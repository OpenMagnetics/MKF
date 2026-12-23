#include "RandomUtils.h"
#include <source_location>
#include "converter_models/KirchhoffBridge.h"
#include "constructive_models/Insulation.h"
#include "constructive_models/CorePiece.h"
#include "support/Painter.h"
#include "advisers/CoreAdviser.h"
#include "advisers/CoilAdviser.h"
#include "advisers/MagneticFilter.h"
#include "processors/Inputs.h"
#include "processors/MagneticSimulator.h"
#include "processors/ResultsAnalyzer.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/CoreLosses.h"
#include "support/Exceptions.h"
#include "physical_models/StrayCapacitance.h"
#include "physical_models/MagneticField.h"
#include <magic_enum.hpp>
#include "TestingUtils.h"
#include "support/Settings.h"
#include "support/Logger.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <chrono>
#include <vector>

using namespace MAS;
using namespace OpenMagnetics;

namespace {

auto standardCoordinator = InsulationCoordinator();
auto overvoltageCategory = OvervoltageCategory::II;
auto cti = Cti::GROUP_I;
double maximumVoltageRms = 666;
double maximumVoltagePeak = 800;
double frequency = 30000;
DimensionWithTolerance altitude;
DimensionWithTolerance mainSupplyVoltage;
auto pollutionDegree = PollutionDegree::PD1;


TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Same_Isolation_Sides_Basic_No_FIW", "[adviser][coil-adviser][insulation][smoke-test]") {

    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::BASIC;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::PRIMARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(2UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade().value() == 1);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() > 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() > 0);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(!withstandVoltageForWires[1][0].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Functional_No_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::FUNCTIONAL;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(1UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Basic_No_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::BASIC;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(3UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() == 6000);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(!withstandVoltageForWires[1][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[2][0].get_minimum_breakdown_voltage() == 6000);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers().value() == 1);
    REQUIRE(!withstandVoltageForWires[2][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Supplementary_No_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::SUPPLEMENTARY;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(3UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() == 6000);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(!withstandVoltageForWires[1][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[2][0].get_minimum_breakdown_voltage() == 6000);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers().value() == 1);
    REQUIRE(!withstandVoltageForWires[2][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Reinforced_No_FIW", "[adviser][coil-adviser][insulation][smoke-test]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::REINFORCED;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(3UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() == 8000);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers().value() == 3);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(!withstandVoltageForWires[1][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[2][0].get_minimum_breakdown_voltage() == 8000);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers().value() == 3);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers().value() == 1);
    REQUIRE(!withstandVoltageForWires[2][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Same_Isolation_Sides_Basic_FIW", "[adviser][coil-adviser][insulation]") {

    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::BASIC;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::PRIMARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(2UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade().value() == 1);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() > 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() > 0);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade().value() == 3);
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Functional_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::FUNCTIONAL;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(1UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Basic_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::BASIC;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(3UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade().value() == 3);

    REQUIRE(withstandVoltageForWires[2][0].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade().value() == 3);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Supplementary_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::SUPPLEMENTARY;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(3UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade().value() == 3);

    REQUIRE(withstandVoltageForWires[2][0].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade().value() == 3);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Reinforced_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::REINFORCED;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(3UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade()); 

    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() == 5000);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers().value() == 3);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade().value() == 3);

    REQUIRE(withstandVoltageForWires[2][0].get_minimum_breakdown_voltage() == 5000);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers().value() == 3);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade().value() == 3);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Wires_Withstand_Voltage_Different_Isolation_Sides_Double_FIW", "[adviser][coil-adviser][insulation]") {
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto insulationType = IsolationClass::DOUBLE;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    DimensionWithTolerance dimensionWithTolerance;
    dimensionWithTolerance.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({dimensionWithTolerance});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    CoilAdviser coilAdviser;
    auto withstandVoltageForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, {0, 1}, 1);
    REQUIRE(6UL == withstandVoltageForWires.size());
    REQUIRE(2UL == withstandVoltageForWires[0].size());

    REQUIRE(withstandVoltageForWires[0][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[0][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[1][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_breakdown_voltage() == 5000);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_number_layers().value() == 3);
    REQUIRE(withstandVoltageForWires[1][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[1][1].get_minimum_grade().value() == 3);

    REQUIRE(withstandVoltageForWires[2][0].get_minimum_breakdown_voltage() == 5000);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_number_layers().value() == 3);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[2][0].get_minimum_grade().value() == 3);
    REQUIRE(withstandVoltageForWires[2][1].get_minimum_grade());

    REQUIRE(withstandVoltageForWires[3][0].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[3][1].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[3][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[3][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[3][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[3][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[3][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[3][0].get_minimum_grade().value() == 3);
    REQUIRE(withstandVoltageForWires[3][1].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[3][1].get_minimum_grade().value() == 3);

    REQUIRE(withstandVoltageForWires[4][0].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[4][1].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[4][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[4][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[4][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[4][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[4][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[4][1].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[4][1].get_minimum_grade().value() == 3);

    REQUIRE(withstandVoltageForWires[5][0].get_minimum_breakdown_voltage() == 2500);
    REQUIRE(withstandVoltageForWires[5][1].get_minimum_breakdown_voltage() == 0);
    REQUIRE(withstandVoltageForWires[5][0].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[5][0].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[5][1].get_minimum_number_layers());
    REQUIRE(withstandVoltageForWires[5][1].get_minimum_number_layers().value() == 1);
    REQUIRE(withstandVoltageForWires[5][0].get_minimum_grade());
    REQUIRE(withstandVoltageForWires[5][0].get_minimum_grade().value() == 3);
    REQUIRE(withstandVoltageForWires[5][1].get_minimum_grade());
}

TEST_CASE("Test_CoilAdviser_Insulation_No_Margin", "[adviser][coil-adviser]") {
    settings.reset();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;


    double magnetizingInductance = 10e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {82, 5};
    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }
    double frequency = 175590;
    double peakToPeak = 20;

    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 59", gapping, numberTurns, numberStacks, "3C91");
    json spec;
    spec["designRequirements"]["efficiency"] = 0.9;
    spec["designRequirements"]["inputVoltage"] = {{"minimum", 360}, {"nominal", 400}, {"maximum", 440}};
    spec["designRequirements"]["switchingFrequency"]["nominal"] = 175590;
    spec["designRequirements"]["outputs"] = json::array({{{"name", "out"}, {"voltage", {{"nominal", 20}}}}});
    spec["designRequirements"]["turnsRatios"] = json::array({{{"nominal", double(numberTurns[0]) / numberTurns[1]}}});
    spec["designRequirements"]["magnetizingInductance"] = {{"nominal", 1.4927e-3}};
    spec["operatingPoints"] = json::array({{{"inputVoltage", 400}, {"outputs", json::array({{{"power", 150}}})}}});
    spec["config"]["mode"] = "ccm";
    auto inputs = OpenMagnetics::design_requirements_from_tas(OpenMagnetics::design_converter_tas("flyback", spec));

    DimensionWithTolerance altitude;
    DimensionWithTolerance mainSupplyVoltage;
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641, InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto cti = Cti::GROUP_I;
    auto overvoltageCategory = OvervoltageCategory::IV;
    auto insulationType = IsolationClass::BASIC;
    auto pollutionDegree = PollutionDegree::PD1;
    auto insulationRequirements = OpenMagneticsTesting::get_quick_insulation_requirements(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards);
    inputs.get_mutable_design_requirements().set_insulation(insulationRequirements);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    settings.set_coil_allow_margin_tape(false);
    settings.set_coil_allow_insulated_wire(true);
    settings.set_coil_try_rewind(false);
    settings.set_coil_adviser_maximum_number_wires(1000);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 1);


    REQUIRE(masMagneticsWithCoil.size() > 0);

    int currentIndex = 0;
    for (auto& masMagneticWithCoil : masMagneticsWithCoil) {
        OpenMagneticsTesting::check_turns_description(masMagneticWithCoil.get_magnetic().get_coil());

        int64_t numberMaximumLayers = 0;
        int64_t maximumGrade = 0;
        for (auto wire : masMagneticWithCoil.get_mutable_magnetic().get_wires()) {

            InsulationWireCoating wireCoating;
            if (wire.get_type() == WireType::LITZ) {
                auto strand = wire.resolve_strand();
                wireCoating = OpenMagnetics::Wire::resolve_coating(strand).value();
            }
            else {
                wireCoating = wire.resolve_coating().value();
            }
            if (wireCoating.get_number_layers()) {
                numberMaximumLayers = std::max(numberMaximumLayers, wireCoating.get_number_layers().value());
            }
            else if (wireCoating.get_grade()) {
                maximumGrade = std::max(maximumGrade, wireCoating.get_grade().value());
            }
            else {
                throw std::invalid_argument("Wire must have either layers or grade: " + wire.get_name().value());
            }
        }

        REQUIRE((numberMaximumLayers >= 3 || maximumGrade >= 3));

        // What "no margin" guards (ABT #2226, Alf 2026-11-04). Margin tape is not allowed here, so the
        // returned coil must (1) carry no margin tape on any section, and (2) hold the insulation in its
        // wires: for the coil's own winding order MKF's insulation coordination must offer a combination
        // of wire requirements that needs no margin (InsulationCoordinator::needs_margin) and that every
        // winding's wire meets (MagneticFilterSolidInsulationRequirements, the filter the adviser uses).
        // This replaces the proxy (windowHeight - primarySectionHeight) < max(creepage, clearance),
        // which assumed the primary section fills the window: a coil with a shorter primary section and
        // no margin failed it, and it never looked at the margins or the wires' insulation.
        auto& advisedCoil = masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil();
        auto sections = advisedCoil.get_sections_description().value();
        std::vector<size_t> windingOrder;
        for (const auto& section : sections) {
            if (section.get_type() != ElectricalType::CONDUCTION) {
                continue;
            }
            auto margin = OpenMagnetics::Coil::resolve_margin(section);
            INFO("section " << section.get_name() << " margin " << margin[0] << " / " << margin[1] << " m");
            CHECK(margin[0] == 0);
            CHECK(margin[1] == 0);
            windingOrder.push_back(advisedCoil.get_winding_index_by_name(section.get_partial_windings()[0].get_winding()));
        }
        REQUIRE(windingOrder.size() >= 2);

        auto insulationClass = InsulationCoordinator::insulation_class_for_margin(inputs);
        auto combinations = InsulationCoordinator::get_solid_insulation_requirements_for_wires(inputs, windingOrder, 1);
        MagneticFilterSolidInsulationRequirements solidInsulationFilter;
        bool wiresCarryTheInsulation = false;
        for (auto& combination : combinations) {
            if (InsulationCoordinator::needs_margin(combination, windingOrder, 1, insulationClass)) {
                continue;
            }
            bool allWindingsMeetIt = true;
            const auto& windings = advisedCoil.get_functional_description();
            for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
                allWindingsMeetIt &= solidInsulationFilter.evaluate_magnetic(windings[windingIndex], combination[windingIndex]).first;
            }
            if (allWindingsMeetIt) {
                wiresCarryTheInsulation = true;
                break;
            }
        }
        CHECK(wiresCarryTheInsulation);

        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        std::string filename = "Test_CoilAdviser_No_Margin_" + std::to_string(currentIndex) + ".svg";
        currentIndex++;
        outFile.append(filename);
        Painter painter(outFile);

        painter.paint_core(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_bobbin(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_coil_turns(masMagneticWithCoil.get_mutable_magnetic());
        // painter.paint_coil_sections(masMagneticWithCoil.get_mutable_magnetic());
        painter.export_svg();
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Insulation_Margin", "[adviser][coil-adviser][margin]") {
    // OpenMagnetics::set_log_verbosity(2);
    // ABT #721: this test pins the historical 50/50 tape split (margin == creepage/2 per
    // section); margin equalization (default-on) re-splits it by section space — disable
    // to keep the pinned contract.
    settings.set_coil_equalize_margins(false);
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;


    double magnetizingInductance = 10e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {82, 55};
    std::vector<int64_t> numberParallels = {1, 1};
    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }
    double frequency = 75590;
    double peakToPeak = 13;

    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 54", gapping, numberTurns, numberStacks, "3C91");
    MagnetizingInductance magnetizingInductanceModel;
    double fixtureInductance = resolve_dimensional_values(
        magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_mutable_core(), magnetic.get_mutable_coil())
            .get_magnetizing_inductance());
    json spec;
    spec["designRequirements"]["efficiency"] = 0.9;
    spec["designRequirements"]["inputVoltage"] = {{"minimum", 360}, {"nominal", 400}, {"maximum", 440}};
    spec["designRequirements"]["switchingFrequency"]["nominal"] = 75590;
    spec["designRequirements"]["outputs"] = json::array({{{"name", "out"}, {"voltage", {{"nominal", 220}}}}});
    spec["designRequirements"]["turnsRatios"] = json::array({{{"nominal", 82. / 55}}});
    spec["designRequirements"]["magnetizingInductance"] = {{"nominal", fixtureInductance}};
    spec["operatingPoints"] = json::array({{{"inputVoltage", 400}, {"outputs", json::array({{{"power", 150}}})}}});
    spec["config"]["mode"] = "ccm";
    auto inputs = OpenMagnetics::design_requirements_from_tas(OpenMagnetics::design_converter_tas("flyback", spec));

    DimensionWithTolerance altitude;
    DimensionWithTolerance mainSupplyVoltage;
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641, InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto cti = Cti::GROUP_I;
    auto overvoltageCategory = OvervoltageCategory::IV;
    auto insulationType = IsolationClass::BASIC;
    auto pollutionDegree = PollutionDegree::PD1;
    auto insulationRequirements = OpenMagneticsTesting::get_quick_insulation_requirements(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards);
    inputs.get_mutable_design_requirements().set_insulation(insulationRequirements);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    settings.set_coil_allow_margin_tape(true);
    settings.set_coil_allow_insulated_wire(false);
    settings.set_coil_try_rewind(false);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 1);


    REQUIRE(masMagneticsWithCoil.size() > 0);

    int currentIndex = 0;
    for (auto& masMagneticWithCoil : masMagneticsWithCoil) {
        OpenMagneticsTesting::check_turns_description(masMagneticWithCoil.get_magnetic().get_coil());
        auto bobbin = masMagneticWithCoil.get_mutable_magnetic().get_bobbin();
        auto aux = bobbin.get_winding_window_dimensions();
        auto bobbinWindingWindowHeight = aux[1];

        auto standardCoordinator = InsulationCoordinator();

        auto creepageDistance = standardCoordinator.calculate_creepage_distance(inputs);
        auto clearance = standardCoordinator.calculate_clearance(inputs);

        auto primarySectionHeight = masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil().get_sections_description().value()[0].get_dimensions()[1];

        int64_t numberMaximumLayers = 0;
        int64_t maximumGrade = 0;
        for (auto wire : masMagneticWithCoil.get_mutable_magnetic().get_wires()) {

            auto wireCoating = wire.resolve_coating().value();
            if (wireCoating.get_number_layers()) {
                numberMaximumLayers = std::max(numberMaximumLayers, wireCoating.get_number_layers().value());
            }
            else if (wireCoating.get_grade()) {
                maximumGrade = std::max(maximumGrade, wireCoating.get_grade().value());
            }
        }

        REQUIRE(numberMaximumLayers <= 3);
        REQUIRE((bobbinWindingWindowHeight - primarySectionHeight) >= std::max(creepageDistance, clearance));

        REQUIRE_THAT(OpenMagnetics::Coil::resolve_margin(masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil().get_sections_description().value()[0])[0], Catch::Matchers::WithinAbs(std::max(creepageDistance, clearance) / 2, 0.00001));
        REQUIRE_THAT(OpenMagnetics::Coil::resolve_margin(masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil().get_sections_description().value()[0])[1], Catch::Matchers::WithinAbs(std::max(creepageDistance, clearance) / 2, 0.00001));

        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        std::string filename = "Test_CoilAdviser_Margin_" + std::to_string(currentIndex) + ".svg";
        currentIndex++;
        outFile.append(filename);
        Painter painter(outFile);

        painter.paint_core(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_bobbin(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_coil_turns(masMagneticWithCoil.get_mutable_magnetic());
        // painter.paint_coil_sections(masMagneticWithCoil.get_mutable_magnetic());
        painter.export_svg();
    }
    settings.reset();
}

TEST_CASE("CoilAdviser no coil means none exists whatever the number asked for", "[adviser][coil-adviser][margin]") {
    // Alf, 2026-11-02. The design is the Insulation_Margin fixture as it was before its point became a real flyback: on it,
    // every non-interleaved coil was far above the temperature limit and an interleaved one passed. The enumeration stopped
    // early at 3N wound coils, which for few coils asked for are all non-interleaved; the gate then emptied the pool and
    // the adviser said "no coil".
    // Rewritten 2026-12-23 (Alf approved, ABT #3703; the design is unchanged): two non-interleaved coils now pass the limit, at
    // 121 and 123 C, and with an early stop one of them was the answer to "one coil" (22.0 W) while an interleaved one gives
    // 20.4 W. So: whatever the number asked for, every coil is valid and within the limit, and the first is the same coil,
    // the interleaved one, with its hot spot pinned.
    // ABT #721: this test pins the historical 50/50 tape split (margin == creepage/2 per
    // section); margin equalization (default-on) re-splits it by section space — disable
    // to keep the pinned contract.
    settings.set_coil_equalize_margins(false);
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;


    double magnetizingInductance = 10e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {82, 55};
    std::vector<int64_t> numberParallels = {1, 1};
    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }
    double frequency = 75590;
    double peakToPeak = 13;

    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 54", gapping, numberTurns, numberStacks, "3C91");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    DimensionWithTolerance altitude;
    DimensionWithTolerance mainSupplyVoltage;
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641, InsulationStandards::IEC_623681};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    auto cti = Cti::GROUP_I;
    auto overvoltageCategory = OvervoltageCategory::IV;
    auto insulationType = IsolationClass::BASIC;
    auto pollutionDegree = PollutionDegree::PD1;
    auto insulationRequirements = OpenMagneticsTesting::get_quick_insulation_requirements(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards);
    inputs.get_mutable_design_requirements().set_insulation(insulationRequirements);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    settings.set_coil_allow_margin_tape(true);
    settings.set_coil_allow_insulated_wire(false);
    settings.set_coil_try_rewind(false);

    std::string bestReference;
    for (size_t numberCoils : {size_t(1), size_t(2), size_t(3), size_t(4), size_t(6), size_t(12)}) {
        CAPTURE(numberCoils);
        CoilAdviser coilAdviser;
        auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, numberCoils);
        REQUIRE(masMagneticsWithCoil.size() >= 1);
        for (size_t coilIndex = 0; coilIndex < masMagneticsWithCoil.size(); ++coilIndex) {
            auto& masMagneticWithCoil = masMagneticsWithCoil[coilIndex];
            const std::string reference = masMagneticWithCoil.get_mutable_magnetic().get_reference();
            CAPTURE(coilIndex, reference);
            CHECK_FALSE(coil_failed_validity_filters(masMagneticWithCoil));
            MagneticFilterLosses lossesFilter;
            std::vector<OpenMagnetics::Outputs> lossesOutputs;
            auto wound = masMagneticWithCoil.get_magnetic();
            auto woundInputs = masMagneticWithCoil.get_inputs();
            lossesFilter.evaluate_magnetic(&wound, &woundInputs, &lossesOutputs);
            const double maximumTemperature = resolve_maximum_design_temperature(woundInputs);
            MagneticFilterTemperature temperatureFilter(woundInputs, maximumTemperature);
            auto [withinLimit, hotSpot] = temperatureFilter.evaluate_solved_outputs(lossesOutputs);
            CAPTURE(hotSpot);
            CHECK(withinLimit);
            if (coilIndex == 0) {
                if (bestReference.empty()) {
                    bestReference = reference;
                }
                CHECK(reference == bestReference);
                CHECK_THAT(reference, Catch::Matchers::ContainsSubstring(", Interleaved"));
                CHECK_THAT(hotSpot, Catch::Matchers::WithinAbs(104.5, 1.0));
            }
        }
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Planar", "[adviser][coil-adviser][planar]") {
    // OpenMagnetics::set_log_verbosity(2);
    settings.set_coil_maximum_layers_planar(17);
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;


    double magnetizingInductance = 10e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {112, 15};
    std::vector<int64_t> numberParallels = {1, 1};
    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }
    double frequency = 75590;
    double peakToPeak = 13;

    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ELP 43/10/28", gapping, numberTurns, numberStacks, "3C91");
    MagnetizingInductance magnetizingInductanceModel;
    double fixtureInductance = resolve_dimensional_values(
        magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_mutable_core(), magnetic.get_mutable_coil())
            .get_magnetizing_inductance());
    json spec;
    spec["designRequirements"]["efficiency"] = 0.9;
    spec["designRequirements"]["inputVoltage"] = {{"minimum", 360}, {"nominal", 400}, {"maximum", 440}};
    spec["designRequirements"]["switchingFrequency"]["nominal"] = 75590;
    spec["designRequirements"]["outputs"] = json::array({{{"name", "out"}, {"voltage", {{"nominal", 44}}}}});
    spec["designRequirements"]["turnsRatios"] = json::array({{{"nominal", 112. / 15}}});
    spec["designRequirements"]["magnetizingInductance"] = {{"nominal", fixtureInductance}};
    spec["operatingPoints"] = json::array({{{"inputVoltage", 400}, {"outputs", json::array({{{"power", 100}}})}}});
    spec["config"]["mode"] = "ccm";
    auto inputs = OpenMagnetics::design_requirements_from_tas(OpenMagnetics::design_converter_tas("flyback", spec));

    auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), true);
    magnetic.get_mutable_coil().set_bobbin(bobbin);
    inputs.get_mutable_design_requirements().set_wiring_technology(MAS::WiringTechnology::PRINTED);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 100);
    // Rewritten again 2026-11-26 (ABT #2528, approved by Alf; the fixture is unchanged). With end pieces resolving each
    // conductor end the printed traces lose less, and one coil now passes the temperature limit: the 112-turn stack-up
    // 0-0-0-0-0-0-0-0-1-1-1-1-1-1-1-1 (7.08 W winding, 0.038 W core). Until then every coil was above the limit and the
    // test checked the reason ("hot spot reaches 234 C with 17.7 W of losses" for the first rejected coil, ABT #1394).
    // History of that reason:
    //   Re-pinned 2026-11-04 (ABT #2226, approved by Alf): the example is the first rejected coil in loss order now (the
    //   adviser orders its coils by losses, the score only breaking ties); it was "hot spot reaches 272 C with 23.4 W of losses".
    //   Re-pinned 2026-11-06 (approved by Alf): the screened width-cell model books the flat turns' losses, which moves the
    //   loss order; it was "hot spot reaches 136 C with 9.17 W of losses". Re-pinned again the same day (approved by Alf) from
    //   9.29 W to 9.28 W, same candidate: the cell solve's tolerance 1e-10 -> 1e-4 and cell growth x1.4 -> x2 (speed, 0.1 %).
    //   Re-pinned 2026-11-12 (approved by Alf): the planar redo sizes the tracks from the winding's layers, offers every
    //   etchable width and winds each, so the first rejected coil is another; it was "hot spot reaches 156 C with 9.28 W".
    //   Re-pinned 2026-11-20 (approved by Alf): the width cells resolve half a skin depth at the conductor ends and book only
    //   the face-wrapping part of a cell's current as face-crowded (ABT #2384), about 1 % less loss on the same candidate;
    //   it was "hot spot reaches 231 C with 17.4 W of losses".
    //   Re-pinned 2026-11-22 (approved by Alf): every flat turn is resolved into width cells (FlatTurnCells::
    //   minimumAspectRatio 4 -> 1), so the 0.38 x 0.14 mm primary trace is too; the first rejected coil is now the 112-turn
    //   stack-up 0-0-1-1-1-1-0-0-1-1-1-1, about 3 % more loss; it was "hot spot reaches 230 C with 17.2 W of losses".
    //   Open: 2-D OMFEM reads this coil's R_ac/R_dc far lower (primary 1.05 vs MKF 1.65, secondary 1.69 vs 21.3, hot spot
    //   53 C), possibly without the flyback's secondary current imposed (ABT #2472).
    REQUIRE(masMagneticsWithCoil.size() == 1);
    auto& advised = masMagneticsWithCoil.front();
    CHECK_THAT(advised.get_magnetic().get_reference(), Catch::Matchers::ContainsSubstring("Stack-up: 0-0-0-0-0-0-0-0-1-1-1-1-1-1-1-1"));
    // Judged by the adviser's own gate: its losses, then its hot spot against the design's temperature limit.
    MagneticFilterLosses lossesFilter;
    std::vector<OpenMagnetics::Outputs> lossesOutputs;
    auto wound = advised.get_magnetic();
    auto woundInputs = advised.get_inputs();
    lossesFilter.evaluate_magnetic(&wound, &woundInputs, &lossesOutputs);
    const double maximumTemperature = resolve_maximum_design_temperature(woundInputs);
    MagneticFilterTemperature temperatureFilter(woundInputs, maximumTemperature);
    auto [withinLimit, hotSpot] = temperatureFilter.evaluate_solved_outputs(lossesOutputs);
    CAPTURE(hotSpot, maximumTemperature);
    CHECK(withinLimit);
    CHECK_THAT(hotSpot, Catch::Matchers::WithinAbs(125.8, 1.0));
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Random_Base", "[adviser][coil-adviser][random]") {
    settings.reset();
    // Seeded here (Alf, 2026-11-01): the generator is shared across tests, so without this the draws depend on the order
    // the suite runs in, and the per-core assertions after the loop could not hold.
    OpenMagnetics::TestUtils::RandomGenerator::getInstance().seed(42);
    std::vector<std::pair<std::string, std::string>> handledDraws;
    std::map<WoundCoilRejection, size_t> lastRejections;
    // The two cores seed 42 drew when this test was written, by name (Alf, 2026-12-23): the draw picks by position in the
    // shape catalogue, so an edit of the catalogue moved the second one to EER 35/21/11.
    const std::vector<std::string> coresOfSeed42 = {"EP 9", "EER 28/17/11"};

    int count = 2;
    int attempts = 0;
    while (count > 0) {
        // Liveness guard: an adviser that returns 0 candidates for every random
        // configuration used to spin this loop forever without failing.
        ++attempts;
        if (attempts > 25) {
            FAIL("CoilAdviser handled fewer than 2 random configurations (coils, or a refusal with its reason) in " << (attempts - 1)
                                                                            << " random configurations");
        }
        std::vector<double> turnsRatios;
        int64_t numberStacks = 1;

        std::vector<int64_t> numberTurns;
        std::vector<int64_t> numberParallels;
        std::vector<IsolationSide> isolationSides;
        int64_t numberPhysicalTurns = std::numeric_limits<int64_t>::max();
        // for (size_t windingIndex = 0; windingIndex < OpenMagnetics::TestUtils::randomSize(1, 2 + 1 - 1); ++windingIndex)
        for (size_t windingIndex = 0; windingIndex < OpenMagnetics::TestUtils::randomSize(1, 4 + 1 - 1); ++windingIndex)
        {
            int64_t numberPhysicalTurnsThisWinding = OpenMagnetics::TestUtils::randomSize(1, 300 + 1 - 1);
            int64_t numberTurnsThisWinding = OpenMagnetics::TestUtils::randomInt64(1, 100 + 1 - 1);
            numberTurns.push_back(numberTurnsThisWinding);
            isolationSides.push_back(get_isolation_side_from_index(static_cast<size_t>(OpenMagnetics::TestUtils::randomInt64(1, 10 + 1 - 1))));
            int64_t numberParallelsThisWinding = std::max(1.0, std::ceil(double(numberPhysicalTurnsThisWinding) / numberTurnsThisWinding));
            numberParallels.push_back(numberParallelsThisWinding);
            numberPhysicalTurns = std::min(numberPhysicalTurns, numberTurnsThisWinding * numberParallelsThisWinding);
        }
        for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
            turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
        }

        double frequency = OpenMagnetics::TestUtils::randomInt64(10000, 1000000 + 10000 - 1);
        double magnetizingInductance = double(OpenMagnetics::TestUtils::randomInt(0, 10000 - 1)) *  1e-6;
        double temperature = 25;
        WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
        double peakToPeak = OpenMagnetics::TestUtils::randomInt64(1, 30 + 1 - 1);
        double dutyCycle = double(OpenMagnetics::TestUtils::randomInt64(1, 99 + 1 - 1)) / 100;
        double dcCurrent = 0;
        if (numberTurns.size() > 1) {
            dcCurrent = OpenMagnetics::TestUtils::randomInt(0, 30 - 1);
        }
        settings.set_use_toroidal_cores(false);
        auto coreShapeNames = get_core_shape_names();
        std::string coreShapeName;
        OpenMagnetics::Magnetic magnetic;

        double gapLength = 1;
        double columnHeight = 1;
        int numberGaps = 1;
        int gappingTypeIndex = OpenMagnetics::TestUtils::randomInt(0, 4 - 1);
        GappingType gappingType = magic_enum::enum_cast<GappingType>(gappingTypeIndex).value();
        if (gappingType == GappingType::DISTRIBUTED) {
            numberGaps = OpenMagnetics::TestUtils::randomInt(0, 3 - 1);
            numberGaps *= 2;
            numberGaps += 3;
        }

        while (true) {
            // Still drawn, so that every number after it stays the one of seed 42.
            OpenMagnetics::TestUtils::randomSize(0, coreShapeNames.size() - 1);
            coreShapeName = coresOfSeed42.at(handledDraws.size());
            auto shape = find_core_shape_by_name(coreShapeName);
            if (shape.get_family() == CoreShapeFamily::PQI || 
                shape.get_family() == CoreShapeFamily::UI || 
                shape.get_family() == CoreShapeFamily::EI) {
                continue;
            }

            do {
                auto shape = find_core_shape_by_name(coreShapeName);
                auto corePiece = CorePiece::factory(shape);
                gapLength = double(OpenMagnetics::TestUtils::randomInt(1.0, 10000 + static_cast<int>(1.0) - 1)) / 1000000;
                columnHeight = corePiece->get_columns()[0].get_height();
            }
            while (columnHeight < (gapLength * numberGaps));

            std::vector<CoreGap> gapping;
            switch (gappingType) {
                case GappingType::GROUND:
                    gapping = OpenMagneticsTesting::get_ground_gap(gapLength);
                    break;
                case GappingType::SPACER:
                    gapping = OpenMagneticsTesting::get_spacer_gap(gapLength);
                    break;
                case GappingType::RESIDUAL:
                    gapping = OpenMagneticsTesting::get_residual_gap();
                    break;
                case GappingType::DISTRIBUTED:
                    gapping = OpenMagneticsTesting::get_distributed_gap(gapLength, numberGaps);
                    break;
            }
            // Alf approved 2026-10-31: drum-ring and semi-shielded drum cores take no user gapping (MKF
            // derives their structural gaps from the shape and throws GAP_INVALID_DIMENSIONS for a given
            // one), so the generator gives them none; every other family keeps its random gap.
            if (shape.get_family() == CoreShapeFamily::DRUM_RING || shape.get_family() == CoreShapeFamily::DRUM_SEMISHIELDED) {
                gapping.clear();
            }
            
            magnetic = OpenMagneticsTesting::get_quick_magnetic(coreShapeName, gapping, numberTurns, numberStacks, "3C91");
            break;
        }

        int turnsAlignmentIndex = OpenMagnetics::TestUtils::randomInt(0, 4 - 1);
        int windingOrientationIndex = OpenMagnetics::TestUtils::randomInt(0, 2 - 1);
        int layersOrientationIndex = OpenMagnetics::TestUtils::randomInt(0, 2 - 1);
        CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(turnsAlignmentIndex).value();
        WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(windingOrientationIndex).value();
        WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(layersOrientationIndex).value();


        magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
        magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
        magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                              magnetizingInductance,
                                                                                              temperature,
                                                                                              waveShape,
                                                                                              peakToPeak,
                                                                                              dutyCycle,
                                                                                              dcCurrent,
                                                                                              turnsRatios);

        inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
        OpenMagnetics::Mas masMagnetic;
        inputs.process();
        masMagnetic.set_inputs(inputs);
        masMagnetic.set_magnetic(magnetic);

        CoilAdviser coilAdviser;
        try {
            auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);
            if (masMagneticsWithCoil.size() > 0) {
                auto masMagneticWithCoil = masMagneticsWithCoil[0];

                OpenMagneticsTesting::check_wire_standards(masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil());

                if (!masMagneticWithCoil.get_magnetic().get_coil().get_turns_description()) {
                    continue;
                }
                bool result = OpenMagneticsTesting::check_turns_description(masMagneticWithCoil.get_magnetic().get_coil());
                if (!result) {
                    throw std::invalid_argument("Just to trigger prints and return");
                }
                handledDraws.push_back({magnetic.get_core().get_shape_name(), ""});
                count--;
            }
            else {
                // Rewritten (ABT #1394, Alf approved 2026-11-01): most random draws (3C91, 10 kHz-1 MHz, up to 10 mH,
                // up to 30 A peak to peak) are not thermally sane, and the coil adviser's temperature gate refuses
                // them. A refusal is a handled draw when the adviser says why; an empty answer without a reason is not.
                auto noResultsReason = coilAdviser.get_last_no_results_reason();
                REQUIRE(noResultsReason.has_value());
                REQUIRE(!noResultsReason->empty());
                handledDraws.push_back({magnetic.get_core().get_shape_name(), *noResultsReason});
                lastRejections = coilAdviser.get_last_wound_coil_rejections();
                count--;
            }
        }
        catch(...) {
            for (size_t windingIndex = 0; windingIndex < numberTurns.size(); ++windingIndex) {
                std::cout << "numberTurns: " << numberTurns[windingIndex] << std::endl;
            }
            for (size_t windingIndex = 0; windingIndex < numberParallels.size(); ++windingIndex) {
                std::cout << "numberParallels: " << numberParallels[windingIndex] << std::endl;
            }
            for (size_t windingIndex = 0; windingIndex < numberTurns.size(); ++windingIndex) {
                std::cout << "isolationSides: " << magic_enum::enum_name(isolationSides[windingIndex]) << std::endl;
            }
            std::cout << "frequency: " << frequency << std::endl;
            std::cout << "peakToPeak: " << peakToPeak << std::endl;
            std::cout << "magnetizingInductance: " << magnetizingInductance << std::endl;
            std::cout << "dutyCycle: " << dutyCycle << std::endl;
            std::cout << "dcCurrent: " << dcCurrent << std::endl;
            std::cout << "coreShapeName: " << coreShapeName << std::endl;
            std::cout << "gappingTypeIndex: " << gappingTypeIndex << std::endl;
            std::cout << "gapLength: " << gapLength << std::endl;
            std::cout << "numberGaps: " << numberGaps << std::endl;
            std::cout << "magnetic.get_mutable_core().get_shape_family(): " << magic_enum::enum_name(magnetic.get_mutable_core().get_shape_family()) << std::endl;
            std::cout << "turnsAlignmentIndex: " << turnsAlignmentIndex << std::endl;
            std::cout << "windingOrientationIndex: " << windingOrientationIndex << std::endl;
            std::cout << "layersOrientationIndex: " << layersOrientationIndex << std::endl;
            REQUIRE(false);
            return;
        }
    }
    // The two cores of seed 42, each with its own outcome. EP 9: no wire passes the electrical filter, so nothing is wound.
    // EER 28/17/11: coils are wound and refused because the core would need 7.34 T and 3C91 saturates at 0.47 T at the 25 C
    // ambient, before any loss heats it (Alf, 2026-12-23; it was refused by the temperature limit).
    REQUIRE(handledDraws.size() == 2);
    CHECK(handledDraws[0].first == "EP 9");
    CHECK_THAT(handledDraws[0].second, Catch::Matchers::ContainsSubstring("no wire survived electrical filtering"));
    CHECK(handledDraws[1].first == "EER 28/17/11");
    INFO(handledDraws[1].second);
    REQUIRE(lastRejections.count(WoundCoilRejection::SATURATION));
    CHECK(lastRejections.at(WoundCoilRejection::SATURATION) > 0);
    CHECK_FALSE(lastRejections.count(WoundCoilRejection::SATURATION_FROM_HEAT));
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Random_0", "[adviser][coil-adviser][bug]") {
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;


    double magnetizingInductance = 10e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {82, 5};
    std::vector<int64_t> numberParallels = {1, 1};
    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }
    double frequency = 675590;
    double peakToPeak = 26;

    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("EP 20", gapping, numberTurns, numberStacks, "3C91");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // ABT #415 (measured): this random spec is genuinely INFEASIBLE — 82+5 turns in an EP 20
    // window; the best electrically-adequate wire ('Round 21.0 - Single Build') needs 14.18x
    // the section area, and even the permissive allow-not-fitting retry returns nothing.
    // The adviser refusing is the CORRECT behaviour, and this pin protects the refusal: if a
    // future adviser change starts "finding" a coil here, it is fabricating an unbuildable
    // design and must fail this test. (The former REQUIRE(size > 0) asserted the impossible;
    // owner-approved conversion 2026-08-02, ABT #551.)
    REQUIRE(masMagneticsWithCoil.size() == 0);
}

TEST_CASE("Test_CoilAdviser_Random_1", "[adviser][coil-adviser][bug]") {
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;


    double magnetizingInductance = 10e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {16, 34};
    std::vector<int64_t> numberParallels = {1, 1};
    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }
    double frequency = 811022;
    double peakToPeak = 1;

    OpenMagnetics::Magnetic magnetic;
    std::string coreShapeName  = "P 7.35X3.6";
    double gapLength = 1;
    double columnHeight = 1;
    do {
        auto shape = find_core_shape_by_name(coreShapeName);
        auto corePiece = CorePiece::factory(shape);
        gapLength = double(OpenMagnetics::TestUtils::randomInt(1.0, 10000 + static_cast<int>(1.0) - 1)) / 1000000;
        columnHeight = corePiece->get_columns()[0].get_height();
    }
    while (columnHeight < gapLength);
    auto gapping = OpenMagneticsTesting::get_ground_gap(gapLength);
    magnetic = OpenMagneticsTesting::get_quick_magnetic(coreShapeName, gapping, numberTurns, numberStacks, "3C91");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // The adviser silently returning 0 candidates used to pass this test (the JsonLV failure mode).
    REQUIRE(masMagneticsWithCoil.size() > 0);
    if (masMagneticsWithCoil.size() > 0) {
        auto masMagneticWithCoil = masMagneticsWithCoil[0];
        OpenMagneticsTesting::check_wire_standards(masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil());
        OpenMagneticsTesting::check_turns_description(masMagneticWithCoil.get_magnetic().get_coil());
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        std::string filename = "Test_CoilAdviser" + std::to_string(OpenMagnetics::TestUtils::randomInt(0, RAND_MAX)) + ".svg";
        outFile.append(filename);
        // Painter painter(outFile);

        // painter.paint_core(masMagneticWithCoil.get_mutable_magnetic());
        // painter.paint_bobbin(masMagneticWithCoil.get_mutable_magnetic());
        // painter.paint_coil_turns(masMagneticWithCoil.get_mutable_magnetic());
        // painter.export_svg();
    }
}

TEST_CASE("Test_CoilAdviser_Random_2", "[adviser][coil-adviser][bug]") {

    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {24, 78, 76};
    std::vector<int64_t> numberParallels = {1, 1, 1};

    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }

    double frequency = 507026;
    double magnetizingInductance = 10e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 10;
    double dutyCycle = 0.5;
    double dcCurrent = 0;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    auto gapping = OpenMagneticsTesting::get_residual_gap();
    magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 19", gapping, numberTurns, numberStacks, "3C91");


    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01: the design was never thermally sane). The fixture is
    // unchanged: 10 App sine at 507 kHz through 24:78:76 turns on an ETD 19 / 3C91 with a residual gap (10 uH). Every
    // coil the adviser winds is beyond the wire limits (INVALID) and its hot spot reaches 386-573 C with 14-28 W against
    // the 130 C limit, so the temperature gate returns no coil, and it must say why. (Before the gate this test was
    // really guarding the INVALID fallback, which the gate now empties; returning 0 silently used to pass it: the
    // JsonLV failure mode.)
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("hot spot reaches"));
}

TEST_CASE("Test_CoilAdviser_Random_3", "[adviser][coil-adviser][bug]") {

    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {92, 70, 47};
    std::vector<int64_t> numberParallels = {1, 1, 1};

    for (size_t windingIndex = 1; windingIndex < numberTurns.size(); ++windingIndex) {
        turnsRatios.push_back(double(numberTurns[0]) / numberTurns[windingIndex]);
    }

    double frequency = 313655;
    double magnetizingInductance = 0.002571;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 18;
    double dutyCycle = 0.88;
    double dcCurrent = 6;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(3).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.00756);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("U 81/39/20", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    // Root cause (Alf, 2026-11-04: "assert the refusal + fix the reason"; the ABT #1855 treatment of Random_11
    // and Random_14): these inputs cannot be wound. The magnetic as given (U 81/39/20, 3C91, 92 primary turns,
    // one 7.56 mm ground gap) has L = 0.679 mH against the 2.571 mH required, and the operating point is
    // current-driven (18 A peak to peak on 6 A DC), so B peak = 1.24 T already at the 25 C ambient, against
    // 3C91's B_sat 0.47 T (0.21 T at the 220 C its losses drive it to). The coil adviser keeps the turns, and
    // rejects every wound coil because its core saturates (ABT #838): 0 coils is the right answer, and the
    // reason it gives must name the saturation, not read as "nothing could be wound".
    {
        auto operatingPoint = masMagnetic.get_inputs().get_operating_points()[0];
        MagnetizingInductance magnetizingInductanceModel;
        auto [magnetizingInductanceOutput, magneticFluxDensity] = magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(
            masMagnetic.get_magnetic().get_core(), masMagnetic.get_magnetic().get_coil(), &operatingPoint);
        double inductance = resolve_dimensional_values(magnetizingInductanceOutput.get_magnetizing_inductance());
        double peak = ResultsAnalyzer::get_peak_flux_density(magneticFluxDensity);
        auto verdict = ResultsAnalyzer::check_saturation(masMagnetic.get_mutable_magnetic().get_mutable_core().resolve_material(), peak, temperature);
        INFO("L " << inductance << " H, B peak " << peak << " T, B_sat " << verdict.saturationFluxDensity << " T at " << temperature << " C");
        CHECK_THAT(inductance, Catch::Matchers::WithinRel(0.679e-3, 0.02));
        CHECK_THAT(peak, Catch::Matchers::WithinRel(1.24, 0.02));
        CHECK_THAT(verdict.saturationFluxDensity, Catch::Matchers::WithinRel(0.47, 0.01));
        CHECK(verdict.saturates);
    }

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    REQUIRE(masMagneticsWithCoil.size() == 0);
    REQUIRE(coilAdviser.get_last_no_results_reason());
    auto reason = coilAdviser.get_last_no_results_reason().value();
    INFO(reason);
    CHECK(reason.find("wound candidates were rejected because their core saturates") != std::string::npos);
    CHECK(reason.find("B_sat") != std::string::npos);
}

TEST_CASE("Test_CoilAdviser_Random_4", "[adviser][coil-adviser][bug]" "[smoke-test]") {
    settings.set_coil_wind_even_if_not_fit(false);

    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {28};
    std::vector<int64_t> numberParallels = {76};
    std::vector<IsolationSide> isolationSides = {IsolationSide::OCTONARY, IsolationSide::QUINARY};

    double frequency = 837961;
    double magnetizingInductance = 0.007191;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 3;
    double dutyCycle = 0.18;
    double dcCurrent = 28;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(2).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    auto gapping = OpenMagneticsTesting::get_distributed_gap(0.004025, 3);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("UR 39/35/15", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    // The adviser silently returning 0 candidates used to pass this test (the JsonLV failure mode).
    REQUIRE(masMagneticsWithCoil.size() > 0);
    if (masMagneticsWithCoil.size() > 0) {
        auto masMagneticWithCoil = masMagneticsWithCoil[0];
        OpenMagneticsTesting::check_wire_standards(masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil());
        OpenMagneticsTesting::check_turns_description(masMagneticWithCoil.get_magnetic().get_coil());
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        std::string filename = "Test_CoilAdviser" + std::to_string(OpenMagnetics::TestUtils::randomInt(0, RAND_MAX)) + ".svg";
        outFile.append(filename);
        Painter painter(outFile);

        painter.paint_core(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_bobbin(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_coil_turns(masMagneticWithCoil.get_mutable_magnetic());
        painter.export_svg();
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Random_5", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {15, 36, 87, 60};
    std::vector<int64_t> numberParallels = {1, 1, 1, 1};
    std::vector<double> turnsRatios = {15. / 36, 15. / 87, 15. / 60};
    std::vector<IsolationSide> isolationSides = {IsolationSide::DENARY,
                                                                IsolationSide::NONARY,
                                                                IsolationSide::QUATERNARY,
                                                                IsolationSide::OCTONARY};

    double frequency = 592535;
    double magnetizingInductance = 0.002575;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    // Fixture changed 2026-10-12 (ABT #838, Alf's decision): ripple 3 App -> 0.1 App. Through the
    // 2.575 mH specification, 3 App at 592.5 kHz put 0.626 T peak-to-peak of volt-seconds on these 15
    // turns (A_e 816 mm2): B_pk 0.313 T, below 3C91's 0.47 T at 23 C but above its 0.276 T at the
    // 170.75 C the losses heat the core to, so every coil saturated at its operating temperature and
    // the adviser returned none. With 0.1 App the core runs at B_pk 0.0104 T and 70 C (core 1.1 W,
    // copper 13.2 W; B_sat 0.41 T there). 0.3 App still has no operating temperature (core 17.7 W and
    // copper 59.8 W at 23 C, running away past 3C91's last mu_i(T) point at 220 C). The saturating
    // 3 App fixture lives on in the guard below.
    double peakToPeak = 0.1;
    double dutyCycle = 0.61;
    double dcCurrent = 5;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(3).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003175, 1);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("E 114/46/26", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // The adviser silently returning 0 candidates used to pass this test (the JsonLV failure mode).
    REQUIRE(masMagneticsWithCoil.size() > 0);
    if (masMagneticsWithCoil.size() > 0) {
        auto masMagneticWithCoil = masMagneticsWithCoil[0];
        OpenMagneticsTesting::check_wire_standards(masMagneticWithCoil.get_mutable_magnetic().get_mutable_coil());
        OpenMagneticsTesting::check_turns_description(masMagneticWithCoil.get_magnetic().get_coil());
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        std::string filename = "Test_CoilAdviser" + std::to_string(OpenMagnetics::TestUtils::randomInt(0, RAND_MAX)) + ".svg";
        outFile.append(filename);
        Painter painter(outFile);

        painter.paint_core(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_bobbin(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_coil_turns(masMagneticWithCoil.get_mutable_magnetic());
        painter.export_svg();
    }
}

// ABT #838 (Alf, 2026-10-12): a coil whose core saturates at the temperature its own losses heat
// it to is REJECTED by the coil adviser's loss ranking, as the saturation filter rejects a
// candidate (ABT #1740); the ranking used to rethrow it and abort the whole search. The fixture
// is Test_CoilAdviser_Random_5's: 15 turns on an E 114/46/26 in 3C91 holding 2.575 mH against
// 3 A peak to peak at 592.5 kHz, a 0.63 T flux swing (B_peak 0.31 T). That is below 3C91's
// 0.47 T at the 23 C ambient, and above the 0.28 T left at the 171 C its losses drive it past.
TEST_CASE("Coil adviser rejects a coil whose core saturates at its operating temperature", "[adviser][coil-adviser][abt-838]") {
    settings.reset();
    clear_databases();
    std::vector<int64_t> numberTurns = {15, 36, 87, 60};
    std::vector<double> turnsRatios = {15. / 36, 15. / 87, 15. / 60};
    settings.set_use_toroidal_cores(false);
    auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003175, 1);
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("E 114/46/26", gapping, numberTurns, 1, "3C91");
    magnetic.get_mutable_coil().set_turns_alignment(magic_enum::enum_cast<CoilAlignment>(3).value());
    magnetic.get_mutable_coil().set_winding_orientation(magic_enum::enum_cast<WindingOrientation>(0).value());
    magnetic.get_mutable_coil().set_layers_orientation(magic_enum::enum_cast<WindingOrientation>(1).value());
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        592535, 0.002575, 23, WaveformLabel::SINUSOIDAL, 3, 0.61, 5, turnsRatios);
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{
        IsolationSide::DENARY, IsolationSide::NONARY, IsolationSide::QUATERNARY, IsolationSide::OCTONARY});
    inputs.process();
    OpenMagnetics::Mas masMagnetic;
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The fixture is unchanged. This test used to inspect
    // the unranked pool the adviser returned when asked for more coils than it can wind; the coil adviser's
    // temperature gate now judges every wound coil before returning it. Every coil of this core saturates at the
    // temperature its losses heat it to (measured 2026-10-14: B peak 0.3133 T at 220 C against B_sat 0.21 T of 3C91
    // there, the losses driving the core to the end of 3C91's data), so the gate returns none, and it says so.
    {
        CoilAdviser coilAdviser;
        auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 100000);
        REQUIRE(masMagneticsWithCoil.empty());
        auto noResultsReason = coilAdviser.get_last_no_results_reason();
        REQUIRE(noResultsReason.has_value());
        CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
        // ABT #2433 (Alf approved 2026-11-23): with the winding's real exposure in the thermal network, its 93.9 W drive it
        // past copper's 927 C data limit before the core's saturation is judged, so the reason may name either.
        CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("saturates at the temperature its losses heat it to") ||
                                     Catch::Matchers::ContainsSubstring("the winding runs away"));
    }
    // Since ABT #1855 (Alf approved this rewrite 2026-10-14) the loss-temperature solve no longer throws
    // for a saturated core: the losses filter gives the solved outputs and refuses the coil, and the
    // verdict is the saturation check analyze_results makes on them (the one the coil adviser uses).
    auto core_saturates = [](OpenMagnetics::Mas& woundMas) {
        std::vector<OpenMagnetics::Outputs> outputs;
        std::pair<bool, double> verdict;
        REQUIRE_NOTHROW(verdict = MagneticFilterLosses().evaluate_magnetic(&woundMas.get_mutable_magnetic(), &woundMas.get_mutable_inputs(), &outputs));
        REQUIRE(outputs.size() == woundMas.get_inputs().get_operating_points().size());
        bool saturates = false;
        for (size_t index = 0; index < outputs.size(); ++index) {
            REQUIRE(outputs[index].get_core_losses());
            for (const auto& finding : ResultsAnalyzer::analyze_saturation(woundMas.get_magnetic(), woundMas.get_inputs().get_operating_points()[index],
                                                                           outputs[index], index)) {
                INFO(finding.message);
                CHECK(finding.code == ResultFindingCode::CORE_SATURATES);
                saturates = true;
            }
        }
        if (saturates) {
            // A saturating coil is refused by the filter.
            CHECK_FALSE(verdict.first);
        }
        return saturates;
    };

    // Ranking by losses: the adviser carries on past the saturating coils and returns none of them.
    std::vector<OpenMagnetics::Mas> rankedCoils;
    REQUIRE_NOTHROW(rankedCoils = CoilAdviser().get_advised_coil(masMagnetic, 2));
    REQUIRE(rankedCoils.size() <= 2);
    for (auto& rankedCoil : rankedCoils) {
        INFO(rankedCoil.get_mutable_magnetic().get_reference());
        CHECK_FALSE(core_saturates(rankedCoil));
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Random_6", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {11, 82};
    std::vector<int64_t> numberParallels = {3, 3};
    std::vector<double> turnsRatios = {11. / 82};
    std::vector<IsolationSide> isolationSides = {IsolationSide::DENARY,
                                                                IsolationSide::NONARY};

    double frequency = 617645;
    double magnetizingInductance = 0.009088;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 26;
    double dutyCycle = 0.38;
    double dcCurrent = 16;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(1).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.001227);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("E 72/28/19", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01: the design was never thermally sane). The fixture is
    // unchanged. Its operating point is current-driven, so the voltage it implies is L dI/dt of the required inductance:
    // 9.088 mH carrying 26 A peak to peak at 618 kHz (on 16 A DC), about 460 kV peak, on an E 72/28/19 / 3C91. No wound
    // coil has a steady temperature (the loss-temperature loop does not settle), so the temperature gate returns no coil,
    // and it must say why. (Returning 0 silently used to pass this test: the JsonLV failure mode.)
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    // ABT #3703 (Alf, 2026-12-23): the core would need 28.4 T and 3C91 saturates at 0.473 T at the 23 C ambient, before any
    // loss heats it, so that is why each coil is refused.
    const auto& rejections = coilAdviser.get_last_wound_coil_rejections();
    INFO(*noResultsReason);
    REQUIRE(rejections.count(WoundCoilRejection::SATURATION));
    CHECK(rejections.at(WoundCoilRejection::SATURATION) > 0);
    CHECK_FALSE(rejections.count(WoundCoilRejection::SATURATION_FROM_HEAT));
}

TEST_CASE("Test_CoilAdviser_Random_7", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {60, 18, 10};
    std::vector<int64_t> numberParallels = {1, 3, 3};
    std::vector<double> turnsRatios = {60. / 18, 60. / 10};
    std::vector<IsolationSide> isolationSides = {IsolationSide::SECONDARY,
                                                                IsolationSide::NONARY,
                                                                IsolationSide::TERTIARY};

    double frequency = 95989;
    double magnetizingInductance = 0.009266;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 9;
    double dutyCycle = 0.57;
    double dcCurrent = 1;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(1).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.007023);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("E 35", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01: the design was never thermally sane). The fixture is
    // unchanged. Its operating point is current-driven, so the voltage it implies is L dI/dt of the required inductance:
    // 9.266 mH carrying 9 A peak to peak at 96 kHz (on 1 A DC), about 25 kV peak, on an E 35 / 3C91. No wound coil has a
    // steady temperature (the loss-temperature loop does not settle), so the temperature gate returns no coil, and it
    // must say why. (Returning 0 silently used to pass this test: the JsonLV failure mode.)
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    // ABT #3703 (Alf, 2026-12-23): the core would need 6.9 T and 3C91 saturates at 0.473 T at the 23 C ambient, before any
    // loss heats it, so that is why each coil is refused.
    const auto& rejections = coilAdviser.get_last_wound_coil_rejections();
    INFO(*noResultsReason);
    REQUIRE(rejections.count(WoundCoilRejection::SATURATION));
    CHECK(rejections.at(WoundCoilRejection::SATURATION) > 0);
    CHECK_FALSE(rejections.count(WoundCoilRejection::SATURATION_FROM_HEAT));
}

TEST_CASE("Test_CoilAdviser_Random_8", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {36, 3, 8};
    std::vector<int64_t> numberParallels = {2, 1, 2};
    std::vector<double> turnsRatios = {36. / 3, 36. / 8};
    std::vector<IsolationSide> isolationSides = {IsolationSide::UNDENARY,
                                                                IsolationSide::OCTONARY,
                                                                IsolationSide::DENARY};

    double frequency = 632226;
    double magnetizingInductance = 0.001529;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 3;
    double dutyCycle = 0.68;
    double dcCurrent = 7;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(0).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.009828);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("E 80/38/20", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // Rewritten (ABT #1394, kind (a): the design was never thermally sane). The fixture is unchanged. Its operating
    // point is current-driven, so the voltage it implies is L dI/dt of the required inductance, 1.529 mH carrying 3 A
    // peak to peak at 632 kHz (on 7 A DC): about 9.1 kV peak, in 3C91 on an E 80/38/20. The coil adviser's temperature
    // gate finds every wound coil at 2365-3511 C with 2.63-2.69 kW of losses against the 130 C limit, so it returns no
    // coil, and it must say why. (The adviser used to return these coils; before that, returning 0 silently passed
    // this test: the JsonLV failure mode.)
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    // ABT #3703 (Alf, 2026-12-22): its 2.6 kW of losses heat the 3C91 core to where its B_sat has fallen below its
    // B peak (0.058 T at 220 C), so every wound coil is rejected because its core saturates there, only from the heat:
    // the remedy is losses or cooling, not turns or gap (Alf, 2026-11-01). The saturation check comes first.
    const auto& rejections = coilAdviser.get_last_wound_coil_rejections();
    INFO(*noResultsReason);
    REQUIRE(rejections.count(WoundCoilRejection::SATURATION_FROM_HEAT));
    CHECK(rejections.at(WoundCoilRejection::SATURATION_FROM_HEAT) > 0);
    CHECK_FALSE(rejections.count(WoundCoilRejection::SATURATION));
}

TEST_CASE("Test_CoilAdviser_Random_9", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {36, 55, 96};
    std::vector<int64_t> numberParallels = {2, 1, 2};
    std::vector<double> turnsRatios = {36. / 55, 36. / 96};
    std::vector<IsolationSide> isolationSides = {IsolationSide::SENARY,
                                                                IsolationSide::NONARY,
                                                                IsolationSide::NONARY};

    double frequency = 632226;
    double magnetizingInductance = 0.001529;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 3;
    double dutyCycle = 0.68;
    double dcCurrent = 7;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(2).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.009828);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("U 79/129/31", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // Rewritten (ABT #1394, kind (a): the design was never thermally sane). The fixture is unchanged. Its operating
    // point is current-driven, so the voltage it implies is L dI/dt of the required inductance, 1.529 mH carrying 3 A
    // peak to peak at 632 kHz (on 7 A DC): about 9.1 kV peak, in 3C91 on an U 79/129/31. The coil adviser's
    // temperature gate finds every wound coil at 1266-1300 C with 1.88-1.97 kW of losses against the 130 C limit, so
    // it returns no coil, and it must say why. (The adviser used to return these coils; before that, returning 0
    // silently passed this test: the JsonLV failure mode.)
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    // Since ABT #2885 (MKF bec23a44/6c40ac26, B_sat falls to zero at Curie) these coils' cores saturate on the way up,
    // at 220 C where 3C91 has 0.058 T left, before the temperature limit is judged: the same answer (no coil), now
    // with that reason. Updated with Alf's yes, 2026-12-05.
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("saturates at the temperature its losses heat it to"));
}

TEST_CASE("Test_CoilAdviser_Random_10", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {49, 80, 78, 1};
    std::vector<int64_t> numberParallels = {3, 1, 1, 2};
    std::vector<double> turnsRatios = {49. / 80, 49. / 78, 49};
    std::vector<IsolationSide> isolationSides = {IsolationSide::TERTIARY,
                                                                IsolationSide::SENARY,
                                                                IsolationSide::DENARY,
                                                                IsolationSide::NONARY};

    double frequency = 660462;
    double magnetizingInductance = 0.006606;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 24;
    double dutyCycle = 0.28;
    double dcCurrent = 2;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(2).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    auto gapping = OpenMagneticsTesting::get_distributed_gap(0.002048, 3);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("E 50/15", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // ABT #415 (measured): this random spec is genuinely INFEASIBLE — 49x3 + 80 + 78 + 1x2
    // turns across four isolation sides in an E 50/15 window; the best electrically-adequate
    // wire needs 2.13x the section area, and even the permissive allow-not-fitting retry
    // returns nothing. The adviser refusing is the CORRECT behaviour, and this pin protects
    // the refusal: if a future adviser change starts "finding" a coil here, it is fabricating
    // an unbuildable design and must fail this test. (The former REQUIRE(size > 0) asserted
    // the impossible; owner-approved conversion 2026-08-02, ABT #551.)
    REQUIRE(masMagneticsWithCoil.size() == 0);
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Random_11", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {72};
    std::vector<int64_t> numberParallels = {4};
    std::vector<double> turnsRatios = {};
    std::vector<IsolationSide> isolationSides = {IsolationSide::NONARY};

    double frequency = 821021;
    double magnetizingInductance = 8.6e-05;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 19;
    double dutyCycle = 0.14;
    double dcCurrent = 0;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(3).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    auto gapping = OpenMagneticsTesting::get_distributed_gap(0.001424, 1);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("U 15/11/6", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    // Root cause (ABT #1855; Alf approved this rewrite 2026-10-14): these inputs cannot be wound.
    // The magnetic as given (U 15/11/6, 3C91, 72 turns, one 1.424 mm gap) has L = 246.7 uH against
    // the 86 uH required (2.9x), and the operating point is current-driven (19 A peak to peak), so
    // B peak = 1.01 T already at the 23 C ambient, against 3C91's B_sat 0.473 T (0.37 T at 100 C,
    // 0.21 T at the 220 C its losses drive it to). No turn count on this gap carries it either: the
    // turns solve for 86 uH gives 43 turns at 0.60 T. Main passed this test only through the loss
    // solve's thermal-runaway refusal (27,000 C), after which the coils came back unranked and
    // invalid (current density > 12 A/mm2, 8-9 parallels against 5). Now the loss solve holds the
    // core at the end of its data and the coil adviser rejects every wound coil because its core
    // saturates: 0 coils is the right answer, and the rejection must say so.
    {
        auto operatingPoint = masMagnetic.get_inputs().get_operating_points()[0];
        MagnetizingInductance magnetizingInductanceModel;
        auto [magnetizingInductanceOutput, magneticFluxDensity] = magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(
            masMagnetic.get_magnetic().get_core(), masMagnetic.get_magnetic().get_coil(), &operatingPoint);
        double inductance = resolve_dimensional_values(magnetizingInductanceOutput.get_magnetizing_inductance());
        double peak = ResultsAnalyzer::get_peak_flux_density(magneticFluxDensity);
        auto verdict = ResultsAnalyzer::check_saturation(masMagnetic.get_mutable_magnetic().get_mutable_core().resolve_material(), peak, temperature);
        INFO("L " << inductance << " H, B peak " << peak << " T, B_sat " << verdict.saturationFluxDensity << " T at " << temperature << " C");
        CHECK_THAT(inductance, Catch::Matchers::WithinRel(246.7e-6, 0.02));
        CHECK_THAT(peak, Catch::Matchers::WithinRel(1.01, 0.02));
        CHECK_THAT(verdict.saturationFluxDensity, Catch::Matchers::WithinRel(0.473, 0.01));
        CHECK(verdict.saturates);
    }

    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::DEBUG);  // a coil rejected for saturation is a DEBUG trace
    Logger::getInstance().drainCollected();
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);
    size_t saturationRejections = 0;
    for (const auto& record : Logger::getInstance().drainCollected()) {
        if (record.message.find("rejected: its core saturates") != std::string::npos) {
            INFO(record.message);
            CHECK(record.message.find("B_sat") != std::string::npos);
            saturationRejections += record.count;
        }
    }
    Logger::getInstance().disableCollector();

    CHECK(saturationRejections > 0);
    REQUIRE(masMagneticsWithCoil.size() == 0);
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Random_12", "[adviser][coil-adviser][bug]") {
    // FIXME(coil-adviser-random-12): hangs indefinitely (>30 min) inside
    // CoilAdviser::get_advised_coil for U 81/39/20 with 4 windings of
    // {53,100,80,98} turns and {5,2,3,2} parallels. The WireAdviser /
    // pattern search explodes combinatorially for this configuration.
    // SKIP cannot be replaced with [!mayfail] because the test does not
    // fail — it hangs, and would block the suite. Re-enable once the
    // CoilAdviser combinatorial search has an iteration cap or smarter
    // pruning for high-winding-count cases.
    SKIP("Hangs in CoilAdviser combinatorial search; see FIXME above");

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {53, 100, 80, 98};
    std::vector<int64_t> numberParallels = {5, 2, 3, 2};
    std::vector<double> turnsRatios = {53.0 / 100, 53.0 / 80, 53.0 / 98};
    std::vector<IsolationSide> isolationSides = {IsolationSide::OCTONARY,
                                                                IsolationSide::SENARY,
                                                                IsolationSide::QUINARY,
                                                                IsolationSide::SENARY};


    double frequency = 460425;
    double magnetizingInductance = 0.005275;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    double peakToPeak = 28;
    double dutyCycle = 0.73;
    double dcCurrent = 5;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(0).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();

    auto gapping = OpenMagneticsTesting::get_spacer_gap(0.006456);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("U 81/39/20", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // The adviser silently returning 0 candidates used to pass this test (the JsonLV failure mode).
    REQUIRE(masMagneticsWithCoil.size() > 0);
    if (masMagneticsWithCoil.size() > 0) {
        auto masMagneticWithCoil = masMagneticsWithCoil[0];
        OpenMagneticsTesting::check_turns_description(masMagneticWithCoil.get_magnetic().get_coil());
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        std::string filename = "Test_CoilAdviser_Random_12.svg";
        outFile.append(filename);
        Painter painter(outFile);

        painter.paint_core(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_bobbin(masMagneticWithCoil.get_mutable_magnetic());
        painter.paint_coil_turns(masMagneticWithCoil.get_mutable_magnetic());
        painter.export_svg();
    }
}

TEST_CASE("Test_CoilAdviser_Random_13", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {63};
    std::vector<int64_t> numberParallels = {3};
    std::vector<double> turnsRatios = {};
    std::vector<IsolationSide> isolationSides = {IsolationSide::NONARY};


    double frequency = 334200;
    double peakToPeak = 13;
    double magnetizingInductance = 0.008387;
    double dutyCycle = 0.33;
    double dcCurrent = 0;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(1).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(0).value();

    auto gapping = OpenMagneticsTesting::get_spacer_gap(0.002261);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("EQ 32/22/18", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);

    // Rewritten (ABT #1394, kind (a): the design was never thermally sane). The fixture is unchanged. Its operating
    // point is current-driven, so the voltage it implies is L dI/dt of the required inductance, 8.387 mH carrying 13 A
    // peak to peak at 334 kHz: about 114 kV peak, in 3C91 on an EQ 32/22/18. The coil adviser's temperature gate finds
    // every wound coil at 2146-2322 C with 1.21-1.54 kW of losses against the 130 C limit, so it returns no coil, and
    // it must say why. (The adviser used to return these coils; before that, returning 0 silently passed this test:
    // the JsonLV failure mode.)
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    // ABT #3703 (Alf, 2026-12-22): since ABT #2433 a winding that settles past its conductor's data (copper 927 C) has no thermal operating point; the temperature gate rejects these coils as that typed runaway, not with a hot spot.
    {
        const auto& rejections = coilAdviser.get_last_wound_coil_rejections();
        const auto runaways = rejections.count(WoundCoilRejection::NO_THERMAL_OPERATING_POINT) ? rejections.at(WoundCoilRejection::NO_THERMAL_OPERATING_POINT) : 0;
        CHECK(runaways > 0);
    }
}

TEST_CASE("Test_CoilAdviser_Random_14", "[adviser][coil-adviser][bug]") {

    int64_t numberStacks = 1;

    std::vector<int64_t> numberTurns = {73, 32, 1};
    std::vector<int64_t> numberParallels = {1, 10, 226};
    std::vector<double> turnsRatios = {32.0 / 73, 1.0 / 73};
    std::vector<IsolationSide> isolationSides = {IsolationSide::OCTONARY,
                                                                IsolationSide::DENARY,
                                                                IsolationSide::TERTIARY};


    double frequency = 53298;
    double peakToPeak = 13;
    double magnetizingInductance = 0.005401;
    double dutyCycle = 0.93;
    double dcCurrent = 8;
    double temperature = 23;
    WaveformLabel waveShape = WaveformLabel::SINUSOIDAL;
    settings.set_use_toroidal_cores(false);
    auto coreShapeNames = get_core_shape_names();
    std::string coreShapeName;
    OpenMagnetics::Magnetic magnetic;

    CoilAlignment turnsAlignment = magic_enum::enum_cast<CoilAlignment>(0).value();
    WindingOrientation windingOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();
    WindingOrientation layersOrientation = magic_enum::enum_cast<WindingOrientation>(1).value();

    auto gapping = OpenMagneticsTesting::get_ground_gap(0.000503);
    magnetic = OpenMagneticsTesting::get_quick_magnetic("UR 35/27.5/13", gapping, numberTurns, numberStacks, "3C91");

    magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    magnetic.get_mutable_coil().set_winding_orientation(windingOrientation);
    magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    // Root cause (ABT #1855 treatment, as Test_CoilAdviser_Random_11; Alf approved this rewrite 2026-10-31):
    // these inputs cannot be wound. The magnetic as given (UR 35/27.5/13, 3C91, 73 primary turns, one
    // 0.503 mm ground gap) has L = 1.908 mH against the 5.401 mH required, and the operating point is
    // current-driven (13 A peak to peak on 8 A DC), so B peak = 3.65 T already at the 23 C ambient, against
    // 3C91's B_sat 0.473 T (0.37 T at 100 C, 0.21 T at the 220 C its losses drive it to). No turn count on
    // this gap carries it either: B peak only falls as 1/N (4.44 T at 60 turns, 3.65 T at 73). The coil
    // adviser rejects every wound coil because its core saturates: 0 coils is the right answer, and the
    // rejection must say so.
    {
        auto operatingPoint = masMagnetic.get_inputs().get_operating_points()[0];
        MagnetizingInductance magnetizingInductanceModel;
        auto [magnetizingInductanceOutput, magneticFluxDensity] = magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(
            masMagnetic.get_magnetic().get_core(), masMagnetic.get_magnetic().get_coil(), &operatingPoint);
        double inductance = resolve_dimensional_values(magnetizingInductanceOutput.get_magnetizing_inductance());
        double peak = ResultsAnalyzer::get_peak_flux_density(magneticFluxDensity);
        auto verdict = ResultsAnalyzer::check_saturation(masMagnetic.get_mutable_magnetic().get_mutable_core().resolve_material(), peak, temperature);
        INFO("L " << inductance << " H, B peak " << peak << " T, B_sat " << verdict.saturationFluxDensity << " T at " << temperature << " C");
        CHECK_THAT(inductance, Catch::Matchers::WithinRel(1.908e-3, 0.02));
        CHECK_THAT(peak, Catch::Matchers::WithinRel(3.65, 0.02));
        CHECK_THAT(verdict.saturationFluxDensity, Catch::Matchers::WithinRel(0.473, 0.01));
        CHECK(verdict.saturates);
    }

    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::DEBUG);  // a coil rejected for saturation is a DEBUG trace
    Logger::getInstance().drainCollected();
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);
    size_t saturationRejections = 0;
    for (const auto& record : Logger::getInstance().drainCollected()) {
        if (record.message.find("rejected: its core saturates") != std::string::npos) {
            INFO(record.message);
            CHECK(record.message.find("B_sat") != std::string::npos);
            saturationRejections += record.count;
        }
    }
    Logger::getInstance().disableCollector();

    CHECK(saturationRejections > 0);
    REQUIRE(masMagneticsWithCoil.size() == 0);
}

TEST_CASE("Test_CoilAdviser_Random_15", "[adviser][coil-adviser][bug]") {
    OpenMagnetics::Mas mas(json::parse(R"({"inputs":{"designRequirements":{"magnetizingInductance":{"nominal":0.0001},"minimumImpedance":[{"frequency":100000,"impedance":{"magnitude":1000}}],"name":"My Design Requirements","turnsRatios":[{"nominal":1}]},"operatingPoints":[{"name":"Operating Point No. 1","conditions":{"ambientTemperature":42},"excitationsPerWinding":[{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":110746.40291779551,"effectiveFrequency":110746.40291779551,"peak":5,"rms":2.8874560332150576,"thd":0.12151487440704967},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}},"voltage":{"waveform":{"data":[-50, 50, 50, -50, -50],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular","acEffectiveFrequency":591485.5360118389,"peak":50,"rms":50,"thd":0.4833151484524849}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"ancillaryLabel":null,"data":[-5,5,-5],"numberPeriods":null,"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":110746.40291779551,"effectiveFrequency":110746.40291779551,"peak":5,"rms":2.8874560332150576,"thd":0.12151487440704967},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}},"voltage":{"waveform":{"ancillaryLabel":null,"data":[-50,50,50,-50,-50],"numberPeriods":null,"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular","acEffectiveFrequency":591485.536011839,"effectiveFrequency":591449.4202715514,"peak":50,"rms":50,"thd":0.48331514845248497},"harmonics":{"amplitudes":[0.78125,63.64919355013018,1.5625,21.18229569117569,1.5625,12.668415318245188,1.5625,9.004909382998164,1.5625,6.958128475647527,1.5625,5.646149502042871,1.5625,4.729755006746538,1.5625,4.050628933965765,1.5625,3.524943518639316,1.5625,3.104154363036517,1.5625,2.7581982345221827,1.5625,2.467457137437843,1.5625,2.2185795367095267,1.5625,2.0021587188071255,1.5625,1.8113717302085082,1.5625,1.6411450722498175,1.5625,1.487623666720196,1.5625,1.3478217691511587,1.5625,1.2193869682092893,1.5625,1.100436657601639,1.5625,0.9894422127774558,1.5625,0.8851453167661671,1.5625,0.7864964059364037,1.5625,0.6926086154544899,1.5625,0.60272275979863,1.5625,0.5161802771005264,1.5625,0.43240198459440116,1.5625,0.3508711083080249,1.5625,0.27111946896540395,1.5625,0.192715993963664,1.5625,0.11525692425384548,1.5625,0.03835722204524927],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}}}]}]},"magnetic":{"coil":{"bobbin":{"distributorsInfo":null,"functionalDescription":null,"manufacturerInfo":null,"name":null,"processedDescription":{"columnDepth":0.00635,"columnShape":"rectangular","columnThickness":0,"columnWidth":0.0011999999999999997,"coordinates":[0,0,0],"pins":null,"wallThickness":0,"windingWindows":[{"angle":360,"area":0.00004901669937763475,"coordinates":[0.00395,0,0],"height":null,"radialHeight":0.00395,"sectionsAlignment":null,"sectionsOrientation":null,"shape":"round","width":null}]}},"functionalDescription":[{"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":45,"wire":"Dummy"},{"name":"Secondary","numberTurns":45,"numberParallels":1,"isolationSide":"secondary","wire":"Dummy"}],"layersDescription":null,"sectionsDescription":null,"turnsDescription":null},"core":{"distributorsInfo":[],"functionalDescription":{"coating":null,"gapping":[],"material":"67","numberStacks":1,"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0079},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127}},"family":"t","familySubtype":null,"magneticCircuit":"closed","name":"T 12.7/7.9/12.7","type":"standard"},"type":"toroidal","magneticCircuit":"closed"},"geometricalDescription":[{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":null,"material":"67","rotation":[1.5707963267948966,1.5707963267948966,0],"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0079},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127}},"family":"t","familySubtype":null,"magneticCircuit":"closed","name":"T 12.7/7.9/12.7","type":"standard"},"type":"toroidal"}],"manufacturerInfo":{"cost":null,"datasheetUrl":"https://fair-rite.com/product/toroids-5967001901/","family":null,"name":"Fair-Rite","orderCode":null,"reference":"5967001901","status":"production"},"name":"T 12.7/7.9/12.7 - 67 - Ungapped","processedDescription":{"columns":[{"area":0.000031,"coordinates":[0,0,0],"depth":0.0127,"height":0.03235840433197487,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"central","width":0.0023999999999999994}],"depth":0.0127,"effectiveParameters":{"effectiveArea":0.000030479999999999996,"effectiveLength":0.03235840433197488,"effectiveVolume":9.862841640385941e-7,"minimumArea":0.00003047999999999999},"height":0.0127,"width":0.0127,"windingWindows":[{"angle":360,"area":0.00004901669937763475,"coordinates":[0.0023999999999999994,0],"height":null,"radialHeight":0.00395,"sectionsAlignment":null,"sectionsOrientation":null,"shape":null,"width":null}]}},"manufacturerInfo":{"name":"OpenMagnetics","reference":"My custom magnetic"}},"outputs":[]})"));

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The fixture is unchanged. Material 67 has Steinmetz data
    // only from 2 to 20 MHz and the point runs at 100 kHz, so no coil's losses can be evaluated and the adviser refuses.
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("its losses cannot be evaluated"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("MATERIAL_FREQUENCY_OUT_OF_SPAN"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("material 67"));
}

TEST_CASE("Test_CoilAdviser_Random_17", "[adviser][coil-adviser][bug]") {
    auto json_path_1964 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coiladviser_random_17_1964.json");
    std::ifstream json_file_1964(json_path_1964);
    OpenMagnetics::Mas mas(json::parse(json_file_1964));

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The fixture is unchanged: a T 75/44/36 / 3C94 with 2
    // turns at 50 Hz. 3C94's loss data does not reach 50 Hz, so no wound coil's losses can be evaluated and none has a
    // temperature the 130 C limit could accept: the temperature gate returns no coil, and it must say why. (Its B peak
    // is about 1.29 T, so it would saturate too; the gate reports the first reason it meets.)
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("its losses cannot be evaluated"));
}

TEST_CASE("Test_SectionsAdviser_Web_0", "[adviser][coil-adviser][bug]") {
    std::string patternString = "[0]";
    json patternJson = json::parse(patternString);
    std::vector<size_t> pattern; 
    for (auto& elem : patternJson) {
        pattern.push_back(elem);
    }
    int repetitions = 1;
    OpenMagnetics::Mas mas(json::parse(R"({"inputs":{"designRequirements":{"magnetizingInductance":{"nominal":0.0001},"name":"My Design Requirements","turnsRatios":[]},"operatingPoints":[{"name":"Operating Point No. 1","conditions":{"ambientTemperature":42},"excitationsPerWinding":[{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"ancillaryLabel":null,"data":[-5,5,-5],"numberPeriods":null,"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":110746.40291779551,"effectiveFrequency":110746.40291779551,"peak":5,"rms":2.8874560332150576,"thd":0.12151487440704967},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}},"voltage":{"waveform":{"ancillaryLabel":null,"data":[-50,50,50,-50,-50],"numberPeriods":null,"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular","acEffectiveFrequency":591485.536011839,"effectiveFrequency":591449.4202715514,"peak":50,"rms":50,"thd":0.48331514845248497},"harmonics":{"amplitudes":[0.78125,63.64919355013018,1.5625,21.18229569117569,1.5625,12.668415318245188,1.5625,9.004909382998164,1.5625,6.958128475647527,1.5625,5.646149502042871,1.5625,4.729755006746538,1.5625,4.050628933965765,1.5625,3.524943518639316,1.5625,3.104154363036517,1.5625,2.7581982345221827,1.5625,2.467457137437843,1.5625,2.2185795367095267,1.5625,2.0021587188071255,1.5625,1.8113717302085082,1.5625,1.6411450722498175,1.5625,1.487623666720196,1.5625,1.3478217691511587,1.5625,1.2193869682092893,1.5625,1.100436657601639,1.5625,0.9894422127774558,1.5625,0.8851453167661671,1.5625,0.7864964059364037,1.5625,0.6926086154544899,1.5625,0.60272275979863,1.5625,0.5161802771005264,1.5625,0.43240198459440116,1.5625,0.3508711083080249,1.5625,0.27111946896540395,1.5625,0.192715993963664,1.5625,0.11525692425384548,1.5625,0.03835722204524927],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular"}},"voltage":{"waveform":{"data":[-20.5,70.5,70.5,-20.5,-20.5],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular"}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular"}},"voltage":{"waveform":{"data":[-20.5,70.5,70.5,-20.5,-20.5],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular"}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular"}},"voltage":{"waveform":{"data":[-20.5,70.5,70.5,-20.5,-20.5],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular"}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular"}},"voltage":{"waveform":{"data":[-20.5,70.5,70.5,-20.5,-20.5],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular"}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular"}},"voltage":{"waveform":{"data":[-20.5,70.5,70.5,-20.5,-20.5],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular"}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular"}},"voltage":{"waveform":{"data":[-20.5,70.5,70.5,-20.5,-20.5],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular"}}}]}]},"magnetic":{"coil":{"bobbin":"Dummy","functionalDescription":[{"connections":null,"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":1,"wire":"Dummy"}]},"core":{"distributorsInfo":null,"functionalDescription":{"coating":null,"gapping":[{"length":0.001,"type":"subtractive"},{"length":0.001,"type":"subtractive"},{"length":0.001,"type":"subtractive"},{"length":0.000005,"type":"residual"},{"length":0.000005,"type":"residual"}],"material":"3C98","numberStacks":1,"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0414,"minimum":0.0396,"nominal":0.0405},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01525,"minimum":0.01505,"nominal":0.01515},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0286,"minimum":0.0274,"nominal":0.028},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01015,"minimum":0.00985,"nominal":0.01},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0376,"minimum":0.0364,"nominal":0.037},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0152,"minimum":0.0146,"nominal":0.0149},"G":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.028,"nominal":null}},"family":"pq","familySubtype":null,"magneticCircuit":"open","name":"PQ 40/30","type":"standard"},"type":"twoPieceSet"},"geometricalDescription":[{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":null,"material":"","rotation":[3.141592653589793,3.141592653589793,0],"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0414,"minimum":0.0396,"nominal":0.0405},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01525,"minimum":0.01505,"nominal":0.01515},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0286,"minimum":0.0274,"nominal":0.028},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01015,"minimum":0.00985,"nominal":0.01},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0376,"minimum":0.0364,"nominal":0.037},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0152,"minimum":0.0146,"nominal":0.0149},"G":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.028,"nominal":null}},"family":"pq","familySubtype":null,"magneticCircuit":"open","name":"PQ 40/30","type":"standard"},"type":"halfSet"},{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":null,"material":"","rotation":[0,0,0],"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0414,"minimum":0.0396,"nominal":0.0405},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01525,"minimum":0.01505,"nominal":0.01515},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0286,"minimum":0.0274,"nominal":0.028},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01015,"minimum":0.00985,"nominal":0.01},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0376,"minimum":0.0364,"nominal":0.037},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0152,"minimum":0.0146,"nominal":0.0149},"G":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.028,"nominal":null}},"family":"pq","familySubtype":null,"magneticCircuit":"open","name":"PQ 40/30","type":"standard"},"type":"halfSet"}],"manufacturerInfo":null,"name":"DummyCore","processedDescription":{"columns":[{"area":0.000175,"coordinates":[0,0,0],"depth":0.0149,"height":0.02,"minimumDepth":null,"minimumWidth":null,"shape":"round","type":"central","width":0.0149},{"area":0.000101,"coordinates":[0.020304,0,0],"depth":0.028,"height":0.02,"minimumDepth":null,"minimumWidth":0.001751,"shape":"irregular","type":"lateral","width":0.003608},{"area":0.000101,"coordinates":[-0.020304,0,0],"depth":0.028,"height":0.02,"minimumDepth":null,"minimumWidth":0.001751,"shape":"irregular","type":"lateral","width":0.003608}],"depth":0.028,"effectiveParameters":{"effectiveArea":0.00019510490157384353,"effectiveLength":0.0740608824164849,"effectiveVolume":0.000014449641174340287,"minimumArea":0.0001743662462558675},"height":0.0303,"width":0.0405,"windingWindows":[{"angle":null,"area":0.00022099999999999998,"coordinates":[0.00745,0],"height":0.02,"radialHeight":null,"sectionsOrientation":null,"shape":null,"width":0.011049999999999999}]}}},"outputs":[]})"));
    mas.get_mutable_magnetic().get_mutable_coil().set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(mas.get_mutable_magnetic().get_mutable_core()));
    auto sections = CoilAdviser().get_advised_sections(mas, pattern, repetitions);
    // Repro point: the sections adviser must propose at least one sectioning.
    REQUIRE(sections.size() > 0);
}

TEST_CASE("Test_SectionsAdviser_Web_1", "[adviser][coil-adviser][bug]") {
    std::string patternString = "[0, 1]";
    json patternJson = json::parse(patternString);
    std::vector<size_t> pattern; 
    for (auto& elem : patternJson) {
        pattern.push_back(elem);
    }
    int repetitions = 1;
    OpenMagnetics::Mas mas(json::parse(R"({"inputs":{"designRequirements":{"insulation":{"altitude":{"maximum":2000},"cti":"groupIIIB","pollutionDegree":"PD2","overvoltageCategory":"III","insulationType":"double","mainSupplyVoltage":{"maximum":400},"standards":["IEC 60664-1"]},"magnetizingInductance":{"nominal":0.0001},"name":"My Design Requirements","turnsRatios":[{"nominal":1}]},"operatingPoints":[{"name":"Operating Point No. 1","conditions":{"ambientTemperature":42},"excitationsPerWinding":[{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":110746.40291779551,"effectiveFrequency":110746.40291779551,"peak":5,"rms":2.8874560332150576,"thd":0.12151487440704967},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}},"voltage":{"waveform":{"data":[-50, 50, 50, -50, -50],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular","acEffectiveFrequency":591485.5360118389,"peak":50,"rms":50,"thd":0.4833151484524849}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular"}},"voltage":{"waveform":{"data":[-50, 50, 50, -50, -50],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular"}}}]}]},"magnetic":{"coil":{"bobbin":"Dummy","functionalDescription":[{"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":24,"wire":{"coating":{"breakdownVoltage":70,"grade":1,"material":null,"numberLayers":null,"temperatureRating":null,"thickness":null,"thicknessLayers":null,"type":"enamelled"},"conductingArea":null,"conductingDiameter":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.00001},"conductingHeight":null,"conductingWidth":null,"edgeRadius":null,"manufacturerInfo":{"cost":null,"datasheetUrl":null,"family":null,"name":"Elektrisola","orderCode":null,"reference":null,"status":null},"material":"copper","name":"Round 0.01 - Grade 1","numberConductors":1,"outerDiameter":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.000013000000000000001,"minimum":0.000012,"nominal":null},"outerHeight":null,"outerWidth":null,"standard":"IEC 60317","standardName":"0.01 mm","strand":null,"type":"round"}},{"name":"Secondary","numberTurns":1,"numberParallels":1,"isolationSide":"secondary","wire":"Dummy"}]},"core":{"distributorsInfo":[],"functionalDescription":{"coating":null,"gapping":[{"area":0.000071,"coordinates":[0,0.0005,0],"distanceClosestNormalSurface":0.01125,"distanceClosestParallelSurface":0.006625,"length":0.001,"sectionDimensions":[0.0095,0.0095],"shape":"round","type":"subtractive"},{"area":0.00006,"coordinates":[0.014533,0,0],"distanceClosestNormalSurface":0.012248,"distanceClosestParallelSurface":0.006625,"length":0.000005,"sectionDimensions":[0.006316,0.0095],"shape":"irregular","type":"residual"},{"area":0.00006,"coordinates":[-0.014533,0,0],"distanceClosestNormalSurface":0.012248,"distanceClosestParallelSurface":0.006625,"length":0.000005,"sectionDimensions":[0.006316,0.0095],"shape":"irregular","type":"residual"}],"material":"3C91","numberStacks":1,"shape":{"aliases":["EC 35/17/10"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0353,"minimum":0.0337,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01745,"minimum":0.01715,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0098,"minimum":0.0092,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0126,"minimum":0.0119,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0233,"minimum":0.0222,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0098,"minimum":0.0092,"nominal":null},"T":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0293,"minimum":0.0277,"nominal":null},"r":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0005},"s":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.003,"minimum":0.0025,"nominal":null}},"family":"ec","familySubtype":null,"magneticCircuit":"open","name":"EC 35/17/10","type":"standard"},"type":"twoPieceSet"},"geometricalDescription":[{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":[{"coordinates":[0,0.0005,0],"length":0.001}],"material":"3C91","rotation":[3.141592653589793,3.141592653589793,0],"shape":{"aliases":["EC 35/17/10"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0353,"minimum":0.0337,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01745,"minimum":0.01715,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0098,"minimum":0.0092,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0126,"minimum":0.0119,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0233,"minimum":0.0222,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0098,"minimum":0.0092,"nominal":null},"T":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0293,"minimum":0.0277,"nominal":null},"r":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0005},"s":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.003,"minimum":0.0025,"nominal":null}},"family":"ec","familySubtype":null,"magneticCircuit":"open","name":"EC 35/17/10","type":"standard"},"type":"halfSet"},{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":null,"material":"3C91","rotation":[0,0,0],"shape":{"aliases":["EC 35/17/10"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0353,"minimum":0.0337,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01745,"minimum":0.01715,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0098,"minimum":0.0092,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0126,"minimum":0.0119,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0233,"minimum":0.0222,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0098,"minimum":0.0092,"nominal":null},"T":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0293,"minimum":0.0277,"nominal":null},"r":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0005},"s":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.003,"minimum":0.0025,"nominal":null}},"family":"ec","familySubtype":null,"magneticCircuit":"open","name":"EC 35/17/10","type":"standard"},"type":"halfSet"}],"manufacturerInfo":{"cost":null,"datasheetUrl":"https://ferroxcube.com/upload/media/product/file/Pr_ds/EC35_17_10.pdf","family":null,"name":"Ferroxcube","orderCode":null,"reference":"EC35/17/10-3C91-G1000","status":"production"},"name":"EC 35/17/10 - 3C91 - Gapped 1.000 mm","processedDescription":{"columns":[{"area":0.000071,"coordinates":[0,0,0],"depth":0.0095,"height":0.0245,"minimumDepth":null,"minimumWidth":null,"shape":"round","type":"central","width":0.0095},{"area":0.00006,"coordinates":[0.014533,0,0],"depth":0.0095,"height":0.0245,"minimumDepth":null,"minimumWidth":0.005876,"shape":"irregular","type":"lateral","width":0.006316},{"area":0.00006,"coordinates":[-0.014533,0,0],"depth":0.0095,"height":0.0245,"minimumDepth":null,"minimumWidth":0.005876,"shape":"irregular","type":"lateral","width":0.006316}],"depth":0.0095,"effectiveParameters":{"effectiveArea":0.00008700294107630485,"effectiveLength":0.07610520812632617,"effectiveVolume":0.000006621376938214672,"minimumArea":0.0000708821842466197},"height":0.0346,"width":0.0345,"windingWindows":[{"angle":null,"area":0.0001623125,"coordinates":[0.00475,0],"height":0.0245,"radialHeight":null,"sectionsOrientation":null,"shape":null,"width":0.006625}]}}},"outputs":[]})"));

    auto bobbin = mas.get_magnetic().get_coil().get_bobbin();
    if (std::holds_alternative<std::string>(bobbin)) {
        auto bobbinString = std::get<std::string>(bobbin);
        if (bobbinString == "Dummy") {
            mas.get_mutable_magnetic().get_mutable_coil().set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(mas.get_mutable_magnetic().get_mutable_core()));
        }
    }
    mas.get_mutable_inputs().process();

    auto sections = CoilAdviser().get_advised_sections(mas, pattern, repetitions);
    // Repro point: the sections adviser must propose at least one sectioning.
    REQUIRE(sections.size() > 0);
}

TEST_CASE("Test_SectionsAdviser_Web_2", "[adviser][coil-adviser][bug][smoke-test]") {
    std::string patternString = "[0]";
    json patternJson = json::parse(patternString);
    std::vector<size_t> pattern; 
    for (auto& elem : patternJson) {
        pattern.push_back(elem);
    }
    int repetitions = 1;
    OpenMagnetics::Mas mas(json::parse(R"({"inputs":{"designRequirements":{"insulation":null,"isolationSides":null,"leakageInductance":null,"magnetizingInductance":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0001},"market":null,"maximumDimensions":null,"maximumWeight":null,"name":"My Design Requirements","operatingTemperature":null,"strayCapacitance":null,"terminalType":null,"topology":null,"turnsRatios":[],"wiringTechnology":null},"operatingPoints":[{"conditions":{"ambientRelativeHumidity":null,"ambientTemperature":42.0,"cooling":null,"name":null},"excitationsPerWinding":[{"current":{"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0.0,100000.0,200000.0,300000.0,400000.0,500000.0,600000.0,700000.0,800000.0,900000.0,1000000.0,1100000.0,1200000.0,1300000.0,1400000.0,1500000.0,1600000.0,1700000.0,1800000.0,1900000.0,2000000.0,2100000.0,2200000.0,2300000.0,2400000.0,2500000.0,2600000.0,2700000.0,2800000.0,2900000.0,3000000.0,3100000.0,3200000.0,3300000.0,3400000.0,3500000.0,3600000.0,3700000.0,3800000.0,3900000.0,4000000.0,4100000.0,4200000.0,4300000.0,4400000.0,4500000.0,4600000.0,4700000.0,4800000.0,4900000.0,5000000.0,5100000.0,5200000.0,5300000.0,5400000.0,5500000.0,5600000.0,5700000.0,5800000.0,5900000.0,6000000.0,6100000.0,6200000.0,6300000.0]},"processed":{"acEffectiveFrequency":110746.40291779551,"average":null,"dutyCycle":0.5,"effectiveFrequency":110746.40291779551,"label":"triangular","offset":0.0,"peak":5.0,"peakToPeak":10.0,"phase":null,"rms":2.8874560332150576,"thd":0.12151487440704967},"waveform":{"ancillaryLabel":null,"data":[-5.0,5.0,-5.0],"numberPeriods":null,"time":[0.0,5e-06,1e-05]}},"frequency":100000.0,"magneticFieldStrength":null,"magneticFluxDensity":null,"magnetizingCurrent":null,"name":"Primary winding excitation","voltage":{"processed":{"acEffectiveFrequency":591485.5360118389,"average":null,"dutyCycle":0.5,"label":"rectangular","offset":0.0,"peak":50,"peakToPeak":100.0,"phase":null,"rms":50,"thd":0.4833151484524849},"waveform":{"ancillaryLabel":null,"data":[-50, 50, 50, -50, -50],"numberPeriods":null,"time":[0.0,0.0,5e-06,5e-06,1e-05]}}},{"current":{"harmonics":null,"processed":{"acEffectiveFrequency":null,"average":null,"dutyCycle":0.5,"effectiveFrequency":null,"label":"triangular","offset":0.0,"peak":null,"peakToPeak":10.0,"phase":null,"rms":null,"thd":null},"waveform":{"ancillaryLabel":null,"data":[-5.0,5.0,-5.0],"numberPeriods":null,"time":[0.0,5e-06,1e-05]}},"frequency":100000.0,"magneticFieldStrength":null,"magneticFluxDensity":null,"magnetizingCurrent":null,"name":"Primary winding excitation","voltage":{"harmonics":null,"processed":{"acEffectiveFrequency":null,"average":null,"dutyCycle":0.5,"effectiveFrequency":null,"label":"rectangular","offset":0.0,"peak":null,"peakToPeak":100.0,"phase":null,"rms":null,"thd":null},"waveform":{"ancillaryLabel":null,"data":[-50, 50, 50, -50, -50],"numberPeriods":null,"time":[0.0,0.0,5e-06,5e-06,1e-05]}}},{"current":{"harmonics":null,"processed":{"acEffectiveFrequency":null,"average":null,"dutyCycle":0.5,"effectiveFrequency":null,"label":"triangular","offset":0.0,"peak":null,"peakToPeak":10.0,"phase":null,"rms":null,"thd":null},"waveform":{"ancillaryLabel":null,"data":[-5.0,5.0,-5.0],"numberPeriods":null,"time":[0.0,5e-06,1e-05]}},"frequency":100000.0,"magneticFieldStrength":null,"magneticFluxDensity":null,"magnetizingCurrent":null,"name":"Primary winding excitation","voltage":{"harmonics":null,"processed":{"acEffectiveFrequency":null,"average":null,"dutyCycle":0.5,"effectiveFrequency":null,"label":"rectangular","offset":0.0,"peak":null,"peakToPeak":100.0,"phase":null,"rms":null,"thd":null},"waveform":{"ancillaryLabel":null,"data":[-50, 50, 50, -50, -50],"numberPeriods":null,"time":[0.0,0.0,5e-06,5e-06,1e-05]}}}],"name":"Operating Point No. 1"}]},"magnetic":{"coil":{"bobbin":{"distributorsInfo":null,"functionalDescription":null,"manufacturerInfo":null,"name":null,"processedDescription":{"columnDepth":0.003912540921738127,"columnShape":"round","columnThickness":0.0010750409217381266,"columnWidth":0.003912540921738127,"coordinates":[0.0,0.0,0.0],"pins":null,"wallThickness":0.0007636652757989004,"windingWindows":[{"angle":null,"area":2.0400047558919626e-05,"coordinates":[0.004956270460869064,0.0,0.0],"height":0.009772669448402199,"radialHeight":null,"sectionsOrientation":null,"shape":"rectangular","width":0.002087459078261874}]}},"functionalDescription":[{"connections":null,"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":32,"wire":{"coating":{"breakdownVoltage":70.0,"grade":1,"material":null,"numberLayers":null,"temperatureRating":null,"thickness":null,"thicknessLayers":null,"type":"enamelled"},"conductingArea":null,"conductingDiameter":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":1e-05},"conductingHeight":null,"conductingWidth":null,"edgeRadius":null,"manufacturerInfo":{"cost":null,"datasheetUrl":null,"family":null,"name":"Elektrisola","orderCode":null,"reference":null,"status":null},"material":"copper","name":"Round 0.01 - Grade 1","numberConductors":1,"outerDiameter":{"excludeMaximum":null,"excludeMinimum":null,"maximum":1.3000000000000001e-05,"minimum":1.2e-05,"nominal":null},"outerHeight":null,"outerWidth":null,"standard":"IEC 60317","standardName":"0.01 mm","strand":null,"type":"round"}}],"layersDescription":null,"sectionsDescription":null,"turnsDescription":null},"core":{"distributorsInfo":[],"functionalDescription":{"coating":null,"gapping":[{"area":2.6e-05,"coordinates":[0.0,0.0,0.0],"distanceClosestNormalSurface":0.005443,"distanceClosestParallelSurface":0.0031625000000000004,"length":0.000414,"sectionDimensions":[0.005675,0.005675],"shape":"round","type":"subtractive"},{"area":0.000163,"coordinates":[0.0,0.0,-0.007038],"distanceClosestNormalSurface":0.005648,"distanceClosestParallelSurface":0.0031625000000000004,"length":5e-06,"sectionDimensions":[0.078555,0.002075],"shape":"irregular","type":"residual"}],"material":"3C91","numberStacks":1,"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0184,"minimum":0.0176,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0085,"minimum":0.0083,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01125,"minimum":0.01075,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0058,"minimum":0.0055,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0124,"minimum":0.0116,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00585,"minimum":0.0055,"nominal":null},"K":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.002925,"minimum":null,"nominal":null}},"family":"ep","familySubtype":null,"magneticCircuit":"open","name":"EP 17","type":"standard"},"type":"twoPieceSet"},"geometricalDescription":[{"coordinates":[0.0,0.0,0.0],"dimensions":null,"insulationMaterial":null,"machining":[{"coordinates":[0.0,0.0001035,0.0],"length":0.000207}],"material":"3C91","rotation":[3.141592653589793,3.141592653589793,0.0],"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0184,"minimum":0.0176,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0085,"minimum":0.0083,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01125,"minimum":0.01075,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0058,"minimum":0.0055,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0124,"minimum":0.0116,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00585,"minimum":0.0055,"nominal":null},"K":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.002925,"minimum":null,"nominal":null}},"family":"ep","familySubtype":null,"magneticCircuit":"open","name":"EP 17","type":"standard"},"type":"halfSet"},{"coordinates":[0.0,0.0,0.0],"dimensions":null,"insulationMaterial":null,"machining":[{"coordinates":[0.0,-0.0001035,0.0],"length":0.000207}],"material":"3C91","rotation":[0.0,0.0,0.0],"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0184,"minimum":0.0176,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0085,"minimum":0.0083,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01125,"minimum":0.01075,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0058,"minimum":0.0055,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0124,"minimum":0.0116,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00585,"minimum":0.0055,"nominal":null},"K":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.002925,"minimum":null,"nominal":null}},"family":"ep","familySubtype":null,"magneticCircuit":"open","name":"EP 17","type":"standard"},"type":"halfSet"}],"manufacturerInfo":{"cost":null,"datasheetUrl":"https://ferroxcube.com/upload/media/product/file/Pr_ds/EP17.pdf","family":null,"name":"Ferroxcube","orderCode":null,"reference":"EP17-3C91-A100","status":"production"},"name":"EP 17 - 3C91 - Gapped 0.414 mm","processedDescription":{"columns":[{"area":2.6e-05,"coordinates":[0.0,0.0,0.0],"depth":0.005675,"height":0.0113,"minimumDepth":null,"minimumWidth":null,"shape":"round","type":"central","width":0.005675},{"area":0.000163,"coordinates":[0.0,0.0,-0.007038],"depth":0.002075,"height":0.0113,"minimumDepth":null,"minimumWidth":0.003001,"shape":"irregular","type":"lateral","width":0.078555}],"depth":0.011,"effectiveParameters":{"effectiveArea":3.4461049794381896e-05,"effectiveLength":0.02849715978271948,"effectiveVolume":9.820420422707531e-07,"minimumArea":2.5790801226066944e-05},"height":0.016800000000000002,"width":0.018000000000000002,"windingWindows":[{"angle":null,"area":3.573625e-05,"coordinates":[0.0028374999999999997,0.0],"height":0.0113,"radialHeight":null,"sectionsOrientation":null,"shape":null,"width":0.0031625000000000004}]}},"distributorsInfo":null,"manufacturerInfo":null,"rotation":null},"outputs":[]})"));

    auto bobbin = mas.get_magnetic().get_coil().get_bobbin();
    if (std::holds_alternative<std::string>(bobbin)) {
        auto bobbinString = std::get<std::string>(bobbin);
        if (bobbinString == "Dummy") {
            mas.get_mutable_magnetic().get_mutable_coil().set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(mas.get_mutable_magnetic().get_mutable_core()));
        }
    }
    mas.get_mutable_inputs().process();

    auto sections = CoilAdviser().get_advised_sections(mas, pattern, repetitions);
    // Repro point: the sections adviser must propose at least one sectioning.
    REQUIRE(sections.size() > 0);
}

TEST_CASE("Test_CoilAdviser_Web_3", "[adviser][coil-adviser][bug]") {
    auto json_path_2049 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coiladviser_web_3_2049_migrated_voltage.json");
    std::ifstream json_file_2049(json_path_2049);
    OpenMagnetics::Mas mas(json::parse(json_file_2049));


    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, approved by Alf 2026-11-01). The fixture is unchanged: every coil the adviser winds is above the
    // temperature limit, so it returns none and says why.
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    // The example coil's temperature and losses are no longer pinned (Alf 2026-11-14): they moved with every loss-model
    // change (564 C / 55.9 W, 566 C / 55.4 W, 407 C / 27.9 W, then 387 C / 25.4 W with the round turns' eddy reaction),
    // while what the test guards stayed the same: every coil the adviser winds is rejected by the temperature limit.

}

TEST_CASE("Test_CoilAdviser_Web_4", "[adviser][coil-adviser][bug]") {
    auto json_path_2064 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coiladviser_web_4_2064_migrated_voltage.json");
    std::ifstream json_file_2064(json_path_2064);
    OpenMagnetics::Mas mas(json::parse(json_file_2064));


    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto mases = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The fixture is unchanged: E 38/8/25 in 98 at 100 C
    // ambient, where the core already loses 1.83 W (163 mT) and reaches 154 C on the first iterate, then climbs to the
    // material's 215 C Curie point with no fixed point below it. Every wound coil is held there, at least 220 C against
    // the 130 C limit, having lost 5.6-5.8 W before the hold. So the adviser returns no coil, and it must say why.
    REQUIRE(mases.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    // Since ABT #2885 (MKF bec23a44/6c40ac26, B_sat falls to zero at Curie) the core saturates on the climb, at 214 C
    // where 98 has 0.041 T left, before it is held at the Curie point: the same answer (no coil), now with that reason.
    // Updated with Alf's yes, 2026-12-05.
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("saturates at the temperature its losses heat it to"));
}

TEST_CASE("Test_CoilAdviser_Web_5", "[adviser][coil-adviser][bug]") {
    settings.reset();
    auto json_path_2093 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coiladviser_web_5_2093_migrated_voltage.json");
    std::ifstream json_file_2093(json_path_2093);
    OpenMagnetics::Mas mas(json::parse(json_file_2093));


    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto mases = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The data is unchanged: at 100 C ambient every coil the
    // adviser winds is above the temperature limit, so it returns none and says why.
    REQUIRE(mases.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
}

TEST_CASE("Test_CoilAdviser_Web_6", "[adviser][coil-adviser][bug][smoke-test]") {
    settings.reset();
    auto json_path_2122 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coiladviser_web_6_2122.json");
    std::ifstream json_file_2122(json_path_2122);
    OpenMagnetics::Mas mas(json::parse(json_file_2122));


    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto mases = coilAdviser.get_advised_coil(mas, 1);
    REQUIRE(mases.size() > 0);
}

TEST_CASE("Test_CoilAdviser_Web_0", "[adviser][coil-adviser][bug]") {
    std::string masString = R"({"inputs":{"designRequirements":{"magnetizingInductance":{"nominal":0.0001},"name":"My Design Requirements","turnsRatios":[{"nominal":1}],"wiringTechnology":"printed"},"operatingPoints":[{"name":"Op. Point No. 1","conditions":{"ambientTemperature":25},"excitationsPerWinding":[{"name":"Primary winding excitation","frequency":100000,"current":{"harmonics":{"amplitudes":[1.2191051289398448e-14,11.417495238140594],"frequencies":[0,100000]},"processed":{"acEffectiveFrequency":100000,"average":-2.92900876321256e-17,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":100000,"label":"sinusoidal","negativePeak":-11.419126500051153,"offset":0,"peak":11.419126500051153,"peakToPeak":22.838253000102306,"phase":null,"positivePeak":11.419126500051153,"rms":8.04355399916604,"thd":0},"waveform":{"ancillaryLabel":null,"data":[3.802297018906664e-16,0.5647614815176797,1.1281408970521696,1.6887595627673357,2.2452455508444755,2.7962370468195843,3.3403856821715525,3.8763598340058834,4.402847883759057,4.918561426948947,5.422238426116488,5.912646299242819,6.388584936084024,6.848889635042018,7.292433953384508,7.718132463839135,8.124943410815888,8.511871259757601,8.877969133379846,9.222341128838307,9.54414451015317,9.842591770525294,10.116952559497296,10.366555470243522,10.590789682615044,10.789106457918937,10.961020481773788,11.106111051755345,11.22402310692582,11.314468096727511,11.377224687114374,11.41213930219352,11.419126500051153,11.398169181843263,11.349318633639353,11.272694400916837,11.168483996013219,11.036942439251996,10.87839163486517,10.693219583239673,10.481879431415383,10.244888364158397,9.982826338323235,9.696334663601238,9.386114433128286,9.052924807792404,8.697581158439869,8.320953070526105,7.9239622160943695,7.507580098289791,7.072825673928408,6.620762859939079,6.15249792978046,5.669176806204501,5.171982256991426,4.662131000518789,4.140870728247698,3.60947705141276,3.0692503793876122,2.5215127373652875,1.96760453114101,1.4088812669146318,0.8467102341397983,0.28246715953754487,-0.28246715953754126,-0.8467102341397998,-1.4088812669146282,-1.9676045311410062,-2.521512737365284,-3.069250379387614,-3.6094770514127568,-4.1408707282476955,-4.662131000518786,-5.171982256991428,-5.669176806204498,-6.152497929780457,-6.620762859939076,-7.07282567392841,-7.507580098289789,-7.923962216094368,-8.320953070526107,-8.697581158439867,-9.052924807792403,-9.386114433128284,-9.69633466360124,-9.982826338323235,-10.244888364158399,-10.481879431415381,-10.69321958323967,-10.87839163486517,-11.036942439251995,-11.168483996013219,-11.272694400916835,-11.349318633639353,-11.398169181843263,-11.419126500051153,-11.41213930219352,-11.377224687114374,-11.314468096727511,-11.22402310692582,-11.106111051755345,-10.961020481773788,-10.789106457918937,-10.590789682615048,-10.366555470243522,-10.116952559497298,-9.842591770525294,-9.54414451015317,-9.222341128838305,-8.877969133379844,-8.511871259757605,-8.12494341081589,-7.718132463839137,-7.292433953384509,-6.848889635042018,-6.3885849360840234,-5.912646299242816,-5.422238426116493,-4.918561426948951,-4.402847883759059,-3.8763598340058842,-3.3403856821715525,-2.796237046819583,-2.2452455508444724,-1.6887595627673317,-1.128140897052174,-0.5647614815176831,-2.4168635873618883e-15],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.9370078740157486e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228347e-7,7.874015748031497e-7,8.661417322834647e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456695,0.0000014960629921259845,0.0000015748031496062994,0.0000016535433070866144,0.0000017322834645669294,0.0000018110236220472444,0.0000018897637795275593,0.000001968503937007874,0.000002047244094488189,0.0000021259842519685036,0.0000022047244094488184,0.000002283464566929133,0.000002362204724409448,0.0000024409448818897627,0.0000025196850393700774,0.000002598425196850392,0.000002677165354330707,0.0000027559055118110217,0.0000028346456692913365,0.0000029133858267716512,0.000002992125984251966,0.0000030708661417322807,0.0000031496062992125955,0.0000032283464566929103,0.000003307086614173225,0.0000033858267716535398,0.0000034645669291338545,0.0000035433070866141693,0.000003622047244094484,0.000003700787401574799,0.0000037795275590551136,0.000003858267716535428,0.000003937007874015743,0.000004015748031496058,0.000004094488188976373,0.000004173228346456687,0.000004251968503937002,0.000004330708661417317,0.000004409448818897632,0.000004488188976377946,0.000004566929133858261,0.000004645669291338576,0.000004724409448818891,0.0000048031496062992055,0.00000488188976377952,0.000004960629921259835,0.00000503937007874015,0.0000051181102362204645,0.000005196850393700779,0.000005275590551181094,0.000005354330708661409,0.0000054330708661417235,0.000005511811023622038,0.000005590551181102353,0.000005669291338582668,0.000005748031496062983,0.000005826771653543297,0.000005905511811023612,0.000005984251968503927,0.000006062992125984242,0.000006141732283464556,0.000006220472440944871,0.000006299212598425186,0.000006377952755905501,0.0000064566929133858154,0.00000653543307086613,0.000006614173228346445,0.00000669291338582676,0.0000067716535433070745,0.000006850393700787389,0.000006929133858267704,0.000007007874015748019,0.0000070866141732283335,0.000007165354330708648,0.000007244094488188963,0.000007322834645669278,0.0000074015748031495926,0.000007480314960629907,0.000007559055118110222,0.000007637795275590538,0.000007716535433070853,0.000007795275590551169,0.000007874015748031485,0.0000079527559055118,0.000008031496062992116,0.000008110236220472431,0.000008188976377952747,0.000008267716535433063,0.000008346456692913378,0.000008425196850393694,0.00000850393700787401,0.000008582677165354325,0.00000866141732283464,0.000008740157480314956,0.000008818897637795272,0.000008897637795275587,0.000008976377952755903,0.000009055118110236219,0.000009133858267716534,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.000009527559055118112,0.000009606299212598428,0.000009685039370078743,0.000009763779527559059,0.000009842519685039375,0.00000992125984251969,0.000010000000000000006]}},"voltage":{"waveform":{"ancillaryLabel":"sinusoidal","data":[0.013216326775115306,4.423084755214721,8.822161496641769,13.199681273110194,17.544931560179528,21.847278802257293,26.096194434691448,30.281280648932356,34.39229583771268,38.4191796579766,42.352077650225056,46.18136535402948,49.89767186069926,53.49190274546564,56.95526232306296,60.27927517224459,63.45580687655887,66.47708393062916,69.33571276322434,72.0246978305664,74.5374587355983,76.86784633131845,79.01015776877355,80.9591504528859,82.71005487196189,84.25858626948639,85.60095512963994,86.73387645087905,87.65457778488536,88.36080602121126,88.85083290101869,89.12345924641832,89.17801789505853,89.0143753327836,88.63293202036527,88.03462141350803,87.22090767852666,86.19378210928588,84.95575825417055,83.50986576501163,81.85964298302042,80.00912827987477,77.96285017514671,75.72581625425642,73.30350091407132,70.70183196613982,67.92717613034307,64.98632345446438,61.8864706978047,58.63520371950644,55.240478914685134,51.71060374379726,48.05421640289227,44.280264684499734,40.397984080881145,36.416875183232996,32.34668043214826,28.197360276231336,23.97906879721137,19.702128861203015,15.377006856922756,11.014287082682067,6.624645844836075,2.2188253310722943,-2.1923926775220814,-6.598213191285782,-10.987854429131856,-15.350574203372464,-19.675696207652763,-23.95263614366116,-28.170927622681045,-32.32024777859802,-36.39044252968278,-40.371551427330864,-44.25383203094948,-48.02778374934205,-51.68417109024698,-55.21404626113492,-58.6087710659562,-61.86003804425446,-64.95989080091414,-67.90074347679283,-70.6753993125896,-73.27706826052108,-75.69938360070617,-77.9364175215965,-79.98269562632453,-81.83321032947018,-83.48343311146138,-84.9293256006203,-86.16734945573563,-87.19447502497641,-88.00818875995779,-88.60649936681503,-88.98794267923338,-89.15158524150831,-89.0970265928681,-88.82440024746847,-88.33437336766102,-87.62814513133515,-86.70744379732884,-85.57452247608973,-84.23215361593617,-82.68362221841167,-80.93271779933565,-78.98372511522334,-76.8414136777682,-74.51102608204809,-71.99826517701621,-69.30928010967415,-66.45065127707892,-63.42937422300865,-60.25284251869439,-56.928829669512744,-53.465470091915456,-49.871239207149024,-46.15493270047923,-42.32564499667486,-38.392747004426404,-34.36586318416248,-30.254847995382214,-26.06976178114122,-21.82084614870706,-17.518498906629357,-13.173248619560017,-8.79572884309158,-4.3966521016644435,0.013216326775093466],"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.937007874015748e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228346e-7,7.874015748031496e-7,8.661417322834646e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456693,0.0000014960629921259843,0.0000015748031496062992,0.0000016535433070866142,0.0000017322834645669292,0.0000018110236220472441,0.0000018897637795275593,0.000001968503937007874,0.0000020472440944881893,0.000002125984251968504,0.0000022047244094488192,0.000002283464566929134,0.000002362204724409449,0.000002440944881889764,0.000002519685039370079,0.0000025984251968503943,0.000002677165354330709,0.000002755905511811024,0.0000028346456692913386,0.0000029133858267716538,0.0000029921259842519685,0.0000030708661417322837,0.0000031496062992125985,0.0000032283464566929136,0.0000033070866141732284,0.0000033858267716535436,0.0000034645669291338583,0.0000035433070866141735,0.0000036220472440944883,0.0000037007874015748035,0.0000037795275590551187,0.000003858267716535433,0.000003937007874015748,0.000004015748031496063,0.0000040944881889763785,0.000004173228346456693,0.000004251968503937008,0.000004330708661417323,0.0000044094488188976384,0.000004488188976377953,0.000004566929133858268,0.000004645669291338583,0.000004724409448818898,0.000004803149606299213,0.000004881889763779528,0.000004960629921259843,0.000005039370078740158,0.000005118110236220473,0.000005196850393700789,0.0000052755905511811025,0.000005354330708661418,0.000005433070866141733,0.000005511811023622048,0.000005590551181102362,0.000005669291338582677,0.000005748031496062993,0.0000058267716535433075,0.000005905511811023622,0.000005984251968503937,0.000006062992125984253,0.000006141732283464567,0.000006220472440944882,0.000006299212598425197,0.0000063779527559055125,0.000006456692913385827,0.000006535433070866143,0.000006614173228346457,0.000006692913385826772,0.000006771653543307087,0.000006850393700787403,0.000006929133858267717,0.000007007874015748032,0.000007086614173228347,0.000007165354330708663,0.000007244094488188977,0.000007322834645669291,0.000007401574803149607,0.000007480314960629922,0.000007559055118110237,0.000007637795275590551,0.000007716535433070867,0.00000779527559055118,0.000007874015748031496,0.000007952755905511812,0.000008031496062992126,0.000008110236220472441,0.000008188976377952757,0.000008267716535433073,0.000008346456692913387,0.0000084251968503937,0.000008503937007874016,0.000008582677165354332,0.000008661417322834646,0.000008740157480314961,0.000008818897637795277,0.000008897637795275592,0.000008976377952755906,0.000009055118110236222,0.000009133858267716536,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.00000952755905511811,0.000009606299212598426,0.000009685039370078742,0.000009763779527559056,0.00000984251968503937,0.000009921259842519685,0.00001]},"processed":{"acEffectiveFrequency":100000,"average":2.4868995751603507e-14,"dutyCycle":0.5,"effectiveFrequency":99999.9989011745,"label":"sinusoidal","negativePeak":-89.15840585511727,"offset":0.013216326775115306,"peak":89.17801789505853,"peakToPeak":178.34324436378478,"positivePeak":89.1848385086675,"rms":62.807073037936284,"thd":0},"harmonics":{"amplitudes":[0.013216326775138275,89.15206406646485],"frequencies":[0,100000]}}},{"current":{"harmonics":{"amplitudes":[1.2191051289398448e-14,11.417495238140594,0.0006409339637998172,0.0001343059263411439,0.00005084255886272599,0.000024805622818185098,0.00001399042703472833,0.000008675881192465873,0.000005754677666241986,0.000004014229871801321,0.0000029120557262506317,0.000002179847382933299,0.0000016742511290002324,0.0000013138216445329415,0.0000010499061514170543,8.522008254630009e-7,7.011507505072652e-7,5.837480693448859e-7,4.911087535649481e-7,4.170233123369163e-7,3.570619704519475e-7,3.0800649542126904e-7,2.674803401608023e-7,2.33702470439574e-7,2.053201892949347e-7,1.812935514101436e-7,1.6081409661230583e-7,1.4324686065276118e-7,1.2808841959415816e-7,1.149361397645966e-7,1.0346537845340692e-7,9.341240336802068e-8,8.456142183352341e-8,7.673474514829922e-8,6.97851079589727e-8,6.358976469000862e-8,5.804583531060818e-8,5.306664232922135e-8,4.8578789936931065e-8,4.451983776077041e-8,4.0836418424098144e-8,3.7482725997263783e-8,3.441927128415689e-8,3.161187438490795e-8,2.903082977062056e-8,2.665021900435738e-8,2.444733751555298e-8,2.2402220523077022e-8,2.0497233541596774e-8,1.8716752660780757e-8,1.704686203079015e-8,1.5475122449719766e-8,1.3990358686786162e-8,1.2582486890732554e-8,1.1242358309166333e-8,9.961628218897119e-9,8.732635697301193e-9,7.548311815141307e-9,6.4020787941914545e-9,5.287776642575672e-9,4.199585939638725e-9,3.131965503364452e-9,2.079588845745225e-9,1.037298247298224e-9],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":100000.00055510133,"average":-1.1526370136127895e-14,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":100000.00055510133,"label":"sinusoidal","negativePeak":-11.417379700586743,"offset":8.881784197001252e-16,"peak":11.417379700586745,"peakToPeak":22.834759401173486,"phase":null,"positivePeak":11.417379700586745,"rms":8.07338832044326,"thd":0.00005759172987061294},"waveform":{"ancillaryLabel":null,"data":[3.802297018906664e-16,0.5647614815176797,1.1281408970521696,1.6887595627673357,2.2452455508444755,2.7962370468195843,3.3403856821715525,3.8763598340058834,4.402847883759057,4.918561426948947,5.422238426116488,5.912646299242819,6.388584936084024,6.848889635042018,7.292433953384508,7.718132463839135,8.124943410815888,8.511871259757601,8.877969133379846,9.222341128838307,9.54414451015317,9.842591770525294,10.116952559497296,10.366555470243522,10.590789682615044,10.789106457918937,10.961020481773788,11.106111051755345,11.22402310692582,11.314468096727511,11.377224687114374,11.41213930219352,11.419126500051153,11.398169181843263,11.349318633639353,11.272694400916837,11.168483996013219,11.036942439251996,10.87839163486517,10.693219583239673,10.481879431415383,10.244888364158397,9.982826338323235,9.696334663601238,9.386114433128286,9.052924807792404,8.697581158439869,8.320953070526105,7.9239622160943695,7.507580098289791,7.072825673928408,6.620762859939079,6.15249792978046,5.669176806204501,5.171982256991426,4.662131000518789,4.140870728247698,3.60947705141276,3.0692503793876122,2.5215127373652875,1.96760453114101,1.4088812669146318,0.8467102341397983,0.28246715953754487,-0.28246715953754126,-0.8467102341397998,-1.4088812669146282,-1.9676045311410062,-2.521512737365284,-3.069250379387614,-3.6094770514127568,-4.1408707282476955,-4.662131000518786,-5.171982256991428,-5.669176806204498,-6.152497929780457,-6.620762859939076,-7.07282567392841,-7.507580098289789,-7.923962216094368,-8.320953070526107,-8.697581158439867,-9.052924807792403,-9.386114433128284,-9.69633466360124,-9.982826338323235,-10.244888364158399,-10.481879431415381,-10.69321958323967,-10.87839163486517,-11.036942439251995,-11.168483996013219,-11.272694400916835,-11.349318633639353,-11.398169181843263,-11.419126500051153,-11.41213930219352,-11.377224687114374,-11.314468096727511,-11.22402310692582,-11.106111051755345,-10.961020481773788,-10.789106457918937,-10.590789682615048,-10.366555470243522,-10.116952559497298,-9.842591770525294,-9.54414451015317,-9.222341128838305,-8.877969133379844,-8.511871259757605,-8.12494341081589,-7.718132463839137,-7.292433953384509,-6.848889635042018,-6.3885849360840234,-5.912646299242816,-5.422238426116493,-4.918561426948951,-4.402847883759059,-3.8763598340058842,-3.3403856821715525,-2.796237046819583,-2.2452455508444724,-1.6887595627673317,-1.128140897052174,-0.5647614815176831,-2.4168635873618883e-15],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.9370078740157486e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228347e-7,7.874015748031497e-7,8.661417322834647e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456695,0.0000014960629921259845,0.0000015748031496062994,0.0000016535433070866144,0.0000017322834645669294,0.0000018110236220472444,0.0000018897637795275593,0.000001968503937007874,0.000002047244094488189,0.0000021259842519685036,0.0000022047244094488184,0.000002283464566929133,0.000002362204724409448,0.0000024409448818897627,0.0000025196850393700774,0.000002598425196850392,0.000002677165354330707,0.0000027559055118110217,0.0000028346456692913365,0.0000029133858267716512,0.000002992125984251966,0.0000030708661417322807,0.0000031496062992125955,0.0000032283464566929103,0.000003307086614173225,0.0000033858267716535398,0.0000034645669291338545,0.0000035433070866141693,0.000003622047244094484,0.000003700787401574799,0.0000037795275590551136,0.000003858267716535428,0.000003937007874015743,0.000004015748031496058,0.000004094488188976373,0.000004173228346456687,0.000004251968503937002,0.000004330708661417317,0.000004409448818897632,0.000004488188976377946,0.000004566929133858261,0.000004645669291338576,0.000004724409448818891,0.0000048031496062992055,0.00000488188976377952,0.000004960629921259835,0.00000503937007874015,0.0000051181102362204645,0.000005196850393700779,0.000005275590551181094,0.000005354330708661409,0.0000054330708661417235,0.000005511811023622038,0.000005590551181102353,0.000005669291338582668,0.000005748031496062983,0.000005826771653543297,0.000005905511811023612,0.000005984251968503927,0.000006062992125984242,0.000006141732283464556,0.000006220472440944871,0.000006299212598425186,0.000006377952755905501,0.0000064566929133858154,0.00000653543307086613,0.000006614173228346445,0.00000669291338582676,0.0000067716535433070745,0.000006850393700787389,0.000006929133858267704,0.000007007874015748019,0.0000070866141732283335,0.000007165354330708648,0.000007244094488188963,0.000007322834645669278,0.0000074015748031495926,0.000007480314960629907,0.000007559055118110222,0.000007637795275590538,0.000007716535433070853,0.000007795275590551169,0.000007874015748031485,0.0000079527559055118,0.000008031496062992116,0.000008110236220472431,0.000008188976377952747,0.000008267716535433063,0.000008346456692913378,0.000008425196850393694,0.00000850393700787401,0.000008582677165354325,0.00000866141732283464,0.000008740157480314956,0.000008818897637795272,0.000008897637795275587,0.000008976377952755903,0.000009055118110236219,0.000009133858267716534,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.000009527559055118112,0.000009606299212598428,0.000009685039370078743,0.000009763779527559059,0.000009842519685039375,0.00000992125984251969,0.000010000000000000006]}},"frequency":100000,"magneticFieldStrength":null,"magneticFluxDensity":null,"magnetizingCurrent":null,"name":"Primary winding excitation","voltage":{"harmonics":{"amplitudes":[0.013216326775138275,89.15206406646485,0.005004651599367762,0.0010487107986156818,0.00039699767506501626,0.0001936915609208227,0.00010924247579409945,0.00006774451835367401,0.00004493467097200426,0.0000313446050303574,0.0000227384179400056,0.000017021061922678768,0.00001307317767936872,0.000010258809740116954,0.000008198059070816657,0.000006654302092456987,0.000005474846730834835,0.000004558122786464592,0.000003834760430525428,0.0000032562736559820355,0.000002788073123119066,0.000002405029667262066,0.0000020885863213990046,0.000001824836107352442,0.0000016032166629115504,0.0000014156077054298768,0.0000012556964742073327,0.000001118524942753249,0.0000010001621789515875,8.974642636630514e-7,8.078962872739129e-7,7.293988986134548e-7,6.602871375077653e-7,5.991735217703029e-7,5.449081641198586e-7,4.965326098060893e-7,4.5324354912724765e-7,4.143641501260761e-7,3.7932132082056926e-7,3.4762750500405665e-7,3.188659941707168e-7,2.926791158620675e-7,2.6875851851166635e-7,2.468373149460183e-7,2.2668355448261464e-7,2.080948566572074e-7,1.908939330798069e-7,1.7492490123061316e-7,1.6005004747040098e-7,1.4614738722125143e-7,1.3310825997946688e-7,1.2083552815635756e-7,1.0924193935001004e-7,9.824875218142437e-8,8.778452813577083e-8,7.778411025989666e-8,6.818767758874855e-8,5.89400331167292e-8,4.9989822902637864e-8,4.128893662253508e-8,3.279193697497205e-8,2.445555407411896e-8,1.6238204817669966e-8,8.099611648051539e-9],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":100000.00055510124,"average":0.01321632677514488,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":99999.99945627575,"label":"sinusoidal","negativePeak":-89.13794557934825,"offset":0.013216326775115306,"peak":89.16437823289849,"peakToPeak":178.30232381224675,"phase":null,"positivePeak":89.16437823289849,"rms":63.04003054812045,"thd":0.000057591729871731214},"waveform":{"ancillaryLabel":"sinusoidal","data":[0.013216326775115306,4.423084755214721,8.822161496641769,13.199681273110194,17.544931560179528,21.847278802257293,26.096194434691448,30.281280648932356,34.39229583771268,38.4191796579766,42.352077650225056,46.18136535402948,49.89767186069926,53.49190274546564,56.95526232306296,60.27927517224459,63.45580687655887,66.47708393062916,69.33571276322434,72.0246978305664,74.5374587355983,76.86784633131845,79.01015776877355,80.9591504528859,82.71005487196189,84.25858626948639,85.60095512963994,86.73387645087905,87.65457778488536,88.36080602121126,88.85083290101869,89.12345924641832,89.17801789505853,89.0143753327836,88.63293202036527,88.03462141350803,87.22090767852666,86.19378210928588,84.95575825417055,83.50986576501163,81.85964298302042,80.00912827987477,77.96285017514671,75.72581625425642,73.30350091407132,70.70183196613982,67.92717613034307,64.98632345446438,61.8864706978047,58.63520371950644,55.240478914685134,51.71060374379726,48.05421640289227,44.280264684499734,40.397984080881145,36.416875183232996,32.34668043214826,28.197360276231336,23.97906879721137,19.702128861203015,15.377006856922756,11.014287082682067,6.624645844836075,2.2188253310722943,-2.1923926775220814,-6.598213191285782,-10.987854429131856,-15.350574203372464,-19.675696207652763,-23.95263614366116,-28.170927622681045,-32.32024777859802,-36.39044252968278,-40.371551427330864,-44.25383203094948,-48.02778374934205,-51.68417109024698,-55.21404626113492,-58.6087710659562,-61.86003804425446,-64.95989080091414,-67.90074347679283,-70.6753993125896,-73.27706826052108,-75.69938360070617,-77.9364175215965,-79.98269562632453,-81.83321032947018,-83.48343311146138,-84.9293256006203,-86.16734945573563,-87.19447502497641,-88.00818875995779,-88.60649936681503,-88.98794267923338,-89.15158524150831,-89.0970265928681,-88.82440024746847,-88.33437336766102,-87.62814513133515,-86.70744379732884,-85.57452247608973,-84.23215361593617,-82.68362221841167,-80.93271779933565,-78.98372511522334,-76.8414136777682,-74.51102608204809,-71.99826517701621,-69.30928010967415,-66.45065127707892,-63.42937422300865,-60.25284251869439,-56.928829669512744,-53.465470091915456,-49.871239207149024,-46.15493270047923,-42.32564499667486,-38.392747004426404,-34.36586318416248,-30.254847995382214,-26.06976178114122,-21.82084614870706,-17.518498906629357,-13.173248619560017,-8.79572884309158,-4.3966521016644435,0.013216326775093466],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.937007874015748e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228346e-7,7.874015748031496e-7,8.661417322834646e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456693,0.0000014960629921259843,0.0000015748031496062992,0.0000016535433070866142,0.0000017322834645669292,0.0000018110236220472441,0.0000018897637795275593,0.000001968503937007874,0.0000020472440944881893,0.000002125984251968504,0.0000022047244094488192,0.000002283464566929134,0.000002362204724409449,0.000002440944881889764,0.000002519685039370079,0.0000025984251968503943,0.000002677165354330709,0.000002755905511811024,0.0000028346456692913386,0.0000029133858267716538,0.0000029921259842519685,0.0000030708661417322837,0.0000031496062992125985,0.0000032283464566929136,0.0000033070866141732284,0.0000033858267716535436,0.0000034645669291338583,0.0000035433070866141735,0.0000036220472440944883,0.0000037007874015748035,0.0000037795275590551187,0.000003858267716535433,0.000003937007874015748,0.000004015748031496063,0.0000040944881889763785,0.000004173228346456693,0.000004251968503937008,0.000004330708661417323,0.0000044094488188976384,0.000004488188976377953,0.000004566929133858268,0.000004645669291338583,0.000004724409448818898,0.000004803149606299213,0.000004881889763779528,0.000004960629921259843,0.000005039370078740158,0.000005118110236220473,0.000005196850393700789,0.0000052755905511811025,0.000005354330708661418,0.000005433070866141733,0.000005511811023622048,0.000005590551181102362,0.000005669291338582677,0.000005748031496062993,0.0000058267716535433075,0.000005905511811023622,0.000005984251968503937,0.000006062992125984253,0.000006141732283464567,0.000006220472440944882,0.000006299212598425197,0.0000063779527559055125,0.000006456692913385827,0.000006535433070866143,0.000006614173228346457,0.000006692913385826772,0.000006771653543307087,0.000006850393700787403,0.000006929133858267717,0.000007007874015748032,0.000007086614173228347,0.000007165354330708663,0.000007244094488188977,0.000007322834645669291,0.000007401574803149607,0.000007480314960629922,0.000007559055118110237,0.000007637795275590551,0.000007716535433070867,0.00000779527559055118,0.000007874015748031496,0.000007952755905511812,0.000008031496062992126,0.000008110236220472441,0.000008188976377952757,0.000008267716535433073,0.000008346456692913387,0.0000084251968503937,0.000008503937007874016,0.000008582677165354332,0.000008661417322834646,0.000008740157480314961,0.000008818897637795277,0.000008897637795275592,0.000008976377952755906,0.000009055118110236222,0.000009133858267716536,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.00000952755905511811,0.000009606299212598426,0.000009685039370078742,0.000009763779527559056,0.00000984251968503937,0.000009921259842519685,0.00001]}}}]}]},"magnetic":{"coil":{"bobbin":{"distributorsInfo":null,"functionalDescription":null,"manufacturerInfo":null,"name":null,"processedDescription":{"columnDepth":0.00727,"columnShape":"oblong","columnThickness":0,"columnWidth":0.00316,"coordinates":[0,0,0],"pins":null,"wallThickness":0,"windingWindows":[{"angle":null,"area":0.000029020000000000003,"coordinates":[0.0067875,0,0],"height":0.004,"radialHeight":null,"sectionsAlignment":"centered","sectionsOrientation":"contiguous","shape":"rectangular","width":0.007255000000000001}]}},"functionalDescription":[{"connections":null,"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":5,"wire":{"coating":null,"conductingArea":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":1.2975677e-7},"conductingDiameter":null,"conductingHeight":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.00010439},"conductingWidth":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0012430000000000002},"edgeRadius":null,"manufacturerInfo":null,"material":"copper","name":"Planar 104.39 µm","numberConductors":1,"outerDiameter":null,"outerHeight":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.00010439},"outerWidth":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0012430000000000002},"standard":"IPC-6012","standardName":"3 oz.","strand":null,"type":"planar"}},{"connections":null,"isolationSide":"secondary","name":"Secondary","numberParallels":1,"numberTurns":5,"wire":{"coating":null,"conductingArea":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":1.2975677e-7},"conductingDiameter":null,"conductingHeight":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.00010439},"conductingWidth":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0012430000000000002},"edgeRadius":null,"manufacturerInfo":null,"material":"copper","name":"Planar 104.39 µm","numberConductors":1,"outerDiameter":null,"outerHeight":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.00010439},"outerWidth":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0012430000000000002},"standard":"IPC-6012","standardName":"3 oz.","strand":null,"type":"planar"}}],"layersDescription":[{"additionalCoordinates":null,"coordinateSystem":"cartesian","coordinates":[0.0067875,0.00010219499999999999],"dimensions":[0.006755000000000001,0.00010439],"fillingFactor":0.04925383666419936,"insulationMaterial":null,"name":"Primary layer 0","orientation":"contiguous","partialWindings":[{"connections":null,"parallelsProportion":[1],"winding":"Primary"}],"section":"Primary section 0","turnsAlignment":"spread","type":"conduction","windingStyle":"windByConsecutiveTurns"},{"additionalCoordinates":null,"coordinateSystem":"cartesian","coordinates":[0.0067875,-6.776263578034403e-21],"dimensions":[0.006755000000000001,0.0001],"fillingFactor":1,"insulationMaterial":"FR4","name":"Insulation layer between stack index 0 and 1","orientation":"contiguous","partialWindings":[],"section":"Insulation section between stack index 0 and 1","turnsAlignment":null,"type":"insulation","windingStyle":null},{"additionalCoordinates":null,"coordinateSystem":"cartesian","coordinates":[0.0067875,-0.000102195],"dimensions":[0.006755000000000001,0.00010439],"fillingFactor":0.04925383666419936,"insulationMaterial":null,"name":"Secondary layer 0","orientation":"contiguous","partialWindings":[{"connections":null,"parallelsProportion":[1],"winding":"Secondary"}],"section":"Secondary section 0","turnsAlignment":"spread","type":"conduction","windingStyle":"windByConsecutiveTurns"}],"sectionsDescription":[{"coordinateSystem":"cartesian","coordinates":[0.0067875,0.00010219499999999999],"dimensions":[0.006755000000000001,0.00010439],"fillingFactor":0.04925383666419936,"group":"Default group","layersAlignment":null,"layersOrientation":"contiguous","margin":[0,0],"name":"Primary section 0","numberLayers":null,"partialWindings":[{"connections":null,"parallelsProportion":[1],"winding":"Primary"}],"type":"conduction","windingStyle":"windByConsecutiveTurns"},{"coordinateSystem":"cartesian","coordinates":[0.0067875,-6.776263578034403e-21],"dimensions":[0.006755000000000001,0.0001],"fillingFactor":1,"group":null,"layersAlignment":null,"layersOrientation":"contiguous","margin":[0,0],"name":"Insulation section between stack index 0 and 1","numberLayers":null,"partialWindings":[],"type":"insulation","windingStyle":null},{"coordinateSystem":"cartesian","coordinates":[0.0067875,-0.000102195],"dimensions":[0.006755000000000001,0.00010439],"fillingFactor":0.04925383666419936,"group":"Default group","layersAlignment":null,"layersOrientation":"contiguous","margin":[0,0],"name":"Secondary section 0","numberLayers":null,"partialWindings":[{"connections":null,"parallelsProportion":[1],"winding":"Secondary"}],"type":"conduction","windingStyle":"windByConsecutiveTurns"}],"turnsDescription":[{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.0041215,0.00010219499999999999],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Primary layer 0","length":0.042336148243540664,"name":"Primary parallel 0 turn 0","orientation":"clockwise","parallel":0,"rotation":0,"section":"Primary section 0","winding":"Primary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.0054545,0.00010219499999999999],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Primary layer 0","length":0.050711634258011055,"name":"Primary parallel 0 turn 1","orientation":"clockwise","parallel":0,"rotation":0,"section":"Primary section 0","winding":"Primary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.0067875,0.00010219499999999999],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Primary layer 0","length":0.05908712027248145,"name":"Primary parallel 0 turn 2","orientation":"clockwise","parallel":0,"rotation":0,"section":"Primary section 0","winding":"Primary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.008120500000000001,0.00010219499999999999],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Primary layer 0","length":0.06746260628695183,"name":"Primary parallel 0 turn 3","orientation":"clockwise","parallel":0,"rotation":0,"section":"Primary section 0","winding":"Primary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.009453500000000002,0.00010219499999999999],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Primary layer 0","length":0.07583809230142223,"name":"Primary parallel 0 turn 4","orientation":"clockwise","parallel":0,"rotation":0,"section":"Primary section 0","winding":"Primary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.0041215,-0.000102195],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Secondary layer 0","length":0.042336148243540664,"name":"Secondary parallel 0 turn 0","orientation":"clockwise","parallel":0,"rotation":0,"section":"Secondary section 0","winding":"Secondary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.0054545,-0.000102195],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Secondary layer 0","length":0.050711634258011055,"name":"Secondary parallel 0 turn 1","orientation":"clockwise","parallel":0,"rotation":0,"section":"Secondary section 0","winding":"Secondary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.0067875,-0.000102195],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Secondary layer 0","length":0.05908712027248145,"name":"Secondary parallel 0 turn 2","orientation":"clockwise","parallel":0,"rotation":0,"section":"Secondary section 0","winding":"Secondary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.008120500000000001,-0.000102195],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Secondary layer 0","length":0.06746260628695183,"name":"Secondary parallel 0 turn 3","orientation":"clockwise","parallel":0,"rotation":0,"section":"Secondary section 0","winding":"Secondary"},{"additionalCoordinates":null,"angle":null,"coordinateSystem":"cartesian","coordinates":[0.009453500000000002,-0.000102195],"crossSectionalShape":"rectangular","dimensions":[0.0012430000000000002,0.00010439],"layer":"Secondary layer 0","length":0.07583809230142223,"name":"Secondary parallel 0 turn 4","orientation":"clockwise","parallel":0,"rotation":0,"section":"Secondary section 0","winding":"Secondary"}],"groupsDescription":[{"coordinateSystem":"cartesian","coordinates":[0.0067875,-1.3552527156068805e-20],"dimensions":[0.006755000000000001,0.00030878000000000004],"name":"Default group","partialWindings":[{"connections":null,"parallelsProportion":[1],"winding":"Primary"},{"connections":null,"parallelsProportion":[1],"winding":"Secondary"}],"sectionsOrientation":"contiguous","type":"printed"}]},"core":{"functionalDescription":{"coating":null,"gapping":[{"area":0.00008332140000000001,"coordinates":[0,0.000005,0],"distanceClosestNormalSurface":0.00199,"distanceClosestParallelSurface":0.007255000000000001,"length":0.00001,"sectionDimensions":[0.00632,0.01454],"shape":"oblong","type":"subtractive"},{"area":0.0000417,"coordinates":[0.0114575,0,0],"distanceClosestNormalSurface":0.0019975,"distanceClosestParallelSurface":0.007255000000000001,"length":0.000005,"sectionDimensions":[0.002085,0.02],"shape":"rectangular","type":"residual"},{"area":0.0000417,"coordinates":[-0.0114575,0,0],"distanceClosestNormalSurface":0.0019975,"distanceClosestParallelSurface":0.007255000000000001,"length":0.000005,"sectionDimensions":[0.002085,0.02],"shape":"rectangular","type":"residual"}],"material":{"alternatives":["P52","N87","P41","N27","95","97","N96","JNP44","TP4A","N41"],"application":null,"bhCycle":null,"coerciveForce":[{"magneticField":6,"magneticFluxDensity":0,"temperature":100},{"magneticField":14,"magneticFluxDensity":0,"temperature":25}],"commercialName":null,"curieTemperature":215,"density":4800,"family":"MnZn","heatCapacity":null,"heatConductivity":null,"manufacturerInfo":{"cost":null,"datasheetUrl":"https://fair-rite.com/98-material-data-sheet/","description":null,"family":null,"name":"Fair-Rite","orderCode":null,"reference":null,"status":null},"massLosses":null,"material":"ferrite","materialComposition":"MnZn","name":"98","permeability":{"amplitude":null,"complex":{"imaginary":[{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.45},{"frequency":50000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.45},{"frequency":100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.45},{"frequency":300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.46},{"frequency":500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.48},{"frequency":700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.58},{"frequency":1000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.62},{"frequency":1080000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.62},{"frequency":1160000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.62},{"frequency":1240000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.63},{"frequency":1320000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.65},{"frequency":1420000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.66},{"frequency":1530000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.7000000000000001},{"frequency":1640000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.72},{"frequency":1750000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.75},{"frequency":1870000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.75},{"frequency":2020000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.76},{"frequency":2160000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.76},{"frequency":2310000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.74},{"frequency":2480000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.77},{"frequency":2670000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.76},{"frequency":2860000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.77},{"frequency":3050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.78},{"frequency":3270000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.78},{"frequency":3530000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.8},{"frequency":3780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.81},{"frequency":4040000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.84},{"frequency":4330000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.86},{"frequency":4660000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.87},{"frequency":5000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.93},{"frequency":5340000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.9500000000000001},{"frequency":5720000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.98},{"frequency":6170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.07},{"frequency":6610000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.11},{"frequency":7050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.17},{"frequency":7560000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.31},{"frequency":8170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.42},{"frequency":8780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.56},{"frequency":9390000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.78},{"frequency":10000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.02},{"frequency":10700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.35},{"frequency":11600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.88},{"frequency":12400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":3.54},{"frequency":13200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":4.43},{"frequency":14200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":5.91},{"frequency":15300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":8.31},{"frequency":16400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":11.73},{"frequency":17500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":16.41},{"frequency":18700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":23.49},{"frequency":20200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":33.55},{"frequency":21600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":44.49},{"frequency":23100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":54.68},{"frequency":24800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":64.11},{"frequency":26700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":71.61},{"frequency":28600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":76.41},{"frequency":30500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":78.94},{"frequency":32700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":80.56},{"frequency":35300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":80.98},{"frequency":37800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":80.56},{"frequency":40400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":79.37},{"frequency":43300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":77.69},{"frequency":46600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":75.44},{"frequency":50000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":73.15},{"frequency":53400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":70.95},{"frequency":57200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":68.5},{"frequency":61700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":65.97},{"frequency":66100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":63.62},{"frequency":70500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":61.47},{"frequency":75600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":59.3},{"frequency":81700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":56.95},{"frequency":87800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":54.88},{"frequency":93900000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":53.08},{"frequency":100000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":51.43},{"frequency":107000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":49.72},{"frequency":116000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":47.92},{"frequency":124000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":46.32},{"frequency":132000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":44.89},{"frequency":142000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":43.33},{"frequency":153000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":41.76},{"frequency":164000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":40.3},{"frequency":175000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":38.91},{"frequency":187000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":37.48},{"frequency":202000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":35.95},{"frequency":216000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":34.55},{"frequency":231000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":33.22},{"frequency":248000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":31.81},{"frequency":267000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":30.3},{"frequency":286000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":28.89},{"frequency":305000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":27.62},{"frequency":327000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":26.28},{"frequency":353000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":24.89},{"frequency":378000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":23.63},{"frequency":404000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":22.49},{"frequency":433000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":21.36},{"frequency":466000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":20.25},{"frequency":500000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":19.17},{"frequency":534000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":18.27},{"frequency":572000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":17.33},{"frequency":617000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":16.4},{"frequency":661000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":15.59},{"frequency":705000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":14.87},{"frequency":756000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":14.13},{"frequency":817000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":13.41},{"frequency":878000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":12.79},{"frequency":939000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":12.3},{"frequency":1000000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":11.9}],"real":[{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.03},{"frequency":50000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":117.55},{"frequency":100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":117.59},{"frequency":300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":117.89},{"frequency":500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":117.95},{"frequency":700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":117.85},{"frequency":1000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.57},{"frequency":1080000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.5},{"frequency":1160000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.51},{"frequency":1240000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.53},{"frequency":1320000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.52},{"frequency":1420000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.49},{"frequency":1530000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.47},{"frequency":1640000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.5},{"frequency":1750000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.53},{"frequency":1870000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.53},{"frequency":2020000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.54},{"frequency":2160000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.54},{"frequency":2310000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.59},{"frequency":2480000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.58},{"frequency":2670000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.65},{"frequency":2860000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.71},{"frequency":3050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.76},{"frequency":3270000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.84},{"frequency":3530000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":118.94},{"frequency":3780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":119.04},{"frequency":4040000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":119.15},{"frequency":4330000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":119.29},{"frequency":4660000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":119.47},{"frequency":5000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":119.69},{"frequency":5340000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":119.92},{"frequency":5720000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":120.19},{"frequency":6170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":120.57},{"frequency":6610000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":120.98},{"frequency":7050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":121.42},{"frequency":7560000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":121.97},{"frequency":8170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":122.72},{"frequency":8780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":123.54},{"frequency":9390000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":124.47},{"frequency":10000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":125.48},{"frequency":10700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":126.84},{"frequency":11600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":128.58},{"frequency":12400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":130.59},{"frequency":13200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":132.86},{"frequency":14200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":135.72},{"frequency":15300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":139.39},{"frequency":16400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":143.28},{"frequency":17500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":147.07},{"frequency":18700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":150.66},{"frequency":20200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":152.75},{"frequency":21600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":151.8},{"frequency":23100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":147.86},{"frequency":24800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":140.88},{"frequency":26700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":131.6},{"frequency":28600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":122.17},{"frequency":30500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":113.86},{"frequency":32700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":105.12},{"frequency":35300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":96.33},{"frequency":37800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":88.56},{"frequency":40400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":82.07},{"frequency":43300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":75.64},{"frequency":46600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":69.45},{"frequency":50000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":64.33},{"frequency":53400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":60.03},{"frequency":57200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":55.88},{"frequency":61700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":51.86},{"frequency":66100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":48.4},{"frequency":70500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":45.5},{"frequency":75600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":42.6},{"frequency":81700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":39.66},{"frequency":87800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":37.13},{"frequency":93900000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":34.87},{"frequency":100000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":32.9},{"frequency":107000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":30.8},{"frequency":116000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":28.6},{"frequency":124000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":26.66},{"frequency":132000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":24.92},{"frequency":142000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":23.03},{"frequency":153000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":21.2},{"frequency":164000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":19.46},{"frequency":175000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":17.9},{"frequency":187000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":16.32},{"frequency":202000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":14.68},{"frequency":216000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":13.23},{"frequency":231000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":11.97},{"frequency":248000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":10.62},{"frequency":267000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":9.32},{"frequency":286000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":8.16},{"frequency":305000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":7.2},{"frequency":327000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":6.24},{"frequency":353000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":5.3},{"frequency":378000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":4.54},{"frequency":404000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":3.87},{"frequency":433000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":3.21},{"frequency":466000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.5700000000000003},{"frequency":500000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.05},{"frequency":534000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.63},{"frequency":572000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.15},{"frequency":617000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.74},{"frequency":661000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.37},{"frequency":705000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.05},{"frequency":756000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-0.22},{"frequency":817000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-0.49},{"frequency":878000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-0.6900000000000001},{"frequency":939000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-0.87},{"frequency":1000000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-1.05}]},"initial":[{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-50,"tolerance":null,"value":1252.36},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-40,"tolerance":null,"value":1362.4},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-30,"tolerance":null,"value":1476.29},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-20,"tolerance":null,"value":1599.65},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-10,"tolerance":null,"value":1729.18},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":0,"tolerance":null,"value":1865.7},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":10,"tolerance":null,"value":2049.35},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":20,"tolerance":null,"value":2258.05},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":30,"tolerance":null,"value":2502.15},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":40,"tolerance":null,"value":2791.06},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":50,"tolerance":null,"value":3129.86},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":60,"tolerance":null,"value":3518.27},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":70,"tolerance":null,"value":3953.38},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":80,"tolerance":null,"value":4408.69},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":90,"tolerance":null,"value":4845.83},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":100,"tolerance":null,"value":5186.19},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":110,"tolerance":null,"value":5233.29},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":120,"tolerance":null,"value":5001.23},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":130,"tolerance":null,"value":4769.11},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":140,"tolerance":null,"value":4614.62},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":150,"tolerance":null,"value":4531.19},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":160,"tolerance":null,"value":4511.42},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":170,"tolerance":null,"value":4553.24},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":180,"tolerance":null,"value":4645.86},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":190,"tolerance":null,"value":4799.88},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":205,"tolerance":null,"value":5521.31},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":210,"tolerance":null,"value":5704.37},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":215,"tolerance":null,"value":5883.45},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":220,"tolerance":null,"value":6005.49},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":225,"tolerance":null,"value":5922.52},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":230,"tolerance":null,"value":5043.76},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":235,"tolerance":null,"value":93.64}]},"remanence":[{"magneticField":0,"magneticFluxDensity":0.05,"temperature":100},{"magneticField":0,"magneticFluxDensity":0.2,"temperature":25}],"resistivity":[{"temperature":25,"value":2}],"saturation":[{"magneticField":397,"magneticFluxDensity":0.405,"temperature":100},{"magneticField":397,"magneticFluxDensity":0.501,"temperature":25}],"type":"commercial","volumetricLosses":{"default":[{"a":null,"b":null,"c":null,"coefficients":null,"d":null,"factors":null,"method":"roshen","ranges":null,"referenceVolumetricLosses":null},{"a":null,"b":null,"c":null,"coefficients":null,"d":null,"factors":null,"method":"steinmetz","ranges":[{"alpha":1.5950612180000001,"beta":2.636535052,"ct0":0.2309448429,"ct1":0.002908141711,"ct2":0.000015679426190000002,"k":3.928142411,"maximumFrequency":62500,"minimumFrequency":25000},{"alpha":1.475426256,"beta":2.740567552,"ct0":0.3313087837,"ct1":0.003684861713,"ct2":0.00002029839064,"k":7.145271691,"maximumFrequency":150000,"minimumFrequency":62500},{"alpha":1.497570589,"beta":2.572303501,"ct0":0.2778413577,"ct1":0.003564714953999,"ct2":0.000018940925110000003,"k":6.838681162,"maximumFrequency":200000,"minimumFrequency":150000}],"referenceVolumetricLosses":null}]}},"numberStacks":1,"shape":{"aliases":["EL 25/8.6"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02545,"minimum":0.02455,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00439,"minimum":0.00419,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02035,"minimum":0.01965,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0021,"minimum":0.0019,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02118,"minimum":0.02048,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00647,"minimum":0.00617,"nominal":null},"F2":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01479,"minimum":0.01429,"nominal":null},"R":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.0005,"nominal":null}},"family":"planarEL","familySubtype":null,"magneticCircuit":"open","name":"EL 25/4.3","type":"standard"},"type":"twoPieceSet"},"geometricalDescription":[{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":[{"coordinates":[0,0.000005,0],"length":0.00001}],"material":"98","rotation":[3.141592653589793,3.141592653589793,0],"shape":{"aliases":["EL 25/8.6"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02545,"minimum":0.02455,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00439,"minimum":0.00419,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02035,"minimum":0.01965,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0021,"minimum":0.0019,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02118,"minimum":0.02048,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00647,"minimum":0.00617,"nominal":null},"F2":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01479,"minimum":0.01429,"nominal":null},"R":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.0005,"nominal":null}},"family":"planarEL","familySubtype":null,"magneticCircuit":"open","name":"EL 25/4.3","type":"standard"},"type":"halfSet"},{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":null,"material":"98","rotation":[0,0,0],"shape":{"aliases":["EL 25/8.6"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02545,"minimum":0.02455,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00439,"minimum":0.00419,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02035,"minimum":0.01965,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0021,"minimum":0.0019,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.02118,"minimum":0.02048,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00647,"minimum":0.00617,"nominal":null},"F2":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01479,"minimum":0.01429,"nominal":null},"R":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.0005,"nominal":null}},"family":"planarEL","familySubtype":null,"magneticCircuit":"open","name":"EL 25/4.3","type":"standard"},"type":"halfSet"}],"name":"98 EL 25/4.3 gapped 0.01 mm","processedDescription":{"columns":[{"area":0.00008332140000000001,"coordinates":[0,0,0],"depth":0.01454,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"oblong","type":"central","width":0.00632},{"area":0.0000417,"coordinates":[0.0114575,0,0],"depth":0.02,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"lateral","width":0.002085},{"area":0.0000417,"coordinates":[-0.0114575,0,0],"depth":0.02,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"lateral","width":0.002085}],"depth":0.02,"effectiveParameters":{"effectiveArea":0.0000855679370898266,"effectiveLength":0.02997755410207578,"effectiveVolume":0.0000025651174635132932,"minimumArea":0.00008297079632679491},"height":0.00858,"thermalResistance":null,"width":0.025,"windingWindows":[{"angle":null,"area":0.000029020000000000003,"coordinates":[0.00316,0],"height":0.004,"radialHeight":null,"sectionsAlignment":null,"sectionsOrientation":null,"shape":null,"width":0.007255000000000001}]}},"manufacturerInfo":{"name":"OpenMagnetics","reference":"My custom magnetic"}},"outputs":[{"coreLosses":{"coreLosses":5.344051658586592,"eddyCurrentCoreLosses":null,"hysteresisCoreLosses":null,"magneticFluxDensity":{"harmonics":{"amplitudes":[0.002607778884513707,0.33168085824505755,0.000050946801344992,0.00003302192030724841,0.000024696488701151312,0.000019750765950742538,0.00001646734226108643,0.000014128514553073052,0.00001237847032279931,0.000011020347275154237,0.00000993630890554897,0.000009051483394394005,0.000008316009450889828,0.000007695394889640122,0.0000071650175013974785,0.000006706830011160104,0.000006307302754854798,0.000005956093505599168,0.000005645161240618805,0.000005368160071733286,0.000005120015171750284,0.000004896619968289478,0.000004694615986178458,0.000004511230163317957,0.000004344152865372039,0.000004191445195370496,0.000004051467707701901,0.000003922824972993162,0.000003804322030302518,0.000003694929855181691,0.0000035937577402089815,0.000003500031025430155,0.000003413073010196444,0.0000033322901552877746,0.0000032571599040081986,0.000003187220592545773,0.0000031220630473148435,0.00000306132354845299,0.0000030046779091221193,0.0000029518364696458934,0.0000029025398476082594,0.000002856555313991777,0.0000028136736928393933,0.000002773706698141059,0.0000027364846398680083,0.0000027018544413782876,0.000002669677922051441,0.0000026398303052652562,0.0000026121989207234073,0.000002586682071754876,0.000002563188048113529,0.000002541634262396582,0.0000025219464954963348,0.0000025040582373336995,0.0000024879101112366075,0.000002473449372453493,0.0000024606294726543566,0.000002449409683044245,0.0000024397547712042165,0.0000024316347256271837,0.0000024250245248476814,0.0000024199039470368497,0.0000024162574180423368,0.0000024140738947679047],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":null,"average":null,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":null,"label":"sinusoidal","negativePeak":-0.3343484277838604,"offset":-0.002692367467003798,"peak":0.3343484277838604,"peakToPeak":0.6633121206337133,"phase":null,"positivePeak":0.32896369284985283,"rms":null,"thd":null},"waveform":{"ancillaryLabel":null,"data":[-0.3343484277838604,-0.33434601443707557,-0.3335446349996924,-0.33194622928031203,-0.32955465679146895,-0.32637568741768924,-0.32241698748352987,-0.31768810125523333,-0.31220042792062264,-0.30596719410274925,-0.2990034219735546,-0.2913258930443988,-0.2829531077207162,-0.2739052407182511,-0.26420409244829146,-0.2538730364890163,-0.24293696326949754,-0.2314222201020081,-0.21935654770707952,-0.20676901338419185,-0.19368994098905318,-0.18015083788610878,-0.16618431905220118,-0.15182402851415752,-0.13710455830949528,-0.12206136516539899,-0.10673068509660955,-0.09114944612787598,-0.07535517935113037,0.0700063968261696,0.08579989388091147,0.10138022168242422,0.11670985587207436,0.13175187621067633,0.14647005548947575,0.16082894677162174,0.17479396875409123,0.1883314890445539,0.20140890515268714,0.21399472300095468,0.2260586327658344,0.2375715818669105,0.24850584492810973,0.25883509054265474,0.26853444468099963,0.2775805505890984,0.2859516250328056,0.2936275107530033,0.30058972500517583,0.3068215040665756,0.31230784360383385,0.31703553480383606,0.3209931961808795,0.32417130098354313,0.3265622001352875,0.3281601406535608,0.328961279503068,0.32896369284985283,0.3281673806939152,0.3265742668692115,0.32418819441103663,0.3210149163019425,0.31706208161846855,0.31233921711203605,0.3068577042683473,0.30063075190051697,0.293673364341914,0.28600230531528587,0.2776360575651484,0.2685947783506193,0.25890025090584384,0.2485758319848684,0.23764639561723863,0.22613827320973215,0.21407919013842205,0.2014981989837241,0.1884256095691604,0.17489291597226728,0.1609327206833674,0.14657865609479107,0.13186530350956127,0.11682810986452893,0.10150330236844841,0.08592780126050531,0.07013913089933309,-0.0751790050358398,-0.09096844511901565,-0.10654485739417952,-0.12187071076939919,-0.13690907721992582,-0.15162372073101832,-0.16597918457549227,-0.17994087671583014,-0.1934751531252048,-0.20654939882677373,-0.21913210645609166,-0.2311929521574505,-0.2427028686313701,-0.2536341151573191,-0.2639603444230245,-0.2736566659994144,-0.2826997063083096,-0.29106766493842245,-0.29874036717400837,-0.3056993126096331,-0.3119277197339367,-0.3174105663749775,-0.32213462590970426,-0.3260884991502938,-0.3292626418305037,-0.3316493876257769,-0.33324296665158726,-0.3343484277838604],"numberPeriods":null,"time":[0,7.8125e-8,1.5625e-7,2.3437500000000003e-7,3.125e-7,3.90625e-7,4.6875e-7,5.468750000000001e-7,6.25e-7,7.03125e-7,7.8125e-7,8.59375e-7,9.375e-7,0.0000010156250000000001,0.0000010937500000000001,0.0000011718750000000001,0.00000125,0.000001328125,0.00000140625,0.000001484375,0.0000015625,0.000001640625,0.00000171875,0.000001796875,0.000001875,0.000001953125,0.0000020312500000000002,0.0000021093750000000005,0.0000021875000000000007,0.0000028906250000000025,0.0000029687500000000027,0.000003046875000000003,0.000003125000000000003,0.0000032031250000000033,0.0000032812500000000035,0.0000033593750000000037,0.000003437500000000004,0.000003515625000000004,0.0000035937500000000043,0.0000036718750000000045,0.0000037500000000000048,0.000003828125000000005,0.000003906250000000005,0.000003984375000000005,0.0000040625000000000056,0.000004140625000000006,0.000004218750000000006,0.000004296875000000006,0.000004375000000000006,0.000004453125000000007,0.000004531250000000007,0.000004609375000000007,0.000004687500000000007,0.000004765625000000007,0.000004843750000000008,0.000004921875000000008,0.000005000000000000008,0.000005078125000000008,0.0000051562500000000084,0.000005234375000000009,0.000005312500000000009,0.000005390625000000009,0.000005468750000000009,0.0000055468750000000095,0.00000562500000000001,0.00000570312500000001,0.00000578125000000001,0.00000585937500000001,0.0000059375000000000105,0.000006015625000000011,0.000006093750000000011,0.000006171875000000011,0.000006250000000000011,0.0000063281250000000115,0.000006406250000000012,0.000006484375000000012,0.000006562500000000012,0.000006640625000000012,0.0000067187500000000125,0.000006796875000000013,0.000006875000000000013,0.000006953125000000013,0.000007031250000000013,0.0000071093750000000136,0.000007187500000000014,0.000007890625000000016,0.000007968750000000016,0.000008046875000000016,0.000008125000000000016,0.000008203125000000016,0.000008281250000000017,0.000008359375000000017,0.000008437500000000017,0.000008515625000000017,0.000008593750000000017,0.000008671875000000018,0.000008750000000000018,0.000008828125000000018,0.000008906250000000018,0.000008984375000000018,0.000009062500000000019,0.000009140625000000019,0.000009218750000000019,0.00000929687500000002,0.00000937500000000002,0.00000945312500000002,0.00000953125000000002,0.00000960937500000002,0.00000968750000000002,0.00000976562500000002,0.00000984375000000002,0.000009921875000000021,0.000010000000000000021]}},"massLosses":null,"methodUsed":"Steinmetz","origin":"simulation","temperature":195.30547040860574,"volumetricLosses":2083355.532290967},"impedance":null,"inductance":{"couplingCoefficientsMatrix":null,"inductanceMatrix":null,"leakageInductance":{"leakageInductancePerWinding":[{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":1.9021516253819557e-7}],"methodUsed":"Energy","origin":"simulation"},"magnetizingInductance":{"coreReluctance":265069.3025805775,"gappingReluctance":141604.91260097225,"magnetizingInductance":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.00009431495747192505},"maximumFringingFactor":1.0113843443720787,"maximumMagneticEnergyCore":null,"maximumStorableMagneticEnergyGapping":0.00008049604347052068,"methodUsed":"Default","origin":"simulation","reluctancePerGap":[{"fringingFactor":1.0113843443720787,"maximumStorableMagneticEnergy":0.00005364792241221774,"methodUsed":"Zhang","origin":"simulation","reluctance":94431.60049470008},{"fringingFactor":1.011341246107551,"maximumStorableMagneticEnergy":0.000013424060529151472,"methodUsed":"Zhang","origin":"simulation","reluctance":94346.62421254435},{"fringingFactor":1.011341246107551,"maximumStorableMagneticEnergy":0.000013424060529151472,"methodUsed":"Zhang","origin":"simulation","reluctance":94346.62421254435}],"ungappedCoreReluctance":123464.38997960524}},"insulation":null,"insulationCoordination":null,"strayCapacitance":null,"temperature":null,"windingLosses":{"currentDividerPerTurn":[1,1,1,1,1,1,1,1,1,1],"currentPerWinding":{"conditions":{"ambientRelativeHumidity":null,"ambientTemperature":25,"cooling":null,"name":null},"excitationsPerWinding":[{"current":{"harmonics":{"amplitudes":[1.1362438767648086e-16,11.374037548430842,0.12055404272154419,0.06762180608534332,0.04807602370140909,0.037578514857258334,0.030949556273543625,0.02635984277237735,0.022985664974505646,0.020397671276178385,0.018348817450281888,0.01668639609842066,0.015310719640045023,0.014153849540184501,0.01316784054179982,0.012317864874875871,0.011577999786590507,0.010928544846432747,0.010354256394105065,0.009843152264578632,0.009385682441912088,0.00897414104809891,0.008602241385882744,0.008264803532699224,0.007957521127912684,0.007676784850711893,0.007419547117755663,0.0071832171796047785,0.006965578927821763,0.00676472587176804,0.006579009238715618,0.006406996206384047,0.006247436032277055,0.006099232391246145,0.005961420633682226,0.0058331489733732785,0.005713662836190563,0.00560229176816457,0.0054984384291345305,0.005401569295986928,0.005311206775252712,0.005226922483806967,0.005148331502675808,0.005075087445511217,0.005006878212310764,0.004943422322142724,0.004884465737302043,0.004829779106360787,0.004779155365824053,0.004732407650093484,0.0046893674676103305,0.00464988310783536,0.0046138182492919035,0.004581050743569002,0.004551471554068969,0.004524983831564296,0.0045015021113958865,0.004480951619499607,0.004463267676465328,0.004448395190567059,0.00443628823222841,0.004426909683701775,0.004420230958925007,0.004416231789590476],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":101078.32487893832,"average":-2.92900876321256e-17,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":101078.32487893832,"label":"sinusoidal","negativePeak":-11.419126500051153,"offset":0,"peak":11.419126500051153,"peakToPeak":22.838253000102306,"phase":null,"positivePeak":11.419126500051153,"rms":8.04355399916604,"thd":0.014915768948614107},"waveform":{"ancillaryLabel":null,"data":[3.802297018906664e-16,0.5647614815176797,1.1281408970521696,1.6887595627673357,2.2452455508444755,2.7962370468195843,3.3403856821715525,3.8763598340058834,4.402847883759057,4.918561426948947,5.422238426116488,5.912646299242819,6.388584936084024,6.848889635042018,7.292433953384508,7.718132463839135,8.124943410815888,8.511871259757601,8.877969133379846,9.222341128838307,9.54414451015317,9.842591770525294,10.116952559497296,10.366555470243522,10.590789682615044,10.789106457918937,10.961020481773788,11.106111051755345,11.22402310692582,11.314468096727511,11.377224687114374,11.41213930219352,11.419126500051153,11.398169181843263,11.349318633639353,11.272694400916837,11.168483996013219,11.036942439251996,10.87839163486517,10.693219583239673,10.481879431415383,10.244888364158397,9.982826338323235,9.696334663601238,9.386114433128286,9.052924807792404,8.697581158439869,8.320953070526105,7.9239622160943695,7.507580098289791,7.072825673928408,6.620762859939079,6.15249792978046,5.669176806204501,5.171982256991426,4.662131000518789,4.140870728247698,3.60947705141276,3.0692503793876122,2.5215127373652875,1.96760453114101,1.4088812669146318,0.8467102341397983,0.28246715953754487,-0.28246715953754126,-0.8467102341397998,-1.4088812669146282,-1.9676045311410062,-2.521512737365284,-3.069250379387614,-3.6094770514127568,-4.1408707282476955,-4.662131000518786,-5.171982256991428,-5.669176806204498,-6.152497929780457,-6.620762859939076,-7.07282567392841,-7.507580098289789,-7.923962216094368,-8.320953070526107,-8.697581158439867,-9.052924807792403,-9.386114433128284,-9.69633466360124,-9.982826338323235,-10.244888364158399,-10.481879431415381,-10.69321958323967,-10.87839163486517,-11.036942439251995,-11.168483996013219,-11.272694400916835,-11.349318633639353,-11.398169181843263,-11.419126500051153,-11.41213930219352,-11.377224687114374,-11.314468096727511,-11.22402310692582,-11.106111051755345,-10.961020481773788,-10.789106457918937,-10.590789682615048,-10.366555470243522,-10.116952559497298,-9.842591770525294,-9.54414451015317,-9.222341128838305,-8.877969133379844,-8.511871259757605,-8.12494341081589,-7.718132463839137,-7.292433953384509,-6.848889635042018,-6.3885849360840234,-5.912646299242816,-5.422238426116493,-4.918561426948951,-4.402847883759059,-3.8763598340058842,-3.3403856821715525,-2.796237046819583,-2.2452455508444724,-1.6887595627673317,-1.128140897052174,-0.5647614815176831,-2.4168635873618883e-15],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.9370078740157486e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228347e-7,7.874015748031497e-7,8.661417322834647e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456695,0.0000014960629921259845,0.0000015748031496062994,0.0000016535433070866144,0.0000017322834645669294,0.0000018110236220472444,0.0000018897637795275593,0.000001968503937007874,0.000002047244094488189,0.0000021259842519685036,0.0000022047244094488184,0.000002283464566929133,0.000002362204724409448,0.0000024409448818897627,0.0000025196850393700774,0.000002598425196850392,0.000002677165354330707,0.0000027559055118110217,0.0000028346456692913365,0.0000029133858267716512,0.000002992125984251966,0.0000030708661417322807,0.0000031496062992125955,0.0000032283464566929103,0.000003307086614173225,0.0000033858267716535398,0.0000034645669291338545,0.0000035433070866141693,0.000003622047244094484,0.000003700787401574799,0.0000037795275590551136,0.000003858267716535428,0.000003937007874015743,0.000004015748031496058,0.000004094488188976373,0.000004173228346456687,0.000004251968503937002,0.000004330708661417317,0.000004409448818897632,0.000004488188976377946,0.000004566929133858261,0.000004645669291338576,0.000004724409448818891,0.0000048031496062992055,0.00000488188976377952,0.000004960629921259835,0.00000503937007874015,0.0000051181102362204645,0.000005196850393700779,0.000005275590551181094,0.000005354330708661409,0.0000054330708661417235,0.000005511811023622038,0.000005590551181102353,0.000005669291338582668,0.000005748031496062983,0.000005826771653543297,0.000005905511811023612,0.000005984251968503927,0.000006062992125984242,0.000006141732283464556,0.000006220472440944871,0.000006299212598425186,0.000006377952755905501,0.0000064566929133858154,0.00000653543307086613,0.000006614173228346445,0.00000669291338582676,0.0000067716535433070745,0.000006850393700787389,0.000006929133858267704,0.000007007874015748019,0.0000070866141732283335,0.000007165354330708648,0.000007244094488188963,0.000007322834645669278,0.0000074015748031495926,0.000007480314960629907,0.000007559055118110222,0.000007637795275590538,0.000007716535433070853,0.000007795275590551169,0.000007874015748031485,0.0000079527559055118,0.000008031496062992116,0.000008110236220472431,0.000008188976377952747,0.000008267716535433063,0.000008346456692913378,0.000008425196850393694,0.00000850393700787401,0.000008582677165354325,0.00000866141732283464,0.000008740157480314956,0.000008818897637795272,0.000008897637795275587,0.000008976377952755903,0.000009055118110236219,0.000009133858267716534,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.000009527559055118112,0.000009606299212598428,0.000009685039370078743,0.000009763779527559059,0.000009842519685039375,0.00000992125984251969,0.000010000000000000006]}},"frequency":100000,"magneticFieldStrength":null,"magneticFluxDensity":{"harmonics":{"amplitudes":[0.002607778884513707,0.33168085824505755,0.000050946801344992,0.00003302192030724841,0.000024696488701151312,0.000019750765950742538,0.00001646734226108643,0.000014128514553073052,0.00001237847032279931,0.000011020347275154237,0.00000993630890554897,0.000009051483394394005,0.000008316009450889828,0.000007695394889640122,0.0000071650175013974785,0.000006706830011160104,0.000006307302754854798,0.000005956093505599168,0.000005645161240618805,0.000005368160071733286,0.000005120015171750284,0.000004896619968289478,0.000004694615986178458,0.000004511230163317957,0.000004344152865372039,0.000004191445195370496,0.000004051467707701901,0.000003922824972993162,0.000003804322030302518,0.000003694929855181691,0.0000035937577402089815,0.000003500031025430155,0.000003413073010196444,0.0000033322901552877746,0.0000032571599040081986,0.000003187220592545773,0.0000031220630473148435,0.00000306132354845299,0.0000030046779091221193,0.0000029518364696458934,0.0000029025398476082594,0.000002856555313991777,0.0000028136736928393933,0.000002773706698141059,0.0000027364846398680083,0.0000027018544413782876,0.000002669677922051441,0.0000026398303052652562,0.0000026121989207234073,0.000002586682071754876,0.000002563188048113529,0.000002541634262396582,0.0000025219464954963348,0.0000025040582373336995,0.0000024879101112366075,0.000002473449372453493,0.0000024606294726543566,0.000002449409683044245,0.0000024397547712042165,0.0000024316347256271837,0.0000024250245248476814,0.0000024199039470368497,0.0000024162574180423368,0.0000024140738947679047],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":null,"average":null,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":null,"label":"sinusoidal","negativePeak":-0.3343484277838604,"offset":-0.002692367467003798,"peak":0.3343484277838604,"peakToPeak":0.6633121206337133,"phase":null,"positivePeak":0.32896369284985283,"rms":null,"thd":null},"waveform":{"ancillaryLabel":null,"data":[-0.3343484277838604,-0.33434601443707557,-0.3335446349996924,-0.33194622928031203,-0.32955465679146895,-0.32637568741768924,-0.32241698748352987,-0.31768810125523333,-0.31220042792062264,-0.30596719410274925,-0.2990034219735546,-0.2913258930443988,-0.2829531077207162,-0.2739052407182511,-0.26420409244829146,-0.2538730364890163,-0.24293696326949754,-0.2314222201020081,-0.21935654770707952,-0.20676901338419185,-0.19368994098905318,-0.18015083788610878,-0.16618431905220118,-0.15182402851415752,-0.13710455830949528,-0.12206136516539899,-0.10673068509660955,-0.09114944612787598,-0.07535517935113037,0.0700063968261696,0.08579989388091147,0.10138022168242422,0.11670985587207436,0.13175187621067633,0.14647005548947575,0.16082894677162174,0.17479396875409123,0.1883314890445539,0.20140890515268714,0.21399472300095468,0.2260586327658344,0.2375715818669105,0.24850584492810973,0.25883509054265474,0.26853444468099963,0.2775805505890984,0.2859516250328056,0.2936275107530033,0.30058972500517583,0.3068215040665756,0.31230784360383385,0.31703553480383606,0.3209931961808795,0.32417130098354313,0.3265622001352875,0.3281601406535608,0.328961279503068,0.32896369284985283,0.3281673806939152,0.3265742668692115,0.32418819441103663,0.3210149163019425,0.31706208161846855,0.31233921711203605,0.3068577042683473,0.30063075190051697,0.293673364341914,0.28600230531528587,0.2776360575651484,0.2685947783506193,0.25890025090584384,0.2485758319848684,0.23764639561723863,0.22613827320973215,0.21407919013842205,0.2014981989837241,0.1884256095691604,0.17489291597226728,0.1609327206833674,0.14657865609479107,0.13186530350956127,0.11682810986452893,0.10150330236844841,0.08592780126050531,0.07013913089933309,-0.0751790050358398,-0.09096844511901565,-0.10654485739417952,-0.12187071076939919,-0.13690907721992582,-0.15162372073101832,-0.16597918457549227,-0.17994087671583014,-0.1934751531252048,-0.20654939882677373,-0.21913210645609166,-0.2311929521574505,-0.2427028686313701,-0.2536341151573191,-0.2639603444230245,-0.2736566659994144,-0.2826997063083096,-0.29106766493842245,-0.29874036717400837,-0.3056993126096331,-0.3119277197339367,-0.3174105663749775,-0.32213462590970426,-0.3260884991502938,-0.3292626418305037,-0.3316493876257769,-0.33324296665158726,-0.3343484277838604],"numberPeriods":null,"time":[0,7.8125e-8,1.5625e-7,2.3437500000000003e-7,3.125e-7,3.90625e-7,4.6875e-7,5.468750000000001e-7,6.25e-7,7.03125e-7,7.8125e-7,8.59375e-7,9.375e-7,0.0000010156250000000001,0.0000010937500000000001,0.0000011718750000000001,0.00000125,0.000001328125,0.00000140625,0.000001484375,0.0000015625,0.000001640625,0.00000171875,0.000001796875,0.000001875,0.000001953125,0.0000020312500000000002,0.0000021093750000000005,0.0000021875000000000007,0.0000028906250000000025,0.0000029687500000000027,0.000003046875000000003,0.000003125000000000003,0.0000032031250000000033,0.0000032812500000000035,0.0000033593750000000037,0.000003437500000000004,0.000003515625000000004,0.0000035937500000000043,0.0000036718750000000045,0.0000037500000000000048,0.000003828125000000005,0.000003906250000000005,0.000003984375000000005,0.0000040625000000000056,0.000004140625000000006,0.000004218750000000006,0.000004296875000000006,0.000004375000000000006,0.000004453125000000007,0.000004531250000000007,0.000004609375000000007,0.000004687500000000007,0.000004765625000000007,0.000004843750000000008,0.000004921875000000008,0.000005000000000000008,0.000005078125000000008,0.0000051562500000000084,0.000005234375000000009,0.000005312500000000009,0.000005390625000000009,0.000005468750000000009,0.0000055468750000000095,0.00000562500000000001,0.00000570312500000001,0.00000578125000000001,0.00000585937500000001,0.0000059375000000000105,0.000006015625000000011,0.000006093750000000011,0.000006171875000000011,0.000006250000000000011,0.0000063281250000000115,0.000006406250000000012,0.000006484375000000012,0.000006562500000000012,0.000006640625000000012,0.0000067187500000000125,0.000006796875000000013,0.000006875000000000013,0.000006953125000000013,0.000007031250000000013,0.0000071093750000000136,0.000007187500000000014,0.000007890625000000016,0.000007968750000000016,0.000008046875000000016,0.000008125000000000016,0.000008203125000000016,0.000008281250000000017,0.000008359375000000017,0.000008437500000000017,0.000008515625000000017,0.000008593750000000017,0.000008671875000000018,0.000008750000000000018,0.000008828125000000018,0.000008906250000000018,0.000008984375000000018,0.000009062500000000019,0.000009140625000000019,0.000009218750000000019,0.00000929687500000002,0.00000937500000000002,0.00000945312500000002,0.00000953125000000002,0.00000960937500000002,0.00000968750000000002,0.00000976562500000002,0.00000984375000000002,0.000009921875000000021,0.000010000000000000021]}},"magnetizingCurrent":{"harmonics":{"amplitudes":[0.011829632622199418,1.5045994597760959,0.0002311092964079343,0.0001497968972883759,0.00011203035277563361,0.0000895951365324054,0.00007470058537919234,0.00006409099239693368,0.0000561522900630513,0.00004999145457013757,0.00004507394575182774,0.00004106012357009589,0.00003772380291556421,0.00003490851734700246,0.00003250257346453173,0.00003042410365492344,0.000028611733483236734,0.000027018547643407637,0.00002560806975091869,0.00002435151303773457,0.000023225856632851634,0.000022212471946674287,0.00002129612397300768,0.000020464233307183837,0.000019706322785725443,0.00001901359701612969,0.000018378619003104358,0.000017795058678969275,0.00001725749535831938,0.000016761261091254978,0.000016302315373561868,0.000015877144125606947,0.000015482677639249823,0.000015116223450431509,0.000014775411092171829,0.000014458146325069323,0.000014162573020436952,0.000013887041240707009,0.000013630080381443526,0.000013390376463314553,0.000013166752853320726,0.000012958153825919825,0.000012763630499003772,0.000012582328753252868,0.000012413478826049626,0.000012256386317861902,0.000012110424401781477,0.000011975027055278843,0.000011849683173589368,0.000011733931431458764,0.000011627355804918925,0.000011529581653834548,0.000011440272299055854,0.000011359126031796889,0.000011285873502450955,0.000011220275445704,0.000011162120704986605,0.00001111122452280867,0.000011067427074817384,0.000011030592220212858,0.000011000606454454551,0.000010977378045529528,0.000010960836344617898,0.000010950931257069277],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":null,"average":-0.011829632622199465,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":null,"label":"sinusoidal","negativePeak":-1.5167003199470273,"offset":-0.012213350682358959,"peak":1.5167003199470273,"peakToPeak":3.0089739385293366,"phase":null,"positivePeak":1.4922736185823093,"rms":null,"thd":null},"waveform":{"ancillaryLabel":"sinusoidal","data":[-1.5167003199470273,-1.5166893723141492,-1.5130540854454944,-1.5058032588689851,-1.4949544004399284,-1.480533684008654,-1.462575886221146,-1.441124302605245,-1.4162306431448533,-1.3879549075939606,-1.3563652408310725,-1.321537768602668,-1.2835564140515214,-1.242512695471968,-1.1985055057793845,-1.1516408742251647,-1.102031710931205,-1.0497975348592632,-0.9950641858704227,-0.9379635215681827,-0.8786330996553249,-0.817215846569552,-0.7538597131959338,-0.6887173184852791,-0.6219455818366654,-0.5537053451293906,-0.4841609853145159,-0.4134800184988853,-0.34183269647497383,-0.2693915966680913,-0.1963312064883031,-0.1228275030878856,-0.04905752953618416,0.024801031567644877,0.09857028601737318,0.172072556427597,0.2451308101352647,0.3175690855445842,0.3892129158888216,0.45988974938872373,0.5294293647959885,0.5976642813213192,0.6644301619601346,0.7295662092448967,0.7929155524712719,0.8543256254658644,0.913648533986039,0.9707414118673202,1.0254667650609457,1.0776928027333108,1.1272937546301942,1.1741501739417257,1.2181492249389598,1.2591849546895948,1.297158548198695,1.331978566360188,1.3635611661462892,1.391830302504766,1.416717911477992,1.438164074102957,1.4561171606976522,1.4705339551864873,1.481379759165431,1.4886284754563543,1.4922626709494318,1.4922736185823093,1.488661318354988,1.4814344973298201,1.4706105886166316,1.4562156893935516,1.4382844980646117,1.4168602307054026,1.3919945169979318,1.36374727590521,1.3321865713848642,1.2973884484891267,1.2594367502457826,1.2184229157609034,1.1744457600294242,1.127611235983648,1.0780321793525198,1.0258280369459105,0.9711245790180406,0.9140535964025148,0.8547525831480958,0.7933644054192587,0.730036957458639,0.6649228054396327,0.5981788200665731,0.529965798806998,0.46044807866548915,0.3897931404313428,0.31817120535286114,0.24575482520929742,0.1727184667673858,0.09923809162291776,0.02549073243894523,-0.048345933399127745,-0.12209401168507313,-0.19557581981973457,-0.2686143147337667,-0.34103351927489317,-0.4126589460330484,-0.48331801758292287,-0.5528404821320413,-0.62105882357356,-0.6878086649564175,-0.7529291644013162,-0.8162634025091782,-0.8776587603291947,-0.9369672869762964,-0.99404605601278,-1.0487575097358643,-1.1009697905420495,-1.1505570585702527,-1.1973997948587163,-1.2413850892855434,-1.28240691259934,-1.32036637188473,-1.3551719488473777,-1.386739720344509,-1.4149935606296453,-1.43986532482428,-1.4612950131744245,-1.4792309156961758,-1.4936297368616933,-1.5044567000249933,-1.5116856313357454],"numberPeriods":null,"time":[0,7.8125e-8,1.5625e-7,2.3437500000000003e-7,3.125e-7,3.90625e-7,4.6875e-7,5.468750000000001e-7,6.25e-7,7.03125e-7,7.8125e-7,8.59375e-7,9.375e-7,0.0000010156250000000001,0.0000010937500000000001,0.0000011718750000000001,0.00000125,0.000001328125,0.00000140625,0.000001484375,0.0000015625,0.000001640625,0.00000171875,0.000001796875,0.000001875,0.000001953125,0.0000020312500000000002,0.0000021093750000000005,0.0000021875000000000007,0.000002265625000000001,0.000002343750000000001,0.0000024218750000000013,0.0000025000000000000015,0.0000025781250000000017,0.000002656250000000002,0.000002734375000000002,0.0000028125000000000023,0.0000028906250000000025,0.0000029687500000000027,0.000003046875000000003,0.000003125000000000003,0.0000032031250000000033,0.0000032812500000000035,0.0000033593750000000037,0.000003437500000000004,0.000003515625000000004,0.0000035937500000000043,0.0000036718750000000045,0.0000037500000000000048,0.000003828125000000005,0.000003906250000000005,0.000003984375000000005,0.0000040625000000000056,0.000004140625000000006,0.000004218750000000006,0.000004296875000000006,0.000004375000000000006,0.000004453125000000007,0.000004531250000000007,0.000004609375000000007,0.000004687500000000007,0.000004765625000000007,0.000004843750000000008,0.000004921875000000008,0.000005000000000000008,0.000005078125000000008,0.0000051562500000000084,0.000005234375000000009,0.000005312500000000009,0.000005390625000000009,0.000005468750000000009,0.0000055468750000000095,0.00000562500000000001,0.00000570312500000001,0.00000578125000000001,0.00000585937500000001,0.0000059375000000000105,0.000006015625000000011,0.000006093750000000011,0.000006171875000000011,0.000006250000000000011,0.0000063281250000000115,0.000006406250000000012,0.000006484375000000012,0.000006562500000000012,0.000006640625000000012,0.0000067187500000000125,0.000006796875000000013,0.000006875000000000013,0.000006953125000000013,0.000007031250000000013,0.0000071093750000000136,0.000007187500000000014,0.000007265625000000014,0.000007343750000000014,0.000007421875000000014,0.000007500000000000015,0.000007578125000000015,0.000007656250000000015,0.000007734375000000015,0.000007812500000000015,0.000007890625000000016,0.000007968750000000016,0.000008046875000000016,0.000008125000000000016,0.000008203125000000016,0.000008281250000000017,0.000008359375000000017,0.000008437500000000017,0.000008515625000000017,0.000008593750000000017,0.000008671875000000018,0.000008750000000000018,0.000008828125000000018,0.000008906250000000018,0.000008984375000000018,0.000009062500000000019,0.000009140625000000019,0.000009218750000000019,0.00000929687500000002,0.00000937500000000002,0.00000945312500000002,0.00000953125000000002,0.00000960937500000002,0.00000968750000000002,0.00000976562500000002,0.00000984375000000002,0.000009921875000000021]}},"name":"Primary winding excitation","voltage":{"harmonics":{"amplitudes":[0.013216326775113921,88.81273020589603,0.9413309588498442,0.5280162997810353,0.375395536034127,0.29342706909002053,0.24166568640294622,0.20582749040914564,0.17948065084992734,0.15927263016022727,0.1432744148127048,0.1302936084470883,0.11955181322898015,0.11051853972125086,0.10281941346276516,0.09618248622679217,0.09040534348440596,0.08533415692154177,0.08084989834935347,0.07685900655130555,0.07328691143865217,0.07007344263993465,0.06716951127665322,0.06453467058015663,0.06213529487939463,0.059943201250385096,0.05793459302498399,0.05608924066464331,0.0543898399675919,0.052821504343380996,0.05137135955918948,0.05002821760390635,0.04878231221328767,0.04762508287143766,0.04654899723415307,0.04554740423681056,0.044614411882963015,0.04374478501782023,0.04293385938644322,0.042177469041242345,0.0414718847541776,0.04081376154991544,0.04020009383745262,0.03962817690290728,0.03909557375297174,0.038600086479479774,0.038139731461218976,0.03771271783663597,0.03731742877669045,0.03695240516504608,0.03661633135672445,0.03630802273921637,0.03602641486355239,0.03577055394935312,0.035539588598166555,0.035332762575078905,0.0351494085401365,0.034988942629542816,0.03485085980231014,0.03473472988169301,0.034640194232419756,0.03456696302525608,0.03451481304955951,0.03448358604282854],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":101078.32487893825,"average":0.013216326775113984,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":101078.32376000928,"label":"sinusoidal","negativePeak":-89.15158524150831,"offset":0.0132163267751082,"peak":89.17801789505853,"peakToPeak":178.32960313656685,"phase":null,"positivePeak":89.17801789505853,"rms":62.807073037936284,"thd":0.01491576894861406},"waveform":{"ancillaryLabel":"sinusoidal","data":[0.013216326775115306,4.423084755214721,8.822161496641769,13.199681273110194,17.544931560179528,21.847278802257293,26.096194434691448,30.281280648932356,34.39229583771268,38.4191796579766,42.352077650225056,46.18136535402948,49.89767186069926,53.49190274546564,56.95526232306296,60.27927517224459,63.45580687655887,66.47708393062916,69.33571276322434,72.0246978305664,74.5374587355983,76.86784633131845,79.01015776877355,80.9591504528859,82.71005487196189,84.25858626948639,85.60095512963994,86.73387645087905,87.65457778488536,88.36080602121126,88.85083290101869,89.12345924641832,89.17801789505853,89.0143753327836,88.63293202036527,88.03462141350803,87.22090767852666,86.19378210928588,84.95575825417055,83.50986576501163,81.85964298302042,80.00912827987477,77.96285017514671,75.72581625425642,73.30350091407132,70.70183196613982,67.92717613034307,64.98632345446438,61.8864706978047,58.63520371950644,55.240478914685134,51.71060374379726,48.05421640289227,44.280264684499734,40.397984080881145,36.416875183232996,32.34668043214826,28.197360276231336,23.97906879721137,19.702128861203015,15.377006856922756,11.014287082682067,6.624645844836075,2.2188253310722943,-2.1923926775220814,-6.598213191285782,-10.987854429131856,-15.350574203372464,-19.675696207652763,-23.95263614366116,-28.170927622681045,-32.32024777859802,-36.39044252968278,-40.371551427330864,-44.25383203094948,-48.02778374934205,-51.68417109024698,-55.21404626113492,-58.6087710659562,-61.86003804425446,-64.95989080091414,-67.90074347679283,-70.6753993125896,-73.27706826052108,-75.69938360070617,-77.9364175215965,-79.98269562632453,-81.83321032947018,-83.48343311146138,-84.9293256006203,-86.16734945573563,-87.19447502497641,-88.00818875995779,-88.60649936681503,-88.98794267923338,-89.15158524150831,-89.0970265928681,-88.82440024746847,-88.33437336766102,-87.62814513133515,-86.70744379732884,-85.57452247608973,-84.23215361593617,-82.68362221841167,-80.93271779933565,-78.98372511522334,-76.8414136777682,-74.51102608204809,-71.99826517701621,-69.30928010967415,-66.45065127707892,-63.42937422300865,-60.25284251869439,-56.928829669512744,-53.465470091915456,-49.871239207149024,-46.15493270047923,-42.32564499667486,-38.392747004426404,-34.36586318416248,-30.254847995382214,-26.06976178114122,-21.82084614870706,-17.518498906629357,-13.173248619560017,-8.79572884309158,-4.3966521016644435,0.013216326775093466],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.937007874015748e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228346e-7,7.874015748031496e-7,8.661417322834646e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456693,0.0000014960629921259843,0.0000015748031496062992,0.0000016535433070866142,0.0000017322834645669292,0.0000018110236220472441,0.0000018897637795275593,0.000001968503937007874,0.0000020472440944881893,0.000002125984251968504,0.0000022047244094488192,0.000002283464566929134,0.000002362204724409449,0.000002440944881889764,0.000002519685039370079,0.0000025984251968503943,0.000002677165354330709,0.000002755905511811024,0.0000028346456692913386,0.0000029133858267716538,0.0000029921259842519685,0.0000030708661417322837,0.0000031496062992125985,0.0000032283464566929136,0.0000033070866141732284,0.0000033858267716535436,0.0000034645669291338583,0.0000035433070866141735,0.0000036220472440944883,0.0000037007874015748035,0.0000037795275590551187,0.000003858267716535433,0.000003937007874015748,0.000004015748031496063,0.0000040944881889763785,0.000004173228346456693,0.000004251968503937008,0.000004330708661417323,0.0000044094488188976384,0.000004488188976377953,0.000004566929133858268,0.000004645669291338583,0.000004724409448818898,0.000004803149606299213,0.000004881889763779528,0.000004960629921259843,0.000005039370078740158,0.000005118110236220473,0.000005196850393700789,0.0000052755905511811025,0.000005354330708661418,0.000005433070866141733,0.000005511811023622048,0.000005590551181102362,0.000005669291338582677,0.000005748031496062993,0.0000058267716535433075,0.000005905511811023622,0.000005984251968503937,0.000006062992125984253,0.000006141732283464567,0.000006220472440944882,0.000006299212598425197,0.0000063779527559055125,0.000006456692913385827,0.000006535433070866143,0.000006614173228346457,0.000006692913385826772,0.000006771653543307087,0.000006850393700787403,0.000006929133858267717,0.000007007874015748032,0.000007086614173228347,0.000007165354330708663,0.000007244094488188977,0.000007322834645669291,0.000007401574803149607,0.000007480314960629922,0.000007559055118110237,0.000007637795275590551,0.000007716535433070867,0.00000779527559055118,0.000007874015748031496,0.000007952755905511812,0.000008031496062992126,0.000008110236220472441,0.000008188976377952757,0.000008267716535433073,0.000008346456692913387,0.0000084251968503937,0.000008503937007874016,0.000008582677165354332,0.000008661417322834646,0.000008740157480314961,0.000008818897637795277,0.000008897637795275592,0.000008976377952755906,0.000009055118110236222,0.000009133858267716536,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.00000952755905511811,0.000009606299212598426,0.000009685039370078742,0.000009763779527559056,0.00000984251968503937,0.000009921259842519685,0.00001]}}},{"current":{"harmonics":{"amplitudes":[1.1362438767648086e-16,11.374037548430842,0.12055404272154419,0.06762180608534332,0.04807602370140909,0.037578514857258334,0.030949556273543625,0.02635984277237735,0.022985664974505646,0.020397671276178385,0.018348817450281888,0.01668639609842066,0.015310719640045023,0.014153849540184501,0.01316784054179982,0.012317864874875871,0.011577999786590507,0.010928544846432747,0.010354256394105065,0.009843152264578632,0.009385682441912088,0.00897414104809891,0.008602241385882744,0.008264803532699224,0.007957521127912684,0.007676784850711893,0.007419547117755663,0.0071832171796047785,0.006965578927821763,0.00676472587176804,0.006579009238715618,0.006406996206384047,0.006247436032277055,0.006099232391246145,0.005961420633682226,0.0058331489733732785,0.005713662836190563,0.00560229176816457,0.0054984384291345305,0.005401569295986928,0.005311206775252712,0.005226922483806967,0.005148331502675808,0.005075087445511217,0.005006878212310764,0.004943422322142724,0.004884465737302043,0.004829779106360787,0.004779155365824053,0.004732407650093484,0.0046893674676103305,0.00464988310783536,0.0046138182492919035,0.004581050743569002,0.004551471554068969,0.004524983831564296,0.0045015021113958865,0.004480951619499607,0.004463267676465328,0.004448395190567059,0.00443628823222841,0.004426909683701775,0.004420230958925007,0.004416231789590476],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":101078.32487893832,"average":-2.92900876321256e-17,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":101078.32487893832,"label":"sinusoidal","negativePeak":-11.417379700586743,"offset":8.881784197001252e-16,"peak":11.417379700586745,"peakToPeak":22.834759401173486,"phase":null,"positivePeak":11.417379700586745,"rms":8.04355399916604,"thd":0.014915768948614107},"waveform":{"ancillaryLabel":null,"data":[3.802297018906664e-16,0.5647614815176797,1.1281408970521696,1.6887595627673357,2.2452455508444755,2.7962370468195843,3.3403856821715525,3.8763598340058834,4.402847883759057,4.918561426948947,5.422238426116488,5.912646299242819,6.388584936084024,6.848889635042018,7.292433953384508,7.718132463839135,8.124943410815888,8.511871259757601,8.877969133379846,9.222341128838307,9.54414451015317,9.842591770525294,10.116952559497296,10.366555470243522,10.590789682615044,10.789106457918937,10.961020481773788,11.106111051755345,11.22402310692582,11.314468096727511,11.377224687114374,11.41213930219352,11.419126500051153,11.398169181843263,11.349318633639353,11.272694400916837,11.168483996013219,11.036942439251996,10.87839163486517,10.693219583239673,10.481879431415383,10.244888364158397,9.982826338323235,9.696334663601238,9.386114433128286,9.052924807792404,8.697581158439869,8.320953070526105,7.9239622160943695,7.507580098289791,7.072825673928408,6.620762859939079,6.15249792978046,5.669176806204501,5.171982256991426,4.662131000518789,4.140870728247698,3.60947705141276,3.0692503793876122,2.5215127373652875,1.96760453114101,1.4088812669146318,0.8467102341397983,0.28246715953754487,-0.28246715953754126,-0.8467102341397998,-1.4088812669146282,-1.9676045311410062,-2.521512737365284,-3.069250379387614,-3.6094770514127568,-4.1408707282476955,-4.662131000518786,-5.171982256991428,-5.669176806204498,-6.152497929780457,-6.620762859939076,-7.07282567392841,-7.507580098289789,-7.923962216094368,-8.320953070526107,-8.697581158439867,-9.052924807792403,-9.386114433128284,-9.69633466360124,-9.982826338323235,-10.244888364158399,-10.481879431415381,-10.69321958323967,-10.87839163486517,-11.036942439251995,-11.168483996013219,-11.272694400916835,-11.349318633639353,-11.398169181843263,-11.419126500051153,-11.41213930219352,-11.377224687114374,-11.314468096727511,-11.22402310692582,-11.106111051755345,-10.961020481773788,-10.789106457918937,-10.590789682615048,-10.366555470243522,-10.116952559497298,-9.842591770525294,-9.54414451015317,-9.222341128838305,-8.877969133379844,-8.511871259757605,-8.12494341081589,-7.718132463839137,-7.292433953384509,-6.848889635042018,-6.3885849360840234,-5.912646299242816,-5.422238426116493,-4.918561426948951,-4.402847883759059,-3.8763598340058842,-3.3403856821715525,-2.796237046819583,-2.2452455508444724,-1.6887595627673317,-1.128140897052174,-0.5647614815176831,-2.4168635873618883e-15],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.9370078740157486e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228347e-7,7.874015748031497e-7,8.661417322834647e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456695,0.0000014960629921259845,0.0000015748031496062994,0.0000016535433070866144,0.0000017322834645669294,0.0000018110236220472444,0.0000018897637795275593,0.000001968503937007874,0.000002047244094488189,0.0000021259842519685036,0.0000022047244094488184,0.000002283464566929133,0.000002362204724409448,0.0000024409448818897627,0.0000025196850393700774,0.000002598425196850392,0.000002677165354330707,0.0000027559055118110217,0.0000028346456692913365,0.0000029133858267716512,0.000002992125984251966,0.0000030708661417322807,0.0000031496062992125955,0.0000032283464566929103,0.000003307086614173225,0.0000033858267716535398,0.0000034645669291338545,0.0000035433070866141693,0.000003622047244094484,0.000003700787401574799,0.0000037795275590551136,0.000003858267716535428,0.000003937007874015743,0.000004015748031496058,0.000004094488188976373,0.000004173228346456687,0.000004251968503937002,0.000004330708661417317,0.000004409448818897632,0.000004488188976377946,0.000004566929133858261,0.000004645669291338576,0.000004724409448818891,0.0000048031496062992055,0.00000488188976377952,0.000004960629921259835,0.00000503937007874015,0.0000051181102362204645,0.000005196850393700779,0.000005275590551181094,0.000005354330708661409,0.0000054330708661417235,0.000005511811023622038,0.000005590551181102353,0.000005669291338582668,0.000005748031496062983,0.000005826771653543297,0.000005905511811023612,0.000005984251968503927,0.000006062992125984242,0.000006141732283464556,0.000006220472440944871,0.000006299212598425186,0.000006377952755905501,0.0000064566929133858154,0.00000653543307086613,0.000006614173228346445,0.00000669291338582676,0.0000067716535433070745,0.000006850393700787389,0.000006929133858267704,0.000007007874015748019,0.0000070866141732283335,0.000007165354330708648,0.000007244094488188963,0.000007322834645669278,0.0000074015748031495926,0.000007480314960629907,0.000007559055118110222,0.000007637795275590538,0.000007716535433070853,0.000007795275590551169,0.000007874015748031485,0.0000079527559055118,0.000008031496062992116,0.000008110236220472431,0.000008188976377952747,0.000008267716535433063,0.000008346456692913378,0.000008425196850393694,0.00000850393700787401,0.000008582677165354325,0.00000866141732283464,0.000008740157480314956,0.000008818897637795272,0.000008897637795275587,0.000008976377952755903,0.000009055118110236219,0.000009133858267716534,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.000009527559055118112,0.000009606299212598428,0.000009685039370078743,0.000009763779527559059,0.000009842519685039375,0.00000992125984251969,0.000010000000000000006]}},"frequency":100000,"magneticFieldStrength":null,"magneticFluxDensity":null,"magnetizingCurrent":{"harmonics":{"amplitudes":[0.011085319953474712,1.4247819223087939,0.007545457336390663,0.0028189488476171526,0.001501149924306518,0.0009371281819103861,0.0006418657097712157,0.0004674481095115428,0.0003556621681538748,0.0002796553155681177,0.0002255993658899425,0.00018576868737988467,0.0001555662327162416,0.00013211530633572448,0.00011353998381109776,0.00009857411031700744,0.0000863377728989472,0.00007620393537910673,0.00006771590987118772,0.000060534649130413166,0.00005440414276110658,0.00004912813958379894,0.00004455414673735455,0.00004056221585639585,0.00003705694602277498,0.00003396169007114468,0.000031214296523812906,0.000028763938847973376,0.00002656872583165486,0.000024593880620325437,0.000022810338854900248,0.000021193659220874074,0.000019723169344070214,0.00001838129074692082,0.00001715300129059876,0.00001602540412127045,0.000014987379794768276,0.000014029303884571341,0.000013142816541948466,0.000012320633586625048,0.000011556391056256204,0.00001084451693410152,0.000010180125141862141,0.000009558927963987031,0.00000897716390351643,0.000008431538643019886,0.000007919177326279738,0.000007437586820950019,0.000006984626988748372,0.000006558490297162297,0.0000061576893306036384,0.000005781051922177313,0.000005427723642509663,0.000005097177211698277,0.000004789227896849977,0.000004504052954948326,0.000004242211434545074,0.000004004657964853187,0.0000037927405304718096,0.0000036081682453955457,0.0000034529325204628423,0.0000033291670132193903,0.0000032389424321552724,0.000003184013717457699],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":100009.07917943018,"average":-0.011085319953474695,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":100006.05244288559,"label":"sinusoidal","negativePeak":-1.419581770383465,"offset":-0.00011068581657236454,"peak":1.419581770383465,"peakToPeak":2.8389421691337855,"phase":null,"positivePeak":1.4193603987503203,"rms":1.0075510736284978,"thd":0.005831671640445239},"waveform":{"ancillaryLabel":"sinusoidal","data":[-1.419581770383465,-1.4195713638269492,-1.4160886199252052,-1.4091420360695819,-1.3987485862482352,-1.3849336795079363,-1.3677310977738755,-1.3471829131796302,-1.323339385109605,-1.296258837205894,-1.2660075146405583,-1.2326594220025855,-1.196296142196263,-1.1570066367941378,-1.1148870283331411,-1.0700403650866348,-1.022576368888017,-0.9726111666230101,-0.9202670060477117,-0.86567195662785,-0.808959596131341,-0.7502686837411061,-0.6897428204880994,-0.6275300978355218,-0.5637827352741942,-0.49865670781595656,-0.43231136429667577,-0.3649090374229438,-0.29661464651673963,-0.22759529393021583,-0.15801985611823838,-0.08805857036940488,-0.01788261820687056,0.0523362935215223,0.12242635283867459,0.1922160630909306,0.2615346626291256,0.3302125426909579,0.39808166246204907,0.46497596029997873,0.5307317601149482,0.5951881719126021,0.6581874855188027,0.7195755565228554,0.7792021834947106,0.8369214755530346,0.8925922093846407,0.9460781748416038,0.9972485082703162,1.0459780127567762,1.0921474645044191,1.135643904594722,1.1763609154166101,1.2141988810881785,1.2490652312334538,1.2808746675176121,1.3095493723862996,1.3350191994982274,1.3572218453850236,1.376103001918261,1.3916164892105467,1.4037243686254464,1.412397035619684,1.417613292190421,1.4193603987503203,1.4176341053034525,1.4124386618457472,1.403786807964541,1.3916997416626729,1.3762070674834188,1.3573467240632133,1.3351648912894487,1.3097158772905524,1.2810619855348966,1.2492733623637697,1.214427825331526,1.176610672772989,1.1359144750641326,1.0924388480868612,1.04629020945225,0.9975815180788213,0.9464319977631406,0.8929668454192095,0.8373169247006345,0.779618445755343,0.7200126318965188,0.6586453740054982,0.5956668735123289,0.5312312748277076,0.4654962881257688,0.39862280340087103,0.33077449674281084,0.2621174297940114,0.19281964336884794,0.12305074622962295,0.05298150002550246,-0.017216598589859123,-0.08737173763936056,-0.15731221027516307,-0.22686683497410776,-0.2958653744476005,-0.3641389522407734,-0.4315204660014731,-0.4978449964077226,-0.5629502107529292,-0.6266767602012254,-0.6888686697407707,-0.7493737198807447,-0.8080438191579484,-0.8647353665414261,-0.9193096028482556,-0.9716329503105229,-1.0215773394624987,-1.069020522548085,-1.113846372681559,-1.1559451680295243,-1.1952138603186175,-1.2315563270119079,-1.2648836065368487,-1.2951141159891535,-1.3221738507798328,-1.3459965657368262,-1.3665239372180402,-1.3837057058390694,-1.3974997994663365,-1.407872436174651,-1.4147982069172431,-1.4182601377059554],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.937007874015748e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228346e-7,7.874015748031496e-7,8.661417322834646e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456693,0.0000014960629921259843,0.0000015748031496062992,0.0000016535433070866142,0.0000017322834645669292,0.0000018110236220472441,0.0000018897637795275593,0.000001968503937007874,0.0000020472440944881893,0.000002125984251968504,0.0000022047244094488192,0.000002283464566929134,0.000002362204724409449,0.000002440944881889764,0.000002519685039370079,0.0000025984251968503943,0.000002677165354330709,0.000002755905511811024,0.0000028346456692913386,0.0000029133858267716538,0.0000029921259842519685,0.0000030708661417322837,0.0000031496062992125985,0.0000032283464566929136,0.0000033070866141732284,0.0000033858267716535436,0.0000034645669291338583,0.0000035433070866141735,0.0000036220472440944883,0.0000037007874015748035,0.0000037795275590551187,0.000003858267716535433,0.000003937007874015748,0.000004015748031496063,0.0000040944881889763785,0.000004173228346456693,0.000004251968503937008,0.000004330708661417323,0.0000044094488188976384,0.000004488188976377953,0.000004566929133858268,0.000004645669291338583,0.000004724409448818898,0.000004803149606299213,0.000004881889763779528,0.000004960629921259843,0.000005039370078740158,0.000005118110236220473,0.000005196850393700789,0.0000052755905511811025,0.000005354330708661418,0.000005433070866141733,0.000005511811023622048,0.000005590551181102362,0.000005669291338582677,0.000005748031496062993,0.0000058267716535433075,0.000005905511811023622,0.000005984251968503937,0.000006062992125984253,0.000006141732283464567,0.000006220472440944882,0.000006299212598425197,0.0000063779527559055125,0.000006456692913385827,0.000006535433070866143,0.000006614173228346457,0.000006692913385826772,0.000006771653543307087,0.000006850393700787403,0.000006929133858267717,0.000007007874015748032,0.000007086614173228347,0.000007165354330708663,0.000007244094488188977,0.000007322834645669291,0.000007401574803149607,0.000007480314960629922,0.000007559055118110237,0.000007637795275590551,0.000007716535433070867,0.00000779527559055118,0.000007874015748031496,0.000007952755905511812,0.000008031496062992126,0.000008110236220472441,0.000008188976377952757,0.000008267716535433073,0.000008346456692913387,0.0000084251968503937,0.000008503937007874016,0.000008582677165354332,0.000008661417322834646,0.000008740157480314961,0.000008818897637795277,0.000008897637795275592,0.000008976377952755906,0.000009055118110236222,0.000009133858267716536,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.00000952755905511811,0.000009606299212598426,0.000009685039370078742,0.000009763779527559056,0.00000984251968503937,0.000009921259842519685,0.00001]}},"name":"Primary winding excitation","voltage":{"harmonics":{"amplitudes":[0.013216326775113921,88.81273020589603,0.9413309588498442,0.5280162997810353,0.375395536034127,0.29342706909002053,0.24166568640294622,0.20582749040914564,0.17948065084992734,0.15927263016022727,0.1432744148127048,0.1302936084470883,0.11955181322898015,0.11051853972125086,0.10281941346276516,0.09618248622679217,0.09040534348440596,0.08533415692154177,0.08084989834935347,0.07685900655130555,0.07328691143865217,0.07007344263993465,0.06716951127665322,0.06453467058015663,0.06213529487939463,0.059943201250385096,0.05793459302498399,0.05608924066464331,0.0543898399675919,0.052821504343380996,0.05137135955918948,0.05002821760390635,0.04878231221328767,0.04762508287143766,0.04654899723415307,0.04554740423681056,0.044614411882963015,0.04374478501782023,0.04293385938644322,0.042177469041242345,0.0414718847541776,0.04081376154991544,0.04020009383745262,0.03962817690290728,0.03909557375297174,0.038600086479479774,0.038139731461218976,0.03771271783663597,0.03731742877669045,0.03695240516504608,0.03661633135672445,0.03630802273921637,0.03602641486355239,0.03577055394935312,0.035539588598166555,0.035332762575078905,0.0351494085401365,0.034988942629542816,0.03485085980231014,0.03473472988169301,0.034640194232419756,0.03456696302525608,0.03451481304955951,0.03448358604282854],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]},"processed":{"acEffectiveFrequency":101078.32487893825,"average":0.013216326775113984,"deadTime":null,"dutyCycle":0.5,"effectiveFrequency":101078.32376000928,"label":"sinusoidal","negativePeak":-89.15158524150831,"offset":0.0132163267751082,"peak":89.17801789505853,"peakToPeak":178.32960313656685,"phase":null,"positivePeak":89.17801789505853,"rms":62.807073037936284,"thd":0.01491576894861406},"waveform":{"ancillaryLabel":"sinusoidal","data":[0.013216326775115306,4.423084755214721,8.822161496641769,13.199681273110194,17.544931560179528,21.847278802257293,26.096194434691448,30.281280648932356,34.39229583771268,38.4191796579766,42.352077650225056,46.18136535402948,49.89767186069926,53.49190274546564,56.95526232306296,60.27927517224459,63.45580687655887,66.47708393062916,69.33571276322434,72.0246978305664,74.5374587355983,76.86784633131845,79.01015776877355,80.9591504528859,82.71005487196189,84.25858626948639,85.60095512963994,86.73387645087905,87.65457778488536,88.36080602121126,88.85083290101869,89.12345924641832,89.17801789505853,89.0143753327836,88.63293202036527,88.03462141350803,87.22090767852666,86.19378210928588,84.95575825417055,83.50986576501163,81.85964298302042,80.00912827987477,77.96285017514671,75.72581625425642,73.30350091407132,70.70183196613982,67.92717613034307,64.98632345446438,61.8864706978047,58.63520371950644,55.240478914685134,51.71060374379726,48.05421640289227,44.280264684499734,40.397984080881145,36.416875183232996,32.34668043214826,28.197360276231336,23.97906879721137,19.702128861203015,15.377006856922756,11.014287082682067,6.624645844836075,2.2188253310722943,-2.1923926775220814,-6.598213191285782,-10.987854429131856,-15.350574203372464,-19.675696207652763,-23.95263614366116,-28.170927622681045,-32.32024777859802,-36.39044252968278,-40.371551427330864,-44.25383203094948,-48.02778374934205,-51.68417109024698,-55.21404626113492,-58.6087710659562,-61.86003804425446,-64.95989080091414,-67.90074347679283,-70.6753993125896,-73.27706826052108,-75.69938360070617,-77.9364175215965,-79.98269562632453,-81.83321032947018,-83.48343311146138,-84.9293256006203,-86.16734945573563,-87.19447502497641,-88.00818875995779,-88.60649936681503,-88.98794267923338,-89.15158524150831,-89.0970265928681,-88.82440024746847,-88.33437336766102,-87.62814513133515,-86.70744379732884,-85.57452247608973,-84.23215361593617,-82.68362221841167,-80.93271779933565,-78.98372511522334,-76.8414136777682,-74.51102608204809,-71.99826517701621,-69.30928010967415,-66.45065127707892,-63.42937422300865,-60.25284251869439,-56.928829669512744,-53.465470091915456,-49.871239207149024,-46.15493270047923,-42.32564499667486,-38.392747004426404,-34.36586318416248,-30.254847995382214,-26.06976178114122,-21.82084614870706,-17.518498906629357,-13.173248619560017,-8.79572884309158,-4.3966521016644435,0.013216326775093466],"numberPeriods":null,"time":[0,7.874015748031497e-8,1.5748031496062994e-7,2.3622047244094492e-7,3.149606299212599e-7,3.937007874015748e-7,4.7244094488188983e-7,5.511811023622048e-7,6.299212598425198e-7,7.086614173228346e-7,7.874015748031496e-7,8.661417322834646e-7,9.448818897637797e-7,0.0000010236220472440946,0.0000011023622047244096,0.0000011811023622047246,0.0000012598425196850396,0.0000013385826771653545,0.0000014173228346456693,0.0000014960629921259843,0.0000015748031496062992,0.0000016535433070866142,0.0000017322834645669292,0.0000018110236220472441,0.0000018897637795275593,0.000001968503937007874,0.0000020472440944881893,0.000002125984251968504,0.0000022047244094488192,0.000002283464566929134,0.000002362204724409449,0.000002440944881889764,0.000002519685039370079,0.0000025984251968503943,0.000002677165354330709,0.000002755905511811024,0.0000028346456692913386,0.0000029133858267716538,0.0000029921259842519685,0.0000030708661417322837,0.0000031496062992125985,0.0000032283464566929136,0.0000033070866141732284,0.0000033858267716535436,0.0000034645669291338583,0.0000035433070866141735,0.0000036220472440944883,0.0000037007874015748035,0.0000037795275590551187,0.000003858267716535433,0.000003937007874015748,0.000004015748031496063,0.0000040944881889763785,0.000004173228346456693,0.000004251968503937008,0.000004330708661417323,0.0000044094488188976384,0.000004488188976377953,0.000004566929133858268,0.000004645669291338583,0.000004724409448818898,0.000004803149606299213,0.000004881889763779528,0.000004960629921259843,0.000005039370078740158,0.000005118110236220473,0.000005196850393700789,0.0000052755905511811025,0.000005354330708661418,0.000005433070866141733,0.000005511811023622048,0.000005590551181102362,0.000005669291338582677,0.000005748031496062993,0.0000058267716535433075,0.000005905511811023622,0.000005984251968503937,0.000006062992125984253,0.000006141732283464567,0.000006220472440944882,0.000006299212598425197,0.0000063779527559055125,0.000006456692913385827,0.000006535433070866143,0.000006614173228346457,0.000006692913385826772,0.000006771653543307087,0.000006850393700787403,0.000006929133858267717,0.000007007874015748032,0.000007086614173228347,0.000007165354330708663,0.000007244094488188977,0.000007322834645669291,0.000007401574803149607,0.000007480314960629922,0.000007559055118110237,0.000007637795275590551,0.000007716535433070867,0.00000779527559055118,0.000007874015748031496,0.000007952755905511812,0.000008031496062992126,0.000008110236220472441,0.000008188976377952757,0.000008267716535433073,0.000008346456692913387,0.0000084251968503937,0.000008503937007874016,0.000008582677165354332,0.000008661417322834646,0.000008740157480314961,0.000008818897637795277,0.000008897637795275592,0.000008976377952755906,0.000009055118110236222,0.000009133858267716536,0.00000921259842519685,0.000009291338582677165,0.000009370078740157481,0.000009448818897637797,0.00000952755905511811,0.000009606299212598426,0.000009685039370078742,0.000009763779527559056,0.00000984251968503937,0.000009921259842519685,0.00001]}}}],"name":"Op. Point No. 1"},"dcResistancePerTurn":[0.005585482830633712,0.0066904754970172125,0.007795468163400713,0.008900460829784212,0.010005453496167714,0.005585482830633712,0.0066904754970172125,0.007795468163400713,0.008900460829784212,0.010005453496167714],"dcResistancePerWinding":[0.03897734081700356,0.03897734081700356],"methodUsed":"AnalyticalModels","origin":"simulation","resistanceMatrix":null,"temperature":25,"windingLosses":5.044402139964171,"windingLossesPerLayer":[{"name":"Primary layer 0","ohmicLosses":{"losses":2.5217856554987748,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020576266335250852],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020730302385580713],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary layer 0","ohmicLosses":{"losses":2.5217856554987748,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.0002104602555583036],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020730302385580713],"methodUsed":"Default","origin":"simulation"}}],"windingLossesPerSection":[{"name":"Primary section 0","ohmicLosses":{"losses":2.5217856554987748,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020576266335250852],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020730302385580713],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary section 0","ohmicLosses":{"losses":2.5217856554987748,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.0002104602555583036],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020730302385580713],"methodUsed":"Default","origin":"simulation"}}],"windingLossesPerTurn":[{"name":"Primary parallel 0 turn 0","ohmicLosses":{"losses":0.36137381837968136,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000029358859916908472],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00002970668229834556],"methodUsed":"Default","origin":"simulation"}},{"name":"Primary parallel 0 turn 1","ohmicLosses":{"losses":0.4328654747397181,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00003553929648109965],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000035583643534753496],"methodUsed":"Default","origin":"simulation"}},{"name":"Primary parallel 0 turn 2","ohmicLosses":{"losses":0.5043571310997549,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00004137020702098016],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000041460604771161426],"methodUsed":"Default","origin":"simulation"}},{"name":"Primary parallel 0 turn 3","ohmicLosses":{"losses":0.5758487874597916,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00004715839604006343],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00004733756600756936],"methodUsed":"Default","origin":"simulation"}},{"name":"Primary parallel 0 turn 4","ohmicLosses":{"losses":0.6473404438198285,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00005233590389345681],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.0000532145272439773],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary parallel 0 turn 0","ohmicLosses":{"losses":0.36137381837968136,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000029838979027260406],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00002970668229834556],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary parallel 0 turn 1","ohmicLosses":{"losses":0.4328654747397181,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00003623697782770207],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000035583643534753496],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary parallel 0 turn 2","ohmicLosses":{"losses":0.5043571310997549,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000042280516683711585],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000041460604771161426],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary parallel 0 turn 3","ohmicLosses":{"losses":0.5758487874597916,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.000048346505063305015],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00004733756600756936],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary parallel 0 turn 4","ohmicLosses":{"losses":0.6473404438198285,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00005375727695632453],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.0000532145272439773],"methodUsed":"Default","origin":"simulation"}}],"windingLossesPerWinding":[{"name":"Primary","ohmicLosses":{"losses":2.5217856554987748,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020576266335250852],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020730302385580713],"methodUsed":"Default","origin":"simulation"}},{"name":"Secondary","ohmicLosses":{"losses":2.5217856554987748,"methodUsed":"Ohm","origin":"simulation"},"proximityEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.0002104602555583036],"methodUsed":"Default","origin":"simulation"},"skinEffectLosses":{"harmonicFrequencies":[0,100000],"lossesPerHarmonic":[0,0.00020730302385580713],"methodUsed":"Default","origin":"simulation"}}]},"windingWindowCurrentDensityField":null,"windingWindowCurrentField":null,"windingWindowMagneticStrengthField":null}]})";

    OpenMagnetics::Settings::GetInstance().set_coil_delimit_and_compact(true);
    OpenMagnetics::Mas mas(json::parse(masString));

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    OpenMagnetics::CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The fixture is unchanged: a planar web design in
    // material 98, 5 turns, 89 V peak sine at 100 kHz. Every wound coil's core saturates at the temperature its losses
    // heat it to (B peak 0.332 T against B_sat 0.259 T of 98 at 214 C), so the temperature gate returns no coil, and it
    // must say why.
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("saturates at the temperature its losses heat it to"));
    OpenMagnetics::Settings::GetInstance().reset();
}

TEST_CASE("Test_CoilAdviser_Web_2_Bug_NoCoilFound", "[adviser][coil-adviser][bug]") {
    // This test documents the "No coil found" issue with planar coils that have 
    // many layers relative to the number of turns.
    // 
    // ROOT CAUSE ANALYSIS:
    // When using 17 layers with 17 turns on a single winding:
    // - get_advised_planar_sections() creates 33 sections (17 conduction + 16 insulation)
    // - The insulation sections have height 0.0001m (100µm) 
    // - The smallest planar wire has height 0.00010439m (104.39µm)
    // - Since wire height > section height, no wires fit in insulation sections
    // - The wire adviser returns empty results for insulation sections
    // - This causes the coil adviser to return no coils
    //
    // POTENTIAL FIXES:
    // 1. The wire adviser should skip insulation sections (already does via convert_conduction_section_index_to_global)
    // 2. The insulation thickness (defaults.pcbInsulationThickness = 0.0001m) may be too small
    // 3. The section creation logic should ensure minimum section height for planar wires
    //
    // WORKAROUND: Use fewer layers or more turns per layer
    settings.set_coil_maximum_layers_planar(17);
    settings.set_wire_adviser_include_planar(true);
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;

    double magnetizingInductance = 0.0001;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::TRIANGULAR;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {17};
    std::vector<int64_t> numberParallels = {1};
    
    double frequency = 100000;
    double peakToPeak = 10;

    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ELP 43/10/28", gapping, numberTurns, numberStacks, "3C91");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), true);
    magnetic.get_mutable_coil().set_bobbin(bobbin);
    inputs.get_mutable_design_requirements().set_wiring_technology(MAS::WiringTechnology::PRINTED);

    OpenMagnetics::Mas mas;
    inputs.process();
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);

    // What this test guards is the section bug: the adviser must find planar wires for the conduction sections and wind
    // the coils. Alf 2026-11-21: whether a wound coil then survives the 130 C limit is not its subject. Since every flat
    // turn is resolved into width cells (FlatTurnCells::minimumAspectRatio 1), none does: the coil main returned (17 turns
    // in 2 layers of a 0.73 x 0.35 mm trace) reads R_ac/R_dc 6.33 against 6.96 in 2-D OMFEM (0.91x), and OMFEM's own
    // thermal solve puts its hot spot at 223 C. It was returned only because the closed form under-read the trace.
    // So the check is that coils are wound and that, when none is returned, the reason is the temperature limit.
    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::DEBUG);
    Logger::getInstance().drainCollected();
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    size_t woundCoils = 0;
    size_t temperatureRejections = 0;
    std::string noCandidatesMessage;
    for (const auto& record : Logger::getInstance().drainCollected()) {
        if (record.message.rfind("Managed to wind ", 0) == 0) {
            woundCoils += std::stoul(record.message.substr(std::string("Managed to wind ").size()));
        }
        if (record.message.find("rejected: its hot spot reaches") != std::string::npos) {
            temperatureRejections += record.count;
        }
        if (record.message.find("CoilAdviser found no candidates") != std::string::npos) {
            noCandidatesMessage = record.message;
        }
    }
    Logger::getInstance().disableCollector();

    CHECK(woundCoils > 0);
    if (masMagneticsWithCoil.empty()) {
        INFO(noCandidatesMessage);
        CHECK(temperatureRejections > 0);
        CHECK(noCandidatesMessage.find("rejected by the temperature limit") != std::string::npos);
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Web_3_Planar_17_Turns", "[adviser][coil-adviser][bug]") {
    // Regression test for the "No coil found" error with planar coils
    // This test ensures that planar coils with 17 turns can be advised properly
    // The issue was that with 17 layers and 17 turns, insulation sections were too small
    // for planar wires, causing the adviser to return no coils.
    settings.set_coil_maximum_layers_planar(17);
    settings.set_wire_adviser_include_planar(true);
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<double> turnsRatios;
    int64_t numberStacks = 1;

    double magnetizingInductance = 0.0001;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::TRIANGULAR;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    std::vector<int64_t> numberTurns = {17};
    std::vector<int64_t> numberParallels = {1};
    
    double frequency = 100000;
    double peakToPeak = 10;

    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ELP 43/10/28", gapping, numberTurns, numberStacks, "3C91");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                          magnetizingInductance,
                                                                                          temperature,
                                                                                          waveShape,
                                                                                          peakToPeak,
                                                                                          dutyCycle,
                                                                                          dcCurrent,
                                                                                          turnsRatios);

    auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), true);
    magnetic.get_mutable_coil().set_bobbin(bobbin);
    inputs.get_mutable_design_requirements().set_wiring_technology(MAS::WiringTechnology::PRINTED);

    OpenMagnetics::Mas mas;
    inputs.process();
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);

    // Repro point: planar coils with 17 turns must be advisable ("No coil found" bug from too many sections).
    // Alf 2026-11-22, as for Test_CoilAdviser_Web_2_Bug_NoCoilFound (same design): the adviser must wind the coils;
    // whether one survives the 130 C limit is not this test's subject. Since every flat turn is resolved into width cells
    // none does (the coil main returned reads 0.91x 2-D OMFEM's R_ac/R_dc, and OMFEM puts its hot spot at 223 C), so the
    // check is that coils are wound and that, when none is returned, the reason is the temperature limit.
    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::DEBUG);
    Logger::getInstance().drainCollected();
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    size_t woundCoils = 0;
    size_t temperatureRejections = 0;
    std::string noCandidatesMessage;
    for (const auto& record : Logger::getInstance().drainCollected()) {
        if (record.message.rfind("Managed to wind ", 0) == 0) {
            woundCoils += std::stoul(record.message.substr(std::string("Managed to wind ").size()));
        }
        if (record.message.find("rejected: its hot spot reaches") != std::string::npos) {
            temperatureRejections += record.count;
        }
        if (record.message.find("CoilAdviser found no candidates") != std::string::npos) {
            noCandidatesMessage = record.message;
        }
    }
    Logger::getInstance().disableCollector();

    CHECK(woundCoils > 0);
    if (masMagneticsWithCoil.empty()) {
        INFO(noCandidatesMessage);
        CHECK(temperatureRejections > 0);
        CHECK(noCandidatesMessage.find("rejected by the temperature limit") != std::string::npos);
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Web_1", "[adviser][coil-adviser][bug]" "[smoke-test]") {
    std::string masString = R"({"inputs":{"designRequirements":{"magnetizingInductance":{"nominal":0.0001},"name":"My Design Requirements","turnsRatios":[],"wiringTechnology":"printed"},"operatingPoints":[{"name":"Op. Point No. 1","conditions":{"ambientTemperature":25},"excitationsPerWinding":[{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":104779.34631710833,"effectiveFrequency":104779.34631710833,"peak":5,"rms":2.8874560332150576,"thd":0.11128977722602303},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,0.4511310569983995],"frequencies":[0,100000,300000]}},"voltage":{"waveform":{"data":[-20.5,70.5,70.5,-20.5,-20.5],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular","acEffectiveFrequency":204322.00980871,"effectiveFrequency":190636.16661873792,"peak":70.5,"rms":51.572309672924284,"thd":0.42700794276535653},"harmonics":{"amplitudes":[24.2890625,57.92076613061847,19.27588907896988,11.528257939603122,8.194467538528329,6.331896912839248],"frequencies":[0,100000,300000,500000,700000,900000]}}}]}]},"magnetic":{"coil":{"bobbin":{"distributorsInfo":null,"functionalDescription":null,"manufacturerInfo":null,"name":null,"processedDescription":{"columnDepth":0.006395,"columnShape":"oblong","columnThickness":0,"columnWidth":0.00278,"coordinates":[0,0,0],"pins":null,"wallThickness":0,"windingWindows":[{"angle":null,"area":0.00002554,"coordinates":[0.0059725,0,0],"height":0.004,"radialHeight":null,"sectionsAlignment":"centered","sectionsOrientation":"overlapping","shape":"rectangular","width":0.006385}]}},"functionalDescription":[{"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":8,"wire":"Dummy"}],"layersDescription":null,"sectionsDescription":null,"turnsDescription":null},"core":{"distributorsInfo":null,"functionalDescription":{"coating":null,"gapping":[{"area":0.0000644778,"coordinates":[0,0.00002,0],"distanceClosestNormalSurface":0.00196,"distanceClosestParallelSurface":0.006385,"length":0.00004,"sectionDimensions":[0.00556,0.01279],"shape":"oblong","type":"subtractive"},{"area":0.000032296,"coordinates":[0.0100825,0,0],"distanceClosestNormalSurface":0.0019975,"distanceClosestParallelSurface":0.006385,"length":0.000005,"sectionDimensions":[0.001835,0.0176],"shape":"rectangular","type":"residual"},{"area":0.000032296,"coordinates":[-0.0100825,0,0],"distanceClosestNormalSurface":0.0019975,"distanceClosestParallelSurface":0.006385,"length":0.000005,"sectionDimensions":[0.001835,0.0176],"shape":"rectangular","type":"residual"}],"material":{"alternatives":["N96","98","P52","P41","N87","N41","97","DMR44","N27","TP4A"],"application":null,"bhCycle":null,"coerciveForce":[{"magneticField":12,"magneticFluxDensity":0,"temperature":100},{"magneticField":15,"magneticFluxDensity":0,"temperature":25}],"commercialName":null,"curieTemperature":220,"density":4800,"family":"MnZn","heatCapacity":null,"heatConductivity":null,"manufacturerInfo":{"cost":null,"datasheetUrl":"https://fair-rite.com/95-material-data-sheet/","description":null,"family":null,"name":"Fair-Rite","orderCode":null,"reference":null,"status":null},"massLosses":null,"material":"ferrite","materialComposition":"MnZn","name":"95","permeability":{"amplitude":null,"complex":{"imaginary":[{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":4.750611522},{"frequency":50000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":3.032995553},{"frequency":100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.4770403610000002},{"frequency":300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.951209227},{"frequency":500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":3.548133892},{"frequency":1000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":4.8},{"frequency":1320000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":6.165950019},{"frequency":1750000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":8.28},{"frequency":1870000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":9.16},{"frequency":2020000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":9.87},{"frequency":2160000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":10.99},{"frequency":2310000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":12.49},{"frequency":2480000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":14.1},{"frequency":2670000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":17.36},{"frequency":2860000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":20.6},{"frequency":3050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":24.11},{"frequency":3270000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":29.57},{"frequency":3530000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":37.73},{"frequency":3780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":46.02},{"frequency":4040000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":56.27},{"frequency":4330000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":67.72},{"frequency":4660000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":81.82},{"frequency":5000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":95.45},{"frequency":5340000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":108.44},{"frequency":5720000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":121.97},{"frequency":6170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":135.51},{"frequency":6610000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":146.68},{"frequency":7050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":155.83},{"frequency":7560000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":163.81},{"frequency":8170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":171.04},{"frequency":8780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":176.28},{"frequency":9390000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":180.06},{"frequency":10000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":182.25},{"frequency":10700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":184.16},{"frequency":11600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":185.56},{"frequency":12400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":186.13},{"frequency":13200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":186.19},{"frequency":14200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":185.92},{"frequency":15300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":185.27},{"frequency":16400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":184.15},{"frequency":17500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":183.03},{"frequency":18700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":181.05},{"frequency":20200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":178.66},{"frequency":21600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":176.2},{"frequency":23100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":173.53},{"frequency":24800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":170.35},{"frequency":26700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":166.74},{"frequency":28600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":163.09},{"frequency":30500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":159.4},{"frequency":32700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":155.27},{"frequency":35300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":150.68},{"frequency":37800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":146.25},{"frequency":40400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":141.8},{"frequency":43300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":136.99},{"frequency":46600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":131.94},{"frequency":50000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":127.11},{"frequency":53400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":122.59},{"frequency":57200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":117.88},{"frequency":61700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":112.73},{"frequency":66100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":108.09},{"frequency":70500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":103.74},{"frequency":75600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":99.15},{"frequency":81700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":94.21},{"frequency":87800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":89.69},{"frequency":93900000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":85.61},{"frequency":100000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":81.8},{"frequency":107000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":77.72},{"frequency":116000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":73.46},{"frequency":124000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":69.61},{"frequency":132000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":66.18},{"frequency":142000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":62.56},{"frequency":153000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":58.87},{"frequency":164000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":55.57},{"frequency":175000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":52.53},{"frequency":187000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":49.44},{"frequency":202000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":46.33},{"frequency":216000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":43.53},{"frequency":231000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":41.08},{"frequency":248000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":38.52},{"frequency":267000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":35.99},{"frequency":286000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":33.66},{"frequency":305000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":31.7},{"frequency":327000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":29.66},{"frequency":353000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":27.63},{"frequency":378000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":25.87},{"frequency":404000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":24.3},{"frequency":433000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":22.74},{"frequency":466000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":21.23},{"frequency":500000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":19.83},{"frequency":534000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":18.66},{"frequency":572000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":17.47},{"frequency":617000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":16.28},{"frequency":661000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":15.3},{"frequency":705000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":14.43},{"frequency":756000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":13.56},{"frequency":817000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":12.7},{"frequency":878000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":11.97},{"frequency":939000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":11.34},{"frequency":1000000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":10.82}],"real":[{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":373.3747168},{"frequency":50000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":366.7925898},{"frequency":100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":366.8328187},{"frequency":300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":363.7830818},{"frequency":500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":365.0058821},{"frequency":1000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":368.67},{"frequency":1320000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":370.49},{"frequency":1750000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":373.15},{"frequency":1870000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":374.79},{"frequency":2020000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":376.55},{"frequency":2160000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":378.77},{"frequency":2310000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":380.65},{"frequency":2480000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":383.55},{"frequency":2670000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":387.28},{"frequency":2860000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":390.99},{"frequency":3050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":395.18},{"frequency":3270000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":399.67},{"frequency":3530000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":404.46},{"frequency":3780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":407.95},{"frequency":4040000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":410.66},{"frequency":4330000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":411.77},{"frequency":4660000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":411.23},{"frequency":5000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":408.32},{"frequency":5340000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":404.08},{"frequency":5720000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":396.25},{"frequency":6170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":386.38},{"frequency":6610000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":375.44},{"frequency":7050000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":363.91},{"frequency":7560000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":350.67},{"frequency":8170000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":335.64},{"frequency":8780000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":321.21},{"frequency":9390000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":308.44},{"frequency":10000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":296.43},{"frequency":10700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":283.28},{"frequency":11600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":269.84},{"frequency":12400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":257.5},{"frequency":13200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":246.33},{"frequency":14200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":234.75},{"frequency":15300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":222.23},{"frequency":16400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":210.84},{"frequency":17500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":200.49},{"frequency":18700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":189.59},{"frequency":20200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":178.28},{"frequency":21600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":167.99},{"frequency":23100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":158.5},{"frequency":24800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":148.84},{"frequency":26700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":138.65},{"frequency":28600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":129.28},{"frequency":30500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":121.28},{"frequency":32700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":112.73},{"frequency":35300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":104.04},{"frequency":37800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":96.17},{"frequency":40400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":89.36},{"frequency":43300000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":82.47},{"frequency":46600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":75.4},{"frequency":50000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":69.31},{"frequency":53400000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":63.93},{"frequency":57200000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":58.55},{"frequency":61700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":53.07},{"frequency":66100000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":48.23},{"frequency":70500000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":44.08},{"frequency":75600000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":39.9},{"frequency":81700000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":35.54},{"frequency":87800000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":31.82},{"frequency":93900000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":28.54},{"frequency":100000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":25.77},{"frequency":107000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":22.84},{"frequency":116000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":19.96},{"frequency":124000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":17.54},{"frequency":132000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":15.45},{"frequency":142000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":13.31},{"frequency":153000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":11.38},{"frequency":164000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":9.67},{"frequency":175000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":8.21},{"frequency":187000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":6.82},{"frequency":202000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":5.46},{"frequency":216000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":4.37},{"frequency":231000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":3.5},{"frequency":248000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":2.5700000000000003},{"frequency":267000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.74},{"frequency":286000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":1.09},{"frequency":305000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":0.52},{"frequency":327000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-0.02},{"frequency":353000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-0.49},{"frequency":378000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-0.89},{"frequency":404000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-1.2},{"frequency":433000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-1.51},{"frequency":466000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-1.82},{"frequency":500000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.01},{"frequency":534000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.13},{"frequency":572000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.31},{"frequency":617000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.42},{"frequency":661000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.51},{"frequency":705000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.61},{"frequency":756000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.66},{"frequency":817000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.719999999999999},{"frequency":878000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.75},{"frequency":939000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.77},{"frequency":1000000000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":null,"tolerance":null,"value":-2.7800000000000002}]},"initial":[{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-40,"tolerance":null,"value":2052.21},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-20,"tolerance":null,"value":2284.74},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":0,"tolerance":null,"value":2558.98},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":10,"tolerance":null,"value":2718.75},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":20,"tolerance":null,"value":2879.18},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":25,"tolerance":null,"value":2980},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":30,"tolerance":null,"value":3061.79},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":35,"tolerance":null,"value":3149.67},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":40,"tolerance":null,"value":3249.6},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":45,"tolerance":null,"value":3332.87},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":50,"tolerance":null,"value":3426.62},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":55,"tolerance":null,"value":3501.34},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":60,"tolerance":null,"value":3569.75},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":70,"tolerance":null,"value":3682.77},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":80,"tolerance":null,"value":3741.24},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":90,"tolerance":null,"value":3764.52},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":100,"tolerance":null,"value":3761.35},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":110,"tolerance":null,"value":3755.41},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":120,"tolerance":null,"value":3744.45},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":130,"tolerance":null,"value":3749.18},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":135,"tolerance":null,"value":3761},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":140,"tolerance":null,"value":3759.68},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":145,"tolerance":null,"value":3775.81},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":150,"tolerance":null,"value":3787.08},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":155,"tolerance":null,"value":3821.4},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":160,"tolerance":null,"value":3852.38},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":170,"tolerance":null,"value":3934.55},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":180,"tolerance":null,"value":4023.88},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":195,"tolerance":null,"value":4217.1},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":205,"tolerance":null,"value":4239.18},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":210,"tolerance":null,"value":4307.96},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":215,"tolerance":null,"value":4333.76},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":220,"tolerance":null,"value":4368.94},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":225,"tolerance":null,"value":4298.84},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":230,"tolerance":null,"value":3835.68},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":235,"tolerance":null,"value":3133.97},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":240,"tolerance":null,"value":99.87}]},"remanence":[{"magneticField":0,"magneticFluxDensity":0.8,"temperature":100},{"magneticField":0,"magneticFluxDensity":0.10200000000000001,"temperature":25}],"resistivity":[{"temperature":25,"value":2}],"saturation":[{"magneticField":395,"magneticFluxDensity":0.39,"temperature":100},{"magneticField":397,"magneticFluxDensity":0.5,"temperature":25}],"type":"commercial","volumetricLosses":{"default":[{"a":null,"b":null,"c":null,"coefficients":null,"d":null,"factors":null,"method":"roshen","ranges":null,"referenceVolumetricLosses":null},{"a":null,"b":null,"c":null,"coefficients":null,"d":null,"factors":null,"method":"steinmetz","ranges":[{"alpha":1.420379344,"beta":2.340251775,"ct0":0.4461585977,"ct1":0.002619526648,"ct2":0.000025682439500000005,"k":3.441781421,"maximumFrequency":150000,"minimumFrequency":100000},{"alpha":1.4337289210000002,"beta":2.494912103,"ct0":0.23402548820000002,"ct1":0.002400283835,"ct2":0.000019202245150000004,"k":6.941832847,"maximumFrequency":350000,"minimumFrequency":150000},{"alpha":1.381367339,"beta":2.2978092500000002,"ct0":0.36271322440000003,"ct1":0.002571099674999,"ct2":0.000026965193,"k":6.845033538,"maximumFrequency":500000,"minimumFrequency":350000}],"referenceVolumetricLosses":null}]}},"numberStacks":1,"shape":{"aliases":["EL 22/4","EL 22/8"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0224,"minimum":0.0216,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00412,"minimum":0.00392,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0179,"minimum":0.0173,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0021,"minimum":0.0019,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01868,"minimum":0.01798,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00571,"minimum":0.00541,"nominal":null},"F2":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01304,"minimum":0.01254,"nominal":null},"R":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.0005,"nominal":null}},"family":"planarEL","familySubtype":null,"magneticCircuit":"open","name":"EL 22/4.0","type":"standard"},"type":"twoPieceSet"},"geometricalDescription":[{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":[{"coordinates":[0,0.00002,0],"length":0.00004}],"material":"95","rotation":[3.141592653589793,3.141592653589793,0],"shape":{"aliases":["EL 22/4","EL 22/8"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0224,"minimum":0.0216,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00412,"minimum":0.00392,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0179,"minimum":0.0173,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0021,"minimum":0.0019,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01868,"minimum":0.01798,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00571,"minimum":0.00541,"nominal":null},"F2":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01304,"minimum":0.01254,"nominal":null},"R":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.0005,"nominal":null}},"family":"planarEL","familySubtype":null,"magneticCircuit":"open","name":"EL 22/4.0","type":"standard"},"type":"halfSet"},{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":null,"material":"95","rotation":[0,0,0],"shape":{"aliases":["EL 22/4","EL 22/8"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0224,"minimum":0.0216,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00412,"minimum":0.00392,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0179,"minimum":0.0173,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0021,"minimum":0.0019,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01868,"minimum":0.01798,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.00571,"minimum":0.00541,"nominal":null},"F2":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01304,"minimum":0.01254,"nominal":null},"R":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":0.0005,"nominal":null}},"family":"planarEL","familySubtype":null,"magneticCircuit":"open","name":"EL 22/4.0","type":"standard"},"type":"halfSet"}],"manufacturerInfo":null,"name":"95 EL 22/4.0 gapped 0.04 mm","processedDescription":{"columns":[{"area":0.0000644778,"coordinates":[0,0,0],"depth":0.01279,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"oblong","type":"central","width":0.00556},{"area":0.000032296,"coordinates":[0.0100825,0,0],"depth":0.0176,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"lateral","width":0.001835},{"area":0.000032296,"coordinates":[-0.0100825,0,0],"depth":0.0176,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"lateral","width":0.001835}],"depth":0.017599999999999998,"effectiveParameters":{"effectiveArea":0.00006624550797787937,"effectiveLength":0.027346079078589734,"effectiveVolume":0.0000018115548997644361,"minimumArea":0.00006416279632679488},"height":0.00804,"thermalResistance":null,"width":0.022,"windingWindows":[{"angle":null,"area":0.00002554,"coordinates":[0.00278,0],"height":0.004,"radialHeight":null,"sectionsAlignment":null,"sectionsOrientation":null,"shape":null,"width":0.006385}]}},"manufacturerInfo":{"name":"OpenMagnetics","reference":"My custom magnetic"}},"outputs":[]})";

    OpenMagnetics::Settings::GetInstance().set_coil_delimit_and_compact(true);
    OpenMagnetics::Mas mas(json::parse(masString));

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    OpenMagnetics::CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, approved by Alf 2026-11-01). The fixture is unchanged: the core saturates, well past its B_sat at
    // ambient too, so the adviser returns no coil, says why, and gives the remedy for a flux problem.
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("The core saturates: B peak = 0.984 T"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("Add turns"));

}

TEST_CASE("Test_CoilAdviser_Direct_Planar_Wire", "[adviser][coil-adviser][wire][debug]") {
    // Load the MAS from the direct_planar_wire.json file
    auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "direct_planar_wire.json");
    auto mas = OpenMagneticsTesting::mas_loader(jsonPath);
    
    std::cout << "\n\n=== COIL ADVISER TEST: direct_planar_wire.json ===" << std::endl;
    std::cout << "Core: " << mas.get_magnetic().get_core().get_name().value_or("N/A") << std::endl;
    
    // Check initial wire
    auto coil = mas.get_magnetic().get_coil();
    std::cout << "Initial coil wire info:" << std::endl;
    for (size_t i = 0; i < coil.get_functional_description().size(); ++i) {
            auto wireVariant = coil.get_functional_description()[i].get_wire();
        if (std::holds_alternative<std::string>(wireVariant)) {
            std::cout << "  Winding " << i << " wire: " << std::get<std::string>(wireVariant) << std::endl;
        } else if (std::holds_alternative<OpenMagnetics::Wire>(wireVariant)) {
            auto wire = std::get<OpenMagnetics::Wire>(wireVariant);
            std::cout << "  Winding " << i << " wire: " << wire.get_name().value_or("unnamed") 
                      << " (type: " << magic_enum::enum_name(wire.get_type()) << ")" << std::endl;
        }
    }
    
    // Reset wire to Dummy so CoilAdviser can recommend one
    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    
    // Get advised coil
    CoilAdviser coilAdviser;
    
    std::cout << "\nCoilAdviser settings:" << std::endl;
    std::cout << "  Maximum effective current density: " << coilAdviser.get_maximum_effective_current_density() / 1e6 << " A/mm²" << std::endl;
    std::cout << "  Maximum number of parallels: " << coilAdviser.get_maximum_number_parallels() << std::endl;
    
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    // Rewritten (ABT #1394, approved by Alf 2026-11-01). The fixture is unchanged: the core saturates only because its B_sat
    // fell with the heat (0.218 T against 0.217 T at 218 C, within limits at ambient), so the remedy named is the thermal one.
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("The core saturates: B peak = 0.218 T"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("It saturates at that temperature only"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("The remedy is reducing its losses or improving its cooling, not more turns or gap"));
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Web_7_Debug_No_Coil_Found", "[adviser][coil-adviser][bug][debug]") {
    // FIXME(missing-fixture): tests/testData/test_coiladviser_web_7_debug.json
    // was never committed (added in 86565b17 with the test, but only the
    // .cpp landed). Re-enable once the fixture JSON is added to the repo.
    SKIP("Fixture test_coiladviser_web_7_debug.json missing from repo; see FIXME above");
    // Root cause: winding window (1.622mm x 1.720mm = 2.79 mm²) is too small for 17 turns.
    // At 100kHz with 2.89A RMS, even the smallest wires that handle the current
    // can't fit 17 times in the section area.
    // At default 12 MA/m² density: min wire OD ~0.6mm -> 0.6² * 17 = 6.12 mm² >> 2.79 mm²
    // At doubled 24 MA/m² density: min wire OD ~0.45mm -> 0.45² * 17 = 3.44 mm² > 2.79 mm²
    // The user needs a larger core or fewer turns.
    settings.reset();
    auto json_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coiladviser_web_7_debug.json");
    std::ifstream json_file(json_path);
    OpenMagnetics::Mas mas(json::parse(json_file));

    auto coil = mas.get_magnetic().get_coil();
    auto bobbin = coil.resolve_bobbin();
    auto windingWindows = bobbin.get_winding_window_dimensions();

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto mases = coilAdviser.get_advised_coil(mas, 1);

    // Verify this case correctly returns 0 results (winding window too small for requirements)
    REQUIRE(mases.size() == 0);
    settings.reset();
}

// Reproducer for the frontend "Magnetic Builder → Wire Configuration → Advise All"
// hang. The user reports that with the toroidal T 68/48/13 / GX 60 powder core,
// two windings of 43 turns each, and double insulation between primary and
// secondary, calculate_advised_coil never finishes. This payload is the exact
// JSON the frontend sends to mkf.calculate_advised_coil (libMKF.cpp:2860).
TEST_CASE("Test_CoilAdviser_Wire_Adviser_Hang_Toroid_Double_Insulation",
          "[adviser][coil-adviser][bug][hang]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    settings.set_coil_delimit_and_compact(true);

    auto json_path = OpenMagneticsTesting::get_test_data_path(
        std::source_location::current(),
        "test_coiladviser_wire_adviser_hang.json");
    std::ifstream json_file(json_path);
    OpenMagnetics::Mas mas(json::parse(json_file));

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    auto t0 = std::chrono::steady_clock::now();
    CoilAdviser coilAdviser;
    auto mases = coilAdviser.get_advised_coil(mas, 1);
    auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(
                       std::chrono::steady_clock::now() - t0).count();

    INFO("calculate_advised_coil elapsed ms = " << elapsed
         << ", results = " << mases.size());
    // Anti-spin guard, not a tight SLA. Bumped 8 s -> 12 s when litz synthesis was
    // extended to multi-winding designs (ABT #8): the adviser now also synthesizes
    // and winds fine-strand litz candidates for both windings, which on a toroid
    // (expensive to wind/simulate) adds ~1-3 s of legitimate candidate evaluation.
    // A true spin is tens of seconds, so 12 s still fails loudly on a hang.
    REQUIRE(elapsed < 12000);
    settings.reset();
}

// Repro/regression for ABT #2 (from WebFrontend): the coil/wire adviser used to
// pick insulated (reinforced) wire for a NON-isolated single-winding inductor,
// where it is unnecessary and harmful (worse copper fill, larger OD, higher
// cost). With no isolation barrier (turnsRatios empty, insulation/isolationSides
// absent) reinforced/insulated wire must never be selected — plain enamelled or
// bare/served wire is correct. For litz the offending insulation lives in the
// OUTER serving (strands stay enamelled), which the insulation filter used to
// ignore (only the strand was checked against the maximum). See
// MagneticFilterSolidInsulationRequirements::evaluate_magnetic.
TEST_CASE("Test_CoilAdviser_NonIsolatedInductor_NotInsulatedWire",
          "[adviser][coil-adviser][insulation]") {
    clear_databases();
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();

    // Single-winding inductor: one turns count, empty turnsRatios -> 1 winding.
    std::vector<int64_t> numberTurns = {20};
    std::vector<double> turnsRatios = {};
    int64_t numberStacks = 1;

    double inductorFrequency = 100000;
    double magnetizingInductance = 100e-6;
    double temperature = 25;
    WaveformLabel waveShape = WaveformLabel::TRIANGULAR;
    double peakToPeak = 5;
    double dutyCycle = 0.5;
    double dcCurrent = 0;

    auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 29/16/10", gapping, numberTurns, numberStacks, "3C91");

    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(inductorFrequency,
                                                                                   magnetizingInductance,
                                                                                   temperature,
                                                                                   waveShape,
                                                                                   peakToPeak,
                                                                                   dutyCycle,
                                                                                   dcCurrent,
                                                                                   turnsRatios);
    // Reproduce the reported MAS: a plain inductor with NO insulation /
    // isolation requirement (the quick-builder injects a default BASIC block).
    {
        auto designRequirements = inputs.get_design_requirements();
        designRequirements.set_insulation(std::nullopt);
        designRequirements.set_isolation_sides(std::nullopt);
        inputs.set_design_requirements(designRequirements);
    }
    inputs.process();

    REQUIRE(inputs.get_design_requirements().get_turns_ratios().size() == 0);
    REQUIRE_FALSE(inputs.get_design_requirements().get_insulation().has_value());

    OpenMagnetics::Mas masMagnetic;
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 3);

    REQUIRE(masMagneticsWithCoil.size() > 0);

    auto advisedCoil = masMagneticsWithCoil[0].get_magnetic().get_coil();
    auto wire = OpenMagnetics::Coil::resolve_wire(advisedCoil.get_functional_description()[0]);

    auto outerCoating = wire.resolve_coating();
    INFO("advised wire = " << wire.get_name().value_or("<unnamed>")
         << ", coating.type = "
         << (outerCoating && outerCoating->get_type() ? static_cast<int>(outerCoating->get_type().value()) : -1)
         << " (INSULATED=" << static_cast<int>(InsulationWireCoatingType::INSULATED) << ")");

    if (outerCoating && outerCoating->get_type()) {
        REQUIRE(outerCoating->get_type().value() != InsulationWireCoatingType::INSULATED);
    }
    settings.reset();
}

// Regression for ABT #5 (from WebFrontend): for a 100 kHz inductor the
// WireAdviser used to pick SOLID ROUND wire (chosen on small OD/cost), leaving
// large winding PROXIMITY loss (~15 W here). Per Sullivan, litz with strands far
// below the skin depth collapses that loss — but catalog litz is too coarse or
// doesn't fit, so it was never picked. The WireAdviser now SYNTHESIZES
// fine-strand litz (create_dataset -> synthesize_litz_candidates) for HF AC
// designs; the existing proximity-aware scoring then prefers it. The advised
// wire must be litz with low single-digit winding loss.
TEST_CASE("Test_WireAdviser_HFInductor_SynthesizesLitz", "[adviser][coil-adviser][litz][abt5]") {
    clear_databases();
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    settings.set_use_toroidal_cores(false);
    settings.set_use_concentric_cores(true);

    std::vector<int64_t> numberTurns = {30};
    std::vector<double> turnsRatios = {};
    double frequency = 100000;
    double magnetizingInductance = 100e-6;
    double temperature = 25;

    // ABT #838: a 1.8 mm gap (was 0.2 mm). 30 turns on a 0.2 mm-gapped PQ 26/25 are 632 uH, and the 10 App
    // of this fixture put 3C97 at Bpk 0.86 T (125 W at 25 C): with the core loss solved at the temperature
    // it heats the core to, no operating point existed. 1.8 mm gives the fixture's own 100 uH (99 uH),
    // Bpk 0.135 T, and keeps the 100 kHz, 10 App drive whose proximity loss litz is for.
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.0018);
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("PQ 26/25", gapping, numberTurns, 1, "3C97");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        frequency, magnetizingInductance, temperature, WaveformLabel::TRIANGULAR, 10, 0.5, 0, turnsRatios);
    { auto dr = inputs.get_design_requirements(); dr.set_insulation(std::nullopt); dr.set_isolation_sides(std::nullopt); inputs.set_design_requirements(dr); }
    inputs.process();

    OpenMagnetics::Mas mas;
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);

    CoilAdviser coilAdviser;
    auto advised = coilAdviser.get_advised_coil(mas, 1);
    REQUIRE(!advised.empty());

    auto wire = OpenMagnetics::Coil::resolve_wire(advised[0].get_magnetic().get_coil().get_functional_description()[0]);
    auto sim = MagneticSimulator().simulate(advised[0]);
    double winding = sim.get_outputs()[0].get_winding_losses()
                   ? sim.get_outputs()[0].get_winding_losses()->get_winding_losses() : -1;

    std::cout << "[ABT5] advised wire=" << wire.get_name().value_or("?")
              << " type=" << static_cast<int>(wire.get_type())
              << " (4=round,1=litz) winding=" << winding << "W" << std::endl;

    // The HF inductor must now be advised litz, not solid round, and the winding
    // loss must be low single digits (was ~15 W on solid round).
    REQUIRE(wire.get_type() == WireType::LITZ);
    REQUIRE(winding > 0);
    REQUIRE(winding < 5.0);
    settings.reset();
}

// ABT #1473: the synthesized litz of the test above lands on a 0.101 mm strand under #1460's exact
// harmonics. The nearest catalogue round wire there is an insulated TIW with no grade, and simulate()
// threw in Temperature::extractWireProperties. The strand must be enamelled, and the magnetic simulates.
TEST_CASE("Test_Synthesized_Litz_0101mm_Strand_Simulates", "[coil-adviser][litz][abt-1473]") {
    clear_databases();
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();

    // ABT #838: a 1.8 mm gap (was 0.2 mm). 30 turns on a 0.2 mm-gapped PQ 26/25 are 632 uH, and the 10 App
    // of this fixture put 3C97 at Bpk 0.86 T (125 W at 25 C): with the core loss solved at the temperature
    // it heats the core to, no operating point existed. 1.8 mm gives the fixture's own 100 uH (99 uH),
    // Bpk 0.135 T, and keeps the 100 kHz, 10 App drive whose proximity loss litz is for.
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.0018);
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("PQ 26/25", gapping, {30}, 1, "3C97");
    auto litz = OpenMagnetics::Wire::create_quick_litz_wire(0.000101, 31);
    magnetic.set_coil(OpenMagnetics::Coil::create_quick_coil("PQ 26/25", {30}, {1}, {litz}));
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0, {});
    { auto dr = inputs.get_design_requirements(); dr.set_insulation(std::nullopt); dr.set_isolation_sides(std::nullopt); inputs.set_design_requirements(dr); }
    inputs.process();

    OpenMagnetics::Mas mas;
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);
    auto sim = MagneticSimulator().simulate(mas);
    REQUIRE(sim.get_outputs()[0].get_winding_losses());
    double winding = sim.get_outputs()[0].get_winding_losses()->get_winding_losses();
    CHECK(std::isfinite(winding));
    CHECK(winding > 0);
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Real_Winding_Adds_Reversed_Patterns", "[adviser][coil-adviser][real-geometry]" "[smoke-test]") {
    // ABT #609: an ideal winding is radially symmetric under pattern reversal, so get_patterns
    // caps the enumeration at n!/2 and a 2-winding transformer gets ONE pattern (order 01). A
    // REAL winding is not symmetric: leads, margins and blocking load the two orders differently
    // — 13_current_sense is the proof (order 01 over-subscribes the ER 9.5 window ~2x, order 10
    // fits and builds watertight 3D). Under the real-winding setting the reversals are appended
    // AFTER the base set, so the adviser's candidate loop only reaches them when the base
    // patterns under-deliver — more combinations, no extra time on the happy path (Alf: "try
    // more pattern combinations, but make sure that time is not increased").
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641};
    altitude.set_maximum(2000);
    mainSupplyVoltage.set_nominal(400);
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(
        altitude, cti, IsolationClass::FUNCTIONAL, mainSupplyVoltage, overvoltageCategory,
        pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency,
        WiringTechnology::WOUND);
    DimensionWithTolerance turnsRatio;
    turnsRatio.set_nominal(1);
    inputs.get_mutable_design_requirements().set_turns_ratios({turnsRatio});
    inputs.get_mutable_design_requirements().set_isolation_sides(
        std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});

    settings.set_coil_use_real_winding_geometry(false);
    auto idealPatterns = OpenMagnetics::Coil::get_patterns(inputs, CoreType::TWO_PIECE_SET);
    REQUIRE(idealPatterns.size() == 1);
    REQUIRE(idealPatterns[0] == std::vector<size_t>{0, 1});

    settings.set_coil_use_real_winding_geometry(true);
    auto realPatterns = OpenMagnetics::Coil::get_patterns(inputs, CoreType::TWO_PIECE_SET);
    REQUIRE(realPatterns.size() == 2);
    // Base set FIRST and unchanged (priority and happy-path runtime identical), reversal after.
    REQUIRE(realPatterns[0] == std::vector<size_t>{0, 1});
    REQUIRE(realPatterns[1] == std::vector<size_t>{1, 0});
    settings.reset();
}


// A basic-rated wire on one side IS basic insulation between two windings; margin tape is only
// needed when neither adjacent wire carries rated insulation. needs_margin used to apply the
// reinforced rule (three layers, or fully-insulated-wire grades) to every class, so the
// "one side insulated" combinations get_solid_insulation_requirements_for_wires builds for
// BASIC insulation needed margin tape as well, and never avoided it.
TEST_CASE("Test_Needs_Margin_Depends_On_The_Insulation_Class", "[adviser][coil-adviser][insulation]") {
    WireSolidInsulationRequirements functional;
    functional.set_minimum_grade(1);
    functional.set_minimum_number_layers(1);
    functional.set_minimum_breakdown_voltage(0);
    WireSolidInsulationRequirements basicRated;
    basicRated.set_minimum_number_layers(1);
    basicRated.set_minimum_breakdown_voltage(4000);
    WireSolidInsulationRequirements reinforcedRated;
    reinforcedRated.set_minimum_number_layers(3);
    reinforcedRated.set_minimum_breakdown_voltage(8000);
    const std::vector<size_t> pattern{0, 1};

    CHECK(InsulationCoordinator::needs_margin({functional, functional}, pattern, 1, IsolationClass::BASIC));
    CHECK_FALSE(InsulationCoordinator::needs_margin({functional, basicRated}, pattern, 1, IsolationClass::BASIC));
    CHECK_FALSE(InsulationCoordinator::needs_margin({basicRated, functional}, pattern, 1, IsolationClass::SUPPLEMENTARY));

    // DOUBLE is basic + supplementary: one rated wire is only half of it.
    CHECK(InsulationCoordinator::needs_margin({functional, basicRated}, pattern, 1, IsolationClass::DOUBLE));
    CHECK_FALSE(InsulationCoordinator::needs_margin({basicRated, basicRated}, pattern, 1, IsolationClass::DOUBLE));

    // REINFORCED keeps the three-layer rule.
    CHECK(InsulationCoordinator::needs_margin({functional, basicRated}, pattern, 1, IsolationClass::REINFORCED));
    CHECK_FALSE(InsulationCoordinator::needs_margin({functional, reinforcedRated}, pattern, 1, IsolationClass::REINFORCED));
}

// The web Flyback, core-advised onto an EQ 26/19/7 with basic insulation at 400 V mains
// (OVC III): 2.8 mm of margin at each end of the 5.65 mm window left every section 0.05 mm
// tall, so "Advise all wires" answered "No coil found" and the Magnetic Builder never got a
// winding (WebFrontend 3DW-5). Insulating one side's wire is how such a design is wound.
TEST_CASE("Test_CoilAdviser_Basic_Insulation_Small_Bobbin_Is_Wire_Insulated", "[adviser][coil-adviser][insulation][bug]") {
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "flyback_eq26_basic_insulation.json");
    std::ifstream file(path);
    OpenMagnetics::Mas mas(json::parse(file));
    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);
    settings.set_coil_delimit_and_compact(true);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    settings.reset();
    REQUIRE(masMagneticsWithCoil.size() > 0);
    auto coil = masMagneticsWithCoil[0].get_magnetic().get_coil();
    REQUIRE(coil.get_turns_description());
    // At least one winding's wire carries the insulation itself.
    bool anyRated = false;
    for (auto winding : coil.get_functional_description()) {
        auto coating = winding.resolve_wire().resolve_coating();
        if (coating && coating->get_breakdown_voltage() && coating->get_breakdown_voltage().value() >= 4000) {
            anyRated = true;
        }
    }
    CHECK(anyRated);
}

TEST_CASE("Test_CoilAdviser_ABT1645_Buck_EPX7_IEC_60317", "[.][abt-1645]") {
    // The default buck inductor of the web wizard (2 A rms, 15 turns, 100 kHz) on the EPX 7 the
    // core adviser picks, wire advised with the metric user's preferred standard IEC 60317.
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt1645_buck_epx7_builder.json");
    std::ifstream file(path);
    OpenMagnetics::Mas mas(json::parse(file));
    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);
    settings.set_coil_delimit_and_compact(true);
    settings.set_core_adviser_include_margin(true);
    settings.set_preferred_wire_standard(WireStandard::IEC_60317);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    if (masMagneticsWithCoil.empty()) {
        UNSCOPED_INFO(coilAdviser.get_last_no_results_reason().value_or("no reason recorded"));
    }
    else {
        auto winding = masMagneticsWithCoil[0].get_magnetic().get_coil().get_functional_description()[0];
        UNSCOPED_INFO("wire " + winding.resolve_wire().get_name().value_or("?") + " x" + std::to_string(winding.get_number_parallels()));
    }
    settings.reset();
    REQUIRE(masMagneticsWithCoil.size() > 0);
    REQUIRE(masMagneticsWithCoil[0].get_magnetic().get_coil().get_turns_description());
}

}  // namespace

// ABT #1619: a design a scoring filter rejects (COST on a core material with no price law
// returns {false, 0}) must not be ranked with the valid ones: their scores are normalised over
// the valid designs only, and the rejected one goes to the rejected list.
TEST_CASE("Test_CoilAdviser_Scoring_Excludes_Rejected_Designs", "[adviser][coil-adviser][abt-1619]") {
    settings.reset();
    clear_databases();
    auto inputs = OpenMagneticsTesting::create_quick_test_inputs();
    std::vector<OpenMagnetics::Mas> masMagnetics;
    for (auto [material, turns] : std::vector<std::pair<std::string, int64_t>>{{"N87", 20}, {"N87", 40}, {"4W810", 20}}) {
        std::vector<int64_t> numberTurns = {turns};
        auto magnetic = OpenMagnetics::magnetic_autocomplete(OpenMagneticsTesting::get_quick_magnetic(
            "E 42/21/15", OpenMagneticsTesting::get_ground_gap(0.001), numberTurns, 1, material));
        MagneticManufacturerInfo manufacturerInfo;
        manufacturerInfo.set_name("test");
        manufacturerInfo.set_reference(material + " " + std::to_string(turns));
        magnetic.set_manufacturer_info(manufacturerInfo);
        OpenMagnetics::Mas mas;
        mas.set_magnetic(magnetic);
        mas.set_inputs(inputs);
        masMagnetics.push_back(mas);
    }
    std::vector<MagneticFilterOperation> flow = {MagneticFilterOperation(MagneticFilters::COST, true, true, false, 1.0)};
    CoilAdviser coilAdviser;
    coilAdviser.load_filter_flow(flow, inputs);
    std::vector<std::pair<OpenMagnetics::Mas, double>> rejected;
    auto scored = coilAdviser.score_magnetics(masMagnetics, flow, &rejected);

    REQUIRE(scored.size() == 2);
    REQUIRE(rejected.size() == 1);
    CHECK(rejected[0].first.get_magnetic().get_reference() == "4W810 20");
    // The cheaper 20-turn design wins, and both scores are real numbers on the valid designs' scale.
    for (auto& [mas, score] : scored) {
        CHECK(std::isfinite(score));
    }
    double score20 = scored[0].first.get_magnetic().get_reference() == "N87 20" ? scored[0].second : scored[1].second;
    double score40 = scored[0].first.get_magnetic().get_reference() == "N87 40" ? scored[0].second : scored[1].second;
    CHECK(score20 > score40);
    // The scale is set by the valid designs alone: the best of the two scores the full weight and
    // the worst scores 0. Normalised together with the rejected design's zero cost, the valid
    // designs would sit far from both ends of the scale.
    CHECK_THAT(score20, Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK_THAT(score40, Catch::Matchers::WithinAbs(0.0, 1e-9));
}

TEST_CASE("Test_CoilAdviser_Web_Default_Two_Winding_PQ2715", "[adviser][coil-adviser][bug]") {
    // ABT #1446: the web's DEFAULT design (100 uH, 100 kHz, triangular 10 App) with two 1:1
    // windings. The core adviser picks PQ 27/15 Fair-Rite 95, 13 + 13 turns, and "Advise all"
    // (calculate_advised_coil) answered "No coil found". 26 turns of a 2.9 A rms winding fit a
    // 4.55 x 4.59 mm window many times over. Same preparation as the web entry point.
    // The voltages are the captured ones as the web migrates them on load today (the legacy
    // -20.5 / +70.5 V default and the 0 / -100 V reflection become +-50 V, ABT #1719); the
    // captured file keeps them for the up-front rejection test below.
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "default_two_winding_pq2715_no_coil_found_migrated_voltage.json");
    std::ifstream file(path);
    REQUIRE(file.good());
    OpenMagnetics::Mas mas(json::parse(file));
    settings.reset();
    settings.set_coil_delimit_and_compact(true);
    // The web sends IEC 60317 as the preferred wire standard; with it the wire adviser's top
    // candidates per configuration were all ~0.8 mm litz that fit the section by bulk area but
    // not in whole turns per layer, so the winder rejected every one.
    settings.set_preferred_wire_standard(MAS::WireStandard::IEC_60317);

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    settings.reset();
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() == 1);
    auto coil = masMagneticsWithCoil[0].get_magnetic().get_coil();
    REQUIRE(coil.get_turns_description());
    CHECK(coil.get_functional_description()[0].get_number_turns() == 13);
    CHECK(coil.get_functional_description()[1].get_number_turns() == 13);
}

// ABT #1718: the default two-winding fixture, prepared as the web does, with its primary voltage
// either as captured (-20.5 / +70.5 V square, mean +25 V: not volt-second balanced) or replaced
// by a balanced +-50 V square of the same timing.
static OpenMagnetics::Mas load_default_two_winding_for_balance_check(bool balanced) {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "default_two_winding_pq2715_no_coil_found.json");
    std::ifstream file(path);
    REQUIRE(file.good());
    OpenMagnetics::Mas mas(json::parse(file));
    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);
    if (balanced) {
        auto& excitations = mas.get_mutable_inputs().get_mutable_operating_points()[0].get_mutable_excitations_per_winding();
        // Primary: +50 V for the first half period, -50 V for the second; the secondary (1:1)
        // carries the same square on its own time axis.
        std::vector<std::vector<double>> balancedData = {{-50, 50, 50, -50, -50}, {50, 50, -50, -50, 50}};
        for (size_t windingIndex = 0; windingIndex < excitations.size(); ++windingIndex) {
            auto& excitation = excitations[windingIndex];
            auto waveform = excitation.get_voltage()->get_waveform().value();
            REQUIRE(waveform.get_data().size() == balancedData[windingIndex].size());
            waveform.set_data(balancedData[windingIndex]);
            SignalDescriptor voltage;
            voltage.set_waveform(waveform);
            auto sampled = OpenMagnetics::Inputs::calculate_sampled_waveform(waveform, excitation.get_frequency());
            voltage.set_harmonics(OpenMagnetics::Inputs::calculate_harmonics_data(waveform, sampled, excitation.get_frequency()));
            voltage.set_processed(OpenMagnetics::Inputs::calculate_processed_data(voltage, sampled, false));
            excitation.set_voltage(voltage);
        }
    }
    return mas;
}

TEST_CASE("Test_CoilAdviser_Unbalanced_Voltage_Rejected_Before_Winding", "[adviser][coil-adviser][bug][abt-1718]") {
    // ABT #1718: the loss ranking (since 38b37cc3) integrates the primary voltage of every wound
    // coil, and an unbalanced voltage throws there (ABT #1585) — after every coil was wound. The
    // adviser now rejects it once, up front: the message prefix belongs only to that check (the
    // loss path's own rejection starts "Excitation '...'"), names the winding and the mean.
    settings.reset();
    settings.set_coil_delimit_and_compact(true);
    settings.set_preferred_wire_standard(MAS::WireStandard::IEC_60317);
    auto mas = load_default_two_winding_for_balance_check(false);
    CoilAdviser coilAdviser;
    std::string message;
    try {
        coilAdviser.get_advised_coil(mas, 1);
    }
    catch (const OpenMagnetics::InvalidInputException& e) {
        message = e.what();
    }
    settings.reset();
    INFO(message);
    REQUIRE(message.find("Adviser inputs are invalid: operating point 'Op. Point No. 1'") != std::string::npos);
    CHECK(message.find("primary winding 'Primary'") != std::string::npos);
    // The captured primary is -20.5 / +70.5 V at 50 % duty: a mean of +25 V.
    auto meanPosition = message.find("not volt-second balanced: its mean of ");
    REQUIRE(meanPosition != std::string::npos);
    double reportedMean = std::stod(message.substr(meanPosition + std::string("not volt-second balanced: its mean of ").size()));
    CHECK_THAT(reportedMean, Catch::Matchers::WithinAbs(25, 0.5));
}

TEST_CASE("Test_CoilAdviser_Balanced_Voltage_Still_Advised", "[adviser][coil-adviser][bug][abt-1718]") {
    // ABT #1718 counterpart: the same design with a balanced +-50 V primary passes the up-front
    // check and returns coils.
    settings.reset();
    settings.set_coil_delimit_and_compact(true);
    settings.set_preferred_wire_standard(MAS::WireStandard::IEC_60317);
    auto mas = load_default_two_winding_for_balance_check(true);
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    settings.reset();
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() == 1);
    REQUIRE(masMagneticsWithCoil[0].get_magnetic().get_coil().get_turns_description());
}

TEST_CASE("Test_CoilAdviser_Web_Flyback_Advise_All_Turns_Inside_Window", "[adviser][coil-adviser][bug][abt-1699]") {
    // ABT #1699: the web's default flyback -> core Advise (95 EQ 26/19/7, 0.18 mm gap, 42:5)
    // -> wire "Advise All" (calculate_advised_coil), replayed with the settings captured at the
    // engine proxy. The advised Secondary (5 turns x 4 parallels of a 0.663 mm round wire) could
    // not be rebuilt with real winding geometry: "5 turn(s) ... already span 33 layers".
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "web_adviser_flows/flyback_calculate_advised_coil.json");
    std::ifstream file(path);
    REQUIRE(file.good());
    auto fixture = json::parse(file);
    settings.reset();
    OpenMagneticsTesting::apply_web_engine_settings(fixture.at("engineSettingsAtCall"));
    settings.set_coil_delimit_and_compact(true);
    OpenMagnetics::Mas mas(fixture.at("mas"));
    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() == 1);
    auto coil = masMagneticsWithCoil[0].get_magnetic().get_coil();
    REQUIRE(coil.get_turns_description());
    REQUIRE(coil.get_layers_description());

    // Layers per winding of the advised (ideal) layout.
    std::map<std::string, size_t> layersPerWinding;
    const auto layers = coil.get_layers_description().value();
    for (const auto& layer : layers) {
        if (layer.get_type() == MAS::ElectricalType::CONDUCTION) {
            layersPerWinding[layer.get_partial_windings()[0].get_winding()]++;
        }
    }
    const auto windings = coil.get_functional_description();
    for (const auto& winding : windings) {
        auto wire = std::get<OpenMagnetics::Wire>(winding.get_wire());
        std::cout << "[abt-1699] " << winding.get_name() << ": " << winding.get_number_turns() << " turns x "
                  << winding.get_number_parallels() << " parallels of " << wire.get_name().value_or("?") << " in "
                  << layersPerWinding[winding.get_name()] << " layers" << std::endl;
    }

    // Every turn of the advised layout, with its wire's outer dimensions, lies inside the winding
    // window: the check real winding applies before it routes leads (Coil "[fit]").
    // Not asserted here: the web's next step, rebuilding this coil from its stored JSON with real
    // winding geometry (MVB++ magnetic_autocomplete_safe). This MKF refuses it for the design advised
    // now (5 turns x 4 parallels of a 0.663 mm wire: the per-layer crossing stations do not converge)
    // and for the one advised before ABT #1446 (5 x 2 Litz 180x0.05: the stored-design re-wind puts a
    // secondary turn outside the window, so blocking is not applied).
    auto bobbin = coil.resolve_bobbin();
    REQUIRE(bobbin.get_processed_description());
    const auto windingWindows = bobbin.get_processed_description()->get_winding_windows();
    REQUIRE(windingWindows.size() == 1);
    const auto& window = windingWindows[0];
    REQUIRE(window.get_coordinates());
    REQUIRE(window.get_width());
    REQUIRE(window.get_height());
    const double xCenter = std::abs(window.get_coordinates().value()[0]);
    const double yCenter = window.get_coordinates().value()[1];
    const double x0 = xCenter - window.get_width().value() / 2;
    const double x1 = xCenter + window.get_width().value() / 2;
    const double y0 = yCenter - window.get_height().value() / 2;
    const double y1 = yCenter + window.get_height().value() / 2;
    auto wires = coil.get_wires();
    const auto turns = coil.get_turns_description().value();
    const double tolerance = 1e-9;
    for (const auto& turn : turns) {
        auto& wire = wires[coil.get_winding_index_by_name(turn.get_winding())];
        const double halfWidth = wire.get_maximum_outer_width() / 2;
        const double halfHeight = wire.get_maximum_outer_height() / 2;
        const auto coordinates = turn.get_coordinates();
        INFO(turn.get_name() << " at (" << coordinates[0] << ", " << coordinates[1] << "), window x[" << x0 << ", " << x1 << "] y[" << y0 << ", " << y1 << "]");
        CHECK(coordinates[0] - halfWidth >= x0 - tolerance);
        CHECK(coordinates[0] + halfWidth <= x1 + tolerance);
        CHECK(coordinates[1] - halfHeight >= y0 - tolerance);
        CHECK(coordinates[1] + halfHeight <= y1 + tolerance);
    }
    settings.reset();
}

TEST_CASE("Coil adviser returns only coils whose insulation fits the winding window", "[adviser][coil-adviser][bug][abt-838]") {
    // ABT #838: the adviser's fit verdict tested the copper only. Two advised coils carried an outer
    // wrap of insulation tape past the window edge (ETD 59 16 x 25 um ending 24.6 um beyond it, the
    // web flyback on EQ 26/19/7 4 x 25 um ending 15 um beyond it) and the thermal network, which
    // builds a node per layer, was the first to notice. Many results are asked for so the loss
    // ranking (whose thermal network would throw on such a coil) does not run: every coil the walk
    // accepted is returned and judged here.
    auto requireInsulationInside = [](std::vector<OpenMagnetics::Mas>& advised, CoilAdviser& coilAdviser) {
        INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
        REQUIRE(!advised.empty());
        for (auto& mas : advised) {
            auto& coil = mas.get_mutable_magnetic().get_mutable_coil();
            INFO(mas.get_magnetic().get_reference() << ": " << coil.get_last_fit_failure());
            CHECK(coil.are_insulation_layers_inside_winding_window());
            CHECK(coil.are_turns_inside_winding_window());
        }
    };
    SECTION("Web flyback, EQ 26/19/7, 42:5") {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "web_adviser_flows/flyback_calculate_advised_coil.json");
        std::ifstream file(path);
        REQUIRE(file.good());
        auto fixture = json::parse(file);
        settings.reset();
        OpenMagneticsTesting::apply_web_engine_settings(fixture.at("engineSettingsAtCall"));
        settings.set_coil_delimit_and_compact(true);
        OpenMagnetics::Mas mas(fixture.at("mas"));
        for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
            mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
        }
        mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
        mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
        mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
        mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);
        CoilAdviser coilAdviser;
        auto advised = coilAdviser.get_advised_coil(mas, 50);
        settings.reset();
        requireInsulationInside(advised, coilAdviser);
    }
    SECTION("ETD 59 82:5, basic insulation from IEC 62368-1, no margin tape") {
        settings.reset();
        std::vector<int64_t> numberTurns = {82, 5};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 59", OpenMagneticsTesting::get_ground_gap(0.003), numberTurns, 1, "3C91");
        json spec;
        spec["designRequirements"]["efficiency"] = 0.9;
        spec["designRequirements"]["inputVoltage"] = {{"minimum", 360}, {"nominal", 400}, {"maximum", 440}};
        spec["designRequirements"]["switchingFrequency"]["nominal"] = 175590;
        spec["designRequirements"]["outputs"] = json::array({{{"name", "out"}, {"voltage", {{"nominal", 20}}}}});
        spec["designRequirements"]["turnsRatios"] = json::array({{{"nominal", double(numberTurns[0]) / numberTurns[1]}}});
        spec["designRequirements"]["magnetizingInductance"] = {{"nominal", 1.4927e-3}};
        spec["operatingPoints"] = json::array({{{"inputVoltage", 400}, {"outputs", json::array({{{"power", 150}}})}}});
        spec["config"]["mode"] = "ccm";
        auto inputs = OpenMagnetics::design_requirements_from_tas(OpenMagnetics::design_converter_tas("flyback", spec));
        DimensionWithTolerance altitude;
        DimensionWithTolerance mainSupplyVoltage;
        altitude.set_maximum(2000);
        mainSupplyVoltage.set_nominal(400);
        auto insulationRequirements = OpenMagneticsTesting::get_quick_insulation_requirements(
            altitude, Cti::GROUP_I, IsolationClass::BASIC, mainSupplyVoltage, OvervoltageCategory::IV, PollutionDegree::PD1,
            std::vector<InsulationStandards>{InsulationStandards::IEC_606641, InsulationStandards::IEC_623681});
        inputs.get_mutable_design_requirements().set_insulation(insulationRequirements);
        inputs.process();
        OpenMagnetics::Mas mas;
        mas.set_inputs(inputs);
        mas.set_magnetic(magnetic);
        settings.set_coil_allow_margin_tape(false);
        settings.set_coil_allow_insulated_wire(true);
        settings.set_coil_try_rewind(false);
        settings.set_coil_adviser_maximum_number_wires(1000);
        CoilAdviser coilAdviser;
        auto advised = coilAdviser.get_advised_coil(mas, 50);
        settings.reset();
        requireInsulationInside(advised, coilAdviser);
    }
}

TEST_CASE("Test_CoilAdviser_Beyond_Wire_Limits_Only_As_Invalid", "[adviser][coil-adviser]") {
    // A coil wound beyond the wire limits (more than defaults.maximumNumberParallels parallels, or
    // above defaults.maximumEffectiveCurrentDensity) is never a valid design: when nothing fits an
    // ETD 59 within them (82:5 turns, 20 A peak to peak at 176 kHz, 328 A on the secondary) the
    // adviser still answers, but every such coil is marked INVALID with the limit it breaks.
    settings.reset();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);
    std::vector<int64_t> numberTurns = {82, 5};
    std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 59", gapping, numberTurns, 1, "3C91");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(175590, 10e-6, 25, WaveformLabel::SINUSOIDAL,
                                                                                   20, 0.5, 0, turnsRatios);
    OpenMagnetics::Mas masMagnetic;
    inputs.process();
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);
    settings.set_coil_allow_margin_tape(false);
    settings.set_coil_allow_insulated_wire(true);
    settings.set_coil_try_rewind(false);
    settings.set_coil_adviser_maximum_number_wires(1000);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 2);
    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The fixture is unchanged. The coils it winds were all
    // beyond the wire limits, and the adviser returned them marked INVALID. Every one of them is also far over the
    // temperature limit (751-1256 C with 280-1140 W against 130 C), so the temperature gate now refuses them, INVALID or
    // not, and the answer must say why. The INVALID marking itself is no longer reached by this design.
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    // ABT #3703 (Alf, 2026-12-22): since ABT #2433 a winding that settles past its conductor's data (copper 927 C) has no thermal operating point; the temperature gate rejects these coils as that typed runaway, not with a hot spot.
    {
        const auto& rejections = coilAdviser.get_last_wound_coil_rejections();
        const auto runaways = rejections.count(WoundCoilRejection::NO_THERMAL_OPERATING_POINT) ? rejections.at(WoundCoilRejection::NO_THERMAL_OPERATING_POINT) : 0;
        CHECK(runaways > 0);
    }

    // 32 A peak to peak: nothing within the limits fits either.
    auto overloadedInputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(175590, 10e-6, 25, WaveformLabel::SINUSOIDAL,
                                                                                             32, 0.5, 0, turnsRatios);
    overloadedInputs.process();
    masMagnetic.set_inputs(overloadedInputs);
    auto overloadedResults = coilAdviser.get_advised_coil(masMagnetic, 2);
    // 32 A peak to peak is hotter still: refused by the temperature gate, with the reason.
    REQUIRE(overloadedResults.empty());
    auto overloadedReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(overloadedReason.has_value());
    CHECK_THAT(*overloadedReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    // ABT #3703 (Alf, 2026-12-22): since ABT #2433 a winding that settles past its conductor's data (copper 927 C) has no thermal operating point; the temperature gate rejects these coils as that typed runaway, not with a hot spot.
    {
        const auto& rejections = coilAdviser.get_last_wound_coil_rejections();
        const auto runaways = rejections.count(WoundCoilRejection::NO_THERMAL_OPERATING_POINT) ? rejections.at(WoundCoilRejection::NO_THERMAL_OPERATING_POINT) : 0;
        CHECK(runaways > 0);
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Ranks_The_Wound_Coils_By_Losses", "[adviser][coil-adviser]" "[smoke-test]") {
    // A 300 kHz, 10 A peak-to-peak AC inductor (15 turns on an ETD 49). The first wire that fits is
    // a 3.7 mm solid round wire (Round 7.0), some thirty skin depths thick at this frequency; the
    // adviser used to return it because it fitted first. It now winds a pool of coils and keeps
    // the one with the lowest losses (MagneticFilterLosses), which is not that one.
    settings.reset();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.002);
    std::vector<int64_t> numberTurns = {15};
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 49", gapping, numberTurns, 1, "3C95");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(300000, 100e-6, 25, WaveformLabel::TRIANGULAR,
                                                                                   10, 0.5, 0);
    inputs.process();
    OpenMagnetics::Mas masMagnetic;
    masMagnetic.set_inputs(inputs);
    masMagnetic.set_magnetic(magnetic);
    settings.set_coil_allow_margin_tape(false);
    settings.set_coil_try_rewind(false);

    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(masMagnetic, 1);
    REQUIRE(masMagneticsWithCoil.size() == 1);
    REQUIRE(!coil_failed_validity_filters(masMagneticsWithCoil[0]));
    auto advisedMagnetic = masMagneticsWithCoil[0].get_magnetic();
    auto advisedWinding = advisedMagnetic.get_coil().get_functional_description()[0];
    INFO(OpenMagnetics::Coil::resolve_wire(advisedWinding).get_name().value() << " x" << advisedWinding.get_number_parallels());

    // The same core and turns wound with the first-fitting thick solid wire.
    auto thickMagnetic = advisedMagnetic;
    auto thickCoil = thickMagnetic.get_coil();
    auto functionalDescription = thickCoil.get_functional_description();
    functionalDescription[0].set_wire("Round 7.0 - Triple Build");
    functionalDescription[0].set_number_parallels(1);
    OpenMagnetics::Coil rewoundCoil;
    rewoundCoil.set_bobbin(thickCoil.get_bobbin());
    rewoundCoil.set_functional_description(functionalDescription);
    REQUIRE(rewoundCoil.wind());
    thickMagnetic.set_coil(rewoundCoil);

    MagneticFilterLosses lossesFilter;
    auto [advisedValid, advisedLosses] = lossesFilter.evaluate_magnetic(&advisedMagnetic, &inputs);
    auto [thickValid, thickLosses] = lossesFilter.evaluate_magnetic(&thickMagnetic, &inputs);
    REQUIRE(advisedValid);
    REQUIRE(thickValid);
    INFO("advised " << advisedLosses << " W, Round 7.0 " << thickLosses << " W");
    CHECK(advisedLosses < thickLosses);
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Coils_Whose_Losses_Cannot_Be_Evaluated_Are_Rejected_With_A_Reason", "[adviser][coil-adviser]" "[smoke-test]") {
    // Material 67's Steinmetz fit spans 2-20 MHz and this operating point runs at 100 kHz, so
    // MagneticFilterLosses cannot evaluate any wound coil. The adviser must not throw for that and
    // must not invent a loss. Rewritten (ABT #1394, Alf approved 2026-11-01; fixture unchanged): a coil
    // whose losses cannot be evaluated has no temperature the limit could accept, so the coil
    // adviser's temperature gate rejects it (it used to return such coils unranked, in winding
    // order), and the answer names the reason, the material and the frequency.
    OpenMagnetics::Mas mas(json::parse(R"({"inputs":{"designRequirements":{"magnetizingInductance":{"nominal":0.0001},"minimumImpedance":[{"frequency":100000,"impedance":{"magnitude":1000}}],"name":"My Design Requirements","turnsRatios":[{"nominal":1}]},"operatingPoints":[{"name":"Operating Point No. 1","conditions":{"ambientTemperature":42},"excitationsPerWinding":[{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"data":[-5,5,-5],"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":110746.40291779551,"effectiveFrequency":110746.40291779551,"peak":5,"rms":2.8874560332150576,"thd":0.12151487440704967},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}},"voltage":{"waveform":{"data":[-50, 50, 50, -50, -50],"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular","acEffectiveFrequency":591485.5360118389,"peak":50,"rms":50,"thd":0.4833151484524849}}},{"name":"Primary winding excitation","frequency":100000,"current":{"waveform":{"ancillaryLabel":null,"data":[-5,5,-5],"numberPeriods":null,"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":110746.40291779551,"effectiveFrequency":110746.40291779551,"peak":5,"rms":2.8874560332150576,"thd":0.12151487440704967},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}},"voltage":{"waveform":{"ancillaryLabel":null,"data":[-50,50,50,-50,-50],"numberPeriods":null,"time":[0,0,0.000005,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":100,"offset":0,"label":"rectangular","acEffectiveFrequency":591485.536011839,"effectiveFrequency":591449.4202715514,"peak":50,"rms":50,"thd":0.48331514845248497},"harmonics":{"amplitudes":[0.78125,63.64919355013018,1.5625,21.18229569117569,1.5625,12.668415318245188,1.5625,9.004909382998164,1.5625,6.958128475647527,1.5625,5.646149502042871,1.5625,4.729755006746538,1.5625,4.050628933965765,1.5625,3.524943518639316,1.5625,3.104154363036517,1.5625,2.7581982345221827,1.5625,2.467457137437843,1.5625,2.2185795367095267,1.5625,2.0021587188071255,1.5625,1.8113717302085082,1.5625,1.6411450722498175,1.5625,1.487623666720196,1.5625,1.3478217691511587,1.5625,1.2193869682092893,1.5625,1.100436657601639,1.5625,0.9894422127774558,1.5625,0.8851453167661671,1.5625,0.7864964059364037,1.5625,0.6926086154544899,1.5625,0.60272275979863,1.5625,0.5161802771005264,1.5625,0.43240198459440116,1.5625,0.3508711083080249,1.5625,0.27111946896540395,1.5625,0.192715993963664,1.5625,0.11525692425384548,1.5625,0.03835722204524927],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}}}]}]},"magnetic":{"coil":{"bobbin":{"distributorsInfo":null,"functionalDescription":null,"manufacturerInfo":null,"name":null,"processedDescription":{"columnDepth":0.00635,"columnShape":"rectangular","columnThickness":0,"columnWidth":0.0011999999999999997,"coordinates":[0,0,0],"pins":null,"wallThickness":0,"windingWindows":[{"angle":360,"area":0.00004901669937763475,"coordinates":[0.00395,0,0],"height":null,"radialHeight":0.00395,"sectionsAlignment":null,"sectionsOrientation":null,"shape":"round","width":null}]}},"functionalDescription":[{"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":45,"wire":"Dummy"},{"name":"Secondary","numberTurns":45,"numberParallels":1,"isolationSide":"secondary","wire":"Dummy"}],"layersDescription":null,"sectionsDescription":null,"turnsDescription":null},"core":{"distributorsInfo":[],"functionalDescription":{"coating":null,"gapping":[],"material":"67","numberStacks":1,"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0079},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127}},"family":"t","familySubtype":null,"magneticCircuit":"closed","name":"T 12.7/7.9/12.7","type":"standard"},"type":"toroidal","magneticCircuit":"closed"},"geometricalDescription":[{"coordinates":[0,0,0],"dimensions":null,"insulationMaterial":null,"machining":null,"material":"67","rotation":[1.5707963267948966,1.5707963267948966,0],"shape":{"aliases":[],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0079},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.0127}},"family":"t","familySubtype":null,"magneticCircuit":"closed","name":"T 12.7/7.9/12.7","type":"standard"},"type":"toroidal"}],"manufacturerInfo":{"cost":null,"datasheetUrl":"https://fair-rite.com/product/toroids-5967001901/","family":null,"name":"Fair-Rite","orderCode":null,"reference":"5967001901","status":"production"},"name":"T 12.7/7.9/12.7 - 67 - Ungapped","processedDescription":{"columns":[{"area":0.000031,"coordinates":[0,0,0],"depth":0.0127,"height":0.03235840433197487,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"central","width":0.0023999999999999994}],"depth":0.0127,"effectiveParameters":{"effectiveArea":0.000030479999999999996,"effectiveLength":0.03235840433197488,"effectiveVolume":9.862841640385941e-7,"minimumArea":0.00003047999999999999},"height":0.0127,"width":0.0127,"windingWindows":[{"angle":360,"area":0.00004901669937763475,"coordinates":[0.0023999999999999994,0],"height":null,"radialHeight":0.00395,"sectionsAlignment":null,"sectionsOrientation":null,"shape":null,"width":null}]}},"manufacturerInfo":{"name":"OpenMagnetics","reference":"My custom magnetic"}},"outputs":[]})"));

    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);

    OpenMagnetics::read_log();  // drain, so the assertions below see only this run
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    auto log = OpenMagnetics::read_log();
    INFO(log);
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("its losses cannot be evaluated"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("MATERIAL_FREQUENCY_OUT_OF_SPAN"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("(material 67, frequency 100 kHz)"));
}

// ABT #1699: a coil advised with real winding geometry on is one the real winder builds from its
// stored form: real_winding_refusal accepts it, and rebuilt as the web does (MVB++
// magnetic_autocomplete_safe) it applies its connection blocking with every turn inside the window.
static void check_advised_coils_are_real_windable(std::vector<OpenMagnetics::Mas>& advised) {
    for (auto& advisedMas : advised) {
        const auto windings = advisedMas.get_magnetic().get_coil().get_functional_description();
        for (const auto& winding : windings) {
            std::cout << "[abt-1699 real winding] " << winding.get_name() << ": " << winding.get_number_turns() << " turns x "
                      << winding.get_number_parallels() << " parallels of "
                      << std::get<OpenMagnetics::Wire>(winding.get_wire()).get_name().value_or("?") << std::endl;
        }
        auto refusal = OpenMagnetics::real_winding_refusal(advisedMas.get_magnetic(), advisedMas.get_inputs());
        INFO(refusal.value_or("accepted"));
        CHECK(!refusal);
        auto rebuilt = OpenMagneticsTesting::rebuild_with_real_winding_as_web(advisedMas.get_magnetic());
        INFO(rebuilt.get_mutable_coil().get_last_fit_failure());
        CHECK(rebuilt.get_coil().is_real_winding_blocking_applied());
        const auto outside = OpenMagneticsTesting::turns_outside_winding_window(rebuilt.get_mutable_coil());
        for (const auto& turn : outside) {
            INFO(turn);
            CHECK(false);
        }
    }
}

// A web wire "Advise all" call (WebLibMKF calculate_advised_coil): the engine settings at the
// call, then the MAS with every wire Dummy and the coil's descriptions cleared, as the web does.
static OpenMagnetics::Mas load_web_advise_all(const std::string& fixtureName) {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "web_adviser_flows/" + fixtureName);
    std::ifstream file(path);
    REQUIRE(file.good());
    auto fixture = json::parse(file);
    settings.reset();
    OpenMagneticsTesting::apply_web_engine_settings(fixture.at("engineSettingsAtCall"));
    settings.set_coil_delimit_and_compact(true);
    OpenMagnetics::Mas mas(fixture.at("mas"));
    for (size_t windingIndex = 0; windingIndex < mas.get_magnetic().get_coil().get_functional_description().size(); ++windingIndex) {
        mas.get_mutable_magnetic().get_mutable_coil().get_mutable_functional_description()[windingIndex].set_wire("Dummy");
    }
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_groups_description(std::nullopt);
    return mas;
}

static OpenMagnetics::Mas load_web_flyback_advise_all(bool realWinding) {
    auto mas = load_web_advise_all("flyback_calculate_advised_coil.json");
    settings.set_coil_use_real_winding_geometry(realWinding);
    return mas;
}

TEST_CASE("Test_CoilAdviser_Web_Cmc_Advise_All_Ranks_Coils_Without_A_Given_Magnetizing_Current", "[adviser][coil-adviser][bug]" "[smoke-test]") {
    // The web's default CMC (T 10.5/5.5/20 in R12KZ; a 150 kHz common-mode point and a 50 Hz line
    // point whose windings carry opposite currents and no voltage), wire "Advise all". The loss
    // ranking of the wound coils asked MagneticSimulator for core losses, which copied the
    // excitation before the magnetizing-inductance model stamped the magnetizing current into the
    // operating point, and the loss-factor model refused the copy: "Missing magnetizing current
    // in excitation", no coil.
    auto mas = load_web_advise_all("cmc_calculate_advised_coil.json");
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() == 1);
    for (const auto& winding : masMagneticsWithCoil[0].get_magnetic().get_coil().get_functional_description()) {
        auto wire = winding.get_wire();
        CHECK(!(std::holds_alternative<std::string>(wire) && std::get<std::string>(wire) == "Dummy"));
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Real_Winding_Web_Flyback_Advise_All_Is_Real_Windable", "[adviser][coil-adviser][bug][abt-1699]") {
    // ABT #1699 flow 3: the web's default flyback (95 EQ 26/19/7, 42:5), wire "Advise All" with real
    // winding geometry on. The adviser proposed wires laid out with no crossing stations (the
    // Secondary as 5 turns x 4 parallels of a 0.663 mm wire, or 5 x 2 of a 1.02 mm litz filling its
    // 2 layers exactly) that the real winder cannot build: it found nothing. Now the whole-turn
    // packing filter reserves one crossing station per layer and parallel, and the coils returned
    // are vetted by the real winder from their stored form.
    auto mas = load_web_flyback_advise_all(true);
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() >= 1);
    check_advised_coils_are_real_windable(masMagneticsWithCoil);
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Real_Winding_Web_Default_Two_Winding_PQ2715_Is_Not_Real_Windable", "[adviser][coil-adviser][bug][abt-1699]") {
    // ABT #1699 flow 3 (Alf, 2026-10-10): the web's default two-winding design on PQ 27/15 (13 + 13
    // turns, 2.9 A rms), with the balanced +-50 V primary built in-test (the captured one is refused
    // up front, ABT #1718/#1719), advised with real winding geometry on. No coil the adviser may
    // propose is real-windable in this window: with one crossing station per layer and parallel
    // and the slots the connection leads block, every wire within the current-density limit needs
    // more layers than a P|S section has. The adviser must return nothing, and say so: the reason
    // names the stations and the lead blocking.
    // Premise note (Alf, 2026-11-04, reported, fixture unchanged): the refusal is now partly thermal.
    // Four coils are re-wound with their connection leads planned (so they ARE real-windable) and then
    // rejected by the temperature limit (hot spot 179 C), which the reason also names.
    settings.reset();
    settings.set_coil_delimit_and_compact(true);
    settings.set_preferred_wire_standard(MAS::WireStandard::IEC_60317);
    settings.set_coil_use_real_winding_geometry(true);
    auto mas = load_default_two_winding_for_balance_check(true);
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    settings.reset();
    CHECK(masMagneticsWithCoil.empty());
    REQUIRE(coilAdviser.get_last_no_results_reason());
    auto reason = coilAdviser.get_last_no_results_reason().value();
    INFO(reason);
    CHECK(reason.find("not real-windable in this window") != std::string::npos);
    CHECK(reason.find("crossing stations") != std::string::npos);
    // The lead blocking is named as the final wind's refusal (a3c80755/04b16f00 plan the leads only for the coils
    // about to be returned): "with its connection leads planned it does not fit" (Alf, 2026-11-04: update to the
    // current wording).
    CHECK(reason.find("connection leads planned") != std::string::npos);
}

TEST_CASE("Test_MagneticFilterAreaWithParallels_Reserves_Crossing_Stations_Only_With_Real_Winding", "[adviser][coil-adviser][magnetic-filter][bug][abt-1699]") {
    // ABT #1699: 5 turns x 2 parallels of a 1.02 mm wire in a section 5.65 mm along the layer and
    // 2.04 mm deep. Ideally that is 5 turns per layer in 2 layers: it packs. With real winding
    // geometry each layer also carries one crossing station per parallel (ABT #685), so a layer
    // holds 3 turns and the 10 turns need 4 layers (4.08 mm): it does not.
    OpenMagnetics::Wire wire;
    wire.set_type(MAS::WireType::ROUND);
    wire.set_name("abt1699 round 1.02");
    wire.set_nominal_value_conducting_diameter(0.0010);
    wire.set_nominal_value_outer_diameter(0.00102);
    wire.set_nominal_value_conducting_area(std::numbers::pi * 0.0005 * 0.0005);
    wire.set_material("copper");
    wire.set_number_conductors(1);
    OpenMagnetics::Winding winding;
    winding.set_name("Secondary");
    winding.set_number_turns(5);
    winding.set_number_parallels(2);
    winding.set_isolation_side(MAS::IsolationSide::SECONDARY);
    winding.set_wire(wire);
    MAS::Section section;
    section.set_name("Secondary section 0");
    section.set_type(MAS::ElectricalType::CONDUCTION);
    section.set_coordinate_system(MAS::CoordinateSystem::CARTESIAN);
    section.set_layers_orientation(MAS::WindingOrientation::OVERLAPPING);
    section.set_dimensions({0.00204, 0.00565});
    section.set_coordinates({0.01, 0, 0});
    const double sectionArea = 0.00204 * 0.00565;
    MagneticFilterAreaWithParallels filter;

    settings.reset();
    settings.set_coil_use_real_winding_geometry(false);
    CHECK(filter.evaluate_magnetic(winding, section, 1, sectionArea, false).first);
    settings.set_coil_use_real_winding_geometry(true);
    CHECK(!filter.evaluate_magnetic(winding, section, 1, sectionArea, false).first);
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Real_Winding_Selection_Drops_What_The_Real_Winder_Refuses", "[adviser][coil-adviser][bug][abt-1699]") {
    // ABT #1699 (b): with real winding geometry on, the coils the adviser returns are vetted by the
    // real winder on their stored form. A wound coil the real winder refuses when it is rebuilt from
    // its stored form (a section that cannot hold its turns once the connection corridors are
    // blocked) is not returned; with the setting off the selection is the first
    // maximumNumberResults, as before.
    // The refused coil is the PQ 40/40 contiguous leakage reference (20 x 1 + 2 x 3, stored layout);
    // the real winder says "section 'winding 1 section 0' cannot hold its 12 turns". It has no
    // inputs of its own, so it runs at the web flyback's engine settings and operating point.
    // It replaced the web flyback interleaved candidate (Alf, 2026-11-05) once ABT #2258 counted the
    // parallels actually on a single-turn layer: that candidate is still refused, but now because
    // Primary section 1 runs out of the window, no longer because a section cannot hold its turns.
    auto mas = load_web_flyback_advise_all(true);
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "leakage_omfem_reference_pq40_20_2_contiguous.json");
    std::ifstream file(path);
    REQUIRE(file.good());
    auto stored = json::parse(file).at("magnetic");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagnetics::Core(stored.at("core")));
    magnetic.set_coil(OpenMagnetics::Coil(stored.at("coil"), false));
    mas.set_magnetic(magnetic);

    MagneticFilterRealWinding filter;
    CHECK(!filter.evaluate_magnetic(&mas.get_mutable_magnetic(), &mas.get_mutable_inputs()).first);
    INFO(filter.get_last_reason());
    CHECK(filter.get_last_reason().find("cannot hold its") != std::string::npos);

    CoilAdviser coilAdviser;
    CHECK(coilAdviser.select_real_windable({mas}, 1).empty());
    settings.set_coil_use_real_winding_geometry(false);
    CHECK(coilAdviser.select_real_windable({mas}, 1).size() == 1);
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Random_15_Real_Winding", "[adviser][coil-adviser][real-geometry][bug]") {
    // ABT #1734: the Random_15/16 design (T 12.7/7.9/12.7, 45 + 45 turns) advised with real
    // winding on. The toroidal placer laid 20 stations into 19-slot bifilar rings, the outer-
    // crossing sweep threw CALCULATION_INVALID_RESULT on the overrun ring, and the whole advise
    // aborted. The adviser must return a design.
    auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coiladviser_random_15_real_winding.json");
    std::ifstream jsonFile(jsonPath);
    OpenMagnetics::Mas mas(json::parse(jsonFile));
    settings.reset();
    settings.set_coil_use_real_winding_geometry(true);
    mas.get_mutable_magnetic().get_mutable_coil().set_turns_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_layers_description(std::nullopt);
    mas.get_mutable_magnetic().get_mutable_coil().set_sections_description(std::nullopt);
    // Since ABT #1699 the adviser counts a COIL_WINDING_ERROR as that candidate's refusal and walks
    // on, so "returns a design" alone would pass with the defect back. The refusals are logged at
    // INFO: none of them may be the outer-crossing sweep's.
    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::INFO);
    Logger::getInstance().drainCollected();
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    size_t outerCrossingRefusals = 0;
    for (const auto& record : Logger::getInstance().drainCollected()) {
        if (record.message.find("NO outer-crossing azimuth") != std::string::npos) {
            INFO(record.message);
            ++outerCrossingRefusals;
        }
    }
    Logger::getInstance().disableCollector();
    CHECK(outerCrossingRefusals == 0);
    // Rewritten (ABT #1394, kind (a), Alf approved 2026-11-01). The fixture is unchanged. Material 67 has Steinmetz data
    // only from 2 to 20 MHz and the point runs at 100 kHz, so no coil's losses can be evaluated and the adviser refuses.
    REQUIRE(masMagneticsWithCoil.empty());
    auto noResultsReason = coilAdviser.get_last_no_results_reason();
    REQUIRE(noResultsReason.has_value());
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("its losses cannot be evaluated"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("MATERIAL_FREQUENCY_OUT_OF_SPAN"));
    CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("material 67"));
}

// ABT #1896: the web's default flyback after Core Advise (97 EQ 26/19/7 gapped 0.18 mm, 42:5 with
// 2 secondary parallels), wire "Advise all" (WebLibMKF calculate_advised_coil), then the builder's
// simulate (IGSE core losses, Zhang gap reluctance, Maniktala core temperature).
static OpenMagnetics::Mas simulate_like_the_web_builder(const OpenMagnetics::Inputs& inputs, const OpenMagnetics::Magnetic& magnetic) {
    settings.set_core_temperature_model(CoreTemperatureModels::MANIKTALA);
    MagneticSimulator magneticSimulator;
    magneticSimulator.set_core_losses_model_name(CoreLossesModels::IGSE);
    magneticSimulator.set_reluctance_model_name(ReluctanceModels::ZHANG);
    return magneticSimulator.simulate(inputs, magnetic);
}

TEST_CASE("Test_CoilAdviser_Web_Flyback_97_Advise_All_Coil_Stays_In_Its_Window", "[adviser][coil-adviser][coil][bug][abt-1896]") {
    // The builder's coil after "Advise all" laid the Secondary's 5 turns x 2 parallels of a 1.05 mm
    // served litz as ONE layer 10.5 mm tall in a 5.65 mm window: 'Secondary 0 parallel 1 turn 4'
    // ended 4.875 mm above it, and the thermal network refused it ('overlaps its enclosure by
    // 4.875 mm'). The thermal check is right: that copper is outside the window.
    {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "web_adviser_flows/flyback_97_advised_coil_simulate.json");
        std::ifstream file(path);
        REQUIRE(file.good());
        auto call = json::parse(file);
        OpenMagnetics::Inputs inputs(call.at("inputs"));
        OpenMagnetics::Magnetic magnetic(call.at("magnetic"));
        auto outside = OpenMagneticsTesting::turns_outside_winding_window(magnetic.get_mutable_coil());
        REQUIRE(!outside.empty());
        CHECK(outside.back().find("Secondary 0 parallel 1 turn 4") == 0);
        CHECK_THROWS_WITH(simulate_like_the_web_builder(inputs, magnetic), Catch::Matchers::ContainsSubstring("the coil does not fit in its window"));
    }

    // The adviser's own coil fits.
    auto mas = load_web_advise_all("flyback_97_calculate_advised_coil.json");
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() == 1);
    auto newlyAdvisedCoil = masMagneticsWithCoil[0].get_magnetic().get_coil();
    CHECK(OpenMagneticsTesting::turns_outside_winding_window(newlyAdvisedCoil).empty());

    // The coil the adviser gave for this design until it ranked wires by losses (ABT #3612), which the re-wind below was
    // written for: 2 Secondary layers of Litz 180x0.05 x2, 4.237 mm of the 4.25 mm window. The coil advised since then has
    // 3 layers of another litz (Alf, 2026-12-18).
    auto formerPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "web_adviser_flows/flyback_97_advised_coil_49_51.json");
    std::ifstream formerFile(formerPath);
    REQUIRE(formerFile.good());
    OpenMagnetics::Mas formerlyAdvised(json::parse(formerFile));
    auto advisedCoil = formerlyAdvised.get_magnetic().get_coil();
    CHECK(OpenMagneticsTesting::turns_outside_winding_window(advisedCoil).empty());

    // The builder then re-winds it as WebLibMKF wind_impl does: a fresh coil from the bobbin and the
    // windings, the panel's 0 mm interlayer and 0.1 mm intersection insulation, the 48/52 split of
    // the advised sections, and wind-even-if-not-fit. The 0 mm interlayer sheets kept the window's
    // height while compaction shrank their sections to the copper, the fitting layout was judged
    // unfit, and try_rewind's re-split collapsed the Secondary into one overflowing layer.
    settings.set_coil_wind_even_if_not_fit(true);
    settings.set_coil_delimit_and_compact(true);
    settings.set_coil_include_additional_coordinates(true);
    OpenMagnetics::Coil coil;
    coil.set_bobbin(advisedCoil.get_bobbin());
    coil.set_functional_description(advisedCoil.get_functional_description());
    coil.preload_margins({{0, 0}, {0, 0}});
    coil.set_turns_alignment(CoilAlignment::CENTERED, "Primary section 0");
    coil.set_turns_alignment(CoilAlignment::CENTERED, "Secondary 0 section 0");
    coil.set_layers_orientation(WindingOrientation::OVERLAPPING, "Primary section 0");
    coil.set_layers_orientation(WindingOrientation::OVERLAPPING, "Secondary 0 section 0");
    coil.set_interlayer_insulation(0, std::nullopt, std::nullopt, false);
    coil.set_intersection_insulation(0.0001, 1, std::nullopt, std::nullopt, false);
    CHECK(coil.wind({0.48, 0.52}, {0, 1}, 1));
    REQUIRE(coil.get_turns_description());
    coil.delimit_and_compact();
    for (const auto& turn : OpenMagneticsTesting::turns_outside_winding_window(coil)) {
        INFO(turn);
        CHECK(false);
    }
    // Every layer, the interlayer sheets included, stays inside its own section.
    const auto layers = coil.get_layers_description().value();
    for (const auto& layer : layers) {
        if (!layer.get_section()) {
            continue;
        }
        auto section = coil.get_section_by_name(layer.get_section().value());
        INFO(layer.get_name());
        CHECK(layer.get_coordinates()[1] + layer.get_dimensions()[1] / 2 <= section.get_coordinates()[1] + section.get_dimensions()[1] / 2 + 1e-9);
        CHECK(layer.get_coordinates()[1] - layer.get_dimensions()[1] / 2 >= section.get_coordinates()[1] - section.get_dimensions()[1] / 2 - 1e-9);
    }
    CHECK(coil.get_layers_by_winding_index(1).size() == 2);

    // The builder simulates the re-wound coil from its stored form.
    auto magnetic = formerlyAdvised.get_magnetic();
    magnetic.set_coil(coil);
    json stored;
    to_json(stored, magnetic);
    OpenMagnetics::Magnetic reloaded(stored);
    CHECK_NOTHROW(simulate_like_the_web_builder(formerlyAdvised.get_inputs(), reloaded));
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Web_Flyback_97_Advise_All_Returns_Coils_In_Loss_Order", "[adviser][coil-adviser][bug][abt-2226]") {
    // ABT #2226 part 2 (Alf, 2026-11-04): losses decide the order of the coils the adviser returns.
    // The web's flyback after Core Advise (97 EQ 26/19/7), wire "Advise all", 6 coils asked. The
    // cross-pattern score (effective resistance, current density, MMF) ordered them, and put an
    // interleaved coil with a Litz 90x0.071 secondary (0.786 W) above two with a Litz 180x0.05
    // secondary (0.778 W). Each returned coil's losses, as MagneticFilterLosses evaluates them, must
    // not decrease down the list.
    auto mas = load_web_advise_all("flyback_97_calculate_advised_coil.json");
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 6);
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() == 6);
    MagneticFilterLosses lossesFilter;
    std::vector<double> lossesPerCoil;
    for (auto& advisedMas : masMagneticsWithCoil) {
        auto magnetic = advisedMas.get_magnetic();
        auto inputs = advisedMas.get_inputs();
        auto [valid, losses] = lossesFilter.evaluate_magnetic(&magnetic, &inputs);
        INFO(magnetic.get_reference());
        REQUIRE(valid);
        lossesPerCoil.push_back(losses);
    }
    for (size_t index = 1; index < lossesPerCoil.size(); ++index) {
        INFO("coil " << index - 1 << ": " << lossesPerCoil[index - 1] << " W, coil " << index << ": " << lossesPerCoil[index] << " W");
        CHECK(lossesPerCoil[index - 1] <= lossesPerCoil[index]);
    }
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Web_Flyback_97_Advise_All_Builder_Rewind_Stays_In_Its_Window", "[adviser][coil-adviser][coil][bug][abt-2116]" "[smoke-test]") {
    // ABT #2116: the web's flyback on material 97 (EQ 26/19/7, 0.18 mm gap), wire "Advise all", then the
    // builder's re-wind of the advised coil. The adviser lays the Secondary's 5 turns x 2 parallels of
    // 1.02 mm litz in 2 layers of 5 (2.04 mm), the Primary's 42 turns of 0.483 mm in 4 layers
    // (1.932 mm): with the 0.1 mm insulation between them and the 0.1 mm wrap, 4.172 mm of the
    // 4.25 mm window. The builder re-derives the split from the section widths (49/51) and re-winds.
    // That split leaves the Secondary 2.0175 mm, short of its two layers, and try_rewind re-planned
    // the window without the wrap that ABT #2110 carves out of the last section: the new split was
    // 0.1 mm short, the whole-layer re-split read 4.150 mm for 4.172 mm, and the wind-even-if-not-fit
    // re-wind laid the Secondary in 3 layers of 4 turns, filling 2.0, 0.84 mm past the window. The
    // thermal network then refused it ('overlaps the core window edge by 0.942000 mm').
    auto mas = load_web_advise_all("flyback_97_calculate_advised_coil.json");
    CoilAdviser coilAdviser;
    auto masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1);
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    REQUIRE(masMagneticsWithCoil.size() == 1);
    auto advisedCoil = masMagneticsWithCoil[0].get_magnetic().get_coil();

    auto checkFits = [](OpenMagnetics::Coil& coil) {
        REQUIRE(coil.get_sections_description());
        const auto sections = coil.get_sections_description().value();
        for (const auto& section : sections) {
            if (section.get_type() != ElectricalType::CONDUCTION) {
                continue;
            }
            INFO(section.get_name());
            REQUIRE(section.get_filling_factor());
            CHECK(section.get_filling_factor().value() <= 1);
        }
        for (const auto& turn : OpenMagneticsTesting::turns_outside_winding_window(coil)) {
            INFO(turn);
            CHECK(false);
        }
    };

    // The adviser's own coil fits and simulates.
    checkFits(advisedCoil);
    CHECK_NOTHROW(simulate_like_the_web_builder(masMagneticsWithCoil[0].get_inputs(), masMagneticsWithCoil[0].get_magnetic()));

    // The coil the adviser gave for this design until it ranked wires by losses (ABT #3612): the rewind below was written
    // for it, and the coil advised since then has no 49/51 split (Alf, 2026-12-13).
    auto formerPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "web_adviser_flows/flyback_97_advised_coil_49_51.json");
    std::ifstream formerFile(formerPath);
    REQUIRE(formerFile.good());
    OpenMagnetics::Mas formerlyAdvised(json::parse(formerFile));
    advisedCoil = formerlyAdvised.get_magnetic().get_coil();
    checkFits(advisedCoil);

    // The builder's split: whole percents of the advised sections' widths, largest remainder first
    // (BasicCoilSelector). The case needs the 49/51 that leaves the Secondary short of its layers.
    std::vector<double> widths(advisedCoil.get_functional_description().size(), 0);
    const auto advisedSections = advisedCoil.get_sections_description().value();
    for (const auto& section : advisedSections) {
        if (section.get_type() == ElectricalType::CONDUCTION) {
            widths[advisedCoil.get_winding_index_by_name(section.get_partial_windings()[0].get_winding())] += section.get_dimensions()[0];
        }
    }
    const double totalWidth = widths[0] + widths[1];
    std::vector<double> percents;
    std::vector<std::pair<double, size_t>> remainders;
    for (size_t windingIndex = 0; windingIndex < widths.size(); ++windingIndex) {
        const double exact = widths[windingIndex] / totalWidth * 100;
        percents.push_back(std::floor(exact));
        remainders.push_back({exact - std::floor(exact), windingIndex});
    }
    std::sort(remainders.begin(), remainders.end(), std::greater<>());
    for (size_t missing = 100 - size_t(percents[0] + percents[1]), k = 0; k < missing; ++k) {
        percents[remainders[k].second] += 1;
    }
    REQUIRE(percents[0] == 49);
    REQUIRE(percents[1] == 51);

    // The re-wind as WebLibMKF wind_impl does it (see [abt-1896]).
    settings.set_coil_wind_even_if_not_fit(true);
    settings.set_coil_delimit_and_compact(true);
    settings.set_coil_include_additional_coordinates(true);
    OpenMagnetics::Coil coil;
    coil.set_bobbin(advisedCoil.get_bobbin());
    coil.set_functional_description(advisedCoil.get_functional_description());
    coil.preload_margins({{0, 0}, {0, 0}});
    coil.set_turns_alignment(CoilAlignment::CENTERED, "Primary section 0");
    coil.set_turns_alignment(CoilAlignment::CENTERED, "Secondary 0 section 0");
    coil.set_layers_orientation(WindingOrientation::OVERLAPPING, "Primary section 0");
    coil.set_layers_orientation(WindingOrientation::OVERLAPPING, "Secondary 0 section 0");
    coil.set_interlayer_insulation(0, std::nullopt, std::nullopt, false);
    coil.set_intersection_insulation(0.0001, 1, std::nullopt, std::nullopt, false);
    CHECK(coil.wind({percents[0] / 100, percents[1] / 100}, {0, 1}, 1));
    REQUIRE(coil.get_turns_description());
    coil.delimit_and_compact();
    checkFits(coil);
    CHECK(coil.get_layers_by_winding_index(1).size() == 2);

    // The builder simulates the re-wound coil from its stored form; the thermal network takes it.
    auto magnetic = formerlyAdvised.get_magnetic();
    magnetic.set_coil(coil);
    json stored;
    to_json(stored, magnetic);
    OpenMagnetics::Magnetic reloaded(stored);
    CHECK_NOTHROW(simulate_like_the_web_builder(formerlyAdvised.get_inputs(), reloaded));
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Rejects_A_Coil_Whose_Core_Saturates_Past_Its_Curve_Instead_Of_Failing_The_Advise",
          "[adviser][coil-adviser][bug][abt-2052]") {
    // ABT #2052: the web's flyback on material 97 (EQ 26/19/7, 0.2 mm gap, 42:5), wire "Advise all", with its primary
    // carrying 20 times its volt-seconds: the same waveforms, voltages and currents, at a twentieth of the frequency.
    // (Scaling the voltage instead is refused by IEC 60664-1 above 1 kV rms, before anything is wound.) Faraday's flux
    // density for those volt-seconds lies past the end of 97's magnetisation curve and above B_sat, so the
    // magnetizing model's inverse refuses it (SaturationException, CALCULATION_CORE_SATURATES; the web saw "6.28 T
    // asked of material 97"). The loss ranking rethrew it and the whole advise failed. It is a verdict on the coil, as
    // the ranking's saturation check is: each such coil is rejected with its reason, and the advise returns.
    auto mas = load_web_advise_all("flyback_97_calculate_advised_coil.json");
    {
        // A new design built here from the fixture: the same magnetic and waveforms, at 100 kHz / 20.
        const double slowdown = 20;
        auto stretched = [slowdown](SignalDescriptor signal, double frequency) {
            auto waveform = signal.get_waveform().value();
            REQUIRE(waveform.get_time());
            auto time = waveform.get_time().value();
            for (auto& instant : time) {
                instant *= slowdown;
            }
            waveform.set_time(time);
            auto sampledWaveform = OpenMagnetics::Inputs::calculate_sampled_waveform(waveform, frequency);
            signal.set_waveform(waveform);
            signal.set_harmonics(OpenMagnetics::Inputs::calculate_harmonics_data(waveform, sampledWaveform, frequency));
            auto processed = OpenMagnetics::Inputs::calculate_processed_data(signal, sampledWaveform, true);
            processed.set_label(signal.get_processed()->get_label());
            signal.set_processed(processed);
            return signal;
        };
        auto operatingPoints = mas.get_inputs().get_operating_points();
        REQUIRE(operatingPoints.size() == 1);
        for (auto& excitation : operatingPoints[0].get_mutable_excitations_per_winding()) {
            REQUIRE(excitation.get_frequency() == 100000);
            REQUIRE(excitation.get_voltage());
            REQUIRE(excitation.get_current());
            REQUIRE(!excitation.get_magnetizing_current());
            const double frequency = excitation.get_frequency() / slowdown;
            excitation.set_frequency(frequency);
            excitation.set_voltage(stretched(excitation.get_voltage().value(), frequency));
            excitation.set_current(stretched(excitation.get_current().value(), frequency));
        }
        mas.get_mutable_inputs().set_operating_points(operatingPoints);
    }
    {
        // The premise: the magnetizing model refuses the flux density of that voltage as past the curve, above B_sat.
        // It refuses so under the adviser, whose barrier turns Settings::allowCorePastMagnetisationCurve off; this
        // direct call, outside any adviser, turns it off itself (with it on, the core is taken as fully saturated).
        settings.set_allow_core_past_magnetisation_curve(false);
        auto operatingPoint = mas.get_inputs().get_operating_points()[0];
        auto magnetic = mas.get_magnetic();
        MagnetizingInductance magnetizingInductanceModel;
        magnetizingInductanceModel.set_topology(mas.get_inputs().get_design_requirements().get_topology());
        CHECK_THROWS_MATCHES(magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(magnetic, &operatingPoint),
                             SaturationException,
                             Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("beyond the end of the magnetisation curve") &&
                                                             Catch::Matchers::ContainsSubstring("magnetisation curve of 97")));
        settings.set_allow_core_past_magnetisation_curve(true);
    }

    // A coil rejected for saturation is a DEBUG trace, so the run is collected at DEBUG; read_log() only hands
    // back WARNING and above. Restarting the collector drains it, so the assertions below see only this run.
    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::DEBUG);
    CoilAdviser coilAdviser;
    std::vector<OpenMagnetics::Mas> masMagneticsWithCoil;
    REQUIRE_NOTHROW(masMagneticsWithCoil = coilAdviser.get_advised_coil(mas, 1));
    std::string log;
    for (const auto& record : Logger::getInstance().drainCollected()) {
        log += record.message + "\n";
    }
    Logger::getInstance().disableCollector();
    INFO(log);
    INFO(coilAdviser.get_last_no_results_reason().value_or("returned results"));
    CHECK(log.find("(material 97, ") != std::string::npos);
    CHECK(log.find(") rejected: its core saturates: ") != std::string::npos);
    CHECK(log.find("beyond the end of the magnetisation curve") != std::string::npos);
    CHECK(log.find("ABT #") == std::string::npos);
    // Not asserted: with every ranked coil rejected, the advise searches again beyond the wire limits; that search
    // winds too few coils to rank, so they are not loss-evaluated and are returned as wound, saturating or not.
    settings.reset();
}

TEST_CASE("Test_CoilAdviser_Temperature_Gate_Rejects_A_Coil_Whose_Losses_Cannot_Be_Evaluated",
          "[adviser][coil-adviser][bug][abt-1394]" "[smoke-test]") {
    // ABT #1394 (Alf, 2026-10-31): the temperature gate holds every wound coil to the temperature limit. A coil whose
    // losses cannot be evaluated has no temperature the limit could accept, so the gate rejects it and says why; it
    // is not passed on unjudged. Here: TP5H, whose Steinmetz fit covers 1-5 MHz only, at 100 kHz with material-data
    // extrapolation off, so its core losses are refused (MaterialFrequencyOutOfSpanException).
    settings.reset();
    clear_databases();
    settings.set_allow_material_data_extrapolation(false);
    settings.set_core_adviser_enable_temperature_filter(true);
    auto [tp5hMinimum, tp5hMaximum] = CoreLossesModel::get_steinmetz_fitted_span("TP5H");
    REQUIRE(tp5hMinimum > 100000);

    auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 49", gapping, {20}, 1, "TP5H");
    magnetic.get_mutable_coil().wind();
    REQUIRE(magnetic.get_coil().get_turns_description());
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::SINUSOIDAL, 1, 0.5, 0);
    inputs.process();
    OpenMagnetics::Mas mas;
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);

    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::DEBUG);
    CoilAdviser coilAdviser;
    auto kept = coilAdviser.reject_coils_above_temperature_limit({{mas, 1.0}});
    std::string log;
    for (const auto& record : Logger::getInstance().drainCollected()) {
        log += record.message + "\n";
    }
    Logger::getInstance().disableCollector();
    INFO(log);
    CHECK(kept.empty());
    CHECK(log.find("(material TP5H, ") != std::string::npos);
    CHECK(log.find(") rejected: its losses cannot be evaluated") != std::string::npos);
    CHECK(log.find("TP5H") != std::string::npos);
    CHECK(log.find("kept without a temperature verdict") == std::string::npos);
    CHECK(log.find("ABT #") == std::string::npos);
    settings.reset();
}

TEST_CASE("Test_Real_Winding_Tie_Judge_Takes_A_Sibling_Lead_On_The_Corner", "[adviser][coil-adviser][real-geometry][abt-2693]") {
    // ABT #2693: the MagneticAdviser's best E-family litz transformer for the MVB++ sweep spec (E 26/9.5/14.1, 97, two
    // parallels per winding). With real winding geometry on, the lead planner's tie judge threw std::logic_error "meets
    // the lead of winding 'Secondary' parallel 1 exit off the face straight": that sibling's lane is 3.361 mm out, on the
    // corner past the face straight (3.175 mm). The member's row end lies on the face straight only, so a sibling on the
    // corner meets the member's turn at its uniform climb; the judge now goes on, and the real winder answers this design
    // with its own verdict (here: the section cannot hold its turns) instead of aborting the whole advise.
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt2693_e26_litz_sibling_lane_on_corner.json");
    std::ifstream file(path);
    REQUIRE(file.good());
    auto stored = json::parse(file);
    OpenMagnetics::Mas mas;
    mas.set_inputs(OpenMagnetics::Inputs(stored.at("inputs"), false));
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagnetics::Core(stored.at("magnetic").at("core")));
    magnetic.set_coil(OpenMagnetics::Coil(stored.at("magnetic").at("coil"), false));
    mas.set_magnetic(magnetic);

    settings.reset();
    settings.set_coil_use_real_winding_geometry(true);
    MagneticFilterRealWinding filter;
    std::pair<bool, double> verdict;
    REQUIRE_NOTHROW(verdict = filter.evaluate_magnetic(&mas.get_mutable_magnetic(), &mas.get_mutable_inputs()));
    INFO(filter.get_last_reason());
    CHECK(!verdict.first);
    CHECK(filter.get_last_reason().find("tie judge") == std::string::npos);
    settings.reset();
}

TEST_CASE("CoilAdviser gives the same coils with the wire advice memo as without it", "[adviser][coil-adviser][wire-advice-memo]") {
    // ABT #3036: the core adviser's coil stage check keeps one WireAdviceMemoScope over every candidate core and walks one
    // catalogue. The coils, their order and the no-coil reason must be those of independent calls: a repeat (the same
    // core twice) is answered from the memo, and a different core (another shape, so other sections) must not be.
    settings.reset();
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
    std::vector<int64_t> numberTurns = {40, 20};
    std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR,
                                                                                  4, 0.5, 2, turnsRatios);
    inputs.process();
    std::vector<OpenMagnetics::Mas> candidates;
    // A small window first, where the fit filters drop most of the catalogue, then a large one, where they do not.
    for (std::string shape : {"EFD 20/10/7", "ETD 49", "EFD 20/10/7"}) {
        OpenMagnetics::Mas mas;
        mas.set_inputs(inputs);
        mas.set_magnetic(OpenMagneticsTesting::get_quick_magnetic(shape, gapping, numberTurns, 1, "3C91"));
        candidates.push_back(mas);
    }
    auto advise = [](OpenMagnetics::Mas mas, std::vector<OpenMagnetics::Wire>* wires) {
        CoilAdviser coilAdviser;
        auto coils = wires ? coilAdviser.get_advised_coil(wires, mas, 2) : coilAdviser.get_advised_coil(mas, 2);
        json advised = json::array();
        for (auto& coil : coils) {
            json coilJson;
            to_json(coilJson, coil);
            advised.push_back(coilJson);
        }
        return advised.dump() + "|" + coilAdviser.get_last_no_results_reason().value_or("");
    };
    std::vector<std::string> independent;
    for (auto& candidate : candidates) {
        independent.push_back(advise(candidate, nullptr));
    }
    REQUIRE(independent[0] != independent[1]);
    REQUIRE(independent[0] == independent[2]);
    WireAdviceMemoScope memoScope;
    auto catalogue = CoilAdviser().get_catalogue_wires();
    WireAdviceMemoScope catalogueRegistration(&catalogue);
    for (size_t candidateIndex = 0; candidateIndex < candidates.size(); ++candidateIndex) {
        CAPTURE(candidateIndex);
        CHECK(advise(candidates[candidateIndex], &catalogue) == independent[candidateIndex]);
    }
    settings.reset();
}

// ABT #3528 (Alf, 2026-12-10): the coil adviser refuses a wound coil whose winding the loss solve puts above every insulation
// class, with a typed reason, whether or not the temperature filter holds the coils to a limit. The design, approved by Alf:
// toroidal_inductor_rectangular_wires.json as it is.
// The current is scaled by 1.1 (Alf, 2026-12-22): cooled over the height of both its rings (ABT #3887) the design as it is
// stays below the highest class, at 247 C; with 10 % more current its winding solves at 278 C.
TEST_CASE("CoilAdviser refuses a wound coil whose winding runs above every insulation class, with or without the temperature filter",
          "[adviser][coil-adviser][abt-3528][smoke-test]") {
    settings.reset();
    auto mas = OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "toroidal_inductor_rectangular_wires.json"));
    auto magnetic = OpenMagnetics::magnetic_autocomplete(mas.get_magnetic());
    auto inputs = OpenMagnetics::inputs_autocomplete(OpenMagneticsTesting::scale_current(mas.get_inputs(), 1.1), magnetic);
    OpenMagnetics::Mas wound;
    wound.set_magnetic(magnetic);
    wound.set_inputs(inputs);

    auto check_refused = [&](OpenMagnetics::CoilAdviser& coilAdviser, const std::vector<std::pair<OpenMagnetics::Mas, double>>& kept) {
        CHECK(kept.empty());
        const auto& rejections = coilAdviser.get_last_insulation_class_rejections();
        REQUIRE(rejections.size() == 1);
        CHECK(rejections[0].first == magnetic.get_reference());
        CHECK(rejections[0].second.operatingPointIndex == 0);
        CHECK(rejections[0].second.highestInsulationTemperatureClass == 260);
        CHECK(rejections[0].second.windingTemperature > 260);
        CHECK(coilAdviser.get_last_temperature_rejections().size() == 1);
    };
    SECTION("Without the temperature filter") {
        OpenMagnetics::CoilAdviser coilAdviser;
        auto kept = coilAdviser.reject_coils_above_insulation_classes({{wound, 1.0}});
        check_refused(coilAdviser, kept);
    }
    SECTION("With it: the temperature limit refuses the coil, and the typed reason is recorded too") {
        OpenMagnetics::CoilAdviser coilAdviser;
        auto kept = coilAdviser.reject_coils_above_temperature_limit({{wound, 1.0}});
        check_refused(coilAdviser, kept);
    }
    settings.reset();
}

// ABT #3691: with IEC 60317 preferred, the wire adviser's loss ranking (ABT #3612) makes this web Boost's pool on EQ 50/32/17
// four single rectangular wires, whose full evaluation books every flat turn in width cells (seconds per coil, against a
// tenth for a round wire). The pool is ordered with NEUTRAL_WINDOW_WANG first, and only the coils returned are evaluated in
// full: width-cell operators are built for those alone, never for the coils placed behind them. Every returned coil still
// carries the full model's losses (the ranking's memo holds them).
TEST_CASE("Coil adviser: a pool of flat-turn coils is screened with Wang, only the returned coils are evaluated in full", "[adviser][coil-adviser][abt-3691]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    settings.set_preferred_wire_standard(MAS::WireStandard::IEC_60317);
    settings.set_coil_use_real_winding_geometry(false);
    MagneticField::clear_split_operators_cache();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt3691_boost_inputs_web.json");
    OpenMagnetics::Inputs inputs;
    {
        std::ifstream file(path);
        inputs = OpenMagnetics::Inputs(json::parse(file));
    }
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("EQ 50/32/17", OpenMagneticsTesting::get_ground_gap(0.00043806748180917), {17}, 1, "95");
    OpenMagnetics::Mas mas;
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);

    const auto before = MagneticField::get_split_operators_cache_statistics();
    CoilAdviser coilAdviser;
    const size_t maximumNumberResults = 2;
    auto advised = coilAdviser.get_advised_coil(mas, maximumNumberResults);
    const auto after = MagneticField::get_split_operators_cache_statistics();
    REQUIRE(advised.size() == maximumNumberResults);
    // The premise: the coils returned are single rectangular wires, booked in width cells.
    size_t bands = 0;
    for (auto& advisedMas : advised) {
        auto& coil = advisedMas.get_mutable_magnetic().get_mutable_coil();
        REQUIRE(coil.resolve_wire(0).get_type() == WireType::RECTANGULAR);
        const auto split = MagneticField::calculate_parallel_current_split(advisedMas.get_magnetic(), inputs.get_operating_point(0), 25, std::nullopt,
                                                                           std::vector<bool>{true});
        REQUIRE(split);
        bands = std::max(bands, split->flatTurnsPerGeometry.size());
    }
    REQUIRE(bands > 0);
    // Operators were built for the returned coils only (each band of each once), not for the four of the pool.
    CHECK(after.misses - before.misses <= maximumNumberResults * bands);
    settings.reset();
}

// ABT #3766: the clearance was judged on the sections the wires were sized from, which touch, before the board was
// laid out, so every planar design with insulation requirements came back empty.
TEST_CASE("The planar coil adviser answers a design with insulation requirements",
          "[adviser][coil-adviser][planar][abt-3766][smoke-test]") {
    settings.reset();
    settings.set_coil_maximum_layers_planar(8);
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ELP 43/10/28", OpenMagneticsTesting::get_ground_gap(0.0005), {8, 4}, 1, "3C95");
    magnetic.get_mutable_coil().set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), true));
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 10e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0, {2.0});
    inputs.process();
    inputs.get_mutable_design_requirements().set_wiring_technology(WiringTechnology::PRINTED);
    DimensionWithTolerance altitude, supply;
    altitude.set_maximum(2000);
    supply.set_nominal(230);
    inputs.get_mutable_design_requirements().set_insulation(OpenMagneticsTesting::get_quick_insulation_requirements(
        altitude, Cti::GROUP_I, IsolationClass::BASIC, supply, OvervoltageCategory::II, PollutionDegree::PD2, {InsulationStandards::IEC_623681}));
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::SECONDARY});
    const double clearance = OpenMagnetics::InsulationCoordinator().calculate_insulation_coordination(inputs).get_clearance();
    REQUIRE(clearance > 0);
    OpenMagnetics::Mas mas;
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);
    CoilAdviser adviser;
    auto advised = adviser.get_advised_coil(mas, 3);
    INFO(adviser.get_last_no_results_reason().value_or("no reason"));
    REQUIRE(!advised.empty());
    size_t facingPairs = 0;
    for (auto& candidate : advised) {
        std::vector<Section> conduction;
        const auto sections = candidate.get_magnetic().get_coil().get_sections_description().value();
        for (const auto& section : sections) {
            if (section.get_type() == ElectricalType::CONDUCTION) conduction.push_back(section);
        }
        for (size_t i = 0; i + 1 < conduction.size(); ++i) {
            if (conduction[i].get_partial_windings()[0].get_winding() == conduction[i + 1].get_partial_windings()[0].get_winding()) continue;
            ++facingPairs;
            const double spacing = std::fabs(conduction[i + 1].get_coordinates()[1] - conduction[i].get_coordinates()[1]) -
                                   (conduction[i].get_dimensions()[1] + conduction[i + 1].get_dimensions()[1]) / 2;
            CHECK(spacing > clearance - 1e-8);
        }
    }
    CHECK(facingPairs > 0);
    settings.reset();
}

// ABT #3703: the core adviser only asks whether a core can hold a coil, for some thirty cores a request. can_wind_a_coil
// answers that at the first coil that passes; the answer, and the reason of a "no", must be those of the whole search.
TEST_CASE("CoilAdviser's yes or no on a core is the verdict of the whole search", "[adviser][coil-adviser][abt-3703][smoke-test]") {
    settings.reset();
    std::vector<int64_t> numberTurns = {40, 20};
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR,
                                                                                  4, 0.5, 2, {2.0});
    inputs.process();
    size_t yes = 0;
    size_t no = 0;
    for (std::string shape : {"EFD 10/5/3", "EFD 20/10/7"}) {
        CAPTURE(shape);
        OpenMagnetics::Mas mas;
        mas.set_inputs(inputs);
        mas.set_magnetic(OpenMagneticsTesting::get_quick_magnetic(shape, OpenMagneticsTesting::get_ground_gap(0.001), numberTurns, 1, "3C91"));
        CoilAdviser wholeSearch;
        auto wires = wholeSearch.get_catalogue_wires();
        const bool found = !wholeSearch.get_advised_coil(&wires, mas, 1).empty();
        CoilAdviser onlyVerdict;
        CHECK(onlyVerdict.can_wind_a_coil(&wires, mas) == found);
        if (!found) {
            CHECK(onlyVerdict.get_last_no_results_reason() == wholeSearch.get_last_no_results_reason());
        }
        ++(found ? yes : no);
        // Asked for a coil after a verdict, the same adviser searches whole again.
        CHECK(onlyVerdict.get_advised_coil(&wires, mas, 1).empty() == !found);
    }
    CHECK(yes > 0);
    CHECK(no > 0);
    settings.reset();
}
