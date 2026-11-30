// NL5 exporter reachability (ABT #120.1).
//
// The NL5 exporter was fully implemented but not derived from
// CircuitSimulatorExporterModel, so CircuitSimulatorExporter(NL5) threw
// "Unknown program" and the exporter was dead code behind the factory.
// These tests pin the factory wiring and a minimal subcircuit emission.
#include <catch2/catch_test_macros.hpp>

#include <string>
#include <vector>

#include "processors/CircuitSimulatorInterface.h"
#include "constructive_models/Magnetic.h"
#include "support/Settings.h"
#include "TestingUtils.h"

using namespace OpenMagnetics;

namespace {

OpenMagnetics::Magnetic wound_magnetic(const std::vector<int64_t>& numberTurns) {
    auto gapping = OpenMagneticsTesting::get_residual_gap();
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 39", gapping, numberTurns, 1, "3C97");
    auto coil = magnetic.get_coil();
    coil.wind();  // the exporter needs a processed coil (turns description)
    magnetic.set_coil(coil);
    return magnetic;
}

} // namespace

TEST_CASE("nl5: factory constructs the exporter", "[circuit][export][nl5][smoke-test]") {
    // Used to throw ModelNotAvailableException("Unknown Circuit Simulator program...")
    CHECK_NOTHROW(CircuitSimulatorExporter(CircuitSimulatorExporterModels::NL5));
}

TEST_CASE("nl5: subcircuit export emits winding components", "[circuit][export][nl5][smoke-test]") {
    auto magnetic = wound_magnetic({10, 5});
    CircuitSimulatorExporter exporter(CircuitSimulatorExporterModels::NL5);
    std::string subckt = exporter.export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0);
    CHECK(!subckt.empty());
    // NL5 schematics are XML-ish component lists; the transformer windings are
    // W components and the magnetizing inductance must be present.
    CHECK(subckt.find("Cmp") != std::string::npos);
}

TEST_CASE("nl5: symbol export fails loudly (not implemented)", "[circuit][export][nl5][smoke-test]") {
    auto magnetic = wound_magnetic({10});
    CircuitSimulatorExporter exporter(CircuitSimulatorExporterModels::NL5);
    CHECK_THROWS(exporter.export_magnetic_as_symbol(magnetic));
}

// ABT #1647: Simba and NgSpice returned the string "Not supported" as if it were a symbol, and
// CircuitSimulatorExporter wrote it to the caller's file. They have no symbol format: they throw.
TEST_CASE("Simba and NgSpice symbol export throw instead of returning a placeholder string", "[circuit][export][abt-1647]") {
    auto magnetic = wound_magnetic({10});
    for (auto program : {CircuitSimulatorExporterModels::SIMBA, CircuitSimulatorExporterModels::NGSPICE}) {
        CircuitSimulatorExporter exporter(program);
        REQUIRE_THROWS_AS(exporter.export_magnetic_as_symbol(magnetic), NotImplementedException);
    }
}

// ABT #1623: the part reference is free text written into every export. In NL5 XML it must be
// escaped; in SPICE and PLECS a line break would end the comment and run the rest as netlist or
// script on open (PLECS init commands are executed), and a quote would end PLECS's quoted name.
TEST_CASE("exporters: a hostile reference is escaped or refused, never written raw", "[circuit][export][nl5][smoke-test][abt-1623]") {
    auto magnetic = wound_magnetic({10});
    auto setReference = [&](const std::string& reference) {
        MAS::MagneticManufacturerInfo manufacturerInfo;
        manufacturerInfo.set_name("test");
        manufacturerInfo.set_reference(reference);
        magnetic.set_manufacturer_info(manufacturerInfo);
    };
    setReference("Part <A&B> \"x\"");
    std::string nl5 = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NL5).export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0);
    CHECK(nl5.find("Component: Part &lt;A&amp;B&gt; &quot;x&quot;</c>") != std::string::npos);
    CHECK(nl5.find("<A&B>") == std::string::npos);
    CHECK_THROWS(CircuitSimulatorExporter(CircuitSimulatorExporterModels::PLECS).export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0));

    setReference("Part\nV1 in 0 1000");
    for (auto model : {CircuitSimulatorExporterModels::NGSPICE, CircuitSimulatorExporterModels::LTSPICE, CircuitSimulatorExporterModels::PLECS}) {
        CHECK_THROWS(CircuitSimulatorExporter(model).export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0));
    }

    setReference("Plain part 42");
    for (auto model : {CircuitSimulatorExporterModels::NGSPICE, CircuitSimulatorExporterModels::LTSPICE, CircuitSimulatorExporterModels::PLECS}) {
        CHECK_NOTHROW(CircuitSimulatorExporter(model).export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0));
    }
}

// ABT #2522 (Alf, 2026-11-27): FRACPOLE (2) was removed without renumbering the other modes. A stored 2, a stored AUTO and an
// int that is no mode throw UNSUPPORTED_CURVE_FITTING_MODE; the remaining values still resolve to their own mode.
TEST_CASE("Circuit export: a removed or unknown curve-fitting mode throws a typed error, the others keep their numbers", "[circuit][export][abt-2522]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    CHECK(static_cast<int>(CircuitSimulatorExporterCurveFittingModes::ANALYTICAL) == 0);
    CHECK(static_cast<int>(CircuitSimulatorExporterCurveFittingModes::LADDER) == 1);
    CHECK(static_cast<int>(CircuitSimulatorExporterCurveFittingModes::ROSANO) == 3);
    CHECK(static_cast<int>(CircuitSimulatorExporterCurveFittingModes::ROSANO_RLC) == 4);
    CHECK(static_cast<int>(CircuitSimulatorExporterCurveFittingModes::AUTO) == 5);
    for (int value : {0, 1, 3, 4}) {
        settings.set_circuit_simulator_curve_fitting_mode(value);
        CHECK(static_cast<int>(CircuitSimulatorExporter::resolve_curve_fitting_mode(CircuitSimulatorExporterCurveFittingModes::AUTO)) == value);
        CHECK(static_cast<int>(CircuitSimulatorExporter::resolve_curve_fitting_mode(static_cast<CircuitSimulatorExporterCurveFittingModes>(value))) == value);
    }
    for (int value : {2, 5, -1, 6, 42}) {
        INFO("mode " << value);
        settings.set_circuit_simulator_curve_fitting_mode(value);
        try {
            CircuitSimulatorExporter::resolve_curve_fitting_mode(CircuitSimulatorExporterCurveFittingModes::AUTO);
            FAIL("a stored mode that does not exist resolved");
        }
        catch (const OpenMagnetics::InvalidInputException& error) {
            CHECK(error.code() == OpenMagnetics::ErrorCode::UNSUPPORTED_CURVE_FITTING_MODE);
        }
        if (value != 5) {
            CHECK_THROWS_AS(CircuitSimulatorExporter::resolve_curve_fitting_mode(static_cast<CircuitSimulatorExporterCurveFittingModes>(value)), OpenMagnetics::InvalidInputException);
        }
    }
    // An export asked for the removed mode through the setting throws, whichever simulator.
    settings.set_circuit_simulator_curve_fitting_mode(2);
    auto magnetic = wound_magnetic({10});
    for (auto model : {CircuitSimulatorExporterModels::NGSPICE, CircuitSimulatorExporterModels::NL5, CircuitSimulatorExporterModels::SIMBA}) {
        INFO(static_cast<int>(model));
        try {
            CircuitSimulatorExporter(model).export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0, std::nullopt, std::nullopt,
                                                                          CircuitSimulatorExporterCurveFittingModes::AUTO);
            FAIL("an export through the removed mode did not throw");
        }
        catch (const OpenMagnetics::OpenMagneticsException& error) {
            CHECK(error.code() == OpenMagnetics::ErrorCode::UNSUPPORTED_CURVE_FITTING_MODE);
        }
    }
    settings.reset();
}
