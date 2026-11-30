// Large-signal behavioural core-loss (GSE) ngspice export.
//
// The exported subcircuit's core loss was small-signal only (a mu(f) resistance ladder). This
// adds an opt-in behavioural GSE element whose cycle-average follows the Steinmetz f^alpha*B^beta
// law under real waveforms. These tests pin the emission + structure and print the reference
// Steinmetz loss and the sinusoidal drive needed for a target flux, so a separate ngspice run can
// check the injected loss matches Steinmetz.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <string>
#include <vector>

#include "processors/CircuitSimulatorInterface.h"
#include "support/Settings.h"
#include "TestingUtils.h"

using namespace OpenMagnetics;

namespace {

OpenMagnetics::Magnetic make_inductor(int64_t turns) {
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 39", gapping, {turns}, 1, "3C97");
    auto coil = magnetic.get_coil();
    coil.wind();
    magnetic.set_coil(coil);
    return magnetic;
}

std::string export_core_loss(OpenMagnetics::Magnetic magnetic, bool steinmetz, double freq) {
    auto& settings = Settings::GetInstance();
    bool previous = settings.get_circuit_simulator_include_steinmetz_core_loss();
    settings.set_circuit_simulator_include_steinmetz_core_loss(steinmetz);
    CircuitSimulatorExporterNgspiceModel exporter;
    auto s = exporter.export_magnetic_as_subcircuit(magnetic, freq, 25.0);
    settings.set_circuit_simulator_include_steinmetz_core_loss(previous);
    return s;
}

}  // namespace

TEST_CASE("steinmetz core loss: OFF by default (no behavioural element)", "[circuit][core-losses][export][smoke-test]") {
    auto s = export_core_loss(make_inductor(30), false, 100000.0);
    CHECK(s.find("Bcloss_") == std::string::npos);
    CHECK(s.find("Behavioural GSE core loss") == std::string::npos);
}
