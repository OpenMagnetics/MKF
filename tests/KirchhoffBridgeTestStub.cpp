// Test-only stand-in for KirchhoffBridge.cpp in a build with MKF_USE_KIRCHHOFF=OFF.
//
// The library leaves KirchhoffBridge.cpp out when Kirchhoff is off, but the coil-adviser tests call
// its functions, so MKF_tests would not link. Each function here throws, so a test that needs
// Kirchhoff fails with this message and every other test in the binary still runs. CMakeLists.txt
// compiles this file only when Kirchhoff is off.
#include "converter_models/KirchhoffBridge.h"

#include <stdexcept>

namespace OpenMagnetics {

namespace {
constexpr const char* kNoKirchhoff = "Kirchhoff is not linked in this build";
}  // namespace

nlohmann::json design_converter_tas(const std::string& /*topology*/, const nlohmann::json& /*spec*/) {
    throw std::runtime_error(kNoKirchhoff);
}

Inputs design_requirements_from_tas(const nlohmann::json& /*tas*/) {
    throw std::runtime_error(kNoKirchhoff);
}

nlohmann::json simulate_tas(const nlohmann::json& /*tas*/, const nlohmann::json& /*fidelity*/) {
    throw std::runtime_error(kNoKirchhoff);
}

}  // namespace OpenMagnetics
