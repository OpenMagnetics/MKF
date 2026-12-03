#include "converter_models/KirchhoffBridge.h"

#include "KirchhoffApi.hpp"   // Kirchhoff::api — string/JSON facade only (no KH MAS types cross the boundary)

#include "support/Exceptions.h"

#include <stdexcept>

namespace OpenMagnetics {

namespace {
// KH's api returns "Exception: " + {"error":{"code","codeNumber","message","data"}} on error (never throws
// across the .so boundary; Kirchhoff src/ApiError.hpp). Re-raise MKF-side as ConverterDesignRefusedException
// with Kirchhoff's sentence as the message and its code, number and data as fields (ABT #2733).
nlohmann::json parse_or_throw(const std::string& r, const char* what) {
    const std::string prefix = "Exception: ";
    if (r.rfind("Exception", 0) != 0)
        return nlohmann::json::parse(r);
    if (r.rfind(prefix + "{", 0) != 0)
        throw std::runtime_error(std::string("Kirchhoff ") + what + " returned an error that is not its error envelope: " + r);
    nlohmann::json envelope;
    try {
        envelope = nlohmann::json::parse(r.substr(prefix.size()));
    }
    catch (const nlohmann::json::exception& e) {
        throw std::runtime_error(std::string("Kirchhoff ") + what + " returned a malformed error envelope (" + e.what() + "): " + r);
    }
    if (!envelope.contains("error") || !envelope["error"].is_object())
        throw std::runtime_error(std::string("Kirchhoff ") + what + " returned an error envelope without 'error': " + r);
    const auto& error = envelope["error"];
    if (!error.contains("code") || !error["code"].is_string() || !error.contains("codeNumber") ||
        !error["codeNumber"].is_number_integer() || !error.contains("message") || !error["message"].is_string() ||
        !error.contains("data") || !error["data"].is_object())
        throw std::runtime_error(std::string("Kirchhoff ") + what + " returned an error envelope without code, codeNumber, message and data: " + r);
    throw ConverterDesignRefusedException(error["code"].get<std::string>(), error["codeNumber"].get<int>(),
                                          error["data"].dump(),
                                          std::string("Kirchhoff ") + what + ": " + error["message"].get<std::string>());
}
}  // namespace

nlohmann::json design_converter_tas(const std::string& topology, const nlohmann::json& spec) {
    return parse_or_throw(Kirchhoff::api::design_tas(topology, spec.dump()), "design_tas");
}

Inputs design_requirements_from_tas(const nlohmann::json& tas) {
    nlohmann::json mainInputs = parse_or_throw(Kirchhoff::api::main_magnetic_inputs(tas.dump()),
                                               "main_magnetic_inputs");
    return mainInputs.get<Inputs>();
}

nlohmann::json simulate_tas(const nlohmann::json& tas, const nlohmann::json& fidelity) {
    // simulate_ngspice returns {"success":false,...} (not an "Exception" string) when it has no simulator,
    // so pass the raw JSON through rather than treating that as an error.
    return nlohmann::json::parse(Kirchhoff::api::simulate_ngspice(tas.dump(), fidelity.dump()));
}

}  // namespace OpenMagnetics
