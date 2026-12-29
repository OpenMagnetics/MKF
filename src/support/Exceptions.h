/**
 * @file Exceptions.h
 * @brief Exception hierarchy for OpenMagnetics library
 * 
 * This file defines a comprehensive exception hierarchy for the OpenMagnetics
 * library, providing structured error handling with descriptive error codes
 * and messages.
 */

#pragma once

#include <exception>
#include <string>
#include <sstream>
#include <optional>
#include <utility>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <vector>

namespace OpenMagnetics {

// Numbers in exception messages: three significant figures (all integer digits kept), not std::to_string's six
// fixed decimals. Kept here rather than taken from support/NumberFormat (format_significant / format_quantity, same
// rules): Kirchhoff compiles WaveformProcessor.cpp, which includes this header, without NumberFormat.cpp.
namespace exception_text {
inline std::string significant(double value) {
    std::ostringstream stream;
    if (!std::isfinite(value) || value == 0 || std::fabs(value) < 1e-4) {
        stream << std::setprecision(3) << value;
        return stream.str();
    }
    int exponent = static_cast<int>(std::floor(std::log10(std::fabs(value))));
    int figures = std::max(3, exponent + 1);
    double scale = std::pow(10.0, exponent + 1 - figures);
    double rounded = std::round(value / scale) * scale;
    int roundedExponent = static_cast<int>(std::floor(std::log10(std::fabs(rounded))));
    stream << std::fixed << std::setprecision(std::max(0, figures - roundedExponent - 1)) << rounded;
    std::string text = stream.str();
    if (text.find('.') != std::string::npos) {
        while (text.back() == '0') {
            text.pop_back();
        }
        if (text.back() == '.') {
            text.pop_back();
        }
    }
    return text == "-0" ? "0" : text;
}

// A value in an SI unit with the prefix that puts it in [1, 1000): (150000, "Hz") -> "150 kHz".
inline std::string quantity(double value, const std::string& unit) {
    static const std::pair<double, const char*> prefixes[] = {{1e12, "T"}, {1e9, "G"}, {1e6, "M"}, {1e3, "k"}, {1, ""},
                                                              {1e-3, "m"}, {1e-6, "u"}, {1e-9, "n"}, {1e-12, "p"}};
    if (!std::isfinite(value) || value == 0) {
        return significant(value) + " " + unit;
    }
    for (const auto& [scale, prefix] : prefixes) {
        if (std::fabs(value) >= scale * 0.9995) {
            return significant(value / scale) + " " + prefix + unit;
        }
    }
    return significant(value / 1e-12) + " p" + unit;
}
} // namespace exception_text

/**
 * @brief Error codes for OpenMagnetics exceptions
 */
enum class ErrorCode : int {
    // General errors (1-99)
    UNKNOWN_ERROR = 1,
    NOT_IMPLEMENTED = 2,
    INVALID_ARGUMENT = 3,
    
    // Core related errors (100-199)
    CORE_NOT_PROCESSED = 100,
    CORE_MATERIAL_NOT_FOUND = 101,
    CORE_SHAPE_NOT_FOUND = 102,
    CORE_INVALID_GAPPING = 103,
    CORE_INVALID_GEOMETRY = 104,
    INVALID_CORE_DATA = 105,
    INVALID_CORE_MATERIAL_DATA = 106,
    
    // Coil related errors (200-299)
    COIL_NOT_PROCESSED = 200,
    COIL_WINDING_ERROR = 201,
    COIL_INVALID_TURNS = 202,
    COIL_WIRE_NOT_FOUND = 203,
    COIL_SHORTED_TURNS = 204,
    COIL_COINCIDENT_TURNS = 205,
    COIL_FORCED_LAYERS_DO_NOT_FIT = 206,  // a section forced to N layers that even its whole winding window cannot hold (ABT #2899)
    COIL_FORCED_LAYERS_OVERLAP_SECTION = 207,  // a drawn section grown for its forced layers would overlap another section (ABT #2899)
    COIL_JUNCTION_UNNAMED = 208,  // a connection of type junction without the pinName naming its node
    COIL_JUNCTION_SINGLE_MEMBER = 209,  // a junction node joins fewer than two connections
    COIL_JUNCTION_NAMED_AS_TERMINAL = 210,  // a junction node's name is a bobbin pin's, or a non-junction connection's
    COIL_STATED_FOIL_HEIGHT_DOES_NOT_FIT = 211,  // a foil whose stated conducting height is taller than the room its section leaves it (ABT #3604)
    
    // Material related errors (300-399)
    MATERIAL_NOT_FOUND = 300,
    MATERIAL_DATA_MISSING = 301,
    MATERIAL_INVALID_PROPERTY = 302,
    MATERIAL_FREQUENCY_OUT_OF_SPAN = 303,  // f outside every fitted loss range (ABT #1456)
    MATERIAL_ABOVE_CURIE_TEMPERATURE = 304,  // loss asked of a material hotter than its Curie point (ABT #1485)
    MATERIAL_REQUESTED_LOSS_MODEL_NOT_AVAILABLE = 305,  // an explicitly requested core-loss model the material cannot run (ABT #1497)
    MATERIAL_TEMPERATURE_OUT_OF_RANGE = 306,  // mu_i(T) asked below Curie but outside the tabulated temperatures (ABT #1739)
    MATERIAL_LOSS_FACTOR_ABOVE_SMALL_SIGNAL_FLUX = 307,  // a small-signal loss factor asked at a larger flux (ABT #2006)
    
    // Calculation errors (400-499)
    CALCULATION_NAN_RESULT = 400,
    CALCULATION_DIVERGED = 401,
    CALCULATION_INVALID_INPUT = 402,
    CALCULATION_ERROR = 403,
    CALCULATION_DIVERGENCE = 404,
    HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY = 405,  // a harmonics RMS asked above every listed (main) harmonic
    
    // Input/Output errors (500-599)
    IO_FILE_NOT_FOUND = 500,
    IO_PARSE_ERROR = 501,
    IO_SCHEMA_VALIDATION_FAILED = 502,
    MISSING_DATA = 503,
    INVALID_INPUT = 504,
    MISSING_CORE_LOSS_REFERENCE_FLUX = 505,  // a circuit export of a non-square-law core loss got no operating point and no flux (ABT #2522)
    OPERATING_POINT_CURRENT_SIGN_CONVENTION = 506,  // a non-primary winding's current is written into the dot, against MAS (ABT #3527)
    
    // Gap related errors (600-699)
    GAP_NOT_PROCESSED = 600,
    GAP_INVALID_DIMENSIONS = 601,
    GAP_SHAPE_NOT_SET = 602,
    GAP_TARGET_NOT_REACHABLE = 603,  // no gap gives the target inductance: the model's L(gap) steps across it (ABT #2550)
    
    // Model errors (700-799)
    MODEL_NOT_AVAILABLE = 700,
    MODEL_INVALID_PARAMETERS = 701,
    UNSUPPORTED_CURVE_FITTING_MODE = 702,  // a circuit-export curve-fitting mode that does not exist (2 was FRACPOLE, ABT #2522)
    
    // Wire related errors (800-899)
    INVALID_WIRE_DATA = 800,
    
    // Bobbin related errors (900-999)
    INVALID_BOBBIN_DATA = 900,
    
    // Coil configuration errors (1000-1099)
    INVALID_COIL_CONFIGURATION = 1000,
    
    // Insulation related errors (1100-1199)
    INVALID_INSULATION_DATA = 1100,
    
    // Design requirements errors (1200-1299)
    INVALID_DESIGN_REQUIREMENTS = 1200,
    
    // Calculation result errors (1300-1399)
    CALCULATION_INVALID_RESULT = 1300,
    CALCULATION_TIMEOUT = 1301,
    INVALID_LOSS_DATA = 1302,
    CALCULATION_CORE_SATURATES = 1303,
    HARMONIC_SELECTION_MISMATCH = 1304,  // two winding-loss steps evaluated different harmonics (ABT #3279)

    // Converter design errors (1400-1499)
    CONVERTER_DESIGN_REFUSED = 1400  // Kirchhoff refused the converter design; its own code travels with it (ABT #2733)
};

/**
 * @brief Convert error code to string
 */
inline std::string to_string(ErrorCode code) {
    switch (code) {
        case ErrorCode::UNKNOWN_ERROR: return "UNKNOWN_ERROR";
        case ErrorCode::NOT_IMPLEMENTED: return "NOT_IMPLEMENTED";
        case ErrorCode::INVALID_ARGUMENT: return "INVALID_ARGUMENT";
        case ErrorCode::CORE_NOT_PROCESSED: return "CORE_NOT_PROCESSED";
        case ErrorCode::CORE_MATERIAL_NOT_FOUND: return "CORE_MATERIAL_NOT_FOUND";
        case ErrorCode::CORE_SHAPE_NOT_FOUND: return "CORE_SHAPE_NOT_FOUND";
        case ErrorCode::CORE_INVALID_GAPPING: return "CORE_INVALID_GAPPING";
        case ErrorCode::CORE_INVALID_GEOMETRY: return "CORE_INVALID_GEOMETRY";
        case ErrorCode::INVALID_CORE_DATA: return "INVALID_CORE_DATA";
        case ErrorCode::INVALID_CORE_MATERIAL_DATA: return "INVALID_CORE_MATERIAL_DATA";
        case ErrorCode::COIL_NOT_PROCESSED: return "COIL_NOT_PROCESSED";
        case ErrorCode::COIL_WINDING_ERROR: return "COIL_WINDING_ERROR";
        case ErrorCode::COIL_INVALID_TURNS: return "COIL_INVALID_TURNS";
        case ErrorCode::COIL_WIRE_NOT_FOUND: return "COIL_WIRE_NOT_FOUND";
        case ErrorCode::COIL_SHORTED_TURNS: return "COIL_SHORTED_TURNS";
        case ErrorCode::COIL_COINCIDENT_TURNS: return "COIL_COINCIDENT_TURNS";
        case ErrorCode::COIL_FORCED_LAYERS_DO_NOT_FIT: return "COIL_FORCED_LAYERS_DO_NOT_FIT";
        case ErrorCode::COIL_FORCED_LAYERS_OVERLAP_SECTION: return "COIL_FORCED_LAYERS_OVERLAP_SECTION";
        case ErrorCode::COIL_JUNCTION_UNNAMED: return "COIL_JUNCTION_UNNAMED";
        case ErrorCode::COIL_JUNCTION_SINGLE_MEMBER: return "COIL_JUNCTION_SINGLE_MEMBER";
        case ErrorCode::COIL_JUNCTION_NAMED_AS_TERMINAL: return "COIL_JUNCTION_NAMED_AS_TERMINAL";
        case ErrorCode::COIL_STATED_FOIL_HEIGHT_DOES_NOT_FIT: return "COIL_STATED_FOIL_HEIGHT_DOES_NOT_FIT";
        case ErrorCode::MATERIAL_NOT_FOUND: return "MATERIAL_NOT_FOUND";
        case ErrorCode::MATERIAL_DATA_MISSING: return "MATERIAL_DATA_MISSING";
        case ErrorCode::MATERIAL_INVALID_PROPERTY: return "MATERIAL_INVALID_PROPERTY";
        case ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN: return "MATERIAL_FREQUENCY_OUT_OF_SPAN";
        case ErrorCode::MATERIAL_ABOVE_CURIE_TEMPERATURE: return "MATERIAL_ABOVE_CURIE_TEMPERATURE";
        case ErrorCode::MATERIAL_REQUESTED_LOSS_MODEL_NOT_AVAILABLE: return "MATERIAL_REQUESTED_LOSS_MODEL_NOT_AVAILABLE";
        case ErrorCode::MATERIAL_LOSS_FACTOR_ABOVE_SMALL_SIGNAL_FLUX: return "MATERIAL_LOSS_FACTOR_ABOVE_SMALL_SIGNAL_FLUX";
        case ErrorCode::MATERIAL_TEMPERATURE_OUT_OF_RANGE: return "MATERIAL_TEMPERATURE_OUT_OF_RANGE";
        case ErrorCode::CALCULATION_NAN_RESULT: return "CALCULATION_NAN_RESULT";
        case ErrorCode::CALCULATION_DIVERGED: return "CALCULATION_DIVERGED";
        case ErrorCode::CALCULATION_INVALID_INPUT: return "CALCULATION_INVALID_INPUT";
        case ErrorCode::CALCULATION_ERROR: return "CALCULATION_ERROR";
        case ErrorCode::CALCULATION_DIVERGENCE: return "CALCULATION_DIVERGENCE";
        case ErrorCode::HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY: return "HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY";
        case ErrorCode::IO_FILE_NOT_FOUND: return "IO_FILE_NOT_FOUND";
        case ErrorCode::IO_PARSE_ERROR: return "IO_PARSE_ERROR";
        case ErrorCode::IO_SCHEMA_VALIDATION_FAILED: return "IO_SCHEMA_VALIDATION_FAILED";
        case ErrorCode::MISSING_DATA: return "MISSING_DATA";
        case ErrorCode::INVALID_INPUT: return "INVALID_INPUT";
        case ErrorCode::MISSING_CORE_LOSS_REFERENCE_FLUX: return "MISSING_CORE_LOSS_REFERENCE_FLUX";
        case ErrorCode::OPERATING_POINT_CURRENT_SIGN_CONVENTION: return "OPERATING_POINT_CURRENT_SIGN_CONVENTION";
        case ErrorCode::GAP_NOT_PROCESSED: return "GAP_NOT_PROCESSED";
        case ErrorCode::GAP_INVALID_DIMENSIONS: return "GAP_INVALID_DIMENSIONS";
        case ErrorCode::GAP_SHAPE_NOT_SET: return "GAP_SHAPE_NOT_SET";
        case ErrorCode::GAP_TARGET_NOT_REACHABLE: return "GAP_TARGET_NOT_REACHABLE";
        case ErrorCode::MODEL_NOT_AVAILABLE: return "MODEL_NOT_AVAILABLE";
        case ErrorCode::MODEL_INVALID_PARAMETERS: return "MODEL_INVALID_PARAMETERS";
        case ErrorCode::UNSUPPORTED_CURVE_FITTING_MODE: return "UNSUPPORTED_CURVE_FITTING_MODE";
        case ErrorCode::INVALID_WIRE_DATA: return "INVALID_WIRE_DATA";
        case ErrorCode::INVALID_BOBBIN_DATA: return "INVALID_BOBBIN_DATA";
        case ErrorCode::INVALID_COIL_CONFIGURATION: return "INVALID_COIL_CONFIGURATION";
        case ErrorCode::INVALID_INSULATION_DATA: return "INVALID_INSULATION_DATA";
        case ErrorCode::INVALID_DESIGN_REQUIREMENTS: return "INVALID_DESIGN_REQUIREMENTS";
        case ErrorCode::CALCULATION_INVALID_RESULT: return "CALCULATION_INVALID_RESULT";
        case ErrorCode::CALCULATION_TIMEOUT: return "CALCULATION_TIMEOUT";
        case ErrorCode::INVALID_LOSS_DATA: return "INVALID_LOSS_DATA";
        case ErrorCode::CALCULATION_CORE_SATURATES: return "CALCULATION_CORE_SATURATES";
        case ErrorCode::HARMONIC_SELECTION_MISMATCH: return "HARMONIC_SELECTION_MISMATCH";
        case ErrorCode::CONVERTER_DESIGN_REFUSED: return "CONVERTER_DESIGN_REFUSED";
        default: return "UNKNOWN";
    }
}

/**
 * @brief Base exception class for all OpenMagnetics exceptions
 */
class OpenMagneticsException : public std::exception {
private:
    ErrorCode _code;
    std::string _message;
    std::string _fullMessage;
    std::string _context;
    
public:
    OpenMagneticsException(ErrorCode code, const std::string& message, const std::string& context = "")
        : _code(code), _message(message), _context(context) {
        std::ostringstream oss;
        oss << "[" << to_string(code) << "] " << message;
        if (!context.empty()) {
            oss << " (Context: " << context << ")";
        }
        _fullMessage = oss.str();
    }
    
    virtual ~OpenMagneticsException() noexcept = default;
    
    const char* what() const noexcept override {
        return _fullMessage.c_str();
    }
    
    ErrorCode code() const noexcept { return _code; }
    const std::string& message() const noexcept { return _message; }
    const std::string& context() const noexcept { return _context; }
};

// ============================================================================
// Core Exceptions
// ============================================================================

class CoreException : public OpenMagneticsException {
public:
    CoreException(ErrorCode code, const std::string& message, const std::string& context = "")
        : OpenMagneticsException(code, message, context) {}
};

class CoreNotProcessedException : public CoreException {
public:
    // `where` names the calculation that needed the core (optional). The cause: the core carries only its
    // functional description (shape, material, gapping) and its geometry was never computed from it.
    explicit CoreNotProcessedException(const std::string& where = "")
        : CoreException(ErrorCode::CORE_NOT_PROCESSED,
                       "The core's geometry (dimensions, columns, winding window and effective parameters: its "
                       "processedDescription) has not been computed from its shape" + (where.empty() ? std::string() : " (" + where + ")") +
                       ". Select the core shape again so it is computed; a core built in code must be processed "
                       "(Core::process_data) before it is used") {}
};

class CoreMaterialNotFoundException : public CoreException {
public:
    explicit CoreMaterialNotFoundException(const std::string& materialName)
        : CoreException(ErrorCode::CORE_MATERIAL_NOT_FOUND,
                       "Core material '" + materialName + "' is not in the library. Choose a material from the catalogue, "
                       "or load the file that defines it") {}
};

class CoreShapeNotFoundException : public CoreException {
public:
    explicit CoreShapeNotFoundException(const std::string& shapeName)
        : CoreException(ErrorCode::CORE_SHAPE_NOT_FOUND,
                       "Core shape '" + shapeName + "' is not in the library. Choose a shape from the catalogue, or "
                       "load the file that defines it") {}
};

class InvalidGappingException : public CoreException {
public:
    explicit InvalidGappingException(const std::string& message)
        : CoreException(ErrorCode::CORE_INVALID_GAPPING, message) {}
};

// ============================================================================
// Coil Exceptions
// ============================================================================

class CoilException : public OpenMagneticsException {
public:
    CoilException(ErrorCode code, const std::string& message, const std::string& context = "")
        : OpenMagneticsException(code, message, context) {}
};

class CoilNotProcessedException : public CoilException {
public:
    // The reason (what is missing, and where) is part of the message: "The coil is not wound completely: <reason>.
    // Wind the coil again." The tag [COIL_NOT_PROCESSED] stays.
    explicit CoilNotProcessedException(const std::string& reason = "")
        : CoilException(ErrorCode::COIL_NOT_PROCESSED,
                       "The coil is not wound completely" + (reason.empty() ? std::string() : ": " + reason) +
                       (!reason.empty() && reason.back() == '.' ? "" : ".") + " Wind the coil again.") {}
};

class WireNotFoundException : public CoilException {
public:
    // The message says which wire is missing and what to do: "Wire 'X' is not in the library. ..." for a
    // name; callers with another reason pass it whole (fromReason).
    explicit WireNotFoundException(const std::string& wireName)
        : CoilException(ErrorCode::COIL_WIRE_NOT_FOUND,
                       "Wire '" + wireName + "' is not in the library. Choose a wire from the catalogue, or load the "
                       "file that defines it") {}
    struct Reason {};
    WireNotFoundException(Reason, const std::string& message)
        : CoilException(ErrorCode::COIL_WIRE_NOT_FOUND, message) {}
};

// ABT #406: two conductors whose COPPER surfaces touch are shorted turns — an electrical fault in
// the described part, not a numerical problem. It surfaced as a divergent turn-to-turn capacitance
// (ABT #395), but the infinity is merely the arithmetic that the fault happens to produce, so name
// the fault instead: a reader told "capacitance is inf" goes looking at the capacitance model,
// while a reader told "these turns are in contact" goes and fixes the wire spec, which is the
// actual defect.
class ShortedTurnsException : public CoilException {
public:
    explicit ShortedTurnsException(const std::string& message)
        : CoilException(ErrorCode::COIL_SHORTED_TURNS, message) {}
};

// ABT #2478 (Alf, 2026-11-30): two turns described at one position (a stored layout edited by hand, or
// written by a tool that stacked them) are not a layout: the ring of one passes through the other, and the
// field kernels answered with their arithmetic ("flux of a ring through itself"). Named after the fault, with
// the two turns, as ShortedTurns is.
class CoincidentTurnsException : public CoilException {
public:
    explicit CoincidentTurnsException(const std::string& message)
        : CoilException(ErrorCode::COIL_COINCIDENT_TURNS, message) {}
};

// ABT #1290 (Alf, 2026-09-20): a corner tighter than the wire's own minimum bend radius is not a
// numerical problem and not a tolerance: the layout asks the wire to do something the wire is not
// qualified to do, so the part it describes does not exist. Raised only under real winding, where
// the drawn corner is a physical claim; the ideal 2D layout is a separate contract and never
// raises it. Named after the fault rather than the symptom, for the same reason ShortedTurns is:
// a reader told "bend below the standard's mandrel" goes and looks at the former's corner radius
// or at the wire, which is where the defect is.
class UnwindableBendException : public CoilException {
public:
    explicit UnwindableBendException(const std::string& message)
        : CoilException(ErrorCode::COIL_WINDING_ERROR, message) {}
};

// ABT #3536 (Alf, 2026-12-12: "Refuse with a clear reason"): why the winder refuses a layout it could only lay by breaking a
// rule. Callers decide on this value, never on the message.
enum class WindingRefusalReason : int {
    WOUND_TOGETHER_TOO_FEW_WIRES_FOR_SECTIONS,  // windings wound together (woundWith) with fewer pairs of wires than sections
    WOUND_TOGETHER_TOO_FEW_WIRES_FOR_LAYERS,    // a section's layers are more than its pairs (a layer has no room for a pair)
    WOUND_TOGETHER_TURNS_NOT_DEALT,             // the sections and layers give a conductor of the band other than its own turns
    RETURN_TOO_FAR_ROUND                        // the returns side by side reach so far round the column that no turn can ride over them
};

// The design cannot be wound this way, whatever the window's fill: another pattern, wire or core may. A wind that meets it does
// not fit, so it returns false (only a layout asked for outside a wind throws it), with the reason in
// Coil::get_winding_refusal_reason() and the text in Coil::get_last_fit_failure().
class WindingRefusedException : public CoilException {
    WindingRefusalReason _reason;

public:
    WindingRefusedException(WindingRefusalReason reason, const std::string& message)
        : CoilException(ErrorCode::COIL_WINDING_ERROR, message), _reason(reason) {}

    WindingRefusalReason reason() const noexcept { return _reason; }
};

// ============================================================================
// Material Exceptions
// ============================================================================

class MaterialException : public OpenMagneticsException {
public:
    MaterialException(ErrorCode code, const std::string& message, const std::string& context = "")
        : OpenMagneticsException(code, message, context) {}
};

class MaterialDataMissingException : public MaterialException {
public:
    explicit MaterialDataMissingException(const std::string& materialName, const std::string& missingData = "")
        : MaterialException(ErrorCode::MATERIAL_DATA_MISSING, 
                           "Material data missing for: " + materialName +
                           (missingData.empty() ? "" : " (missing: " + missingData + ")")) {}
};

// ABT #2522 (Alf, 2026-11-26): a circuit export's core loss that is not proportional to B^2 is evaluated at the design's
// flux (its operating point) or a flux the caller passes; the export got neither. There is no default flux.
class MissingCoreLossReferenceFluxException : public MaterialException {
public:
    explicit MissingCoreLossReferenceFluxException(const std::string& materialName, const std::string& use)
        : MaterialException(ErrorCode::MISSING_CORE_LOSS_REFERENCE_FLUX,
                            "Material " + materialName + ": the circuit export's " + use +
                            " is evaluated at the design's flux; pass the operating point or a core-loss reference flux density") {}
};

/**
 * @brief A loss model was asked for a frequency outside the span its coefficients were fitted on.
 *
 * The Steinmetz ranges in MAS are fits to measured points over [minimumFrequency,
 * maximumFrequency]. Evaluating one outside that span is an extrapolation of a power law the data
 * never constrained: a 1-5 MHz fit evaluated at 100 kHz gave 2-18 % of 3C95's loss for nine MHz
 * grades (ABT #1456). Callers that sweep frequency must use get_fitted_span first; advisers drop
 * such materials through MagneticFilterLossModelFrequencySpan instead of catching this.
 */
class MaterialFrequencyOutOfSpanException : public MaterialException {
    std::string _materialName;
    double _frequency;
    double _spanMinimum;
    double _spanMaximum;
public:
    MaterialFrequencyOutOfSpanException(const std::string& materialName, const std::string& model,
                                        double frequency, double spanMinimum, double spanMaximum)
        : MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
                            "Material " + materialName + ": " + model + " loss coefficients are fitted from " +
                            exception_text::quantity(spanMinimum, "Hz") + " to " + exception_text::quantity(spanMaximum, "Hz") +
                            "; " + exception_text::quantity(frequency, "Hz") + " is " +
                            (frequency < spanMinimum ? "below" : "above") +
                            " that span and would be an extrapolation of the fit"),
          _materialName(materialName), _frequency(frequency), _spanMinimum(spanMinimum), _spanMaximum(spanMaximum) {}

    const std::string& material_name() const noexcept { return _materialName; }
    double frequency() const noexcept { return _frequency; }
    double span_minimum() const noexcept { return _spanMinimum; }
    double span_maximum() const noexcept { return _spanMaximum; }
};

/**
 * @brief Complex permeability was asked for at a frequency outside the material's tabulated range.
 *
 * The complex permeability of a material is a table of measured (or, for materials that only carry
 * a frequency-dependent initial permeability, derived) points. Outside that table there is no data:
 * holding the last point made every higher frequency read the same mu' and mu'' (stale K081 data
 * tabulated 1 Hz to 1 MHz returned its 1 MHz point at 350 MHz and put a common-mode choke's
 * resonance there). Nothing clamps.
 *
 * ComplexPermeability::get_tabulated_complex_permeability throws this outside the tabulated range
 * (the advisers and filters, which stay on the data). ComplexPermeability::get_complex_permeability
 * estimates the missing range instead (ComplexPermeabilityEstimator, ABT #1861) and throws only the
 * subclass ComplexPermeabilityEstimateUnavailableException, for the materials it cannot estimate.
 */
class ComplexPermeabilityFrequencyOutOfRangeException : public MaterialException {
    std::string _materialName;
    double _frequency;
    double _rangeMinimum;
    double _rangeMaximum;
public:
    ComplexPermeabilityFrequencyOutOfRangeException(const std::string& materialName, double frequency,
                                                    double rangeMinimum, double rangeMaximum,
                                                    const std::string& reason = "")
        : MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
                            "Material " + materialName + ": complex permeability is tabulated from " +
                            exception_text::quantity(rangeMinimum, "Hz") + " to " + exception_text::quantity(rangeMaximum, "Hz") +
                            "; " + exception_text::quantity(frequency, "Hz") + " is " +
                            (frequency < rangeMinimum ? "below" : "above") +
                            " that range and there is no data there" + (reason.empty() ? "" : "; " + reason)),
          _materialName(materialName), _frequency(frequency), _rangeMinimum(rangeMinimum), _rangeMaximum(rangeMaximum) {}

    const std::string& material_name() const noexcept { return _materialName; }
    double frequency() const noexcept { return _frequency; }
    double range_minimum() const noexcept { return _rangeMinimum; }
    double range_maximum() const noexcept { return _rangeMaximum; }
};

/**
 * @brief Complex permeability outside the tabulated range, for a material the estimator cannot cover.
 *
 * ComplexPermeability::get_complex_permeability estimates a material's missing frequency range from
 * the other materials of its class (ComplexPermeabilityEstimator, ABT #1861). It cannot for: a class
 * other than FERRITE MN_ZN / NI_ZN (powders, MgZn, a proprietary or missing composition), a material
 * whose complex permeability is derived from its initial permeability (no tabulated MAS data), a
 * class with fewer than 3 donors, and a material whose own data next to the gap cannot be matched.
 * reason() says which; the message names the material, the frequency and the tabulated range.
 */
class ComplexPermeabilityEstimateUnavailableException : public ComplexPermeabilityFrequencyOutOfRangeException {
    std::string _reason;
public:
    ComplexPermeabilityEstimateUnavailableException(const std::string& materialName, double frequency,
                                                    double rangeMinimum, double rangeMaximum, const std::string& reason)
        : ComplexPermeabilityFrequencyOutOfRangeException(materialName, frequency, rangeMinimum, rangeMaximum,
                                                          "and it cannot be estimated: " + reason),
          _reason(reason) {}

    const std::string& reason() const noexcept { return _reason; }
};

/**
 * @brief None of a requirement's frequencies lies inside the material's tabulated mu(f) range.
 *
 * A minimum-impedance requirement is judged only at the frequencies where the core material has
 * complex-permeability data; the points outside are not judged at all. When that leaves no point,
 * nothing about the requirement can be said for the part: it is not ranked, and the adviser reports
 * it with this error (MagneticAdviser::get_failed_candidates).
 */
class RequirementOutsideMaterialDataException : public MaterialException {
public:
    RequirementOutsideMaterialDataException(const std::string& materialName, const std::string& requirement,
                                            double requirementMinimum, double requirementMaximum,
                                            double rangeMinimum, double rangeMaximum,
                                            std::optional<std::pair<double, double>> measuredRange = std::nullopt)
        : MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
                            "Material " + materialName + ": complex permeability is tabulated from " +
                            exception_text::quantity(rangeMinimum, "Hz") + " to " + exception_text::quantity(rangeMaximum, "Hz") +
                            (measuredRange ? "; the part's measured impedance spans " + exception_text::quantity(measuredRange->first, "Hz") +
                                             " to " + exception_text::quantity(measuredRange->second, "Hz")
                                           : std::string()) +
                            "; no " + requirement + " frequency (" + exception_text::quantity(requirementMinimum, "Hz") +
                            " to " + exception_text::quantity(requirementMaximum, "Hz") +
                            ") lies inside " + (measuredRange ? "either range" : "that range") +
                            ", so the requirement cannot be judged on this part") {}
};

// A ferrite above its Curie point is paramagnetic: no loss model describes it, and the magnetic
// no longer works as designed (ABT #1485).
class MaterialAboveCurieTemperatureException : public MaterialException {
    std::string _materialName;
    double _temperature;
    double _curieTemperature;
public:
    MaterialAboveCurieTemperatureException(const std::string& materialName, double temperature, double curieTemperature)
        : MaterialException(ErrorCode::MATERIAL_ABOVE_CURIE_TEMPERATURE,
                            "Material " + materialName + ": core losses asked at " + exception_text::significant(temperature) +
                            " C, at or above its Curie temperature of " + exception_text::significant(curieTemperature) +
                            " C, where the material is no longer ferromagnetic"),
          _materialName(materialName), _temperature(temperature), _curieTemperature(curieTemperature) {}

    const std::string& material_name() const noexcept { return _materialName; }
    double temperature() const noexcept { return _temperature; }
    double curie_temperature() const noexcept { return _curieTemperature; }
};

// The initial permeability of a material was asked at a temperature below its Curie point but outside
// the temperatures its mu_i(T) table covers. There is no data there: the spline through the table is
// not a model of the material outside it (it ran 3C96's 180 C table to the Curie point and floored
// the result at 1). Above the Curie point the material is paramagnetic and mu_i = 1 is returned
// instead; Settings::allowMaterialDataExtrapolation turns this into an evaluation with a WARNING
// (ABT #1739).
class MaterialTemperatureOutOfRangeException : public MaterialException {
    std::string _materialName;
    double _temperature;
    double _tableMinimum;
    double _tableMaximum;
public:
    MaterialTemperatureOutOfRangeException(const std::string& materialName, double temperature,
                                           double tableMinimum, double tableMaximum,
                                           std::optional<double> curieTemperature)
        : MaterialException(ErrorCode::MATERIAL_TEMPERATURE_OUT_OF_RANGE,
                            "Material " + materialName + ": initial permeability is tabulated from " +
                            exception_text::significant(tableMinimum) + " C to " + exception_text::significant(tableMaximum) + " C" +
                            (curieTemperature ? ", Curie temperature " + exception_text::significant(curieTemperature.value()) + " C"
                                              : std::string(", no Curie temperature")) +
                            "; " + exception_text::significant(temperature) + " C is " +
                            (temperature < tableMinimum ? "below" : "above") +
                            " that table and there is no data there"),
          _materialName(materialName), _temperature(temperature), _tableMinimum(tableMinimum), _tableMaximum(tableMaximum) {}

    const std::string& material_name() const noexcept { return _materialName; }
    double temperature() const noexcept { return _temperature; }
    double table_minimum() const noexcept { return _tableMinimum; }
    double table_maximum() const noexcept { return _tableMaximum; }
};

// A caller explicitly asked for one core-loss model and the material cannot be evaluated with it
// (no data for it). Only an explicit request throws this; the default preference walks its cascade
// to the material's own model instead (ABT #1497).
// A loss factor tan(delta)/mu_i is measured at small signal (B <= 0.25 mT, IEC 60401-3). At a larger flux the
// hysteresis loss it leaves out dominates, so a loss computed from it there is not the material's loss (ABT #2006).
class LossFactorAboveSmallSignalFluxException : public MaterialException {
    std::string _materialName;
    double _magneticFluxDensityAmplitude;
    double _maximumMagneticFluxDensity;
public:
    LossFactorAboveSmallSignalFluxException(const std::string& materialName, double magneticFluxDensityAmplitude,
                                            double maximumMagneticFluxDensity)
        : MaterialException(ErrorCode::MATERIAL_LOSS_FACTOR_ABOVE_SMALL_SIGNAL_FLUX,
                            "Material " + materialName + ": its loss factor (tan(delta)/mu_i) is small-signal data, defined up to " +
                            exception_text::quantity(maximumMagneticFluxDensity, "T") + ", and the core losses were asked at a flux amplitude of " +
                            exception_text::quantity(magneticFluxDensityAmplitude, "T") + ", where it does not give the material's loss"),
          _materialName(materialName), _magneticFluxDensityAmplitude(magneticFluxDensityAmplitude),
          _maximumMagneticFluxDensity(maximumMagneticFluxDensity) {}

    const std::string& material_name() const noexcept { return _materialName; }
    double magnetic_flux_density_amplitude() const noexcept { return _magneticFluxDensityAmplitude; }
    double maximum_magnetic_flux_density() const noexcept { return _maximumMagneticFluxDensity; }
};

class RequestedCoreLossesModelNotAvailableException : public MaterialException {
    std::string _materialName;
    std::string _modelName;
    std::string _reason;
public:
    RequestedCoreLossesModelNotAvailableException(const std::string& materialName, const std::string& modelName,
                                                  const std::string& reason)
        : MaterialException(ErrorCode::MATERIAL_REQUESTED_LOSS_MODEL_NOT_AVAILABLE,
                            "Material " + materialName + ": core-loss model " + modelName +
                            " was explicitly requested but cannot be used: " + reason),
          _materialName(materialName), _modelName(modelName), _reason(reason) {}

    const std::string& material_name() const noexcept { return _materialName; }
    const std::string& model_name() const noexcept { return _modelName; }
    const std::string& reason() const noexcept { return _reason; }
};

// ============================================================================
// Calculation Exceptions
// ============================================================================

class CalculationException : public OpenMagneticsException {
public:
    CalculationException(ErrorCode code, const std::string& message, const std::string& context = "")
        : OpenMagneticsException(code, message, context) {}
};

/**
 * @brief A material's magnetisation curve ends (at 1000 times its saturation field strength) below a flux
 * density that is still under its B_sat: the curve and the saturation data contradict each other there, and
 * no field strength can be read for that flux (InitialPermeability::get_magnetomotive_force_for_flux_density,
 * ABT #1942). Seen near the Curie point, where H_sat(T) goes to zero. The loss-temperature solve turns it, at a
 * heated iterate, into that operating point's NoThermalOperatingPointException (Alf, 2026-10-19).
 */
class MagnetisationCurveExhaustedException : public CalculationException {
public:
    explicit MagnetisationCurveExhaustedException(const std::string& message)
        : CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, message) {}
};

/**
 * @brief A material's permeability model gives a relative permeability below the vacuum's 1 at conditions where
 * that is not the saturated state (InitialPermeability::get_initial_permeability): the model, or its frequency or
 * temperature dependence, is outside its valid range there. permeability() is the value the model gave, so a
 * caller judging the material data (MaterialValidator) can report it as the impossible value it is.
 */
class PermeabilityBelowVacuumException : public CalculationException {
    double _permeability;
public:
    PermeabilityBelowVacuumException(const std::string& message, double permeability)
        : CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, message), _permeability(permeability) {}

    double permeability() const noexcept { return _permeability; }
};

// Two steps of one winding-loss calculation evaluated different harmonics (ABT #3279): every step (the parallel-current
// split and its bands of width cells, the field step's inducing and induced meshes, the skin and proximity models) takes
// its harmonic frequencies from get_winding_loss_harmonic_frequencies, so this is an internal invariant broken, never a property of the
// design. Thrown where a step would otherwise read a harmonic that is not there.
class HarmonicSelectionMismatchException : public CalculationException {
public:
    explicit HarmonicSelectionMismatchException(const std::string& message)
        : CalculationException(ErrorCode::HARMONIC_SELECTION_MISMATCH, message) {}
};

class NaNResultException : public CalculationException {
public:
    explicit NaNResultException(const std::string& calculationName)
        : CalculationException(ErrorCode::CALCULATION_NAN_RESULT, 
                              calculationName + " produced NaN result", calculationName) {}
};

class InvalidInputException : public CalculationException {
public:
    explicit InvalidInputException(const std::string& message)
        : CalculationException(ErrorCode::CALCULATION_INVALID_INPUT, message) {}
    
    InvalidInputException(ErrorCode code, const std::string& message)
        : CalculationException(code, message) {}
};

// The operating conditions given with the inputs (their cooling, for instance a heatsink without its
// interfaceThermalResistance) cannot be used as given. Unlike an InvalidInputException about one magnetic,
// no candidate changes this: an adviser stops on it with this message instead of culling every candidate
// as infeasible and returning nothing (ABT #2376).
class InvalidOperatingConditionsException : public InvalidInputException {
public:
    InvalidOperatingConditionsException(ErrorCode code, const std::string& message)
        : InvalidInputException(code, message) {}
};

// An operating point breaks the MAS current-sign convention (MAS docs/inputs.md: a primary-side winding's current is
// positive into the dot, every other winding's positive out of it): Faraday's law on the reference winding's voltage is
// met by reading windingIndices' currents INTO the dot, not by the MAS reading (CurrentSignConvention::check, ABT #3527).
// No candidate changes this, so an adviser stops on it. A caller decides on the code and the indices, never the text.
// operating_point_index() is empty where the operating point was handed in alone (a field or loss call); a caller that
// knows the index attaches it with with_operating_point_index.
class CurrentSignConventionException : public InvalidOperatingConditionsException {
  public:
    struct Details {
        std::vector<size_t> windingIndices;           // the windings read into the dot by the consistent reading
        std::vector<std::string> windingNames;        // their names, same order
        std::optional<size_t> operatingPointIndex;
        std::optional<std::string> operatingPointName;
        double magnetizingInductance;                 // H, the design's, the residuals were taken with
        double residualMasReading;                    // A rms, referred to the reference winding
        double residualIntoDotReading;                // A rms
        double residualRatio;                         // residualMasReading / residualIntoDotReading
    };
    explicit CurrentSignConventionException(Details details)
        : InvalidOperatingConditionsException(ErrorCode::OPERATING_POINT_CURRENT_SIGN_CONVENTION, build_message(details)), _details(std::move(details)) {}

    // The first offending winding (windingIndices is never empty).
    size_t winding_index() const noexcept { return _details.windingIndices.front(); }
    const std::vector<size_t>& winding_indices() const noexcept { return _details.windingIndices; }
    std::optional<size_t> operating_point_index() const noexcept { return _details.operatingPointIndex; }
    const Details& details() const noexcept { return _details; }
    CurrentSignConventionException with_operating_point_index(size_t operatingPointIndex) const {
        Details details = _details;
        details.operatingPointIndex = operatingPointIndex;
        return CurrentSignConventionException(std::move(details));
    }

  private:
    Details _details;
    static std::string build_message(const Details& details) {
        std::string operatingPoint = details.operatingPointIndex ? "Operating point " + std::to_string(details.operatingPointIndex.value() + 1)
                                                                 : std::string("The operating point");
        if (details.operatingPointName && !details.operatingPointName->empty()) {
            operatingPoint += " ('" + details.operatingPointName.value() + "')";
        }
        std::string windings;
        for (size_t i = 0; i < details.windingIndices.size(); ++i) {
            if (i > 0) {
                windings += i + 1 == details.windingIndices.size() ? " and " : ", ";
            }
            windings += "winding " + std::to_string(details.windingIndices[i] + 1);
            if (i < details.windingNames.size() && !details.windingNames[i].empty()) {
                windings += " ('" + details.windingNames[i] + "')";
            }
        }
        const bool several = details.windingIndices.size() > 1;
        return operatingPoint + " gives the current of " + windings + " flowing into the dot. MAS defines a primary-side winding's current "
               "as positive into its dot and every other winding's as positive out of its dot. Read that way, these currents do not match "
               "the magnetizing current the primary voltage implies with the design's magnetizing inductance (" +
               exception_text::quantity(details.magnetizingInductance, "H") + "): they leave " +
               exception_text::quantity(details.residualMasReading, "A") + " rms of it unexplained, against " +
               exception_text::quantity(details.residualIntoDotReading, "A") + " rms when read into the dot. Negate the current waveform" +
               (several ? "s of these windings" : " of this winding") + " (the sign of every sample).";
    }
};


// The core saturates at the given operating point: a physics verdict on the design (this material,
// turn count, gap and core cannot carry that flux), not malformed input and not a failed calculation.
// An adviser rejects the candidate on exactly this exception; every other one still stops the run
// (ABT #1534, #1740). The message names the operating point and the flux against B_sat.
class SaturationException : public CalculationException {
    std::optional<int64_t> _numberTurns;
public:
    explicit SaturationException(const std::string& message)
        : CalculationException(ErrorCode::CALCULATION_CORE_SATURATES, message) {}
    // The turns-from-inductance solve refuses at a definite turn count. It carries that count so a caller
    // that can re-gap from it (the core adviser's seeding, ABT #1875) reads it here, never from the text.
    SaturationException(const std::string& message, int64_t numberTurns)
        : CalculationException(ErrorCode::CALCULATION_CORE_SATURATES, message), _numberTurns(numberTurns) {}

    // The turn count the refused solution had; empty when the refusal is not about one turn count.
    std::optional<int64_t> number_turns() const noexcept { return _numberTurns; }
};

// The thermal network's fixed point did not converge within its iteration limit (Temperature::
// calculateTemperatures with requireConvergence): the losses it was given have no steady temperature on
// that network. Its own type so the loss <-> temperature solve can tell it from every other calculation
// error (ABT #1876): inside that solve it means the operating point has no thermal operating point.
class ThermalNetworkNotConvergedException : public CalculationException {
public:
    explicit ThermalNetworkNotConvergedException(const std::string& message)
        : CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, message) {}
};

// A requirement point outside the material's mu(f) range is judged on the part's own measured
// common-mode |Z| (datasheet impedancePoints). This says why that measured curve cannot be read:
// a point with a non-positive or non-finite frequency or magnitude, two values at one frequency,
// or more than one zero-bias curve to choose from. Malformed data, never a reason to guess.
class InvalidDatasheetImpedanceException : public InvalidInputException {
public:
    InvalidDatasheetImpedanceException(const std::string& reference, const std::string& reason)
        : InvalidInputException(ErrorCode::INVALID_INPUT,
                                "Magnetic " + reference + ": datasheet commonModeChoke impedancePoints cannot be used: " + reason) {}
};

// ============================================================================
// Gap Exceptions
// ============================================================================

class GapException : public OpenMagneticsException {
public:
    GapException(ErrorCode code, const std::string& message, const std::string& context = "")
        : OpenMagneticsException(code, message, context) {}
    
    explicit GapException(const std::string& message)
        : OpenMagneticsException(ErrorCode::GAP_INVALID_DIMENSIONS, message, "") {}
};

// ABT #2550: no gap of this core gives the target inductance within the solve's tolerance, because the inductance
// model's L(gap) steps across the target (its DC-bias solve has two operating points there). A verdict on this
// (core, turns, target), not an invalid input: callers switch on GAP_TARGET_NOT_REACHABLE; the message carries the
// gap and the inductances on both sides of the step for people.
class GapTargetNotReachableException : public GapException {
public:
    explicit GapTargetNotReachableException(const std::string& message)
        : GapException(ErrorCode::GAP_TARGET_NOT_REACHABLE, message) {}
};

class GapNotProcessedException : public GapException {
public:
    explicit GapNotProcessedException(const std::string& missingField)
        : GapException(ErrorCode::GAP_NOT_PROCESSED, 
                      "Gap " + missingField + " is not set") {}
};

// ============================================================================
// I/O Exceptions
// ============================================================================

class IOException : public OpenMagneticsException {
public:
    IOException(ErrorCode code, const std::string& message, const std::string& context = "")
        : OpenMagneticsException(code, message, context) {}
};

class FileNotFoundException : public IOException {
public:
    explicit FileNotFoundException(const std::string& filePath)
        : IOException(ErrorCode::IO_FILE_NOT_FOUND, 
                     "File not found: " + filePath, filePath) {}
};

class ParseException : public IOException {
public:
    explicit ParseException(const std::string& message, const std::string& filePath = "")
        : IOException(ErrorCode::IO_PARSE_ERROR, message, filePath) {}
};

// ============================================================================
// Model Exceptions  
// ============================================================================

class ModelException : public OpenMagneticsException {
public:
    ModelException(ErrorCode code, const std::string& message, const std::string& context = "")
        : OpenMagneticsException(code, message, context) {}
};

class ModelNotAvailableException : public ModelException {
public:
    explicit ModelNotAvailableException(const std::string& modelName, const std::string& materialName = "")
        : ModelException(ErrorCode::MODEL_NOT_AVAILABLE, 
                        "Model '" + modelName + "' not available" + 
                        (materialName.empty() ? "" : " for material: " + materialName)) {}
};

// ============================================================================
// Converter design (Kirchhoff) Exceptions
// ============================================================================

/**
 * @brief Kirchhoff refused a converter design. Kirchhoff's string API returns every refusal as
 * "Exception: " + {"error":{"code","codeNumber","message","data"}} (Kirchhoff src/ApiError.hpp); the bridge
 * turns that into this exception: the message is Kirchhoff's sentence, and Kirchhoff's code, its number and
 * its data (JSON text) travel as fields, so a caller decides on the code, never on the text (ABT #2733).
 */
class ConverterDesignRefusedException : public OpenMagneticsException {
public:
    ConverterDesignRefusedException(const std::string& kirchhoffCode, int kirchhoffCodeNumber,
                                    const std::string& kirchhoffData, const std::string& message)
        : OpenMagneticsException(ErrorCode::CONVERTER_DESIGN_REFUSED, message),
          _kirchhoffCode(kirchhoffCode), _kirchhoffCodeNumber(kirchhoffCodeNumber), _kirchhoffData(kirchhoffData) {}

    const std::string& kirchhoff_code() const noexcept { return _kirchhoffCode; }
    int kirchhoff_code_number() const noexcept { return _kirchhoffCodeNumber; }
    const std::string& kirchhoff_data() const noexcept { return _kirchhoffData; }

private:
    std::string _kirchhoffCode;
    int _kirchhoffCodeNumber;
    std::string _kirchhoffData;
};

// ============================================================================
// Not Implemented Exception
// ============================================================================

class NotImplementedException : public OpenMagneticsException {
public:
    explicit NotImplementedException(const std::string& feature)
        : OpenMagneticsException(ErrorCode::NOT_IMPLEMENTED, 
                                feature + " is not implemented yet") {}
};

} // namespace OpenMagnetics
