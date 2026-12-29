#include "constructive_models/MasMigration.h"
#include "support/SplineFit.h"
#include "support/MasAccess.h"
#include "constructive_models/CorePiece.h"
#include "physical_models/CoreLosses.h"
#include "support/NumberFormat.h"
#include <algorithm>
#include "physical_models/Resistivity.h"
#include "physical_models/InitialPermeability.h"
#include "physical_models/AmplitudePermeability.h"
#include "physical_models/ComplexPermeability.h"

#include "processors/Inputs.h"
#include "processors/WaveformProcessor.h"
#include "processors/CircuitSimulatorInterface.h"
#include "physical_models/Reluctance.h"
#include "physical_models/MagneticField.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/CoreMagneticFluxDensity.h"
#include "support/Exceptions.h"
#include "support/Logger.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <mutex>
#include <set>
#include <span>
#include <cfloat>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include "spline.h"
#include <numbers>
#include <sstream>
#include <streambuf>
#include <string>
#include <vector>
// levmar.h removed - using Eigen LevenbergMarquardt

#include <magic_enum.hpp>
#include <cmrc/cmrc.hpp>
CMRC_DECLARE(coreLossesData);

namespace OpenMagnetics {

thread_local std::map<std::string, std::function<double(double)>> lossFactorInterps;

namespace {

// Duration of segment i of a piecewise-linear flux density waveform, for the core-loss models
// that integrate a function of dB/dt over the period (iGSE, ciGSE, Albach, MSE, NSE, Roshen).
// MAS waveforms mark an instant with two samples at the same time (a rectangular voltage's
// edge is {.., (t, V1), (t, V2), ..}), so zero-length segments are part of the format:
//   - dt == 0 and dB == 0: a repeated sample. The segment has no length and the integrand is
//     finite on it, so it contributes exactly nothing; returned as 0 for the caller to skip.
//     Evaluating it instead gave (0/0)^alpha * 0 = NaN, which then passed every `< 0` guard.
//   - dt == 0 and dB != 0: a step in the FLUX. That takes infinite volts per turn
//     (v = N Ae dB/dt), no real magnetic carries one, and every dB/dt loss integral diverges
//     on it (|dB/dt|^alpha dt with alpha > 1 grows without bound as dt -> 0). The input is
//     wrong -- typically a winding current that commutates to another winding (a flyback
//     primary) taken as the magnetizing current -- so say so rather than return inf * 0 = NaN.
//   - dt < 0: time runs backwards; not a waveform.
double flux_density_segment_duration(const std::vector<double>& magneticFluxDensityData,
                                     const std::vector<double>& magneticFluxDensityTime,
                                     size_t index,
                                     const std::string& modelName) {
    if (index + 1 >= magneticFluxDensityData.size() || index + 1 >= magneticFluxDensityTime.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            modelName + " core losses: flux density waveform has " + std::to_string(magneticFluxDensityData.size()) +
            " samples and " + std::to_string(magneticFluxDensityTime.size()) + " time points; segment " +
            std::to_string(index) + " does not exist");
    }
    double timeDifference = magneticFluxDensityTime[index + 1] - magneticFluxDensityTime[index];
    double fluxDensityDifference = magneticFluxDensityData[index + 1] - magneticFluxDensityData[index];
    if (timeDifference > 0) {
        return timeDifference;
    }
    if (timeDifference == 0) {
        if (fluxDensityDifference == 0) {
            return 0;
        }
        std::ostringstream message;
        message << modelName << " core losses: the flux density waveform steps by " << fluxDensityDifference
                << " T in zero time at t = " << magneticFluxDensityTime[index]
                << " s. A flux step needs infinite volts per turn and makes the dB/dt loss integral diverge; "
                   "the flux-driving (magnetizing) current must be continuous";
        throw InvalidInputException(ErrorCode::INVALID_INPUT, message.str());
    }
    std::ostringstream message;
    message << modelName << " core losses: the flux density waveform's time runs backwards at sample " << index
            << " (t = " << magneticFluxDensityTime[index] << " s, then " << magneticFluxDensityTime[index + 1] << " s)";
    throw InvalidInputException(ErrorCode::INVALID_INPUT, message.str());
}

} // namespace

// The models a material's loss data supports, read from the material in place (CoreLossesModel::get_methods
// copied the material twice and each of its loss tables once per call, once per switching cycle of a line-cycle record).
static std::vector<CoreLossesModels> core_losses_methods_of(const CoreMaterial& materialData) {
    std::vector<CoreLossesModels> models;
    {
        std::vector<VolumetricCoreLossesMethodType> methods;
        const auto& volumetricLossesMethodsVariants = materialData.get_volumetric_losses();
        for (auto& volumetricLossesMethodVariant : volumetricLossesMethodsVariants) {
            const auto& volumetricLossesMethods = volumetricLossesMethodVariant.second;
            for (auto& volumetricLossesMethod : volumetricLossesMethods) {
                if (std::holds_alternative<CoreLossesMethodData>(volumetricLossesMethod)) {
                    const auto& methodData = std::get<CoreLossesMethodData>(volumetricLossesMethod);
                    methods.push_back(methodData.get_method());
                }
            }
        }

        if (std::count(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::STEINMETZ)) {
            models.push_back(CoreLossesModels::STEINMETZ);
            models.push_back(CoreLossesModels::IGSE);
            models.push_back(CoreLossesModels::CIGSE);
            models.push_back(CoreLossesModels::BARG);
            models.push_back(CoreLossesModels::ALBACH);
            models.push_back(CoreLossesModels::MSE);
        }
        if (std::count(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::ROSHEN)) {
            models.push_back(CoreLossesModels::ROSHEN);
        }
        if (std::count(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::MAGNETICS) || std::count(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::MICROMETALS) || std::count(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::POCO) || std::count(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::TDG)) {
            models.push_back(CoreLossesModels::PROPRIETARY);
        }
        if (std::count(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::LOSS_FACTOR)) {
            models.push_back(CoreLossesModels::LOSS_FACTOR);
            // ABT #2006: the loss factor plus the hysteresis of the material's major loop.
            models.push_back(CoreLossesModels::LOSS_FACTOR_HYSTERESIS);
        }
    }

    const auto massLosses = materialData.get_mass_losses();
    if (massLosses) {
        std::vector<MassCoreLossesMethodType> methods;
        const auto& massLossesMethodsVariants = massLosses.value();
        for (auto& massLossesMethodVariant : massLossesMethodsVariants) {
            const auto& massLossesMethods = massLossesMethodVariant.second;
            for (auto& massLossesMethod : massLossesMethods) {
                if (std::holds_alternative<MagnetecCoreLossesMethodData>(massLossesMethod)) {
                    const auto& methodData = std::get<MagnetecCoreLossesMethodData>(massLossesMethod);
                    methods.push_back(methodData.get_method());
                }
            }
        }

        if (std::count(methods.begin(), methods.end(), MassCoreLossesMethodType::MAGNETEC)) {
            models.push_back(CoreLossesModels::PROPRIETARY);
        }
    }

    return models;
}

std::vector<CoreLossesModels> CoreLossesModel::get_methods(CoreMaterialDataOrNameUnion material) {
    // If the material is a string, we have to load its data from the database, unless it is dummy (in order to
    // avoid long loading operatings)
    if (std::holds_alternative<std::string>(material) && std::get<std::string>(material) != "dummy") {
        return core_losses_methods_of(find_core_material_by_name(std::get<std::string>(material)));
    }
    return core_losses_methods_of(std::get<CoreMaterial>(material));
}

// What each model needs in the material's MAS data, for the message of an explicit request the
// material cannot satisfy (ABT #1497). Mirrors CoreLossesModel::get_methods.
static std::string required_loss_data(CoreLossesModels model) {
    switch (model) {
        case CoreLossesModels::STEINMETZ:
        case CoreLossesModels::IGSE:
        case CoreLossesModels::CIGSE:
        case CoreLossesModels::BARG:
        case CoreLossesModels::ALBACH:
        case CoreLossesModels::MSE:
        case CoreLossesModels::NSE:
            return "Steinmetz coefficients (a 'steinmetz' volumetricLosses method)";
        case CoreLossesModels::ROSHEN:
            return "Roshen data (a 'roshen' volumetricLosses method)";
        case CoreLossesModels::PROPRIETARY:
            return "a manufacturer loss model (a 'magnetics', 'micrometals', 'poco' or 'tdg' volumetricLosses method, or 'magnetec' massLosses)";
        case CoreLossesModels::LOSS_FACTOR:
            return "loss-factor data (a 'lossFactor' volumetricLosses method)";
        case CoreLossesModels::LOSS_FACTOR_HYSTERESIS:
            return "loss-factor data (a 'lossFactor' volumetricLosses method) and a major loop (coercive force and remanence, the material's own or its class's)";
    }
    throw InvalidInputException(ErrorCode::INVALID_ARGUMENT,
        "Unknown core-loss model " + std::to_string(static_cast<int>(model)));
}

bool CoreLosses::can_run_requested_model(CoreLossesModels model, const std::vector<CoreLossesModels>& availableMethodsForMaterial) {
    if (std::find(availableMethodsForMaterial.begin(), availableMethodsForMaterial.end(), model) != availableMethodsForMaterial.end()) {
        return true;
    }
    // NSE reads the same Steinmetz coefficients as the rest of the family (CoreLossesNSEModel derives
    // from the Steinmetz model), but get_methods does not list it, so it is judged here.
    return model == CoreLossesModels::NSE &&
           std::find(availableMethodsForMaterial.begin(), availableMethodsForMaterial.end(), CoreLossesModels::STEINMETZ) != availableMethodsForMaterial.end();
}

static void throw_if_requested_model_not_available(CoreLossesModels model, const std::string& materialName,
                                                   const std::vector<CoreLossesModels>& availableMethodsForMaterial) {
    if (CoreLosses::can_run_requested_model(model, availableMethodsForMaterial)) {
        return;
    }
    std::string reason = std::string(magic_enum::enum_name(model)) + " needs " + required_loss_data(model) + ", which the material does not carry; ";
    if (availableMethodsForMaterial.empty()) {
        reason += "the material carries no core-loss data any model can evaluate";
    }
    else {
        reason += "its data supports only ";
        for (size_t index = 0; index < availableMethodsForMaterial.size(); ++index) {
            reason += (index ? ", " : "") + std::string(magic_enum::enum_name(availableMethodsForMaterial[index]));
        }
    }
    throw RequestedCoreLossesModelNotAvailableException(materialName, std::string(magic_enum::enum_name(model)), reason);
}

void CoreLosses::throw_if_requested_model_not_available(CoreLossesModels model, const CoreMaterial& material) {
    OpenMagnetics::throw_if_requested_model_not_available(model, material.get_name(), core_losses_methods_of(material));
}

std::shared_ptr<CoreLossesModel> CoreLosses::get_core_losses_model(const CoreMaterial& material, const OperatingPointExcitation& excitation) {
    // The models are chosen from the loss methods of the material passed, not from a library entry of
    // the same name: a user's material, or a renamed copy, is priced by its own data (ABT #1911).
    auto availableMethodsForMaterial = core_losses_methods_of(material);
    if (_requestedCoreLossesModel) {
        return select_core_losses_model(material.get_name(), availableMethodsForMaterial);
    }
    std::shared_ptr<CoreLossesModel> firstSupported = nullptr;
    for (auto& [modelName, coreLossesModel] : _coreLossesModels) {
        if (std::find(availableMethodsForMaterial.begin(), availableMethodsForMaterial.end(), modelName) == availableMethodsForMaterial.end()) {
            continue;
        }
        if (!coreLossesModel->not_valid_at(material, excitation)) {
            return coreLossesModel;
        }
        if (!firstSupported) {
            firstSupported = coreLossesModel;
        }
    }
    if (firstSupported) {
        return firstSupported;
    }
    return select_core_losses_model(material.get_name(), availableMethodsForMaterial);
}

std::shared_ptr<CoreLossesModel> CoreLosses::get_core_losses_model(std::string materialName) {
    return select_core_losses_model(materialName, CoreLossesModel::get_methods(materialName));
}

std::shared_ptr<CoreLossesModel> CoreLosses::get_core_losses_model(const CoreMaterial& material) {
    return select_core_losses_model(material.get_name(), core_losses_methods_of(material));
}

std::shared_ptr<CoreLossesModel> CoreLosses::select_core_losses_model(const std::string& materialName, const std::vector<CoreLossesModels>& availableMethodsForMaterial) {
    std::shared_ptr<CoreLossesModel> coreLossesModelForMaterial = nullptr;

    // An explicit request is not a preference: run exactly that model or say why not (ABT #1497).
    if (_requestedCoreLossesModel) {
        OpenMagnetics::throw_if_requested_model_not_available(_requestedCoreLossesModel->first, materialName, availableMethodsForMaterial);
        return _requestedCoreLossesModel->second;
    }
    for (auto& [modelName, coreLossesModel] : _coreLossesModels) {
        if (std::find(availableMethodsForMaterial.begin(), availableMethodsForMaterial.end(), modelName) != availableMethodsForMaterial.end()) {
            coreLossesModelForMaterial = coreLossesModel;
            break;
        }
    }
    if (coreLossesModelForMaterial == nullptr) {
        throw ModelNotAvailableException("No model found for material: " + materialName);
    }

    return coreLossesModelForMaterial;
}


// Above its Curie point a ferrite is paramagnetic: every loss model here describes the
// ferromagnetic material, so a loss asked there is not a small number, it is no number (ABT #1485).
// A material that carries no Curie temperature cannot be checked; it is evaluated as before.
static void throw_if_above_curie_temperature(const CoreMaterial& coreMaterial, double temperature) {
    auto curieTemperature = coreMaterial.get_curie_temperature();
    if (curieTemperature && temperature >= curieTemperature.value()) {
        MaterialAboveCurieTemperatureException aboveCurie(coreMaterial.get_name(), temperature, curieTemperature.value());
        // Settings::allowMaterialDataExtrapolation (explicit opt-in): evaluate the ferromagnetic loss
        // model there anyway, with a WARNING naming the material and the Curie point, and the temperature as detail.
        if (material_data_extrapolation_allowed(
                "Material " + coreMaterial.get_name() + ": core losses at or above its Curie temperature of " +
                    format_significant(curieTemperature.value()) + " C are computed with its ferromagnetic loss model, "
                    "which no longer describes the material there",
                {MaterialDataAskedQuantity::TEMPERATURE, temperature, ""})) {
            return;
        }
        throw aboveCurie;
    }
}

// The DC-bias core-loss factor (Alf, 2026-11-21, ABT #2208/#2467): F = mu(0)/mu(H_dc) multiplying the WHOLE loss
// of every model, the exponent n = 1 (MagNet scoring, notes/abt-2208: n = 1 on the whole loss 0.163 median
// |ln(model/measured)| against 0.171 for n = 3 on hysteresis and 0.210 for F = 1). It replaces the DPLE of
// Muehlethaler et al. (APEC 2025), which read mu(H_dc) from permeability.initial with H_dc = B_dc/(mu0 mu_i), and
// Roshen's former exemption from it (ABT #118: nothing in the Roshen path consumes the DC offset).
namespace {

// The law mu/mu(0) = 1 / (1 + (b/b0)^c)^k, b = |B_dc| / B_sat(T), for a MnZn ferrite that has no DC-bias curve.
struct DcBiasPermeabilityLaw {
    const char* maker;
    double b0;
    double c;
    double k;
};

// Fitted on the MnZn mu(H_dc) curves the makers publish in their own datasheets (manufacturer datasheet curves
// only; nothing fitted to measurements), 25 C, least squares in mu/mu0 with every grade weighted equally, points
// with mu/mu0 >= 0.3, bounds b0 [1e-3, 10], c [0.5, 40], k [0.05, 20]. B is the datasheet's own B-H loop midline
// at each H (TDK N48/N49/N51/N87: the multi-curve Ampere solve of TDK's gapped-core figures), B_sat the MAS value
// at 25 C. Source: notes/abt-2208/universal/REPORT.md section 7 (per_maker.py, per_maker.json), ABT #2208.
// A per-maker law needs curves of at least two grades of that maker. Fair-Rite and Magnetics end on the k bound:
// widening it moves the optimum to b0 ~ 5, k ~ 1e3 (the stretched-exponential limit of the same form) for at most
// 2 % lower rms, so the bounded constants are kept, as for the universal fit.
constexpr std::array<DcBiasPermeabilityLaw, 5> dcBiasPermeabilityMakerLaws{{
    {"DMEGC", 0.4392, 7.681, 0.1776},       // DMR44, DMR95
    {"Fair-Rite", 1.778, 4.417, 20.0},      // 77, 78, 79, 98
    {"Ferroxcube", 0.6183, 4.629, 0.6249},  // 3C90, 3C91, 3C94, 3C96, 3C98, 3E6, 3F3
    {"Magnetics", 1.627, 4.165, 20.0},      // F, P, R
    {"TDK", 0.2188, 4.582, 0.1634},         // N30, N48, N49, N51, N87, T35, T37, T38
}};
// All 25 MnZn grades of those makers and TDG TD3 together: REPORT.md "Bottom line" (fit.py).
constexpr DcBiasPermeabilityLaw dcBiasPermeabilityUniversalLaw{"", 0.670, 2.32, 0.831};

// Below this |B_dc| an excitation is unbiased (the threshold the Roshen loop shares, get_dynamic_bh_loop).
constexpr double unbiasedMagneticFluxDensityLimit = 1e-6;
// The factor is held to [1, 10]: a bias does not lower the losses, and 10 bounds a curve read near its end.
constexpr double minimumDcBiasFactor = 1.0;
constexpr double maximumDcBiasFactor = 10.0;

// One mu(H_dc) curve of a material at one temperature (none when its points state none): (H, mu), H ascending.
struct DcBiasPermeabilityCurve {
    std::optional<double> temperature;
    std::vector<std::pair<double, double>> points;
};

// The curves of one permeability field (reversible or incremental) of `material`: its points that carry
// magneticFieldDcBias, one curve per temperature. Empty when the field has none. Throws for malformed data.
std::vector<DcBiasPermeabilityCurve> get_dc_bias_permeability_curves(const CoreMaterial& material, const std::optional<Permeability>& data,
                                                                     const std::string& field) {
    std::vector<DcBiasPermeabilityCurve> curves;
    if (!data) {
        return curves;
    }
    // The points are read in place (a single point is a one-element span), not copied.
    const PermeabilityPoint* firstPoint;
    size_t numberPoints;
    if (std::holds_alternative<PermeabilityPoint>(data.value())) {
        firstPoint = &std::get<PermeabilityPoint>(data.value());
        numberPoints = 1;
    }
    else {
        const auto& pointList = std::get<std::vector<PermeabilityPoint>>(data.value());
        firstPoint = pointList.data();
        numberPoints = pointList.size();
    }
    std::span<const PermeabilityPoint> points(firstPoint, numberPoints);
    auto malformed = [&](const std::string& what) {
        return MaterialException(ErrorCode::MATERIAL_INVALID_PROPERTY,
            "Material " + material.get_name() + ": its " + field + " permeability versus DC field strength " + what +
            ", so the DC-bias factor of its core losses cannot be read from it", material.get_name());
    };
    std::map<double, std::vector<std::pair<double, double>>> byTemperature;
    std::vector<std::pair<double, double>> withoutTemperature;
    std::set<std::string> frequencies;
    // Frequencies are told apart by their formatted text, as before; each distinct raw value is formatted once.
    std::set<double> formattedFrequencies;
    bool pointWithoutFrequency = false;
    for (const auto& point : points) {
        if (!point.get_magnetic_field_dc_bias()) {
            continue;
        }
        double fieldStrength = point.get_magnetic_field_dc_bias().value();
        double permeability = point.get_value();
        if (!std::isfinite(fieldStrength) || fieldStrength < 0 || !std::isfinite(permeability) || !(permeability > 0)) {
            throw malformed("has a point of " + format_significant(permeability) + " at " + format_significant(fieldStrength) + " A/m");
        }
        if (point.get_frequency()) {
            if (formattedFrequencies.insert(point.get_frequency().value()).second) {
                frequencies.insert(format_significant(point.get_frequency().value()));
            }
        }
        else if (!pointWithoutFrequency) {
            pointWithoutFrequency = true;
            frequencies.insert(std::string("none"));
        }
        if (point.get_temperature()) {
            byTemperature[point.get_temperature().value()].emplace_back(fieldStrength, permeability);
        }
        else {
            withoutTemperature.emplace_back(fieldStrength, permeability);
        }
    }
    if (!byTemperature.empty() && !withoutTemperature.empty()) {
        throw malformed("states a temperature on some points and none on others");
    }
    if (frequencies.size() > 1) {
        throw malformed("mixes points measured at " + std::to_string(frequencies.size()) + " frequencies");
    }
    auto addCurve = [&](std::optional<double> temperature, std::vector<std::pair<double, double>> curvePoints) {
        if (curvePoints.empty()) {
            return;
        }
        std::sort(curvePoints.begin(), curvePoints.end());
        std::string where = temperature ? " at " + format_significant(temperature.value()) + " C" : "";
        if (curvePoints.size() < 2) {
            throw malformed("has a single point" + where);
        }
        for (size_t index = 1; index < curvePoints.size(); ++index) {
            if (curvePoints[index].first == curvePoints[index - 1].first) {
                throw malformed("gives two values at " + format_significant(curvePoints[index].first) + " A/m" + where);
            }
        }
        curves.push_back({temperature, std::move(curvePoints)});
    };
    for (auto& [temperature, curvePoints] : byTemperature) {
        addCurve(temperature, std::move(curvePoints));
    }
    addCurve(std::nullopt, std::move(withoutTemperature));
    return curves;
}

// mu on one curve at H: log-linear in H between its points; its lowest point's value below it (that is the curve's
// mu(0) reference). Above its last point (Alf, 2026-11-22): with Settings allowMaterialDataExtrapolation on, the last
// segment continued as a power law, log(mu) linear in log(H), and `extrapolated` set; with it off, it THROWS.
double read_dc_bias_permeability_curve(const CoreMaterial& material, const DcBiasPermeabilityCurve& curve, double fieldStrength,
                                      const std::string& field, bool& extrapolated) {
    const auto& points = curve.points;
    if (fieldStrength > points.back().first && Settings::GetInstance().get_allow_material_data_extrapolation()) {
        const auto& last = points[points.size() - 1];
        const auto& previous = points[points.size() - 2];
        if (!(previous.first > 0)) {
            throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING,
                "Material " + material.get_name() + ": its " + field + " permeability versus DC field strength has only the "
                "points at 0 and " + format_significant(last.first) + " A/m" +
                (curve.temperature ? " at " + format_significant(curve.temperature.value()) + " C" : std::string()) +
                ", so it cannot be extrapolated in log(H) to the DC field strength of this excitation, " +
                format_significant(fieldStrength) + " A/m", material.get_name());
        }
        extrapolated = true;
        double slope = std::log(last.second / previous.second) / std::log(last.first / previous.first);
        return last.second * std::pow(fieldStrength / last.first, slope);
    }
    if (fieldStrength > points.back().first) {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING,
            "Material " + material.get_name() + ": its " + field + " permeability versus DC field strength ends at " +
            format_significant(points.back().first) + " A/m" +
            (curve.temperature ? " at " + format_significant(curve.temperature.value()) + " C" : std::string()) +
            ", below the DC field strength of this excitation, " + format_significant(fieldStrength) +
            " A/m; the DC-bias factor of its core losses is not extrapolated past its data (Settings "
            "allowMaterialDataExtrapolation is off)", material.get_name());
    }
    if (fieldStrength <= points.front().first) {
        return points.front().second;
    }
    auto upper = std::lower_bound(points.begin(), points.end(), std::make_pair(fieldStrength, -std::numeric_limits<double>::infinity()));
    auto lower = upper - 1;
    double fraction = (fieldStrength - lower->first) / (upper->first - lower->first);
    return std::exp(std::log(lower->second) + fraction * (std::log(upper->second) - std::log(lower->second)));
}

// The WARNING an estimated or ignored bias logs, once per material (manufacturer + name), as the heat-conductivity
// and loop-property estimates do (ABT #1752/#1753, #1951). The message is composed only when it is emitted.
template <typename MessageBuilder>
void warn_dc_bias_factor_once(const CoreMaterial& material, const MessageBuilder& message) {
    static std::mutex warnedMutex;
    static std::set<std::string> warned;
    std::lock_guard<std::mutex> lock(warnedMutex);
    if (warned.insert(material.get_manufacturer_info().get_name() + "/" + material.get_name()).second) {
        OM_WARNING_M("Material data", message());
    }
}

} // namespace

CoreLossesDcBiasFactor CoreLosses::calculate_dc_bias_factor(const CoreMaterial& material, const OperatingPointExcitation& excitation, double temperature) {
    CoreLossesDcBiasFactor factor{1.0, 1.0, CoreLossesDcBiasFactorSource::DISABLED};
    if (!Settings::GetInstance().get_core_losses_dc_bias_enabled()) {
        factor.method = "DC-bias core-loss factor disabled (Settings coreLossesDcBiasEnabled)";
        return factor;
    }
    factor.source = CoreLossesDcBiasFactorSource::UNBIASED;
    if (!excitation.get_magnetic_flux_density() || !excitation.get_magnetic_flux_density()->get_processed()) {
        factor.method = "no flux density offset in the excitation";
        return factor;
    }
    double magneticFluxDensityDcBias = std::abs(excitation.get_magnetic_flux_density()->get_processed()->get_offset());
    if (!std::isfinite(magneticFluxDensityDcBias)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "The DC-bias factor of the core losses of " + material.get_name() + ": the flux density offset is " +
            std::to_string(magneticFluxDensityDcBias) + " T");
    }
    if (magneticFluxDensityDcBias < unbiasedMagneticFluxDensityLimit) {
        factor.method = "unbiased";
        return factor;
    }
    factor.magneticFluxDensityDcBias = magneticFluxDensityDcBias;
    auto bound = [&](double unboundedValue) {
        factor.unboundedValue = unboundedValue;
        factor.value = std::clamp(unboundedValue, minimumDcBiasFactor, maximumDcBiasFactor);
        return factor;
    };

    // 1-2: the material's own curve, reversible first, then incremental.
    const auto& permeability = material.get_permeability();
    std::string field = "reversible";
    auto curves = get_dc_bias_permeability_curves(material, permeability.get_reversible(), field);
    factor.source = CoreLossesDcBiasFactorSource::REVERSIBLE;
    if (curves.empty()) {
        field = "incremental";
        curves = get_dc_bias_permeability_curves(material, permeability.get_incremental(), field);
        factor.source = CoreLossesDcBiasFactorSource::INCREMENTAL;
    }
    if (!curves.empty()) {
        // H_dc: the field strength of |B_dc| on the material's magnetisation curve at this temperature and
        // frequency, the curve MagnetizingInductance solves the DC load line sum N I_dc = H l_e + B(H) A_e R_gap on
        // (ABT #2227). The flux density it hands to the core losses is that load line's B, so this is its H.
        // ABT #2470: where the material has a datasheet B-H loop that curve is the loop's midline. Without one it
        // integrates permeability.initial, which puts B on an ungapped core about 4x below a loop's at the same H:
        // B_dc comes out low, while H_dc, read back on the same curve, stays the load line's (about N I_dc / l_e
        // ungapped). The B_dc / B_sat estimate below then sees too small a ratio.
        auto magnetisationCurve = InitialPermeability::get_magnetisation_curve(material, temperature, excitation.get_frequency());
        double magneticFieldDcBias = InitialPermeability::get_magnetomotive_force_for_flux_density(
            *magnetisationCurve, magneticFluxDensityDcBias, 1.0, 1.0, 0.0).first;
        factor.magneticFieldDcBias = magneticFieldDcBias;
        // Curves at several temperatures: linear in T between the two around it. Outside their span the nearest
        // curve is used as it is (a design choice, Alf 2026-11-21: the datasheets give no reason to extrapolate,
        // and the bias effect at fixed H_dc is nearly T-flat, notes/abt-2208/verify_magnet/README.md).
        const DcBiasPermeabilityCurve* lowerCurve = &curves.front();
        const DcBiasPermeabilityCurve* upperCurve = &curves.front();
        double fraction = 0;
        if (curves.size() > 1) {
            if (temperature >= curves.back().temperature.value()) {
                lowerCurve = upperCurve = &curves.back();
            }
            else if (temperature > curves.front().temperature.value()) {
                size_t upperIndex = 1;
                while (curves[upperIndex].temperature.value() < temperature) {
                    ++upperIndex;
                }
                lowerCurve = &curves[upperIndex - 1];
                upperCurve = &curves[upperIndex];
                fraction = (temperature - lowerCurve->temperature.value()) / (upperCurve->temperature.value() - lowerCurve->temperature.value());
            }
        }
        auto atTemperature = [&](double lowerValue, double upperValue) {
            return lowerValue + fraction * (upperValue - lowerValue);
        };
        double permeabilityUnbiased = atTemperature(lowerCurve->points.front().second, upperCurve->points.front().second);
        bool extrapolated = false;
        double permeabilityBiased = atTemperature(read_dc_bias_permeability_curve(material, *lowerCurve, magneticFieldDcBias, field, extrapolated),
                                                  read_dc_bias_permeability_curve(material, *upperCurve, magneticFieldDcBias, field, extrapolated));
        std::ostringstream method;
        method << "mu(0)/mu(H_dc) from its " << field << " permeability curve at H_dc " << format_significant(magneticFieldDcBias) << " A/m";
        if (extrapolated) {
            method << " (EXTRAPOLATED past the curve's last point at " << format_significant(lowerCurve->points.back().first)
                   << " A/m, its last segment continued as a power law; Settings allowMaterialDataExtrapolation)";
        }
        if (curves.size() > 1) {
            method << " (curves at " << curves.size() << " temperatures, read at " << format_significant(temperature) << " C)";
        }
        factor.method = method.str();
        return bound(permeabilityUnbiased / permeabilityBiased);
    }

    // 3-4: no curve.
    if (material.get_material() != MaterialType::FERRITE) {
        factor.source = CoreLossesDcBiasFactorSource::NOT_COVERED;
        factor.method = "no DC-bias permeability curve and not a ferrite: the bias is ignored";
        return factor;
    }
    if (!material.get_material_composition()) {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING,
            "Ferrite " + material.get_name() + " has no DC-bias permeability curve and no materialComposition: MKF cannot tell "
            "whether it is a MnZn ferrite, whose DC-bias core-loss factor it estimates, or another ferrite, whose bias it ignores",
            material.get_name());
    }
    auto composition = material.get_material_composition().value();
    if (composition == MaterialComposition::NI_ZN || composition == MaterialComposition::MG_ZN) {
        factor.source = CoreLossesDcBiasFactorSource::NOT_COVERED;
        factor.method = "no DC-bias permeability curve, " + std::string(magic_enum::enum_name(composition)) + " ferrite: the bias is ignored";
        warn_dc_bias_factor_once(material, [&]() {
            return "Core material '" + material.get_name() + "' (" + std::string(magic_enum::enum_name(composition)) +
                   " ferrite) has no DC-bias permeability curve in MAS: its core losses ignore the DC bias (factor 1; "
                   "the MnZn estimate does not apply to it).";
        });
        return factor;
    }
    if (composition != MaterialComposition::MN_ZN) {
        throw MaterialException(ErrorCode::MATERIAL_INVALID_PROPERTY,
            "Ferrite " + material.get_name() + " has the composition " + std::string(magic_enum::enum_name(composition)) +
            ", which is not a ferrite's: the DC-bias factor of its core losses cannot be chosen", material.get_name());
    }
    if (material.get_saturation().empty()) {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING,
            "Ferrite " + material.get_name() + " has no DC-bias permeability curve and no saturation flux density: the estimate "
            "of its DC-bias core-loss factor reads B_dc / B_sat, so it cannot be made", material.get_name());
    }
    double saturationFluxDensity = Core::get_magnetic_flux_density_saturation(material, temperature, false);
    double saturationRatio = magneticFluxDensityDcBias / saturationFluxDensity;
    const DcBiasPermeabilityLaw* law = &dcBiasPermeabilityUniversalLaw;
    factor.source = CoreLossesDcBiasFactorSource::UNIVERSAL_ESTIMATE;
    const std::string maker = material.get_manufacturer_info().get_name();
    for (const auto& makerLaw : dcBiasPermeabilityMakerLaws) {
        if (maker == makerLaw.maker) {
            law = &makerLaw;
            factor.source = CoreLossesDcBiasFactorSource::MAKER_ESTIMATE;
            break;
        }
    }
    factor.saturationFluxDensityRatio = saturationRatio;
    double unboundedValue = std::pow(1 + std::pow(saturationRatio / law->b0, law->c), law->k);
    std::ostringstream method;
    method << "mu(0)/mu = (1 + (b/" << law->b0 << ")^" << law->c << ")^" << law->k << ", b = B_dc/B_sat = "
           << format_significant(saturationRatio) << ", the "
           << (factor.source == CoreLossesDcBiasFactorSource::MAKER_ESTIMATE ? maker + " law fitted on " + maker + "'s"
                                                                             : std::string("universal MnZn law fitted on the makers'"))
           << " own DC-bias curves";
    factor.method = "ESTIMATED " + method.str();
    bound(unboundedValue);
    warn_dc_bias_factor_once(material, [&]() {
        return "Core material '" + material.get_name() + "' has no DC-bias permeability curve in MAS: the DC-bias factor of its core "
               "losses is ESTIMATED, " + format_significant(factor.value) + " at B_dc " + format_significant(magneticFluxDensityDcBias) +
               " T and " + format_significant(temperature) + " C, from " + method.str() + ".";
    });
    return factor;
}

namespace {

// The same flux through another area: every way the excitation states its flux density (summary numbers, waveform and
// harmonics) times `ratio`. The waveform counts as much as the numbers: iGSE and its kin price its slope (ABT #4217).
OperatingPointExcitation with_flux_density_scaled(OperatingPointExcitation excitation, double ratio) {
    if (!excitation.get_magnetic_flux_density() || !excitation.get_magnetic_flux_density()->get_processed()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Core losses per section: the excitation has no processed flux density");
    }
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    auto processed = magneticFluxDensity.get_processed().value();
    processed.set_offset(processed.get_offset() * ratio);
    if (processed.get_peak()) {
        processed.set_peak(processed.get_peak().value() * ratio);
    }
    if (processed.get_peak_to_peak()) {
        processed.set_peak_to_peak(processed.get_peak_to_peak().value() * ratio);
    }
    // The extremes scale with the rest: the AC-peak readers take the swing centre from them (ABT #2718).
    if (processed.get_positive_peak()) {
        processed.set_positive_peak(processed.get_positive_peak().value() * ratio);
    }
    if (processed.get_negative_peak()) {
        processed.set_negative_peak(processed.get_negative_peak().value() * ratio);
    }
    if (processed.get_average()) {
        processed.set_average(processed.get_average().value() * ratio);
    }
    if (processed.get_rms()) {
        processed.set_rms(processed.get_rms().value() * ratio);
    }
    magneticFluxDensity.set_processed(processed);
    if (magneticFluxDensity.get_waveform()) {
        magneticFluxDensity.set_waveform(Inputs::multiply_waveform(magneticFluxDensity.get_waveform().value(), ratio));
    }
    if (magneticFluxDensity.get_harmonics()) {
        auto harmonics = magneticFluxDensity.get_harmonics().value();
        for (auto& amplitude : harmonics.get_mutable_amplitudes()) {
            amplitude *= ratio;
        }
        magneticFluxDensity.set_harmonics(harmonics);
    }
    excitation.set_magnetic_flux_density(magneticFluxDensity);
    return excitation;
}

} // namespace

// ABT #362: a semi-shielded drum's magnetic circuit runs through a ferrite drum AND a
// magnetic-epoxy shell. The single-material path prices the DRUM's loss density over the
// core's whole effective volume — shell volume included — which overcounts, badly when the
// shell is a large fraction of the body. Here each material is priced over its own volume at
// its own flux density, from the piece's per-material IEC constants:
//     le_i = c1_i^2/c2_i,  Ae_i = c1_i/c2_i,  Ve_i = c1_i^3/c2_i^2
// Flux is continuous, so a section carrying a smaller area sees a proportionally larger B:
//     B_i = B * A / Ae_i, with A the area the excitation's B is over (MagnetizingInductance::get_flux_density_reference_area)
// The shell is not one of those sections: its length, its area and its share of the flux are the inductance model's
// (MagnetizingInductance::get_semishielded_shell_path, ABT #4222).
//
// SHELL LOSSES: used when the shell's core-material record carries volumetricLosses, and
// treated as ZERO otherwise. That zero is a deliberate, user-approved modelling choice
// (Alf, 2026-07-30) for a specific data gap, NOT a silent fallback: it is reported in the
// output's method name, so a consumer can tell a zero-shell-loss result from a priced one,
// and supplying a shell material WITH loss data switches it on with no code change.
//
// The gap is real and was probed hard before accepting it (ABT #362/#364): no public
// magnetic-epoxy compound publishes loss data (Daejoo's GIN-COAT line is confirmed to exist
// and publishes none), and an attempt to FIT the shell loss from RedExpert's 351-part
// WE-LQS/LQ/LQFS loss data failed for four independent reasons — the published lossesac is
// itself a 3-parameter surrogate k*f^a*dI^b (0.25% residual, invariant under DC bias, i.e.
// pre-fitted), the winding AC loss cannot be bounded (skin-only 0.08% vs Dowell 75% of the
// total, and Dowell exceeds the whole published loss for 46/129 parts), the LQS family is
// geometrically self-similar so the ferrite/shell regressors are 0.90-correlated (every shell
// share from 0 to 100% fits within 10% of best RMS), and neither material has a public loss
// model. Same data admits Pv_shell(500 kHz, 25 mT) anywhere in 24 ... 6352 kW/m^3.
//
// What DOES bound the error: with this sectioned split the shell sits at roughly half the
// ferrite's flux density, so even if the epoxy were AS LOSSY as the ferrite it would add only
// 17-29% (median 20%) of the core loss. Zero is therefore a bounded understatement while the
// epoxy is no lossier than the ferrite — a condition nothing public establishes.
CoreLossesOutput CoreLosses::calculate_semishielded_core_losses(Core core, OperatingPointExcitation excitation, double temperature) {
    auto corePiece = CorePiece::factory(core.resolve_shape());
    auto mixedConstants = corePiece->get_mixed_material_constants();
    if (!mixedConstants) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Semi-shielded drum piece did not expose its mixed-material shape constants");
    }
    double coreMaterialC1 = (*mixedConstants)[0];
    double coreMaterialC2 = (*mixedConstants)[1];

    double coreMaterialEffectiveArea = coreMaterialC1 / coreMaterialC2;
    double coreMaterialVolume = pow(coreMaterialC1, 3) / pow(coreMaterialC2, 2);
    // The shell carries its share of the flux, the air around and in the drum the rest (ABT #4222).
    const auto shellPath = MagnetizingInductance::get_semishielded_shell_path(core, temperature);
    double shellMaterialVolume = shellPath.area * shellPath.length;
    // The flux is the same through every section, and the excitation states its density over the wound post.
    const double statedArea = MagnetizingInductance::get_flux_density_reference_area(core);
    auto excitationForArea = [&](double sectionEffectiveArea) {
        return with_flux_density_scaled(excitation, statedArea / sectionEffectiveArea);
    };

    double drumVolumetricLosses = get_periodic_core_volumetric_losses(
        core.resolve_material(), excitationForArea(coreMaterialEffectiveArea), temperature);
    double totalLosses = drumVolumetricLosses * coreMaterialVolume;

    bool shellLossesPriced = false;
    // The shell grade: material[1], or the deprecated magneticEpoxy coating (ABT #2410/#2413). A
    // core with neither, or with both naming different materials, throws there.
    auto shellMaterial = core.resolve_semishielded_shell_material();
    if (shellMaterial.get_volumetric_losses().size() > 0) {
        double shellVolumetricLosses = get_periodic_core_volumetric_losses(
            shellMaterial, excitationForArea(shellPath.area / shellPath.fluxShare), temperature);
        totalLosses += shellVolumetricLosses * shellMaterialVolume;
        shellLossesPriced = true;
    }

    CoreLossesOutput coreLossesOutput;
    coreLossesOutput.set_core_losses(totalLosses);
    coreLossesOutput.set_volumetric_losses(totalLosses / (coreMaterialVolume + shellMaterialVolume));
    coreLossesOutput.set_temperature(temperature);
    coreLossesOutput.set_origin(ResultOrigin::SIMULATION);
    coreLossesOutput.set_method_used(shellLossesPriced
        ? "SemiShieldedPerMaterialSplit"
        : "SemiShieldedPerMaterialSplit(shellLossesAssumedZero)");
    return coreLossesOutput;
}

CoreLossesOutput CoreLosses::calculate_molded_core_losses(Core core, OperatingPointExcitation excitation, double temperature) {
    auto corePiece = CorePiece::factory(core.resolve_shape());
    auto regionConstants = corePiece->get_region_shape_constants();
    if (!regionConstants) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "moulded piece did not expose its per-region shape constants");
    }
    auto regionMaterials = core.resolve_region_materials();
    if (regionMaterials.size() != regionConstants->size()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "moulded body has " + std::to_string(regionConstants->size()) + " regions but its material "
            "list resolves to " + std::to_string(regionMaterials.size()));
    }
    // The flux is the same through every region, and the excitation states its density over the wound post.
    const double statedArea = MagnetizingInductance::get_flux_density_reference_area(core);
    auto excitationForArea = [&](double regionEffectiveArea) {
        return with_flux_density_scaled(excitation, statedArea / regionEffectiveArea);
    };

    double totalLosses = 0;
    double totalVolume = 0;
    std::vector<std::string> unpriced;
    for (size_t regionIndex = 0; regionIndex < regionConstants->size(); ++regionIndex) {
        auto& region = (*regionConstants)[regionIndex];
        double regionVolume = pow(region.c1, 3) / pow(region.c2, 2);
        totalVolume += regionVolume;
        if (!regionMaterials[regionIndex]) {
            continue;  // air: nothing to magnetize, nothing to heat
        }
        auto& material = regionMaterials[regionIndex].value();
        if (material.get_volumetric_losses().empty()) {
            unpriced.push_back(region.name + "=" + material.get_name());
            continue;
        }
        double regionVolumetricLosses = get_periodic_core_volumetric_losses(
            material, excitationForArea(region.c1 / region.c2), temperature);
        totalLosses += regionVolumetricLosses * regionVolume;
    }
    if (unpriced.size() + std::count_if(regionMaterials.begin(), regionMaterials.end(), [](auto& m) { return !m; }) ==
        regionMaterials.size()) {
        throw ModelNotAvailableException("No core-loss model for any region of the moulded body: " +
                                         [&] { std::string joined; for (auto& u : unpriced) { joined += (joined.empty() ? "" : ", ") + u; } return joined; }());
    }

    CoreLossesOutput coreLossesOutput;
    coreLossesOutput.set_core_losses(totalLosses);
    coreLossesOutput.set_volumetric_losses(totalLosses / totalVolume);
    coreLossesOutput.set_temperature(temperature);
    coreLossesOutput.set_origin(ResultOrigin::SIMULATION);
    std::string methodUsed = "MoldedPerRegionSplit";
    if (!unpriced.empty()) {
        methodUsed += "(lossesAssumedZero:";
        for (size_t i = 0; i < unpriced.size(); ++i) {
            methodUsed += (i ? "," : "") + unpriced[i];
        }
        methodUsed += ")";
    }
    coreLossesOutput.set_method_used(methodUsed);
    return coreLossesOutput;
}

CoreLossesOutput CoreLosses::calculate_core_losses(Core core, OperatingPointExcitation excitation, double temperature) {
    CoreLossesModel::store_loss_material(core);  // once per record, not once per switching cycle
    // A record of many switching cycles (a PFC/Vienna line cycle) is priced cycle by cycle, each
    // cycle through this whole path, so the DC-bias correction reads each cycle's own DC flux (ABT #1636).
    auto output = [&] {
        if (auto record = CoreLossesModel::split_into_switching_cycles_shared(excitation)) {
            return CoreLossesModel::combine_switching_cycles(*record, excitation, [&](const OperatingPointExcitation& periodicExcitation) {
                return calculate_periodic_core_losses(core, periodicExcitation, temperature);
            });
        }
        return calculate_periodic_core_losses(core, excitation, temperature);
    }();
    // Every core states the flux density it was priced at, the saturation check's (ABT #4208): the excitation's, over the
    // wound post. A moulded body on a plastic-bobbin post has no grade there: its first grade is the cover's, and so is the
    // flux density it states.
    if (core.get_shape_family() == CoreShapeFamily::MOLDED) {
        const auto regionMaterials = core.resolve_region_materials();
        if (regionMaterials.size() > 1 && !regionMaterials[0]) {
            const auto cover = CorePiece::factory(core.resolve_shape())->get_region_shape_constants().value().at(1);
            excitation = with_flux_density_scaled(excitation, MagnetizingInductance::get_flux_density_reference_area(core) / (cover.c1 / cover.c2));
            output.set_magnetic_flux_density(excitation.get_magnetic_flux_density());
        }
    }
    if (!output.get_magnetic_flux_density()) {
        output.set_magnetic_flux_density(excitation.get_magnetic_flux_density());
    }
    return output;
}

std::vector<double> CoreLossesModel::get_temperature_factor_roots(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum) {
    // The same coefficients, with the same schema defaults, as get_temperature_factor.
    auto [ct0, ct1, ct2] = get_temperature_factor_coefficients(steinmetzDatum);
    // Roots of ct2 T^2 - ct1 T + ct0 = 0.
    std::vector<double> roots;
    if (ct2 == 0) {
        if (ct1 != 0) {
            roots.push_back(ct0 / ct1);
        }
    }
    else {
        double discriminant = ct1 * ct1 - 4 * ct2 * ct0;
        if (discriminant >= 0) {
            double squareRoot = std::sqrt(discriminant);
            roots.push_back((ct1 - squareRoot) / (2 * ct2));
            roots.push_back((ct1 + squareRoot) / (2 * ct2));
        }
    }
    std::sort(roots.begin(), roots.end());
    return roots;
}

std::optional<double> CoreLossesModel::get_temperature_factor_data_end(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum, double fromTemperature) {
    // The same coefficients, with the same schema defaults, as get_temperature_factor.
    auto [ct0, ct1, ct2] = get_temperature_factor_coefficients(steinmetzDatum);
    auto factorAt = [&](double temperature) { return ct2 * pow(temperature, 2) - ct1 * temperature + ct0; };
    if (!(factorAt(fromTemperature) > 0)) {
        return fromTemperature;
    }
    std::optional<double> firstRoot;
    for (double root : get_temperature_factor_roots(steinmetzDatum)) {
        if (root > fromTemperature && (!firstRoot || root < firstRoot.value())) {
            firstRoot = root;
        }
    }
    return firstRoot;
}

std::optional<double> CoreLosses::get_temperature_factor_data_end(Core core, const OperatingPointExcitation& excitation, double fromTemperature) {
    // The materials calculate_periodic_core_losses prices.
    std::vector<CoreMaterial> materials;
    auto regionMaterials = core.get_shape_family() == CoreShapeFamily::MOLDED ? core.resolve_region_materials()
                                                                                : std::vector<std::optional<CoreMaterial>>{};
    if (regionMaterials.size() > 1) {
        for (const auto& regionMaterial : regionMaterials) {
            if (regionMaterial && !regionMaterial->get_volumetric_losses().empty()) {
                materials.push_back(regionMaterial.value());
            }
        }
    }
    else {
        materials.push_back(CoreLossesModel::resolve_loss_material(core));
    }
    // The loops it prices, each looked up at its own switching frequency.
    std::vector<double> frequencies;
    if (auto record = CoreLossesModel::split_into_switching_cycles_shared(excitation)) {
        for (const auto& cycle : record->cycles) {
            frequencies.push_back(Inputs::get_switching_frequency(cycle));
        }
        if (record->envelopePeakToPeak > 0) {
            frequencies.push_back(Inputs::get_switching_frequency(record->envelope));
        }
    }
    else {
        frequencies.push_back(Inputs::get_switching_frequency(excitation));
    }

    std::optional<double> dataEnd;
    auto keepLowest = [&](std::optional<double> end) {
        if (end && (!dataEnd || end.value() < dataEnd.value())) {
            dataEnd = end;
        }
    };
    for (const auto& material : materials) {
        auto model = get_core_losses_model(material, excitation);
        if (!CoreLossesModel::evaluates_steinmetz_ranges(model.get())) {
            continue;
        }
        if (model->is_steinmetz_datum_loaded()) {
            keepLowest(CoreLossesModel::get_temperature_factor_data_end(model->get_steinmetz_datum(), fromTemperature));
            continue;
        }
        for (double frequency : frequencies) {
            keepLowest(CoreLossesModel::get_temperature_factor_data_end(CoreLossesModel::get_steinmetz_coefficients(material, frequency), fromTemperature));
        }
    }
    return dataEnd;
}

CoreLossesOutput CoreLosses::calculate_distributed_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature) {
    const auto& fluxDensity = excitation.get_magnetic_flux_density();
    if (!fluxDensity || !fluxDensity->get_waveform() || !fluxDensity->get_waveform()->get_time()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Distributed core losses need the excitation's sampled flux density waveform B(t)");
    }
    const double frequency = excitation.get_frequency();
    // The map depends on the core (shape, material, stacks) and on the temperature and frequency its magnetisation curve
    // is read at, not on the excitation: the last few are kept, so the thermal loop and the cycles of a line-frequency
    // record do not rebuild it.
    json functionalDescription;
    to_json(functionalDescription, core.get_functional_description());
    std::string key = functionalDescription.dump();
    struct CachedMap {
        std::string key;
        double temperature;
        double frequency;
        std::shared_ptr<const CoreMagneticFluxDensity> map;
    };
    thread_local std::vector<CachedMap> cachedMaps;
    std::shared_ptr<const CoreMagneticFluxDensity> map;
    for (auto cached = cachedMaps.begin(); cached != cachedMaps.end(); ++cached) {
        if (cached->temperature == temperature && cached->frequency == frequency && cached->key == key) {
            map = cached->map;
            std::rotate(cachedMaps.begin(), cached, cached + 1);
            break;
        }
    }
    if (!map) {
        map = std::make_shared<const CoreMagneticFluxDensity>(core, temperature, frequency);
        const size_t maximumCachedMaps = 4;
        if (cachedMaps.size() == maximumCachedMaps) {
            cachedMaps.pop_back();
        }
        cachedMaps.insert(cachedMaps.begin(), CachedMap{std::move(key), temperature, frequency, map});
    }
    auto waveform = CoreMagneticFluxDensity::calculate_waveform(*map, core, fluxDensity->get_waveform().value(), frequency);
    auto lossMap = CoreMagneticFluxDensity::calculate_core_losses(waveform);

    if (!std::isfinite(lossMap.coreLosses)) {
        throw InvalidInputException(ErrorCode::CALCULATION_NAN_RESULT, "Distributed core losses produced a non-finite result (" +
                                    std::to_string(lossMap.coreLosses) + ") for material '" + core.get_material_name() +
                                    "' at temperature " + std::to_string(temperature) + " C");
    }
    CoreLossesOutput coreLossesOutput;
    coreLossesOutput.set_core_losses(lossMap.coreLosses);
    coreLossesOutput.set_volumetric_losses(lossMap.coreLosses / lossMap.volume);
    coreLossesOutput.set_temperature(temperature);
    coreLossesOutput.set_origin(ResultOrigin::SIMULATION);
    std::string methodUsed = "DistributedFluxDensityMap";
    if (!lossMap.unpricedMaterials.empty()) {
        methodUsed += "(lossesAssumedZero:";
        for (size_t index = 0; index < lossMap.unpricedMaterials.size(); ++index) {
            methodUsed += (index ? "," : "") + lossMap.unpricedMaterials[index];
        }
        methodUsed += ")";
    }
    coreLossesOutput.set_method_used(methodUsed);
    return coreLossesOutput;
}

CoreLossesOutput CoreLosses::calculate_periodic_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature) {
    if (Settings::GetInstance().get_core_losses_flux_density_distribution() == CoreLossesFluxDensityDistribution::DISTRIBUTED) {
        return calculate_distributed_core_losses(core, excitation, temperature);
    }
    // Mixed-material circuit: price each material over its own volume (ABT #362).
    if (core.get_shape_family() == CoreShapeFamily::DRUM_SEMISHIELDED) {
        return calculate_semishielded_core_losses(core, excitation, temperature);
    }
    // A moulded body pressed from more than one powder: each region over its own volume (ABT #1002).
    // resolve_region_materials writes its resolution into the core it is called on: a copy, as before.
    std::optional<Core> moldedCore;
    if (core.get_shape_family() == CoreShapeFamily::MOLDED) {
        moldedCore = core;
        if (moldedCore->resolve_region_materials().size() > 1) {
            return calculate_molded_core_losses(*moldedCore, excitation, temperature);
        }
    }
    const Core& pricedCore = moldedCore ? *moldedCore : core;

    std::optional<CoreMaterial> materialStorage;
    const auto& material = CoreLossesModel::resolve_loss_material(pricedCore, materialStorage);
    throw_if_above_curie_temperature(material, temperature);
    auto coreLossesModelForMaterial = get_core_losses_model(material, excitation);

    CoreLossesOutput coreLossesOutput = coreLossesModelForMaterial->compute_core_losses(pricedCore, excitation, temperature);

    // The DC-bias factor multiplies the whole loss of EVERY model (calculate_dc_bias_factor; ABT #118: Roshen was
    // exempted as "handles DC bias natively", but its path never consumes the DC offset).
    {
        double dcBiasFactor = calculate_dc_bias_factor(material, excitation, temperature).value;
        if (dcBiasFactor > 1.0) {
            coreLossesOutput.set_core_losses(coreLossesOutput.get_core_losses() * dcBiasFactor);
            if (coreLossesOutput.get_volumetric_losses()) {
                coreLossesOutput.set_volumetric_losses(coreLossesOutput.get_volumetric_losses().value() * dcBiasFactor);
            }
            if (coreLossesOutput.get_mass_losses()) {
                coreLossesOutput.set_mass_losses(coreLossesOutput.get_mass_losses().value() * dcBiasFactor);
            }
        }
    }

    // Per the "no silent fallbacks" policy: refuse to return a malformed
    // output. NaN/Inf core losses propagate as JSON null (nlohmann), which
    // strips the required field and trips the frontend MAS sentry deep in
    // the simulate path. Throw here so the adviser (or simulate caller)
    // can either skip this candidate or surface the failure cleanly.
    const double cl = coreLossesOutput.get_core_losses();
    if (!std::isfinite(cl)) {
        throw InvalidInputException(ErrorCode::CALCULATION_NAN_RESULT,
            "Core losses model '" + coreLossesOutput.get_method_used() +
            "' produced non-finite result (" + std::to_string(cl) +
            ") for material '" + pricedCore.get_material_name() +
            "' at temperature " + std::to_string(temperature) + " C");
    }

    return coreLossesOutput;
}
double CoreLosses::get_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature){
    // ABT #1636: a record of many switching cycles, priced cycle by cycle (see calculate_core_losses).
    if (auto record = CoreLossesModel::split_into_switching_cycles_shared(excitation)) {
        return CoreLossesModel::combine_switching_cycles(*record, [&](const OperatingPointExcitation& periodicExcitation) {
            return get_periodic_core_volumetric_losses(coreMaterial, periodicExcitation, temperature);
        });
    }
    return get_periodic_core_volumetric_losses(coreMaterial, excitation, temperature);
}

double CoreLosses::get_periodic_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature) {
    throw_if_above_curie_temperature(coreMaterial, temperature);
    auto coreLossesModelForMaterial = get_core_losses_model(coreMaterial, excitation);

    double coreVolumetricLosses = coreLossesModelForMaterial->compute_core_volumetric_losses(coreMaterial, excitation, temperature);

    // The DC-bias factor applies to EVERY model, as in calculate_periodic_core_losses (ABT #118).
    coreVolumetricLosses *= calculate_dc_bias_factor(coreMaterial, excitation, temperature).value;

    return coreVolumetricLosses;
}

double CoreLosses::get_core_losses_series_resistance(Core core, double frequency, double temperature, double magnetizingInductance){
    std::optional<CoreMaterial> materialStorage;
    auto coreLossesModelForMaterial = get_core_losses_model(CoreLossesModel::resolve_loss_material(core, materialStorage));

    double coreLossesSeriesResistance = coreLossesModelForMaterial->get_core_losses_series_resistance(core, frequency, temperature, magnetizingInductance);
    return coreLossesSeriesResistance;
}


std::shared_ptr<CoreLossesModel> CoreLossesModel::factory(std::map<std::string, std::string> models) {
    CoreLossesModels coreLossesModel;
    from_json(models["coreLosses"], coreLossesModel);
    return factory(coreLossesModel);
}

std::shared_ptr<CoreLossesModel> CoreLossesModel::factory(json models) {
    std::string model = models["coreLosses"];
    CoreLossesModels coreLossesModel;
    from_json(model, coreLossesModel);
    return factory(coreLossesModel);
}

std::shared_ptr<CoreLossesModel> CoreLossesModel::factory(CoreLossesModels modelName) {
    if (modelName == CoreLossesModels::STEINMETZ) {
        return std::make_shared<CoreLossesSteinmetzModel>();
    }
    else if (modelName == CoreLossesModels::IGSE) {
        return std::make_shared<CoreLossesIGSEModel>();
    }
    else if (modelName == CoreLossesModels::CIGSE) {
        return std::make_shared<CoreLossesciGSEModel>();
    }
    else if (modelName == CoreLossesModels::MSE) {
        return std::make_shared<CoreLossesMSEModel>();
    }
    else if (modelName == CoreLossesModels::NSE) {
        return std::make_shared<CoreLossesNSEModel>();
    }
    else if (modelName == CoreLossesModels::ALBACH) {
        return std::make_shared<CoreLossesAlbachModel>();
    }
    else if (modelName == CoreLossesModels::BARG) {
        return std::make_shared<CoreLossesBargModel>();
    }
    else if (modelName == CoreLossesModels::ROSHEN) {
        return std::make_shared<CoreLossesRoshenModel>();
    }
    else if (modelName == CoreLossesModels::PROPRIETARY) {
        return std::make_shared<CoreLossesProprietaryModel>();
    }
    else if (modelName == CoreLossesModels::LOSS_FACTOR) {
        return std::make_shared<CoreLossesLossFactorModel>();
    }
    else if (modelName == CoreLossesModels::LOSS_FACTOR_HYSTERESIS) {
        return std::make_shared<CoreLossesLossFactorHysteresisModel>();
    }

    else
        throw ModelNotAvailableException("Unknown Core losses mode, available options are: {STEINMETZ, IGSE, ciGSE, BARG, ALBACH, "
                                 "ROSHEN, OUYANG, NSE, MSE, PROPRIETARY, LOSS_FACTOR, LOSS_FACTOR_HYSTERESIS}");
}

std::vector<VolumetricLossesPoint> CoreLossesModel::get_volumetric_losses_data(CoreMaterial materialData) {
    auto volumetricLossesMethodsVariants = materialData.get_volumetric_losses();

    for (auto& volumetricLossesMethodVariant : volumetricLossesMethodsVariants) {
        if (volumetricLossesMethodVariant.first != "default") {
            continue;
        }
        auto volumetricLossesMethods = volumetricLossesMethodVariant.second;
        for (auto& volumetricLossesMethod : volumetricLossesMethods) {
            if (std::holds_alternative<std::vector<VolumetricLossesPoint>>(volumetricLossesMethod)) {
                return std::get<std::vector<VolumetricLossesPoint>>(volumetricLossesMethod);
            }
        }
    }
    return std::vector<VolumetricLossesPoint>();
}


// get_method_data on the material in place (its by-value parameter copied the material and its loss tables once per
// call, which a line-cycle record makes once per switching cycle).
static CoreLossesMethodData method_data_of(const CoreMaterial& materialData, std::string method) {
    const auto& volumetricLossesMethodsVariants = materialData.get_volumetric_losses();
    std::transform(method.begin(), method.end(), method.begin(), ::toupper);

    for (auto& volumetricLossesMethodVariant : volumetricLossesMethodsVariants) {
        if (volumetricLossesMethodVariant.first != "default") {
            continue;
        }
        const auto& volumetricLossesMethods = volumetricLossesMethodVariant.second;
        for (auto& volumetricLossesMethod : volumetricLossesMethods) {
            if (std::holds_alternative<CoreLossesMethodData>(volumetricLossesMethod)) {
                const auto& methodData = std::get<CoreLossesMethodData>(volumetricLossesMethod);
                std::string methodDataNameString = to_string(methodData.get_method());
                std::transform(methodDataNameString.begin(), methodDataNameString.end(), methodDataNameString.begin(), ::toupper);

                if (methodDataNameString == method) {
                    return methodData;
                }
            }
        }
    }
    throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Material " + materialData.get_name() + " does not have method: " + method);
}

CoreLossesMethodData CoreLossesModel::get_method_data(CoreMaterial materialData, std::string method) {
    return method_data_of(materialData, std::move(method));
}

// The families whose key a core of `family` reads, in order (resolve_loss_material).
static std::vector<CoreShapeFamily> loss_data_families(CoreShapeFamily family) {
    switch (family) {
        case CoreShapeFamily::ETD:
        case CoreShapeFamily::EC:
        case CoreShapeFamily::EER:
        case CoreShapeFamily::PLANAR_ER:
            return {family, CoreShapeFamily::ER, CoreShapeFamily::E};
        case CoreShapeFamily::ER:
        case CoreShapeFamily::EF:
        case CoreShapeFamily::EFD:
        case CoreShapeFamily::PLANAR_E:
            return {family, CoreShapeFamily::E};
        default:
            return {family};
    }
}

// Whether `family` is one of the '/'-separated families of a MAS key, whole tokens only ("E" is not in "EQ/LP").
static bool key_names_family(const std::string& key, CoreShapeFamily family) {
    std::stringstream keyStream(key);
    std::string token;
    while (std::getline(keyStream, token, '/')) {
        token.erase(0, token.find_first_not_of(" \t"));
        token.erase(token.find_last_not_of(" \t") + 1);
        if (magic_enum::enum_cast<CoreShapeFamily>(token, magic_enum::case_insensitive) == family) {
            return true;
        }
    }
    return false;
}

// The methods of the material's loss data that a core of `family` reads, or nothing when they are its "default" ones.
static std::optional<std::vector<VolumetricLossesMethod>> shape_loss_methods(const CoreMaterial& material, CoreShapeFamily family) {
    const auto& variants = material.get_volumetric_losses();
    if (variants.size() < 2) {
        return std::nullopt;
    }
    for (auto candidate : loss_data_families(family)) {
        for (const auto& [key, stated] : variants) {
            if (key == "default" || !key_names_family(key, candidate)) {
                continue;
            }
            auto methods = stated;
            auto defaultVariant = variants.find("default");
            if (defaultVariant != variants.end()) {
                methods.insert(methods.end(), defaultVariant->second.begin(), defaultVariant->second.end());
            }
            return methods;
        }
    }
    return std::nullopt;
}

const CoreMaterial& CoreLossesModel::resolve_loss_material(const Core& core, std::optional<CoreMaterial>& storage) {
    const auto& material = core.resolve_material_unstored(storage);
    auto methods = shape_loss_methods(material, core.get_shape_family());
    if (!methods) {
        return material;
    }
    CoreMaterial pressed = material;
    pressed.set_volumetric_losses({{"default", std::move(methods.value())}});
    storage = std::move(pressed);
    return *storage;
}

void CoreLossesModel::store_loss_material(Core& core) {
    auto& stored = core.get_mutable_functional_description().get_mutable_material();
    if (!std::holds_alternative<CoreMaterial>(stored)) {
        return;  // a name or a list of grades: resolve_loss_material resolves it where it is read
    }
    auto& material = std::get<CoreMaterial>(stored);
    if (auto methods = shape_loss_methods(material, core.get_shape_family())) {
        material.set_volumetric_losses({{"default", std::move(methods.value())}});
    }
}

CoreMaterial CoreLossesModel::resolve_loss_material(const Core& core) {
    std::optional<CoreMaterial> storage;
    return resolve_loss_material(core, storage);
}

static CoreMaterial resolve_core_material_for_losses(const CoreMaterialDataOrNameUnion& material) {
    // If the material is a string, we have to load its data from the database, unless it is dummy (in order to avoid
    // long loading operatings)
    if (std::holds_alternative<std::string>(material) && std::get<std::string>(material) != "dummy") {
        return find_core_material_by_name(std::get<std::string>(material));
    }
    return std::get<CoreMaterial>(material);
}

std::pair<double, double> CoreLossesModel::get_steinmetz_fitted_span(CoreMaterialDataOrNameUnion material) {
    CoreMaterial materialData = resolve_core_material_for_losses(material);
    auto steinmetzData = method_data_of(materialData, "Steinmetz");
    if (!steinmetzData.get_ranges() || steinmetzData.get_ranges()->empty()) {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Material " + materialData.get_name() + " has a Steinmetz method with no ranges");
    }
    double minimumMaterialFrequency = std::numeric_limits<double>::max();
    double maximumMaterialFrequency = std::numeric_limits<double>::lowest();
    auto ranges = steinmetzData.get_ranges().value();  // bind a local: range-for over .value() of a temporary dangles
    for (auto& range : ranges) {
        if (!range.get_minimum_frequency()) {
            throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Missing minimum frequency in material " + materialData.get_name());
        }
        if (!range.get_maximum_frequency()) {
            throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Missing maximum frequency in material " + materialData.get_name());
        }
        minimumMaterialFrequency = std::min(minimumMaterialFrequency, range.get_minimum_frequency().value());
        maximumMaterialFrequency = std::max(maximumMaterialFrequency, range.get_maximum_frequency().value());
    }
    return {minimumMaterialFrequency, maximumMaterialFrequency};
}

bool CoreLossesModel::evaluates_steinmetz_ranges(const CoreLossesModel* model) {
    if (model == nullptr) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "evaluates_steinmetz_ranges: null core losses model");
    }
    return dynamic_cast<const CoreLossesSteinmetzModel*>(model) != nullptr &&
           dynamic_cast<const CoreLossesProprietaryModel*>(model) == nullptr;
}

bool CoreLossesModel::is_frequency_in_steinmetz_span(CoreMaterialDataOrNameUnion material, double frequency) {
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = get_steinmetz_fitted_span(material);
    return frequency >= minimumMaterialFrequency && frequency <= maximumMaterialFrequency;
}

SteinmetzCoreLossesMethodRangeDatum CoreLossesModel::get_steinmetz_coefficients(CoreMaterialDataOrNameUnion material, double frequency) {
    CoreMaterial materialData = resolve_core_material_for_losses(material);

    auto steinmetzData = method_data_of(materialData, "Steinmetz");
    if (!steinmetzData.get_ranges() || steinmetzData.get_ranges()->empty()) {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Material " + materialData.get_name() + " has a Steinmetz method with no ranges");
    }
    auto ranges = steinmetzData.get_ranges().value();
    for (size_t i = 0; i < ranges.size(); ++i) {
        if (!ranges[i].get_minimum_frequency()) {
            throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Missing minimum frequency in material " + materialData.get_name());
        }
        if (!ranges[i].get_maximum_frequency()) {
            throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Missing maximum frequency in material " + materialData.get_name());
        }

        if (frequency >= ranges[i].get_minimum_frequency().value() &&
            frequency <= ranges[i].get_maximum_frequency().value()) {
            return ranges[i];
        }
    }

    // ABT #1456: no range contains f. Below the lowest or above the highest fitted frequency this used to
    // return the nearest range, i.e. extrapolate a power law the data never constrained (a 1-5 MHz fit read
    // at 100 kHz gave 2-18 % of 3C95's loss). Both sides now throw, naming the material and its span.
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = get_steinmetz_fitted_span(materialData);
    // With Settings::allowMaterialDataExtrapolation on (an explicit opt-in, off by default) the range
    // nearest to f is carried past its edge, and a WARNING names the material, f and the span.
    auto nearestRange = [&]() {
        size_t nearestIndex = 0;
        double nearestDistance = std::numeric_limits<double>::max();
        for (size_t i = 0; i < ranges.size(); ++i) {
            double distance = std::max(ranges[i].get_minimum_frequency().value() - frequency,
                                       frequency - ranges[i].get_maximum_frequency().value());
            if (distance < nearestDistance) {
                nearestDistance = distance;
                nearestIndex = i;
            }
        }
        return ranges[nearestIndex];
    };
    if (frequency < minimumMaterialFrequency || frequency > maximumMaterialFrequency) {
        MaterialFrequencyOutOfSpanException outOfSpan(materialData.get_name(), "Steinmetz", frequency,
                                                      minimumMaterialFrequency, maximumMaterialFrequency);
        if (material_data_extrapolation_allowed(
                "Material " + materialData.get_name() + ": its Steinmetz loss coefficients are fitted from " +
                    format_quantity(minimumMaterialFrequency, "Hz") + " to " + format_quantity(maximumMaterialFrequency, "Hz") +
                    "; core losses outside that span are extrapolated from the nearest fitted range",
                {MaterialDataAskedQuantity::FREQUENCY, frequency,
                 std::string(frequency < minimumMaterialFrequency ? "below" : "above") + " that span"})) {
            return nearestRange();
        }
        throw outOfSpan;
    }

    if (material_data_extrapolation_allowed(
            "Material " + materialData.get_name() + ": its Steinmetz loss coefficients, fitted from " +
                format_quantity(minimumMaterialFrequency, "Hz") + " to " + format_quantity(maximumMaterialFrequency, "Hz") +
                ", leave gaps between their ranges; core losses in a gap are extrapolated from the nearest fitted range",
            {MaterialDataAskedQuantity::FREQUENCY, frequency, "in a gap"})) {
        return nearestRange();
    }
    throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT,
                               "Material " + materialData.get_name() + ": " + format_quantity(frequency, "Hz") +
                               " falls in a gap between its Steinmetz ranges (fitted from " +
                               format_quantity(minimumMaterialFrequency, "Hz") + " to " +
                               format_quantity(maximumMaterialFrequency, "Hz") +
                               "), where its data gives no core losses. Choose a material whose loss data covers this "
                               "frequency, or allow material data extrapolation");
}


// ABT #1517: a temperature factor ct(T) <= 0 is not a loss scale, so it must
// never score as a fit. These used to drop the temperature term there instead,
// which made an all-negative ct look like a good temperature-free fit — in the
// optimizer and in the best-of-restarts selection alike — and it was returned.
// The optimizer now sees a residual far larger than any real one (log10 units)
// and retreats; calculate_steinmetz_coefficients throws if no restart ends valid.
constexpr double invalidTemperatureFactorPenalty = 1e3;

double steinmetz_equation_with_temperature_and_log(double x[], double frequency, double magneticFluxDensityAcPeak, double temperature) {
    double temperatureCoefficient = x[3] - x[4] * temperature + x[5] * pow(temperature, 2);
    if (!(temperatureCoefficient > 0)) {
        return invalidTemperatureFactorPenalty;
    }
    return x[0] + frequency * x[1] + magneticFluxDensityAcPeak * x[2] + log10(temperatureCoefficient);
}
double steinmetz_equation_with_temperature_and_log(double x[], double logK, double alpha, double beta, double frequency, double magneticFluxDensityAcPeak, double temperature) {
    double temperatureCoefficient = x[0] - x[1] * temperature + x[2] * pow(temperature, 2);
    if (!(temperatureCoefficient > 0)) {
        return invalidTemperatureFactorPenalty;
    }
    return logK + frequency * alpha + magneticFluxDensityAcPeak * beta + log10(temperatureCoefficient);
}


double steinmetz_equation_log(double x[], double frequency, double magneticFluxDensityAcPeak) {
    if (x[1] < 0 || x[2] < 0) {
        return 0;
    }
    return x[0] + frequency * x[1] + magneticFluxDensityAcPeak * x[2];
}

double steinmetz_equation(double x[], double frequency, double magneticFluxDensityAcPeak) {
    // for(int i=0; i<10; ++i) {
    //     if (x[i] < 0) {
    //         return 0;
    //     }
    // }

    return x[0] * pow(frequency, x[1]) * pow(magneticFluxDensityAcPeak, x[2]);
}

void steinmetz_equation_func(double *p, double *x, int m, int n, void *data) {
    double* aux = static_cast <double*> (data);

    for(int i=0; i<n; ++i) {
        auto frequency = aux[3 + 2 * i];
        auto magneticFluxDensityAcPeak = aux[3 + 2 * i + 1];
        x[i]=steinmetz_equation_log(p, frequency, magneticFluxDensityAcPeak);
    }

    // x[0] = pow(10, x[0]);
}

void steinmetz_equation_with_temperature_func(double *p, double *x, int m, int n, void *data) {
    double* aux = static_cast <double*> (data);

    for(int i=0; i<n; ++i) {
        auto frequency = aux[3 + 3 * i];
        auto magneticFluxDensityAcPeak = aux[3 + 3 * i + 1];
        auto temperature = aux[3 + 3 * i + 2];
        x[i]=steinmetz_equation_with_temperature_and_log(p, frequency, magneticFluxDensityAcPeak, temperature);
    }
}


// ABT #1529: a range whose loss points span exactly two temperatures fixes one temperature ratio,
// so only a linear ct(T) = ct0 - ct1 * T is determined (ct2 held at 0). k/alpha/beta are fitted
// first at one of the two temperatures, as the near-100 C path does, then p = {ct0, ct1}.
void steinmetz_equation_first_only_linear_temperature_func(double *p, double *x, int m, int n, void *data) {
    double* aux = static_cast <double*> (data);
    double temperatureCoefficients[3] = {p[0], p[1], 0.0};

    for(int i=0; i<n; ++i) {
        auto frequency = aux[3 + 3 * i];
        auto magneticFluxDensityAcPeak = aux[3 + 3 * i + 1];
        auto temperature = aux[3 + 3 * i + 2];
        x[i]=steinmetz_equation_with_temperature_and_log(temperatureCoefficients, aux[0], aux[1], aux[2], frequency, magneticFluxDensityAcPeak, temperature);
    }
}

void steinmetz_equation_first_no_temperature_func(double *p, double *x, int m, int n, void *data) {
    double* aux = static_cast <double*> (data);

    for(int i=0; i<n; ++i) {
        auto frequency = aux[2 * i];
        auto magneticFluxDensityAcPeak = aux[2 * i + 1];
        x[i]=steinmetz_equation_log(p, frequency, magneticFluxDensityAcPeak);
    }
}

void steinmetz_equation_first_only_temperature_func(double *p, double *x, int m, int n, void *data) {
    double* aux = static_cast <double*> (data);
    double logK = aux[0];
    double alpha = aux[1];
    double beta = aux[2];

    for(int i=0; i<n; ++i) {
        auto frequency = aux[3 + 3 * i];
        auto magneticFluxDensityAcPeak = aux[3 + 3 * i + 1];
        auto temperature = aux[3 + 3 * i + 2];
        x[i]=steinmetz_equation_with_temperature_and_log(p, logK, alpha, beta, frequency, magneticFluxDensityAcPeak, temperature);
    }
}

std::pair<std::vector<SteinmetzCoreLossesMethodRangeDatum>, std::vector<double>> CoreLossesSteinmetzModel::calculate_steinmetz_coefficients(std::vector<VolumetricLossesPoint> volumetricLosses, std::vector<std::pair<double, double>> ranges) {
    std::vector<double> bestErrorPerRange;
    std::vector<SteinmetzCoreLossesMethodRangeDatum> steinmetzCoefficientsPerRange;

    double opts[5], info[10];

    double lmInitMu = 1e-03;
    double lmStopThresh = 1e-25;
    double lmDiffDelta = 1e-19;

    opts[0]= lmInitMu;
    opts[1]= lmStopThresh;
    opts[2]= lmStopThresh;
    opts[3]= lmStopThresh;
    opts[4]= lmDiffDelta;

    size_t loopIterations = 6;

    std::vector<double> distinctTemperatures;
    for (size_t index = 0; index < volumetricLosses.size(); ++index) {
        auto temperature = volumetricLosses[index].get_temperature();
        if (std::find(distinctTemperatures.begin(), distinctTemperatures.end(), temperature) == distinctTemperatures.end()) {
            distinctTemperatures.push_back(temperature);
        }
    }
    size_t cleaningNumberInputs = distinctTemperatures.size() > 1? 3 : 2;

    // Minimum chunk size for the range merging below; each range then decides its own model.
    size_t cleaningNumberUnknowns = cleaningNumberInputs == 3? 6 : 3;

    std::vector<std::vector<VolumetricLossesPoint>> volumetricLossesChunks;

    if (ranges.size() > 1) {
        for (size_t index = 0; index < ranges.size(); ++index) {
            volumetricLossesChunks.push_back(std::vector<VolumetricLossesPoint>());
        }
        for (auto volumetricLoss : volumetricLosses) {
            auto frequency = volumetricLoss.get_magnetic_flux_density().get_frequency();
            for (size_t chunkIndex = 0; chunkIndex < ranges.size(); ++chunkIndex) {
                if (ranges[chunkIndex].first * 0.8 <= frequency && frequency <= ranges[chunkIndex].second * 1.2) {
                    volumetricLossesChunks[chunkIndex].push_back(volumetricLoss);
                }
            }
        }
    }
    else {
        volumetricLossesChunks = {volumetricLosses};
    }

    // We remove empty or too small chunks
    bool continueCleaning = true;
    while (continueCleaning) {
        continueCleaning = false;        
        for (size_t chunkIndex = 0; chunkIndex < volumetricLossesChunks.size(); ++chunkIndex) {
            auto volumetricLossesChunk = volumetricLossesChunks[chunkIndex];

            if (volumetricLossesChunk.size() <= cleaningNumberUnknowns) {
                if (chunkIndex == 0 && volumetricLossesChunks.size() == 1) {
                    if (volumetricLossesChunks[0].size() > 3) {
                        cleaningNumberInputs = 2;
                        cleaningNumberUnknowns = 3;
                        break;
                    }
                    else {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT, "Too few points");
                    }
                }
                else if (chunkIndex == 0) {
                    for (auto volumetricLosses : volumetricLossesChunk) {
                        volumetricLossesChunks[1].push_back(volumetricLosses);
                        ranges[1] = {ranges[0].first, ranges[1].second};
                    }
                    ranges.erase(ranges.begin() + chunkIndex);
                    volumetricLossesChunks.erase(volumetricLossesChunks.begin() + chunkIndex);
                    continueCleaning = true;        
                    break;
                }
                else {
                    for (auto volumetricLosses : volumetricLossesChunk) {
                        volumetricLossesChunks[chunkIndex - 1].push_back(volumetricLosses);
                        ranges[chunkIndex - 1] = {ranges[chunkIndex - 1].first, ranges[chunkIndex].second};
                    }
                    ranges.erase(ranges.begin() + chunkIndex);
                    volumetricLossesChunks.erase(volumetricLossesChunks.begin() + chunkIndex);
                    continueCleaning = true;        
                    break;
                }
            }
        }
    }

    // ABT #168: refuse under-determined fits loudly instead of returning
    // whatever the optimizer leaves near its seed values. Alpha needs
    // frequency variation and beta needs flux-density variation within each
    // fitted range.
    for (size_t chunkIndex = 0; chunkIndex < volumetricLossesChunks.size(); ++chunkIndex) {
        std::vector<double> distinctFrequencies;
        std::vector<double> distinctFluxDensities;
        for (auto& point : volumetricLossesChunks[chunkIndex]) {
            double frequency = point.get_magnetic_flux_density().get_frequency();
            double peak = point.get_magnetic_flux_density().get_magnetic_flux_density()->get_processed()->get_peak().value();
            if (std::find(distinctFrequencies.begin(), distinctFrequencies.end(), frequency) == distinctFrequencies.end()) {
                distinctFrequencies.push_back(frequency);
            }
            if (std::find(distinctFluxDensities.begin(), distinctFluxDensities.end(), peak) == distinctFluxDensities.end()) {
                distinctFluxDensities.push_back(peak);
            }
        }
        if (distinctFrequencies.size() < 2) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT,
                "Cannot fit Steinmetz alpha for range [" + std::to_string(ranges[chunkIndex].first) + ", " + std::to_string(ranges[chunkIndex].second) +
                "] Hz: all its loss points share the same frequency. Provide points at two or more frequencies per range.");
        }
        if (distinctFluxDensities.size() < 2) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT,
                "Cannot fit Steinmetz beta for range [" + std::to_string(ranges[chunkIndex].first) + ", " + std::to_string(ranges[chunkIndex].second) +
                "] Hz: all its loss points share the same flux density. Provide points at two or more flux densities per range.");
        }
    }

    for (size_t chunkIndex = 0; chunkIndex < volumetricLossesChunks.size(); ++chunkIndex) {
        double bestError = DBL_MAX;
        double initialState = 10;
        std::vector<double> bestCoefficients;
        auto volumetricLossesChunk = volumetricLossesChunks[chunkIndex];
        // ABT #1529: how many temperature coefficients a range can carry is decided by ITS OWN
        // points, not by the whole data set: three ct unknowns need three distinct temperatures
        // in the range (full quadratic ct), two give a linear ct (ct2 = 0), and one gives none
        // (k/alpha/beta only). Deciding it globally fitted a full quadratic through one or two
        // temperatures and returned values such as ct(100 C) = -2e6.
        std::vector<double> chunkTemperatures;
        for (auto& point : volumetricLossesChunk) {
            if (std::find(chunkTemperatures.begin(), chunkTemperatures.end(), point.get_temperature()) == chunkTemperatures.end()) {
                chunkTemperatures.push_back(point.get_temperature());
            }
        }
        // A range also needs more points than unknowns: one with too few points for the
        // temperature terms its temperatures would allow drops to the next smaller model.
        size_t temperatureLevels = chunkTemperatures.size();
        if (temperatureLevels >= 3 && volumetricLossesChunk.size() <= 6) {
            temperatureLevels = 2;
        }
        if (temperatureLevels == 2 && volumetricLossesChunk.size() <= 5) {
            temperatureLevels = 1;
        }
        if (volumetricLossesChunk.size() <= 3) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT,
                "Cannot fit Steinmetz coefficients for range [" + std::to_string(ranges[chunkIndex].first) + ", " +
                std::to_string(ranges[chunkIndex].second) + "] Hz: " + std::to_string(volumetricLossesChunk.size()) +
                " loss points do not determine k, alpha and beta.");
        }
        const size_t numberInputs = temperatureLevels > 1 ? 3 : 2;
        const bool linearTemperatureFactor = temperatureLevels == 2;
        const size_t numberUnknowns = temperatureLevels >= 3 ? 6 : (linearTemperatureFactor ? 5 : 3);
        for (size_t loopIndex = 0; loopIndex < loopIterations; ++loopIndex) {
            size_t numberElements = volumetricLossesChunk.size();
            size_t numberElements100C = 0;

            std::vector<double> volumetricLossesArray(numberElements);

            for (size_t index = 0; index < numberElements; ++index) {
                volumetricLossesArray[index] = log10(volumetricLossesChunk[index].get_value());
                auto temperature = volumetricLossesChunk[index].get_temperature();
                if (temperature >= 90 && temperature <= 110) {
                    numberElements100C++;
                }
            }

            // Always six slots: a linear fit leaves ct2 = 0, a temperature-free fit ignores 3..5.
            std::vector<double> coefficients(6, 0.0);
            for (size_t index = 0; index < numberUnknowns; ++index) {
                coefficients[index] = initialState;
            }

            std::vector<double> volumetricLossesInputs(3 + numberElements * numberInputs);
            for (size_t index = 0; index < numberElements; ++index) {
                volumetricLossesInputs[3 + numberInputs * index] = log10(volumetricLossesChunk[index].get_magnetic_flux_density().get_frequency());
                volumetricLossesInputs[3 + numberInputs * index + 1] = log10(volumetricLossesChunk[index].get_magnetic_flux_density().get_magnetic_flux_density()->get_processed()->get_peak().value());
                if (numberInputs == 3) {
                    volumetricLossesInputs[3 + numberInputs * index + 2] = volumetricLossesChunk[index].get_temperature();
                }
            }

            if (numberInputs == 2) {
                // ABT #168: single-temperature inputs are packed with stride 2
                // (log f, log B), but steinmetz_equation_with_temperature_func
                // reads with stride 3 — the optimizer fitted misaligned garbage
                // and silently returned near-seed coefficients. Use the
                // stride-2 objective, which fits the reduced k/alpha/beta model.
                OpenMagnetics::eigen_levmar_dif(steinmetz_equation_func, coefficients.data(), volumetricLossesArray.data(), numberUnknowns, numberElements, 10000, opts, info, NULL, NULL, static_cast<void*>(volumetricLossesInputs.data()));
            }
            else if (linearTemperatureFactor) {
                // Reference temperature: the one with more points, a tie going to the one nearer
                // 100 C. k/alpha/beta are fitted there, so ct(reference) comes out near 1.
                double referenceTemperature = chunkTemperatures[0];
                size_t referenceCount = 0;
                for (auto candidate : chunkTemperatures) {
                    size_t count = std::count_if(volumetricLossesChunk.begin(), volumetricLossesChunk.end(),
                                                 [&](const VolumetricLossesPoint& point) { return point.get_temperature() == candidate; });
                    if (count > referenceCount ||
                        (count == referenceCount && fabs(candidate - 100) < fabs(referenceTemperature - 100))) {
                        referenceTemperature = candidate;
                        referenceCount = count;
                    }
                }
                std::vector<double> referenceInputs;
                std::vector<double> referenceArray;
                for (size_t index = 0; index < numberElements; ++index) {
                    if (volumetricLossesChunk[index].get_temperature() == referenceTemperature) {
                        referenceArray.push_back(volumetricLossesArray[index]);
                        referenceInputs.push_back(volumetricLossesInputs[3 + numberInputs * index]);
                        referenceInputs.push_back(volumetricLossesInputs[3 + numberInputs * index + 1]);
                    }
                }
                if (referenceArray.size() <= 3) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT,
                        "Cannot fit Steinmetz coefficients for range [" + std::to_string(ranges[chunkIndex].first) + ", " +
                        std::to_string(ranges[chunkIndex].second) + "] Hz: its two temperatures leave " +
                        std::to_string(referenceArray.size()) + " points at " + std::to_string(referenceTemperature) +
                        " C, too few for k, alpha and beta.");
                }
                std::vector<double> referenceCoefficients(3, initialState);
                OpenMagnetics::eigen_levmar_dif(steinmetz_equation_first_no_temperature_func, referenceCoefficients.data(), referenceArray.data(), 3, referenceArray.size(), 10000, opts, info, NULL, NULL, static_cast<void*>(referenceInputs.data()));
                for (size_t index = 0; index < 3; ++index) {
                    coefficients[index] = referenceCoefficients[index];
                    volumetricLossesInputs[index] = referenceCoefficients[index];
                }
                std::vector<double> linearCoefficients = {1.0, 0.0};
                OpenMagnetics::eigen_levmar_dif(steinmetz_equation_first_only_linear_temperature_func, linearCoefficients.data(), volumetricLossesArray.data(), 2, numberElements, 10000, opts, info, NULL, NULL, static_cast<void*>(volumetricLossesInputs.data()));
                coefficients[3] = linearCoefficients[0];
                coefficients[4] = linearCoefficients[1];
                coefficients[5] = 0.0;
            }
            else if (numberInputs == 3 && numberElements100C >= 3) {
                std::vector<double> tempCoefficients(3);
                for (size_t index = 0; index < 3; ++index) {
                    tempCoefficients[index] = initialState;
                }

                std::vector<double> tempVolumetricLossesInputs(numberElements100C * 2);
                std::vector<double> tempVolumetricLossesArray(numberElements100C);
                size_t index100C = 0;
                for (size_t index = 0; index < numberElements; ++index) {
                    if (volumetricLossesChunk[index].get_temperature() >= 90 && volumetricLossesChunk[index].get_temperature() <= 110) {
                        tempVolumetricLossesArray[index100C] = log10(volumetricLossesChunk[index].get_value());
                        tempVolumetricLossesInputs[2 * index100C] = log10(volumetricLossesChunk[index].get_magnetic_flux_density().get_frequency());
                        tempVolumetricLossesInputs[2 * index100C + 1] = log10(volumetricLossesChunk[index].get_magnetic_flux_density().get_magnetic_flux_density()->get_processed()->get_peak().value());
                        index100C++;
                    }
                }

                OpenMagnetics::eigen_levmar_dif(steinmetz_equation_first_no_temperature_func, tempCoefficients.data(), tempVolumetricLossesArray.data(), 3, numberElements100C, 10000, opts, info, NULL, NULL, static_cast<void*>(tempVolumetricLossesInputs.data()));
                coefficients[0] = tempCoefficients[0];
                coefficients[1] = tempCoefficients[1];
                coefficients[2] = tempCoefficients[2];
                volumetricLossesInputs[0] = tempCoefficients[0];
                volumetricLossesInputs[1] = tempCoefficients[1];
                volumetricLossesInputs[2] = tempCoefficients[2];

                // Start ct at 1 (ct0 = 1, ct1 = ct2 = 0): k/alpha/beta were just
                // fitted near 100 C, so "no temperature dependence" is the exact
                // starting model, and it is valid (ct > 0) at every temperature.
                tempCoefficients = {1.0, 0.0, 0.0};
                OpenMagnetics::eigen_levmar_dif(steinmetz_equation_first_only_temperature_func, tempCoefficients.data(), volumetricLossesArray.data(), 3, numberElements, 10000, opts, info, NULL, NULL, static_cast<void*>(volumetricLossesInputs.data()));
                coefficients[3] = tempCoefficients[0];
                coefficients[4] = tempCoefficients[1];
                coefficients[5] = tempCoefficients[2];
            }
            else {
                OpenMagnetics::eigen_levmar_dif(steinmetz_equation_with_temperature_func, coefficients.data(), volumetricLossesArray.data(), numberUnknowns, numberElements, 10000, opts, info, NULL, NULL, static_cast<void*>(volumetricLossesInputs.data()));
            }

            double errorAverage = 0;
            for (size_t index = 0; index < numberElements; ++index) {
                auto frequency = volumetricLossesInputs[3 + numberInputs * index];
                auto magneticFluxDensityAcPeak = volumetricLossesInputs[3 + numberInputs * index + 1];
                double modeledVolumetricLosses = 0;
                if (numberInputs == 3) {
                    auto temperature = volumetricLossesInputs[3 + numberInputs * index + 2];
                    modeledVolumetricLosses = steinmetz_equation_with_temperature_and_log(coefficients.data(), frequency, magneticFluxDensityAcPeak, temperature);
                }
                else {
                    modeledVolumetricLosses = steinmetz_equation_log(coefficients.data(), frequency, magneticFluxDensityAcPeak);
                }
                double error = fabs(pow(10, volumetricLossesArray[index]) - pow(10, modeledVolumetricLosses)) / pow(10, volumetricLossesArray[index]);
                errorAverage += error;
            }


            errorAverage /= numberElements;
            initialState /= 10;

            if (errorAverage < bestError) {
                bestError = errorAverage;
                bestCoefficients = coefficients;
                bestCoefficients[0] = pow(10, std::max(bestCoefficients[0], -15.0));
            }
        }
        if (bestCoefficients.empty()) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT,
                "Cannot fit Steinmetz coefficients for range [" + std::to_string(ranges[chunkIndex].first) + ", " +
                std::to_string(ranges[chunkIndex].second) + "] Hz: no restart produced a finite fit error.");
        }
        if (numberInputs == 3) {
            for (auto& point : volumetricLossesChunk) {
                double temperature = point.get_temperature();
                double factor = bestCoefficients[3] - bestCoefficients[4] * temperature + bestCoefficients[5] * pow(temperature, 2);
                if (!(factor > 0)) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT,
                        "Cannot fit Steinmetz temperature coefficients for range [" + std::to_string(ranges[chunkIndex].first) + ", " +
                        std::to_string(ranges[chunkIndex].second) + "] Hz: no restart gives ct(T) > 0 at " + std::to_string(temperature) +
                        " C (ct0=" + std::to_string(bestCoefficients[3]) + ", ct1=" + std::to_string(bestCoefficients[4]) +
                        ", ct2=" + std::to_string(bestCoefficients[5]) + ").");
                }
            }
        }
        SteinmetzCoreLossesMethodRangeDatum steinmetzCoreLossesMethodRangeDatum;
        steinmetzCoreLossesMethodRangeDatum.set_k(bestCoefficients[0]);
        steinmetzCoreLossesMethodRangeDatum.set_alpha(bestCoefficients[1]);
        steinmetzCoreLossesMethodRangeDatum.set_beta(bestCoefficients[2]);
        if (numberInputs == 3) {
            steinmetzCoreLossesMethodRangeDatum.set_ct0(bestCoefficients[3]);
            steinmetzCoreLossesMethodRangeDatum.set_ct1(bestCoefficients[4]);
            steinmetzCoreLossesMethodRangeDatum.set_ct2(bestCoefficients[5]);
        }
        steinmetzCoreLossesMethodRangeDatum.set_minimum_frequency(ranges[chunkIndex].first);
        steinmetzCoreLossesMethodRangeDatum.set_maximum_frequency(ranges[chunkIndex].second);
        steinmetzCoefficientsPerRange.push_back(steinmetzCoreLossesMethodRangeDatum);
        bestErrorPerRange.push_back(bestError);
    }

    return {steinmetzCoefficientsPerRange, bestErrorPerRange};
};

// ============================================================================
// Records of many switching cycles (ABT #1636)
// ============================================================================
//
// A boost PFC or Vienna inductor is excited over one line period: the record spans the line period
// (its excitation frequency is the line's, or the switching frequency as Kirchhoff labels it) while
// its flux carries a switching-frequency ripple, one minor loop per switching cycle, riding on the
// line-frequency envelope. Evaluated as one periodic excitation, every model priced that record at one
// frequency: at a line harmonic the Steinmetz family read a 60 Hz loop (ferrite ~0 W), and the whole
// envelope swing became a single loop (powder, tens of watts, also at the switching frequency).
//
// The core loss of such a record is the composite of its loops: the minor loop of every switching
// cycle, each at its own frequency 1/T_k, with its own swing and its own local DC flux, averaged
// over the record, plus the major loop the envelope traces once per record. The record is
// split at its flux valleys (one valley per switching cycle); each cycle is closed by removing the
// envelope's drift across it, linearly in time, which keeps the cycle's time-averaged flux (the
// envelope's value there) and leaves the ripple the cycle's own. The cycle-averaged flux at each
// cycle's centre is the envelope.

namespace {

struct PiecewiseLinearSummary {
    double maximum;
    double minimum;
    double maximumTime;
    double average;
    double rms;
};

// Exact time average and rms of a piecewise-linear signal over its samples' span.
PiecewiseLinearSummary summarize_piecewise_linear(const std::vector<double>& time, const std::vector<double>& data) {
    if (time.size() != data.size() || data.size() < 2) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Switching cycle of a line-cycle excitation: " + std::to_string(data.size()) + " samples and " +
            std::to_string(time.size()) + " time points; a cycle needs at least two of each, as many times as samples");
    }
    PiecewiseLinearSummary summary;
    summary.maximum = data[0];
    summary.minimum = data[0];
    summary.maximumTime = time[0];
    double integral = 0;
    double integralOfSquare = 0;
    for (size_t i = 0; i < data.size(); ++i) {
        if (data[i] > summary.maximum) {
            summary.maximum = data[i];
            summary.maximumTime = time[i];
        }
        summary.minimum = std::min(summary.minimum, data[i]);
        if (i + 1 < data.size()) {
            double timeDifference = time[i + 1] - time[i];
            integral += (data[i] + data[i + 1]) / 2 * timeDifference;
            integralOfSquare += (data[i] * data[i] + data[i] * data[i + 1] + data[i + 1] * data[i + 1]) / 3 * timeDifference;
        }
    }
    double duration = time.back() - time.front();
    summary.average = integral / duration;
    summary.rms = sqrt(integralOfSquare / duration);
    return summary;
}

// A measured (CUSTOM) signal descriptor of one loop, its processed fields following MKF's CUSTOM
// conventions (offset = the time-weighted mean, ABT #2718; peak = the larger magnitude of the two extremes).
SignalDescriptor make_loop_signal(std::vector<double> time, std::vector<double> data) {
    auto summary = summarize_piecewise_linear(time, data);
    double duration = time.back() - time.front();
    ProcessedWaveform processed;
    processed.set_label(WaveformLabel::CUSTOM);
    processed.set_offset(summary.average);
    processed.set_peak_to_peak(summary.maximum - summary.minimum);
    processed.set_peak(std::max(summary.maximum, -summary.minimum));
    processed.set_positive_peak(summary.maximum);
    processed.set_negative_peak(summary.minimum);
    processed.set_average(summary.average);
    processed.set_rms(summary.rms);
    processed.set_duty_cycle((summary.maximumTime - time.front()) / duration);

    Waveform waveform;
    waveform.set_data(std::move(data));
    waveform.set_time(std::move(time));
    SignalDescriptor signal;
    signal.set_waveform(std::move(waveform));
    signal.set_processed(std::move(processed));
    return signal;
}

// make_loop_signal(time, data).get_processed()->get_offset(), without building the signal.
double loop_signal_offset(const std::vector<double>& time, const std::vector<double>& data) {
    return summarize_piecewise_linear(time, data).average;
}

// A periodic record read at `time` by linear interpolation, wrapping from its last sample to its first
// one period later. Both records must lie inside one period. The period is the line record's duration,
// not 1 / the excitation's frequency: a line-cycle excitation may carry the switching frequency.
std::vector<double> magnetizing_current_on_time_base(const Waveform& waveform, const std::vector<double>& time, double period) {
    const auto& dataAll = waveform.get_data();
    if (!waveform.get_time()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core losses: the line-cycle magnetizing current has no time axis");
    }
    std::vector<double> sourceTime = waveform.get_time().value();
    if (dataAll.size() < 2 || sourceTime.size() != dataAll.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Core losses: the line-cycle magnetizing current has " + std::to_string(dataAll.size()) + " samples and " +
            std::to_string(sourceTime.size()) + " time points");
    }
    if (!(period > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core losses: the line-cycle flux density record has no duration");
    }
    const double tolerance = period * 1e-6;
    if (!std::is_sorted(sourceTime.begin(), sourceTime.end())) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core losses: the line-cycle magnetizing current's time axis is not ascending");
    }
    // A stored record may run past its period by samples that repeat the ones a period earlier (PFC_Inputs.mas.json:
    // 4087 samples on 0..T+dt, the sample at T+dt bit-identical to the one at dt): a closed periodic record with its
    // wrap samples written out. Such a sample carries nothing new, so it is dropped; a sample past the period that is
    // not an exact repeat of a stored sample one period earlier is a record longer than the period, and is refused below.
    size_t sourceSize = sourceTime.size();
    while (sourceSize > 2 && sourceTime[sourceSize - 1] - sourceTime.front() > period + tolerance) {
        const double wrappedTime = sourceTime[sourceSize - 1] - period;
        auto match = std::lower_bound(sourceTime.begin(), sourceTime.begin() + static_cast<std::ptrdiff_t>(sourceSize) - 1, wrappedTime - tolerance);
        const bool repeats = match != sourceTime.begin() + static_cast<std::ptrdiff_t>(sourceSize) - 1 &&
                             std::abs(*match - wrappedTime) <= tolerance &&
                             dataAll[static_cast<size_t>(match - sourceTime.begin())] == dataAll[sourceSize - 1];
        if (!repeats) {
            break;
        }
        --sourceSize;
    }
    sourceTime.resize(sourceSize);
    const std::vector<double> data(dataAll.begin(), dataAll.begin() + static_cast<std::ptrdiff_t>(sourceSize));
    if (sourceTime.back() - sourceTime.front() > period + tolerance || time.back() - time.front() > period + tolerance) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Core losses: the line-cycle magnetizing current (" + std::to_string(sourceTime.back() - sourceTime.front()) +
            " s) and flux density (" + std::to_string(time.back() - time.front()) + " s) records must each lie inside one period of " +
            std::to_string(period) + " s to be split together");
    }
    std::vector<double> result;
    result.reserve(time.size());
    for (double t : time) {
        // The bracketing samples, the record extended one period either side to wrap.
        auto upper = std::upper_bound(sourceTime.begin(), sourceTime.end(), t);
        double t0, t1, y0, y1;
        if (upper == sourceTime.begin()) {
            t0 = sourceTime.back() - period;
            y0 = data.back();
            t1 = sourceTime.front();
            y1 = data.front();
        }
        else if (upper == sourceTime.end()) {
            t0 = sourceTime.back();
            y0 = data.back();
            t1 = sourceTime.front() + period;
            y1 = data.front();
        }
        else {
            size_t i = static_cast<size_t>(upper - sourceTime.begin());
            t0 = sourceTime[i - 1];
            y0 = data[i - 1];
            t1 = sourceTime[i];
            y1 = data[i];
        }
        result.push_back(t1 > t0 ? y0 + (y1 - y0) * (t - t0) / (t1 - t0) : y0);
    }
    return result;
}

} // namespace

namespace {

bool same_split_bits(const std::vector<double>& a, const std::vector<double>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

// What split_into_switching_cycles reads of a waveform, as a memo key: every field, compared bitwise.
struct SplitWaveformKey {
    std::vector<double> data;
    std::optional<std::vector<double>> time;
    std::optional<int64_t> numberPeriods;
    std::optional<WaveformLabel> ancillaryLabel;

    explicit SplitWaveformKey(const Waveform& waveform)
        : data(waveform.get_data()), time(mas_access::time_ref(waveform)), numberPeriods(waveform.get_number_periods()),
          ancillaryLabel(waveform.get_ancillary_label()) {}

    bool matches(const Waveform& waveform) const {
        if (numberPeriods != waveform.get_number_periods() || ancillaryLabel != waveform.get_ancillary_label()) {
            return false;
        }
        if (!same_split_bits(data, waveform.get_data())) {
            return false;
        }
        const auto& otherTime = mas_access::time_ref(waveform);
        return time.has_value() == otherTime.has_value() && (!time || same_split_bits(*time, *otherTime));
    }
};

// The waveform a split reads from a signal: the signal's waveform, if it has one.
const std::optional<Waveform>* split_waveform(const std::optional<SignalDescriptor>& signal) {
    return signal ? &mas_access::waveform_ref(*signal) : nullptr;
}

bool same_split_key(const std::optional<SplitWaveformKey>& key, const std::optional<SignalDescriptor>& signal) {
    const auto* waveform = split_waveform(signal);
    bool present = waveform && waveform->has_value();
    return key.has_value() == present && (!key || key->matches(waveform->value()));
}

// A split of a sampled flux density reads nothing but the excitation's frequency, the flux density's
// waveform and the magnetizing current's waveform (standardize_waveform only adds the time axis
// from the frequency when the waveform has none), so those, bit for bit, are the whole key. The core
// losses split the same excitation more than once per evaluation (the temperature-factor data end and
// the losses, at every temperature of the loss-temperature solve). Per thread, the last few
// excitations, most recent first; a throwing split stores nothing.
std::optional<SwitchingCyclesRecord> split_into_switching_cycles_uncached(const OperatingPointExcitation& excitation);

struct SplitMemoEntry {
    double frequency;
    std::optional<SplitWaveformKey> fluxDensity;
    std::optional<SplitWaveformKey> magnetizingCurrent;
    std::shared_ptr<const SwitchingCyclesRecord> record;
};

constexpr size_t splitMemoEntries = 4;

std::shared_ptr<const SwitchingCyclesRecord> shared_record(std::optional<SwitchingCyclesRecord>&& record) {
    return record ? std::make_shared<const SwitchingCyclesRecord>(std::move(*record)) : nullptr;
}

} // namespace

std::optional<SwitchingCyclesRecord> CoreLossesModel::split_into_switching_cycles(const OperatingPointExcitation& excitation) {
    auto record = split_into_switching_cycles_shared(excitation);
    if (!record) {
        return std::nullopt;
    }
    return *record;
}

std::shared_ptr<const SwitchingCyclesRecord> CoreLossesModel::split_into_switching_cycles_shared(const OperatingPointExcitation& excitation) {
    const auto* fluxDensityWaveform = split_waveform(mas_access::magnetic_flux_density_ref(excitation));
    if (!fluxDensityWaveform || !fluxDensityWaveform->has_value()) {
        return shared_record(split_into_switching_cycles_uncached(excitation));
    }
    thread_local std::vector<SplitMemoEntry> memo;
    const double frequency = excitation.get_frequency();
    for (size_t i = 0; i < memo.size(); ++i) {
        auto& entry = memo[i];
        if (std::memcmp(&entry.frequency, &frequency, sizeof(double)) == 0 &&
            same_split_key(entry.fluxDensity, mas_access::magnetic_flux_density_ref(excitation)) &&
            same_split_key(entry.magnetizingCurrent, mas_access::magnetizing_current_ref(excitation))) {
            std::rotate(memo.begin(), memo.begin() + static_cast<std::ptrdiff_t>(i), memo.begin() + static_cast<std::ptrdiff_t>(i) + 1);
            return memo.front().record;
        }
    }
    auto record = shared_record(split_into_switching_cycles_uncached(excitation));
    SplitMemoEntry entry{frequency, SplitWaveformKey(fluxDensityWaveform->value()), std::nullopt, record};
    if (const auto* magnetizingCurrentWaveform = split_waveform(mas_access::magnetizing_current_ref(excitation));
        magnetizingCurrentWaveform && magnetizingCurrentWaveform->has_value()) {
        entry.magnetizingCurrent.emplace(magnetizingCurrentWaveform->value());
    }
    if (memo.size() == splitMemoEntries) {
        memo.pop_back();
    }
    memo.insert(memo.begin(), std::move(entry));
    return record;
}

namespace {

std::optional<SwitchingCyclesRecord> split_into_switching_cycles_uncached(const OperatingPointExcitation& excitation) {
    if (!excitation.get_magnetic_flux_density()) {
        return std::nullopt;  // nothing to split; the model reports the missing flux density itself
    }
    auto fluxDensity = excitation.get_magnetic_flux_density().value();
    if (!fluxDensity.get_waveform() && !fluxDensity.get_harmonics()) {
        return std::nullopt;  // processed-only: an analytical shape, one period by construction
    }
    if (fluxDensity.get_waveform() && fluxDensity.get_waveform()->get_data().size() < 2 * CoreLossesModel::minimumSwitchingCyclesInRecord + 1) {
        return std::nullopt;  // too few samples to hold that many cycles
    }
    fluxDensity = Inputs::standardize_waveform(fluxDensity, excitation.get_frequency());
    const auto& fluxDensityWaveform = mas_access::waveform_ref(fluxDensity).value();
    const auto& fluxDensityData = fluxDensityWaveform.get_data();
    const auto& fluxDensityTime = mas_access::time_ref(fluxDensityWaveform).value();
    // A record spans one period of its excitation's frequency, the line frequency for a line-cycle
    // record; a record labelled with another frequency is refused, not re-read (ABT #1467).
    WaveformProcessor::check_time_axis_spans_one_period(fluxDensityTime, excitation.get_frequency());
    if (fluxDensityData.size() != fluxDensityTime.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Core losses: the flux density waveform has " + std::to_string(fluxDensityData.size()) + " samples and " +
            std::to_string(fluxDensityTime.size()) + " time points");
    }
    if (fluxDensityData.size() < 2 * CoreLossesModel::minimumSwitchingCyclesInRecord + 1) {
        return std::nullopt;
    }
    auto switchingCycleValleys = Inputs::find_switching_cycle_valleys(fluxDensityTime, fluxDensityData);
    if (!switchingCycleValleys) {
        return std::nullopt;
    }
    // One switching period per cycle (ABT #2522, Alf 2026-11-27): near a line zero crossing a cycle without a flux
    // reversal spans several periods and a reversal far smaller than the ripple closes a cycle of a few samples
    // (Inputs::regularize_switching_cycle_valleys). The drives AFE record (2048 samples, 8 kHz on 50 Hz) had one cycle
    // of 37 samples (3 periods) and one of 2 among cycles of 12-13.
    auto valleys = Inputs::regularize_switching_cycle_valleys(fluxDensityTime, fluxDensityData, switchingCycleValleys.value());
    double recordDuration = fluxDensityTime.back() - fluxDensityTime.front();

    // The magnetizing current is split with the flux (the loss-factor model prices the magnetizing
    // current, not the flux). The two records need not share samples: the flux is often stored
    // compressed to its corners while the current is uniformly sampled over [0, T) (ABT #1745: a
    // 10942-corner flux against a 16384-sample current, and the current was dropped, so every
    // loss-factor material threw). Off a shared grid the current is read on the flux's time base by
    // linear interpolation, the record wrapping at its period (the flux record's duration).
    std::optional<std::vector<double>> magnetizingCurrentData;
    if (excitation.get_magnetizing_current() && excitation.get_magnetizing_current()->get_waveform()) {
        auto magnetizingCurrentWaveform = excitation.get_magnetizing_current()->get_waveform().value();
        if (magnetizingCurrentWaveform.get_data().size() == fluxDensityData.size() &&
            (!magnetizingCurrentWaveform.get_time() || magnetizingCurrentWaveform.get_time().value() == fluxDensityTime)) {
            magnetizingCurrentData = magnetizingCurrentWaveform.get_data();
        }
        else {
            magnetizingCurrentData = magnetizing_current_on_time_base(magnetizingCurrentWaveform, fluxDensityTime, recordDuration);
        }
    }

    SwitchingCyclesRecord record;
    record.cycles.reserve(valleys.size());
    record.durations.reserve(valleys.size());
    std::vector<double> envelopeTime;
    std::vector<double> envelopeFluxDensity;
    std::vector<double> envelopeMagnetizingCurrent;
    for (size_t cycleIndex = 0; cycleIndex + 1 < valleys.size(); ++cycleIndex) {
        size_t start = valleys[cycleIndex];
        size_t end = valleys[cycleIndex + 1];
        double startTime = fluxDensityTime[start];
        double duration = fluxDensityTime[end] - startTime;
        if (!(duration > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Core losses: switching cycle " + std::to_string(cycleIndex) + " of the line-cycle flux density record has no duration (t = " +
                std::to_string(startTime) + " s)");
        }
        std::vector<double> time;
        for (size_t i = start; i <= end; ++i) {
            time.push_back(fluxDensityTime[i] - startTime);
        }
        // Remove the envelope's drift across the cycle, keeping its time average.
        auto close_loop = [&](const std::vector<double>& data) {
            double drift = data[end] - data[start];
            std::vector<double> loop;
            for (size_t i = start; i <= end; ++i) {
                loop.push_back(data[i] - drift * ((fluxDensityTime[i] - startTime) / duration - 0.5));
            }
            return loop;
        };

        auto cycleFluxDensityData = close_loop(fluxDensityData);
        envelopeTime.push_back(startTime + duration / 2);
        // A loop around a negative DC flux loses what its mirror image around the positive one does
        // (B -> -B leaves an isotropic material's loop unchanged). The loops of a bipolar record (a
        // Vienna inductor's negative half line cycle) are priced as their mirror images, because the
        // models read the AC amplitude as processed peak - offset with the peak taken as the larger
        // magnitude, which is the amplitude only for a non-negative offset.
        bool mirror = loop_signal_offset(time, cycleFluxDensityData) < 0;
        auto mirrored = [&](std::vector<double> data) {
            if (mirror) {
                for (auto& value : data) {
                    value = -value;
                }
            }
            return data;
        };
        OperatingPointExcitation cycle;
        cycle.set_frequency(1 / duration);
        cycle.set_magnetic_flux_density(make_loop_signal(time, mirrored(cycleFluxDensityData)));
        if (magnetizingCurrentData) {
            auto cycleMagnetizingCurrentData = close_loop(magnetizingCurrentData.value());
            cycle.set_magnetizing_current(make_loop_signal(time, mirrored(cycleMagnetizingCurrentData)));
        }
        record.cycles.push_back(std::move(cycle));
        record.durations.push_back(duration);
    }

    envelopeFluxDensity = Inputs::calculate_switching_cycles_envelope(fluxDensityTime, fluxDensityData, valleys);
    if (magnetizingCurrentData) {
        envelopeMagnetizingCurrent = Inputs::calculate_switching_cycles_envelope(fluxDensityTime, magnetizingCurrentData.value(), valleys);
    }

    // The envelope repeats once per record: the record spans one period of the excitation's frequency
    // (the line frequency; standardize_waveform above refuses an axis that does not span 1 / f), and
    // so does the envelope. Its samples sit at the cycles' centres; the period closes one period after
    // the first of them, on the same value (ABT #1467).
    const double linePeriod = 1 / excitation.get_frequency();
    record.envelope.set_frequency(excitation.get_frequency());
    double envelopeStartTime = envelopeTime.front();
    for (auto& time : envelopeTime) {
        time -= envelopeStartTime;
    }
    envelopeTime.push_back(linePeriod);
    envelopeFluxDensity.push_back(envelopeFluxDensity.front());
    if (magnetizingCurrentData) {
        envelopeMagnetizingCurrent.push_back(envelopeMagnetizingCurrent.front());
    }
    auto envelopeFluxDensitySignal = make_loop_signal(envelopeTime, envelopeFluxDensity);
    record.envelopePeakToPeak = envelopeFluxDensitySignal.get_processed()->get_peak_to_peak().value();
    record.envelope.set_magnetic_flux_density(envelopeFluxDensitySignal);
    if (magnetizingCurrentData) {
        record.envelope.set_magnetizing_current(make_loop_signal(envelopeTime, envelopeMagnetizingCurrent));
    }
    return record;
}

} // namespace

double CoreLossesModel::combine_switching_cycles(const SwitchingCyclesRecord& record,
                                                 const std::function<double(const OperatingPointExcitation&)>& evaluate) {
    double energy = 0;
    double duration = 0;
    for (size_t cycleIndex = 0; cycleIndex < record.cycles.size(); ++cycleIndex) {
        energy += evaluate(record.cycles[cycleIndex]) * record.durations[cycleIndex];
        duration += record.durations[cycleIndex];
    }
    double losses = energy / duration;
    if (auto envelopeLosses = price_line_envelope(record, evaluate)) {
        losses += envelopeLosses.value();
    }
    return losses;
}

std::optional<double> CoreLossesModel::price_line_envelope(const SwitchingCyclesRecord& record,
                                                           const std::function<double(const OperatingPointExcitation&)>& evaluate) {
    // An envelope that does not move traces no loop.
    if (!(record.envelopePeakToPeak > 0)) {
        return std::nullopt;
    }
    return evaluate(record.envelope);
}

std::optional<CoreLossesOutput> CoreLossesModel::price_line_envelope(const SwitchingCyclesRecord& record,
                                                                     const std::function<CoreLossesOutput(const OperatingPointExcitation&)>& evaluate) {
    // An envelope that does not move traces no loop.
    if (!(record.envelopePeakToPeak > 0)) {
        return std::nullopt;
    }
    return evaluate(record.envelope);
}

CoreLossesOutput CoreLossesModel::combine_switching_cycles(const SwitchingCyclesRecord& record,
                                                           const OperatingPointExcitation& excitation,
                                                           const std::function<CoreLossesOutput(const OperatingPointExcitation&)>& evaluate) {
    std::vector<CoreLossesOutput> outputs;
    for (const auto& cycle : record.cycles) {
        outputs.push_back(evaluate(cycle));
    }
    std::vector<double> weights = record.durations;
    double duration = std::accumulate(weights.begin(), weights.end(), 0.0);
    for (auto& weight : weights) {
        weight /= duration;
    }
    if (auto envelopeLosses = price_line_envelope(record, evaluate)) {
        outputs.push_back(envelopeLosses.value());
        weights.push_back(1);
    }

    // Each field is the weighted sum of the cycles' and envelope's values; a field one of them
    // lacks is not reported for the record.
    auto combine = [&](const std::function<std::optional<double>(const CoreLossesOutput&)>& field) -> std::optional<double> {
        double total = 0;
        for (size_t index = 0; index < outputs.size(); ++index) {
            auto value = field(outputs[index]);
            if (!value) {
                return std::nullopt;
            }
            total += value.value() * weights[index];
        }
        return total;
    };

    CoreLossesOutput result = outputs.front();
    result.set_core_losses(combine([](const CoreLossesOutput& output) -> std::optional<double> { return output.get_core_losses(); }).value());
    result.set_volumetric_losses(combine([](const CoreLossesOutput& output) { return output.get_volumetric_losses(); }));
    result.set_mass_losses(combine([](const CoreLossesOutput& output) { return output.get_mass_losses(); }));
    result.set_eddy_current_core_losses(combine([](const CoreLossesOutput& output) { return output.get_eddy_current_core_losses(); }));
    result.set_hysteresis_core_losses(combine([](const CoreLossesOutput& output) { return output.get_hysteresis_core_losses(); }));
    result.set_magnetic_flux_density(excitation.get_magnetic_flux_density());
    result.set_method_used(outputs.front().get_method_used() + " per switching cycle (" + std::to_string(record.cycles.size()) +
                           " cycles) plus line envelope");
    return result;
}

CoreLossesOutput CoreLossesModel::get_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature) {
    if (auto record = split_into_switching_cycles_shared(excitation)) {
        return combine_switching_cycles(*record, excitation, [&](const OperatingPointExcitation& periodicExcitation) {
            return compute_core_losses(core, periodicExcitation, temperature);
        });
    }
    return compute_core_losses(core, excitation, temperature);
}

double CoreLossesModel::get_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature) {
    if (auto record = split_into_switching_cycles_shared(excitation)) {
        return combine_switching_cycles(*record, [&](const OperatingPointExcitation& periodicExcitation) {
            return compute_core_volumetric_losses(coreMaterial, periodicExcitation, temperature);
        });
    }
    return compute_core_volumetric_losses(coreMaterial, excitation, temperature);
}

double CoreLossesModel::get_core_mass_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature) {
    if (auto record = split_into_switching_cycles_shared(excitation)) {
        return combine_switching_cycles(*record, [&](const OperatingPointExcitation& periodicExcitation) {
            return compute_core_mass_losses(coreMaterial, periodicExcitation, temperature);
        });
    }
    return compute_core_mass_losses(coreMaterial, excitation, temperature);
}

CoreLossesOutput CoreLossesSteinmetzModel::compute_core_losses(const Core& core,
                                                  const OperatingPointExcitation& excitation,
                                                  double temperature) {
    const auto& magneticFluxDensity = mas_access::magnetic_flux_density_ref(excitation).value();
    double effectiveVolume = mas_access::processed_description_ref(core).value().get_effective_parameters().get_effective_volume();
    std::optional<CoreMaterial> materialStorage;
    const auto& material = resolve_loss_material(core, materialStorage);

    CoreLossesOutput result;
    result.set_magnetic_flux_density(magneticFluxDensity);
    result.set_method_used(_modelName);
    result.set_origin(ResultOrigin::SIMULATION);
    result.set_temperature(temperature);

    // compute_*, not the get_* entry points: this excitation is already one periodic loop (a record
    // of switching cycles was split by get_core_losses), and the entry points would split it again.
    if (usesVolumetricLosses(material)) {
        auto volumetricLosses = compute_core_volumetric_losses(material, excitation, temperature);
        result.set_core_losses(volumetricLosses * effectiveVolume);
        result.set_volumetric_losses(volumetricLosses);
    }
    else {
        auto massLosses = compute_core_mass_losses(material, excitation, temperature);
        // Mass losses are W/kg: multiply by the core MASS, not its volume
        // (the inverse Magnetec path already used get_mass(), confirming the
        // W/kg semantics; using volume was off by the material density)
        Core mutableCore = core;
        result.set_core_losses(massLosses * mutableCore.get_mass());
        result.set_mass_losses(massLosses);
    }


    return result;
};

/**
 * @brief Calculates core volumetric losses using the original Steinmetz equation.
 * 
 * The Steinmetz equation is an empirical formula that relates power loss in magnetic
 * materials to the frequency and peak magnetic flux density of a sinusoidal excitation:
 * 
 *   Pv = k * f^α * B_peak^β
 * 
 * where:
 * - Pv = volumetric power loss [W/m³]
 * - k = material constant (Steinmetz coefficient)
 * - f = frequency [Hz]
 * - B_peak = peak magnetic flux density [T]
 * - α = frequency exponent (typically 1.0-2.0)
 * - β = flux density exponent (typically 2.0-3.0)
 * 
 * Note: This model is only accurate for pure sinusoidal excitation. For non-sinusoidal
 * waveforms, use IGSE, MSE, or other extended models.
 * 
 * Reference:
 * C. P. Steinmetz, "On the Law of Hysteresis," AIEE Trans., vol. IX, pp. 3-64, 1892.
 * Reprinted in Proceedings of the IEEE, vol. 72, no. 2, pp. 197-221, Feb. 1984.
 * https://doi.org/10.1109/PROC.1984.12842
 * 
 * @param coreMaterial Core material with Steinmetz coefficients k, α, β
 * @param excitation Operating point with sinusoidal flux density waveform
 * @param temperature Core temperature [°C]
 * @return Volumetric core losses [W/m³]
 */
double CoreLossesSteinmetzModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                            const OperatingPointExcitation& excitation,
                                                            double temperature) {
    if (!excitation.get_magnetic_flux_density()) {
        throw InvalidInputException("Missing magnetizing flux density in excitation");
    }
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    double mainHarmonicMagneticFluxDensityAcPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);
    double magneticFluxDensityAcPeak = Inputs::get_magnetic_flux_density_ac_amplitude(excitation, frequency);

    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);


    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;
    if (is_steinmetz_datum_loaded()) {
        steinmetzDatum = get_steinmetz_datum();
    }
    else {
        steinmetzDatum = get_steinmetz_coefficients(coreMaterial, frequency);
    }
    return get_volumetric_losses(steinmetzDatum, frequency, mainHarmonicMagneticFluxDensityAcPeak, magneticFluxDensityAcPeak, temperature);
};

double CoreLossesSteinmetzModel::get_volumetric_losses(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum, double frequency,
                                                       double mainHarmonicMagneticFluxDensityAcPeak, double magneticFluxDensityAcPeak, double temperature) {
    double k = steinmetzDatum.get_k();
    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();
    double volumetricLosses;

    if (beta > 2) {
        volumetricLosses = k * pow(frequency, alpha) * pow(mainHarmonicMagneticFluxDensityAcPeak, beta - 2) * pow(magneticFluxDensityAcPeak, 2);
    }
    else {
        volumetricLosses = k * pow(frequency, alpha) * pow(magneticFluxDensityAcPeak, beta);
    }

    return CoreLossesModel::apply_temperature_coefficients(volumetricLosses, steinmetzDatum, temperature);
}

double CoreLossesModel::get_core_losses_series_resistance(Core core,
                                                          double frequency,
                                                          double temperature,
                                                          double magnetizingInductance) {

    double virtualCurrentRms = 1;
    auto coreMaterial = core.resolve_material();
    double effectiveArea = core.get_processed_description().value().get_effective_parameters().get_effective_area();

    double initialPermeability = InitialPermeability::get_initial_permeability(coreMaterial, temperature);
    auto reluctanceModel = ReluctanceModel::factory();
    auto reluctance = reluctanceModel->get_core_reluctance(core, initialPermeability).get_core_reluctance();

    // ABT #1602: the equivalent winding that gives this inductance on this reluctance. It is a
    // model quantity, not a wound count, so it stays real: truncating it to an integer made
    // every L*R < 1 give N = 0, no flux and zero losses, and skewed the rest by up to 1/N.
    if (!(magnetizingInductance > 0) || !(reluctance > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Core-loss series resistance needs a positive magnetizing inductance and core reluctance, got L = " +
            std::to_string(magnetizingInductance) + " H, R = " + std::to_string(reluctance) + " 1/H");
    }
    double numberTurnsPrimary = sqrt(magnetizingInductance * reluctance);
    auto operatingPoint = Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, magnetizingInductance, temperature, {}, {virtualCurrentRms * sqrt(2)});
    operatingPoint = Inputs::process_operating_point(operatingPoint, magnetizingInductance);
    auto excitation = operatingPoint.get_excitations_per_winding()[0];
    auto magneticFlux = MagneticField::calculate_magnetic_flux(excitation.get_magnetizing_current().value(), reluctance, numberTurnsPrimary, excitation.get_frequency());
    auto magneticFluxDensity = MagneticField::calculate_magnetic_flux_density(magneticFlux, effectiveArea);
    excitation.set_magnetic_flux_density(magneticFluxDensity);

    double coreLosses = get_core_losses(core, excitation, temperature).get_core_losses();

    auto seriesResistance = coreLosses / pow(virtualCurrentRms, 2);

    return seriesResistance;
}

/**
 * @brief Calculates the ki coefficient for the improved Generalized Steinmetz Equation (iGSE).
 * 
 * Based on: "Improved Calculation of Core Loss with Nonsinusoidal Waveforms"
 * by Jieli Li, Tarek Abdallah, and Charles R. Sullivan
 * IEEE Industry Applications Society Annual Meeting, 2001
 * https://doi.org/10.1109/IAS.2001.955931
 * 
 * From Eq. (12) in the paper:
 * 
 *   ki = k / [(2π)^(α-1) * ∫₀^(2π) |cos(θ)|^α * 2^(β-α) dθ]
 * 
 * where k, α, β are the original Steinmetz parameters.
 * 
 * This coefficient allows the GSE to be expressed in a form that gives correct
 * results for sinusoidal excitation while also handling arbitrary waveforms.
 * 
 * @param steinmetzDatum Steinmetz coefficients (k, α, β)
 * @return The ki coefficient for iGSE calculations
 */
double CoreLossesIGSEModel::get_ki(SteinmetzCoreLossesMethodRangeDatum steinmetzDatum) {
    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();
    double k = steinmetzDatum.get_k();
    // ki is a function of (k, alpha, beta, the number of sampled points) alone: the last few are kept, so a run of
    // evaluations on the same Steinmetz range (a core loss map's cells, an adviser's candidates) integrates it once.
    const size_t numberPoints = settings.get_inputs_number_points_sampled_waveforms();
    struct KiMemoEntry {
        double k, alpha, beta;
        size_t numberPoints;
        double ki;
    };
    thread_local std::vector<KiMemoEntry> kiMemo;
    for (const auto& entry : kiMemo) {
        if (entry.k == k && entry.alpha == alpha && entry.beta == beta && entry.numberPoints == numberPoints) {
            return entry.ki;
        }
    }
    std::vector<double> theta_vect(settings.get_inputs_number_points_sampled_waveforms());
    std::generate(theta_vect.begin(), theta_vect.end(), [n = 0]() mutable {
        return n++ * 2 * std::numbers::pi / settings.get_inputs_number_points_sampled_waveforms();
    });
    double theta_int = 0;

    for (auto& theta : theta_vect) {
        theta_int += pow(fabs(cos(theta)), alpha) * pow(2, beta - alpha) * 2 * std::numbers::pi /
                     settings.get_inputs_number_points_sampled_waveforms();
    }

    double ki = k / (pow(2 * std::numbers::pi, alpha - 1) * theta_int);
    if (kiMemo.size() == 8) {
        kiMemo.erase(kiMemo.begin());
    }
    kiMemo.push_back({k, alpha, beta, numberPoints, ki});
    return ki;
}

/**
 * @brief Calculates core volumetric losses using the improved Generalized Steinmetz Equation (iGSE).
 * 
 * Based on: "Improved Calculation of Core Loss with Nonsinusoidal Waveforms"
 * by Jieli Li, Tarek Abdallah, and Charles R. Sullivan
 * IEEE Industry Applications Society Annual Meeting, 2001
 * https://doi.org/10.1109/IAS.2001.955931
 * 
 * The iGSE extends the Steinmetz equation to handle arbitrary waveforms by integrating
 * the instantaneous loss over a complete switching period.
 * 
 * From Eq. (6) - the Generalized Steinmetz Equation:
 * 
 *   Pv = (1/T) * ∫₀^T ki |dB/dt|^α * (ΔB)^(β-α) dt
 * 
 * where:
 * - Pv = average volumetric power loss [W/m³]
 * - T = switching period [s]
 * - ki = modified Steinmetz coefficient (from Eq. 12)
 * - dB/dt = instantaneous rate of change of flux density [T/s]
 * - ΔB = peak-to-peak flux density swing [T]
 * - α, β = Steinmetz exponents
 * 
 * From Eq. (14) - simplified form for piecewise-linear waveforms:
 * 
 *   Pv = ki * (ΔB)^(β-α) * Σ[(|ΔBn|/Δtn)^α * Δtn / T]
 * 
 * The key insight is that loss depends on |dB/dt|^α rather than f^α, which allows
 * proper handling of waveforms with different rise/fall rates.
 * 
 * @param coreMaterial Core material with Steinmetz coefficients
 * @param excitation Operating point with arbitrary flux density waveform
 * @param temperature Core temperature [°C]
 * @return Volumetric core losses [W/m³]
 */
double CoreLossesIGSEModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                       const OperatingPointExcitation& excitation,
                                                       double temperature) {

    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    double magneticFluxDensityAcPeakToPeak = Inputs::get_magnetic_flux_density_peak_to_peak(excitation, frequency);

    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, excitation.get_frequency());
    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }

    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;
    if (is_steinmetz_datum_loaded()) {
        steinmetzDatum = get_steinmetz_datum();
    }
    else {
        steinmetzDatum = get_steinmetz_coefficients(coreMaterial, frequency);
    }

    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();
    double ki = get_ki(steinmetzDatum);

    double volumetricLossesSum = 0;
    double timeDifference;
    size_t numberPoints = magneticFluxDensityWaveform.size();

    if (frequency / excitation.get_frequency() > 1) {
        // Clamp: a large frequency ratio (e.g. HF switching harmonic on a line-frequency
        // waveform) can round this to 0 or 1, and `numberPoints - 1` on size_t would
        // underflow to SIZE_MAX (out-of-bounds reads) or silently skip the loop (0 losses).
        numberPoints = std::max(static_cast<size_t>(2), static_cast<size_t>(round(numberPoints / (frequency / excitation.get_frequency()))));
    }

    // When the waveform has explicit time data, check if it spans more than one
    // switching period (e.g. a SPICE waveform covering many cycles). If so, limit
    // the integration to one switching period worth of points.
    if (!magneticFluxDensityTime.empty() && numberPoints > 1) {
        double waveformDuration = magneticFluxDensityTime[numberPoints - 1] - magneticFluxDensityTime[0];
        double switchingPeriod = 1.0 / frequency;
        if (waveformDuration > 1.5 * switchingPeriod) {
            double numCycles = waveformDuration * frequency;
            numberPoints = std::max(static_cast<size_t>(2), static_cast<size_t>(round(numberPoints / numCycles)));
        }
    }

    // Whether the waveform has a time axis, read once: the plain getters copy the whole waveform.
    const bool hasTime = magneticFluxDensity.get_waveform().value().get_time().has_value();
    for (size_t i = 0; i < numberPoints - 1; ++i) {
        if (hasTime) {
            timeDifference = flux_density_segment_duration(magneticFluxDensityWaveform, magneticFluxDensityTime, i, "iGSE");
            if (timeDifference == 0) {
                continue;  // a repeated sample: a zero-length segment adds nothing to the integral
            }
        }
        else {
            timeDifference = 1 / frequency / settings.get_inputs_number_points_sampled_waveforms();
        }
        volumetricLossesSum +=
            pow(fabs((magneticFluxDensityWaveform[i + 1] - magneticFluxDensityWaveform[i]) / timeDifference), alpha) *
            timeDifference;
    }

    // double volumetricLosses = ki * pow(mainHarmonicMagneticFluxDensityPeakToPeak, beta - alpha) * frequency * volumetricLossesSum;
    double volumetricLosses = ki * pow(magneticFluxDensityAcPeakToPeak, beta - alpha) * frequency * volumetricLossesSum;
    return CoreLossesModel::apply_temperature_coefficients(volumetricLosses, steinmetzDatum, temperature);
}

// ============================================================================
// ciGSE (Composite Improved Generalized Steinmetz Equation) Implementation
// ============================================================================
//
// Based on: "The Composite Improved Generalized Steinmetz Equation (ciGSE):
// An Accurate Model Combining the Composite Waveform Hypothesis With Classical Approaches"
// by A. Arruti, J. Anzola, F.J. Pérez-Cebolla, I. Aizpuru, and M. Mazuela
// IEEE Transactions on Power Electronics, vol. 39, no. 1, pp. 1162-1173, Jan. 2024
// DOI: 10.1109/TPEL.2023.3323577
//
// The ciGSE model uses the Composite Waveform Hypothesis (CWH) which states that
// the total losses of an asymmetric waveform can be calculated by summing the
// weighted losses of each segment:
//
//   P_AB = D * P_AA + (1-D) * P_BB   (Eq. 6)
//
// where D is the duty cycle, and P_AA, P_BB are the losses for symmetric waveforms
// formed by each segment.
//
// The losses for each segment are evaluated using an "expanded loss space" - a
// 5th degree polynomial surface fitted to experimental data:
//
//   ln(Pv) = [X^0 ... X^5] * P * [Y^0 ... Y^5]^T   (Eq. 7)
//
// where X = ln(|dB/dt|), Y = ln(ΔB), and P is a 6x6 coefficient matrix.
//
// The coefficients in Table V of the paper are organized as p[row][col] where:
// - row index corresponds to powers of X = ln(|dB/dt|)
// - col index corresponds to powers of Y = ln(ΔB)
// ============================================================================

// Static member initialization
thread_local std::vector<ciGSECoefficients> CoreLossesciGSEModel::_coefficientsCache;
bool CoreLossesciGSEModel::_coefficientsLoaded = false;

/**
 * @brief Load ciGSE coefficients from embedded JSON resource
 */
void CoreLossesciGSEModel::load_coefficients() {
    if (_coefficientsLoaded) {
        return;
    }
    
    try {
        auto fs = cmrc::coreLossesData::get_filesystem();
        auto data = fs.open("src/data/core_losses/ciGSE_coefficients.json");
        std::string jsonStr(data.begin(), data.end());
        json jsonData = json::parse(jsonStr);
        
        OpenMagnetics::compat::migrate_pre_1_0(jsonData);
        if (!jsonData.contains("coefficients")) {
            _coefficientsLoaded = true;
            return;
        }
        
        auto& coeffsJson = jsonData["coefficients"];
        
        // Iterate over materials
        for (auto& [materialName, tempData] : coeffsJson.items()) {
            // Iterate over temperatures
            for (auto& [tempStr, coeffData] : tempData.items()) {
                ciGSECoefficients coeff;
                coeff.materialName = materialName;
                coeff.temperature = std::stod(tempStr);
                
                // Initialize all coefficients to zero
                for (int i = 0; i < 6; ++i) {
                    for (int j = 0; j < 6; ++j) {
                        coeff.p[i][j] = 0.0;
                    }
                }
                
                // Load coefficients p00 through p55
                for (int i = 0; i < 6; ++i) {
                    for (int j = 0; j < 6; ++j) {
                        std::string key = "p" + std::to_string(i) + std::to_string(j);
                        if (coeffData.contains(key)) {
                            coeff.p[i][j] = coeffData[key].get<double>();
                        }
                    }
                }
                
                _coefficientsCache.push_back(coeff);
            }
        }
    }
    catch (const std::exception& e) {
        // Silently fail - will fall back to iGSE
    }
    
    _coefficientsLoaded = true;
}

/**
 * @brief Find the expanded loss space coefficients for a given material and temperature.
 * 
 * If exact temperature match is not found, returns the closest available temperature.
 * 
 * @param materialName Name of the core material (e.g., "N87", "N27", "3C94")
 * @param temperature Operating temperature in °C
 * @return Pointer to the coefficients, or nullptr if material not found
 */
const ciGSECoefficients*
CoreLossesciGSEModel::get_expanded_loss_space_coefficients(const std::string& /*materialName*/, double /*temperature*/) {
    // The ciGSE polynomial coefficients shipped in
    // src/data/core_losses/ciGSE_coefficients.json (Arruti 2024, Tables II & V)
    // produce non-physical losses when evaluated with the units declared in the
    // file ("dBdt": T/s, "deltaB": T): ln(Pv) saturates to values in the
    // hundreds for ordinary operating points, so exp(lnPv) returns 1e+30..inf.
    // Suspected root cause: the paper trained the polynomial in a different
    // unit system (e.g. kT/s or mT/μs) than declared here; until that's
    // reconciled, return nullptr so get_core_volumetric_losses falls back to
    // iGSE — the model's documented backward-compat path (see line 1148).
    // The polynomial evaluation and coefficient loader are left in place so
    // the eventual re-enable is a one-line change.
    // TODO: validate units against Arruti, "The Composite Improved Generalized
    //       Steinmetz Equation (ciGSE)", IEEE TPEL Jan. 2024, and remove this
    //       short-circuit.
    return nullptr;
}

/**
 * @brief Check if ciGSE coefficients are available for a material.
 */
bool CoreLossesciGSEModel::has_cigse_coefficients(const std::string& materialName, double temperature) {
    return get_expanded_loss_space_coefficients(materialName, temperature) != nullptr;
}

/**
 * @brief Evaluate the expanded loss space polynomial to get volumetric losses.
 * 
 * Implements Equation (7) from the paper:
 *   ln(Pv) = [X^0 ... X^5] * P * [Y^0 ... Y^5]^T
 * where X = ln(|dB/dt|), Y = ln(ΔB)
 * 
 * @param coeffs The polynomial coefficients for the material/temperature
 * @param dBdt Rate of change of magnetic flux density [T/s]
 * @param deltaB Peak-to-peak flux density [T]
 * @return Volumetric losses [W/m³]
 */
double CoreLossesciGSEModel::evaluate_expanded_loss_space(
    const ciGSECoefficients& coeffs,
    double dBdt, double deltaB) {
    
    // Compute X = ln(|dB/dt|) and Y = ln(ΔB)
    // Paper uses dB/dt in T/s and ΔB in T
    double X = log(fabs(dBdt));
    double Y = log(deltaB);
    
    // Build the power vectors [X^0, X^1, ..., X^5] and [Y^0, Y^1, ..., Y^5]
    double Xpow[6], Ypow[6];
    Xpow[0] = 1.0;
    Ypow[0] = 1.0;
    for (int i = 1; i < 6; ++i) {
        Xpow[i] = Xpow[i-1] * X;
        Ypow[i] = Ypow[i-1] * Y;
    }
    
    // Compute ln(Pv) = [Xpow] * P * [Ypow]^T
    // This is a bilinear form: sum over i,j of p[i][j] * X^i * Y^j
    // According to Eq. (7): p[i][j] corresponds to ln(|dB/dt|)^i * ln(ΔB)^j
    double lnPv = 0.0;
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            lnPv += coeffs.p[i][j] * Xpow[i] * Ypow[j];
        }
    }
    
    // Return Pv = exp(ln(Pv))
    return exp(lnPv);
}

/**
 * @brief Calculates core volumetric losses using the ciGSE model.
 * 
 * Based on: "The Composite Improved Generalized Steinmetz Equation (ciGSE):
 * An Accurate Model Combining the Composite Waveform Hypothesis With Classical Approaches"
 * IEEE TPEL, vol. 39, no. 1, Jan. 2024
 * 
 * The ciGSE applies the Composite Waveform Hypothesis (CWH) to calculate losses
 * for asymmetric waveforms by treating each segment separately:
 * 
 *   P_total = Σ (D_n * P_n)
 * 
 * where D_n is the duty cycle of segment n, and P_n is the volumetric loss
 * evaluated from the expanded loss space for that segment's |dB/dt| and ΔB.
 * 
 * For waveforms where ciGSE coefficients are not available, falls back to iGSE.
 * 
 * @param coreMaterial Core material with Steinmetz coefficients
 * @param excitation Operating point with arbitrary flux density waveform
 * @param temperature Core temperature [°C]
 * @return Volumetric core losses [W/m³]
 */
double CoreLossesciGSEModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                        const OperatingPointExcitation& excitation,
                                                        double temperature) {
    
    std::string materialName = coreMaterial.get_name();
    
    // Check if we have ciGSE coefficients for this material
    const ciGSECoefficients* coeffs = get_expanded_loss_space_coefficients(materialName, temperature);
    
    if (coeffs == nullptr) {
        // Fall back to iGSE if no ciGSE coefficients available
        // This provides backward compatibility
        CoreLossesIGSEModel igseModel;
        return igseModel.compute_core_volumetric_losses(coreMaterial, excitation, temperature);
    }
    
    // Get waveform data
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    double magneticFluxDensityAcPeakToPeak = Inputs::get_magnetic_flux_density_peak_to_peak(excitation, frequency);
    
    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }
    
    double period = 1.0 / frequency;
    size_t numberPoints = magneticFluxDensityWaveform.size();
    
    if (frequency / excitation.get_frequency() > 1) {
        // Clamp: a large frequency ratio (e.g. HF switching harmonic on a line-frequency
        // waveform) can round this to 0 or 1, and `numberPoints - 1` on size_t would
        // underflow to SIZE_MAX (out-of-bounds reads) or silently skip the loop (0 losses).
        numberPoints = std::max(static_cast<size_t>(2), static_cast<size_t>(round(numberPoints / (frequency / excitation.get_frequency()))));
    }
    
    // Apply the Composite Waveform Hypothesis:
    // Calculate losses for each segment of the waveform separately,
    // then sum them weighted by their duty cycle (time fraction)
    double totalVolumetricLosses = 0.0;
    
    // Whether the waveform has a time axis, read once: the plain getters copy the whole waveform.
    const bool magneticFluxDensityHasTime = magneticFluxDensity.get_waveform().value().get_time().has_value();
    for (size_t i = 0; i < numberPoints - 1; ++i) {
        double timeDifference;
        if (magneticFluxDensityHasTime) {
            timeDifference = flux_density_segment_duration(magneticFluxDensityWaveform, magneticFluxDensityTime, i, "ciGSE");
            if (timeDifference == 0) {
                continue;  // a repeated sample: a zero-length segment adds nothing to the integral
            }
        }
        else {
            timeDifference = period / settings.get_inputs_number_points_sampled_waveforms();
        }
        
        // Calculate |dB/dt| for this segment
        double deltaB_segment = fabs(magneticFluxDensityWaveform[i + 1] - magneticFluxDensityWaveform[i]);
        
        // Skip segments with negligible change
        if (deltaB_segment < 1e-12) {
            continue;
        }
        
        double dBdt = deltaB_segment / timeDifference;
        
        // The duty cycle for this segment
        double dutyCycle = timeDifference / period;
        
        // Evaluate the expanded loss space for this segment
        // Note: We use the overall peak-to-peak ΔB, not the segment's ΔB
        // This is consistent with the CWH where P_AA and P_BB use the same ΔB as the original waveform
        double segmentLoss = evaluate_expanded_loss_space(*coeffs, dBdt, magneticFluxDensityAcPeakToPeak);
        
        // Apply CWH: weight by duty cycle
        totalVolumetricLosses += dutyCycle * segmentLoss;
    }
    
    // Apply temperature correction if the coefficients are for a different temperature
    // The expanded loss space already accounts for temperature (different coefficients per temp),
    // but we may want to interpolate between temperature points
    if (std::abs(coeffs->temperature - temperature) > 1.0) {
        // Simple linear correction factor based on temperature difference
        // This is a rough approximation; ideally we'd interpolate between coefficient sets
        double tempRatio = 1.0;  // No correction for now - coefficients already per-temperature
        totalVolumetricLosses *= tempRatio;
    }
    
    return totalVolumetricLosses;
}

/**
 * @brief Calculates core volumetric losses using the Albach (MSE) method.
 * 
 * Based on: "Calculating Core Losses in Transformers for Arbitrary Magnetizing Currents:
 * A Comparison of Different Approaches" by Manfred Albach, Thomas Durbaum, Arno Brockmeyer
 * IEEE PESC 1996, https://ieeexplore.ieee.org/document/548774
 * 
 * Also documented in: "Induktivitäten in der Leistungselektronik" by Manfred Albach
 * Springer Vieweg, 2017, ISBN 978-3-658-15081-5
 * Chapter 8: "Die Kernverluste", Section 8.3 "Das Prinzip der äquivalenten Frequenz", pages 210-219
 * 
 * The Modified Steinmetz Equation (MSE) extends the classical Steinmetz equation to
 * handle non-sinusoidal waveforms by computing an "equivalent frequency" that produces
 * the same average rate of flux density change as the actual waveform.
 * 
 * Key equations from the book:
 * 
 * - Eq. (8.15): Equivalent frequency for piecewise-linear flux density
 *   feq = (2/π²) * Σ[(ΔBk/ΔB)² / Δtk]
 *   where ΔBk = flux density change in segment k, Δtk = time duration
 * 
 * - Eq. (8.16): Equivalent frequency (integral form)
 *   feq = (2/π²) * (1/ΔB²) * ∫(dB/dt)² dt
 *   where ΔB = Bmax - Bmin
 * 
 * - Eq. (8.18): Modified Steinmetz volumetric loss equation
 *   Pv = (1/T) * K(feq) * feq^(α-1) * (ΔB/2)^β * C(θ)
 *   where:
 *   - T = period of actual waveform
 *   - K, α, β = Steinmetz coefficients at feq
 *   - C(θ) = temperature correction factor
 * 
 * - Eq. (8.21): Extension for sub-loops (minor hysteresis loops)
 *   Total losses = sum of losses from each separated hysteresis loop
 * 
 * The physical basis is that core losses correlate with the rate of flux density
 * change |dB/dt| averaged over a complete hysteresis loop traverse.
 * 
 * @param coreMaterial Core material with Steinmetz coefficients
 * @param excitation Operating point with flux density waveform
 * @param temperature Core temperature [K]
 * @return Volumetric core losses [W/m³]
 */
double CoreLossesAlbachModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                         const OperatingPointExcitation& excitation,
                                                         double temperature) {
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    // AC amplitude: subtract the DC offset (Steinmetz convention; the raw peak
    // inflated the pow(B_main, beta-2) factor for DC-biased excitations)
    double mainHarmonicMagneticFluxDensityPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);
    double magneticFluxDensityPeakToPeak = Inputs::get_magnetic_flux_density_peak_to_peak(excitation, frequency);
    double magneticFluxDensityAcPeak = Inputs::get_magnetic_flux_density_ac_amplitude(excitation, frequency);
    if (magneticFluxDensityPeakToPeak == 0) {
        // No AC swing: the flux density never moves, so nothing remagnetises the core. The loss is the limit
        // DeltaB -> 0 of a law in DeltaB^beta, zero, as every other model returns; the equivalent frequency itself
        // (normalised by DeltaB^2) is 0 / 0 there.
        return 0;
    }

    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }

    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;
    if (is_steinmetz_datum_loaded()) {
        steinmetzDatum = get_steinmetz_datum();
    }
    else {
        steinmetzDatum = get_steinmetz_coefficients(coreMaterial, frequency);
    }

    double k = steinmetzDatum.get_k();
    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();

    double equivalentSinusoidalFrequency = 0;
    double timeDifference;

    // Limit the |dB/dt|^2 integration to a single switching period. standardize_waveform
    // leaves an IMPORTED (SPICE) waveform spanning many cycles untouched, so summing over the
    // whole thing inflated equivalentSinusoidalFrequency ~N-fold (and losses ~N^(alpha-1)).
    // Synthetic single-period waveforms are unaffected. Same guard iGSE uses.
    size_t albachNumberPoints = magneticFluxDensityWaveform.size();
    if (!magneticFluxDensityTime.empty() && albachNumberPoints > 1) {
        double waveformDuration = magneticFluxDensityTime[albachNumberPoints - 1] - magneticFluxDensityTime[0];
        double switchingPeriod = 1.0 / frequency;
        if (waveformDuration > 1.5 * switchingPeriod) {
            double numCycles = waveformDuration * frequency;
            albachNumberPoints = std::max(static_cast<size_t>(2), static_cast<size_t>(round(albachNumberPoints / numCycles)));
        }
    }

    // Whether the waveform has a time axis, read once: the plain getters copy the whole waveform.
    const bool magneticFluxDensityHasTime = magneticFluxDensity.get_waveform().value().get_time().has_value();
    for (size_t i = 0; i < albachNumberPoints - 1; ++i) {
        if (magneticFluxDensityHasTime) {
            timeDifference = flux_density_segment_duration(magneticFluxDensityWaveform, magneticFluxDensityTime, i, "Albach");
            if (timeDifference == 0) {
                continue;  // a repeated sample: a zero-length segment adds nothing to the integral
            }
        }
        else {
            timeDifference = 1 / frequency / settings.get_inputs_number_points_sampled_waveforms();
        }
        equivalentSinusoidalFrequency +=
            pow((magneticFluxDensityWaveform[i + 1] - magneticFluxDensityWaveform[i]) / magneticFluxDensityPeakToPeak,
                2) /
            timeDifference;
    }

    equivalentSinusoidalFrequency = 2 / pow(std::numbers::pi, 2) * equivalentSinusoidalFrequency;


    double volumetricLosses;
    if (beta > 2) {
        volumetricLosses = k * frequency * pow(equivalentSinusoidalFrequency, alpha - 1) * pow(mainHarmonicMagneticFluxDensityPeak, beta - 2) * pow(magneticFluxDensityAcPeak, 2);
    }
    else {
        volumetricLosses = k * frequency * pow(equivalentSinusoidalFrequency, alpha - 1) * pow(magneticFluxDensityAcPeak, beta);
    }

    return CoreLossesModel::apply_temperature_coefficients(volumetricLosses, steinmetzDatum, temperature);
}

/**
 * @brief Calculates core volumetric losses using the Modified Steinmetz Equation (MSE).
 * 
 * Based on: "Calculation of Losses in Ferro- and Ferrimagnetic Materials Based on
 * the Modified Steinmetz Equation" by Jürgen Reinert, Ansgar Brockmeyer, Rik W.A.A. De Doncker
 * IEEE Transactions on Industry Applications, Vol. 37, No. 4, July/August 2001
 * https://doi.org/10.1109/28.936396
 * 
 * The MSE extends the Steinmetz equation to non-sinusoidal waveforms by introducing
 * an "equivalent frequency" based on the average rate of remagnetization.
 * 
 * From Eq. (5) - equivalent frequency:
 * 
 *   feq = (2 / π² * ΔB²) * ∫₀^T (dB/dt)² dt
 * 
 * For piecewise-linear waveforms (Eq. 7):
 * 
 *   feq = (2 / π² * ΔB²) * Σ[(ΔBn)² / Δtn]
 * 
 * The modified Steinmetz equation then becomes:
 * 
 *   Pv = k * feq^(α-1) * f * (ΔB/2)^β
 * 
 * where:
 * - k, α, β = original Steinmetz parameters
 * - feq = equivalent sinusoidal frequency [Hz]
 * - f = actual switching frequency [Hz]
 * - ΔB = peak-to-peak flux density [T]
 * 
 * The physical interpretation is that feq represents the frequency of a sinusoidal
 * waveform that produces the same average rate of flux density change as the
 * actual waveform, weighted by the loss mechanism.
 * 
 * @param coreMaterial Core material with Steinmetz coefficients
 * @param excitation Operating point with arbitrary flux density waveform
 * @param temperature Core temperature [°C]
 * @return Volumetric core losses [W/m³]
 */
double CoreLossesMSEModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                      const OperatingPointExcitation& excitation,
                                                      double temperature) {
    double frequency = Inputs::get_switching_frequency(excitation);
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
    // AC amplitude: subtract the DC offset (Steinmetz convention; the raw peak
    // inflated the pow(B_main, beta-2) factor for DC-biased excitations)
    double mainHarmonicMagneticFluxDensityPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);
    double magneticFluxDensityPeakToPeak = Inputs::get_magnetic_flux_density_peak_to_peak(excitation, frequency);
    double magneticFluxDensityAcPeak = Inputs::get_magnetic_flux_density_ac_amplitude(excitation, frequency);
    if (magneticFluxDensityPeakToPeak == 0) {
        // No AC swing: the flux density never moves, so nothing remagnetises the core. The loss is the limit
        // DeltaB -> 0 of a law in DeltaB^beta, zero, as every other model returns; the equivalent frequency itself
        // (normalised by DeltaB^2) is 0 / 0 there.
        return 0;
    }


    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }

    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;
    if (is_steinmetz_datum_loaded()) {
        steinmetzDatum = get_steinmetz_datum();
    }
    else {
        steinmetzDatum = get_steinmetz_coefficients(coreMaterial, frequency);
    }

    double k = steinmetzDatum.get_k();
    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();

    double equivalentSinusoidalFrequency = 0;
    double timeDifference;

    // Limit the integration to a single switching period (see the Albach model): an imported
    // multi-cycle waveform otherwise inflates equivalentSinusoidalFrequency ~N-fold.
    size_t mseNumberPoints = magneticFluxDensityWaveform.size();
    if (!magneticFluxDensityTime.empty() && mseNumberPoints > 1) {
        double waveformDuration = magneticFluxDensityTime[mseNumberPoints - 1] - magneticFluxDensityTime[0];
        double switchingPeriod = 1.0 / frequency;
        if (waveformDuration > 1.5 * switchingPeriod) {
            double numCycles = waveformDuration * frequency;
            mseNumberPoints = std::max(static_cast<size_t>(2), static_cast<size_t>(round(mseNumberPoints / numCycles)));
        }
    }

    // Whether the waveform has a time axis, read once: the plain getters copy the whole waveform.
    const bool magneticFluxDensityHasTime = magneticFluxDensity.get_waveform().value().get_time().has_value();
    for (size_t i = 0; i < mseNumberPoints - 1; ++i) {
        if (magneticFluxDensityHasTime) {
            timeDifference = flux_density_segment_duration(magneticFluxDensityWaveform, magneticFluxDensityTime, i, "MSE");
            if (timeDifference == 0) {
                continue;  // a repeated sample: a zero-length segment adds nothing to the integral
            }
        }
        else {
            timeDifference = 1 / frequency / settings.get_inputs_number_points_sampled_waveforms();
        }
        equivalentSinusoidalFrequency +=
            pow((magneticFluxDensityWaveform[i + 1] - magneticFluxDensityWaveform[i]) / timeDifference, 2) *
            timeDifference;
    }

    equivalentSinusoidalFrequency =
        2 / pow(std::numbers::pi, 2) / pow(magneticFluxDensityPeakToPeak, 2) * equivalentSinusoidalFrequency;

    double volumetricLosses;
    if (beta > 2) {
        volumetricLosses = k * frequency * pow(equivalentSinusoidalFrequency, alpha - 1) * pow(mainHarmonicMagneticFluxDensityPeak, beta - 2) * pow(magneticFluxDensityAcPeak, 2);
    }
    else {
        volumetricLosses = k * frequency * pow(equivalentSinusoidalFrequency, alpha - 1) * pow(magneticFluxDensityAcPeak, beta);
    }

    return CoreLossesModel::apply_temperature_coefficients(volumetricLosses, steinmetzDatum, temperature);
}

/**
 * @brief Calculates the kn coefficient for the Natural Steinmetz Extension (NSE).
 * 
 * Based on: "Improved Calculation of Core Loss with Nonsinusoidal Waveforms"
 * by Jieli Li, Tarek Abdallah, and Charles R. Sullivan
 * IEEE Industry Applications Society Annual Meeting, 2001
 * https://doi.org/10.1109/IAS.2001.955931
 * 
 * The NSE uses a different normalization than iGSE, computing kn from Eq. (10):
 * 
 *   kn = k / [(2π)^(α-1) * ∫₀^(2π) |cos(θ)|^α dθ]
 * 
 * Note the difference from ki (Eq. 12): kn does not include the 2^(β-α) factor.
 * This affects how ΔB is handled in the loss calculation.
 * 
 * @param steinmetzDatum Steinmetz coefficients (k, α, β)
 * @return The kn coefficient for NSE calculations
 */
double CoreLossesNSEModel::get_kn(SteinmetzCoreLossesMethodRangeDatum steinmetzDatum) {
    double alpha = steinmetzDatum.get_alpha();
    double k = steinmetzDatum.get_k();
    std::vector<double> theta_vect(settings.get_inputs_number_points_sampled_waveforms());
    std::generate(theta_vect.begin(), theta_vect.end(), [n = 0]() mutable {
        return n++ * 2 * std::numbers::pi / settings.get_inputs_number_points_sampled_waveforms();
    });
    double theta_int = 0;

    for (auto& theta : theta_vect) {
        theta_int += pow(fabs(cos(theta)), alpha) * 2 * std::numbers::pi / settings.get_inputs_number_points_sampled_waveforms();
    }

    double ki = k / (pow(2 * std::numbers::pi, alpha - 1) * theta_int);
    return ki;
}

/**
 * @brief Calculates core volumetric losses using the Natural Steinmetz Extension (NSE).
 * 
 * Based on: "Improved Calculation of Core Loss with Nonsinusoidal Waveforms"
 * by Jieli Li, Tarek Abdallah, and Charles R. Sullivan
 * IEEE Industry Applications Society Annual Meeting, 2001
 * https://doi.org/10.1109/IAS.2001.955931
 * 
 * The NSE is an earlier formulation related to iGSE. From Eq. (9):
 * 
 *   Pv = (1/T) * ∫₀^T kn |dB/dt|^α * |B(t)|^(β-α) dt
 * 
 * The key difference from iGSE is that NSE uses the instantaneous |B(t)|^(β-α)
 * rather than the peak-to-peak (ΔB)^(β-α). This can lead to different results
 * for asymmetric waveforms.
 * 
 * In this implementation, B_peak (main harmonic) is used instead of the
 * instantaneous B(t) for computational efficiency, which gives reasonable
 * accuracy for most waveforms.
 * 
 * @param coreMaterial Core material with Steinmetz coefficients
 * @param excitation Operating point with arbitrary flux density waveform
 * @param temperature Core temperature [°C]
 * @return Volumetric core losses [W/m³]
 */
double CoreLossesNSEModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                      const OperatingPointExcitation& excitation,
                                                      double temperature) {
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    // AC amplitude (DeltaB/2): subtract the DC offset like every sibling model;
    // the raw peak inflated NSE losses for DC-biased excitations
    double mainHarmonicMagneticFluxDensityPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);

    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }

    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;
    if (is_steinmetz_datum_loaded()) {
        steinmetzDatum = get_steinmetz_datum();
    }
    else {
        steinmetzDatum = get_steinmetz_coefficients(coreMaterial, frequency);
    }

    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();
    double kn = get_kn(steinmetzDatum);

    double volumetricLossesSum = 0;
    double timeDifference;

    // Whether the waveform has a time axis, read once: the plain getters copy the whole waveform.
    const bool magneticFluxDensityHasTime = magneticFluxDensity.get_waveform().value().get_time().has_value();
    for (size_t i = 0; i < magneticFluxDensityWaveform.size() - 1; ++i) {
        if (magneticFluxDensityHasTime) {
            timeDifference = flux_density_segment_duration(magneticFluxDensityWaveform, magneticFluxDensityTime, i, "NSE");
            if (timeDifference == 0) {
                continue;  // a repeated sample: a zero-length segment adds nothing to the integral
            }
        }
        else {
            timeDifference = 1 / frequency / settings.get_inputs_number_points_sampled_waveforms();
        }
        // std::fabs, not abs: dB/dt is a double, and bare abs() can resolve to
        // the integer overload — which truncates the iGSE integrand, and drives
        // it to exactly zero wherever |dB/dt| < 1 T/s (low frequency, small
        // ripple). Same defect class as ABT #801, where the truncation was
        // proven from the outside.
        volumetricLossesSum +=
            pow(std::fabs((magneticFluxDensityWaveform[i + 1] - magneticFluxDensityWaveform[i]) / timeDifference), alpha) *
            timeDifference;
    }

    double volumetricLosses = kn * pow(mainHarmonicMagneticFluxDensityPeak, beta - alpha) * frequency * volumetricLossesSum;
    return CoreLossesModel::apply_temperature_coefficients(volumetricLosses, steinmetzDatum, temperature);
}

double get_plateau_duty_cycle(std::vector<double> data) {
    // A point is on the plateau when it is within 2 % of the AC amplitude from the top. Measured against the raw
    // maximum, the DC bias widened the band, and a negative maximum put every point on it (ABT #3765).
    const auto [minimum, maximum] = std::minmax_element(data.begin(), data.end());
    const double maxValue = *maximum;
    const double plateauBand = 0.02 * (*maximum - *minimum) / 2;
    int numberPlateauPoints = 0;
    for (auto datum : data) {
        if (maxValue - datum < plateauBand) {
            numberPlateauPoints++;
        }
    }
    auto onPoints = (data.size() / 2.0 - numberPlateauPoints) / data.size();
    return onPoints;
}

/**
 * @brief Calculates core volumetric losses using the Barg model for trapezoidal waveforms.
 * 
 * Based on: "Core Loss Calculation of Symmetric Trapezoidal Flux Density Waveform"
 * by Sobhi Barg and Kent Bertilsson
 * IEEE Open Journal of Power Electronics, Vol. 2, 2021
 * https://doi.org/10.1109/OJPEL.2021.3068930
 * 
 * This model provides improved accuracy for trapezoidal/rectangular flux density
 * waveforms common in power converters, by accounting for the duty cycle effect.
 * 
 * From Eq. (4) - Improved Steinmetz Equation with saturation effect handling:
 * 
 *   Pv = (π/4) * k * f^α * B_p^(β-2) * B_ac^2    (for β > 2)
 *   Pv = (π/4) * k * f^α * B_ac^β                 (for β ≤ 2)
 * 
 * where B_p is the main harmonic peak and B_ac is the AC peak.
 * 
 * The model applies a duty cycle correction factor from empirical data (Fig. 5/Table),
 * which accounts for increased losses at lower duty cycles (more time at saturation):
 * 
 *   Pv_corrected = duty_cycle_factor * Pv
 * 
 * Duty cycle factors interpolated from paper:
 * - D = 0.5: factor = 1.0
 * - D = 0.25: factor ≈ 1.275
 * - D = 0.1: factor ≈ 1.45
 * 
 * @param coreMaterial Core material with Steinmetz coefficients
 * @param excitation Operating point with trapezoidal flux density waveform
 * @param temperature Core temperature [°C]
 * @return Volumetric core losses [W/m³]
 */
double CoreLossesBargModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                      const OperatingPointExcitation& excitation,
                                                      double temperature) {
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
    // AC amplitude: subtract the DC offset (Steinmetz convention; the raw peak
    // inflated the pow(B_main, beta-2) factor for DC-biased excitations)
    double mainHarmonicMagneticFluxDensityPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);
    double magneticFluxDensityAcPeak = Inputs::get_magnetic_flux_density_ac_amplitude(excitation, frequency);


    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }

    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;
    if (is_steinmetz_datum_loaded()) {
        steinmetzDatum = get_steinmetz_datum();
    }
    else {
        steinmetzDatum = get_steinmetz_coefficients(coreMaterial, frequency);
    }

    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();
    double k = steinmetzDatum.get_k();
    double dutyCycle = get_plateau_duty_cycle(magneticFluxDensity.get_waveform().value().get_data());
    // double dutyCycle = magneticFluxDensity.get_processed().value().get_duty_cycle().value();

    double lossesFrameT1;
    if (beta > 2) {
        lossesFrameT1 = std::numbers::pi / 4 * k * pow(frequency, alpha) * pow(mainHarmonicMagneticFluxDensityPeak, beta - 2) * pow(magneticFluxDensityAcPeak, 2);
    }
    else {
        lossesFrameT1 = std::numbers::pi / 4 * k * pow(frequency, alpha) * pow(magneticFluxDensityAcPeak, beta);
    }

    lossesFrameT1 = CoreLossesModel::apply_temperature_coefficients(lossesFrameT1, steinmetzDatum, temperature);
    std::vector<double> plateauDutyCycleValues = {0.1,  0.15, 0.2,  0.25, 0.3,  0.35, 0.4,  0.45, 0.5};
    std::vector<double> factorValues = {1.45,  1.4,  1.35, 1.275, 1.25,  1.2,  1.15, 1.075, 1};

    // Barg's empirical correction table only covers D in [0.1, 0.5] with factors
    // in [1.0, 1.45]; evaluating the Hermite spline outside that domain
    // extrapolates linearly (e.g. a negative plateau duty gave factors ~1.85).
    // Clamp the duty into the documented domain before interpolating.
    double clampedDutyCycle = std::clamp(dutyCycle, 0.1, 0.5);
    tk::spline interp = fit_spline(plateauDutyCycleValues, factorValues, tk::spline::cspline_hermite, true);
    double dutyCycleFactor = std::max(1., interp(clampedDutyCycle));

    return dutyCycleFactor * lossesFrameT1;
} 
 
namespace {
// The minor loop's AC peak get_bh_loop cuts to: half the swing.
double roshen_bh_loop_ac_peak(const OperatingPointExcitation& excitation) {
    const auto& signal = mas_access::magnetic_flux_density_ref(excitation).value();
    return WaveformProcessor::calculate_ac_amplitude(signal);
}
}  // namespace

/**
 * @brief Calculates core losses using the Roshen model with separate hysteresis and eddy current components.
 * 
 * Based on: "Ferrite Core Loss for Power Magnetic Components Design"
 * by Waseem A. Roshen
 * IEEE Transactions on Magnetics, Vol. 27, No. 6, November 1991
 * https://doi.org/10.1109/20.278777
 * 
 * The Roshen model separates core losses into three physically-based components:
 * 
 * 1. Hysteresis losses (Ph): From Eq. (1)-(3)
 *    Calculated by integrating the area of the B-H hysteresis loop.
 *    The model constructs minor loops from material parameters (Hc, Br, Bs, Hs)
 *    using an analytical B-H curve approximation.
 * 
 * 2. Classical eddy current losses (Pe): From Eq. (5)
 *    Pe = (A / 8π * ρ) * f * ∫(dB/dt)² dt
 *    where A = cross-sectional area, ρ = resistivity
 *    Accounts for the actual waveform shape through the (dB/dt)² integration.
 * 
 * 3. Excess eddy current losses (Pex): From Eq. (8)
 *    Pex = √(α*N₀/ρ) * f * ∫|dB/dt|^(3/2) dt
 *    Additional losses from domain wall motion, significant at higher frequencies.
 * 
 * The total volumetric loss is: Pv = Ph + Pe + Pex
 * 
 * This model provides physical insight into loss mechanisms and handles
 * arbitrary waveforms, but requires more material parameters than Steinmetz-based methods.
 * 
 * @param core Core with geometry and material data
 * @param excitation Operating point with flux density waveform
 * @param temperature Core temperature [°C]
 * @return CoreLossesOutput with total, hysteresis, and eddy current losses
 */
CoreLossesOutput CoreLossesRoshenModel::compute_core_losses(const Core& core,
                                                        const OperatingPointExcitation& excitation,
                                                        double temperature) {
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double effectiveVolume = core.get_processed_description().value().get_effective_parameters().get_effective_volume();
    std::optional<CoreMaterial> materialStorage;
    auto [hysteresisVolumetricLosses, eddyCurrentsVolumetricLosses, excessEddyCurrentsVolumetricLosses] =
        get_losses_densities(core, core.resolve_material_unstored(materialStorage), excitation, temperature);
    double volumetricLosses = hysteresisVolumetricLosses + eddyCurrentsVolumetricLosses + excessEddyCurrentsVolumetricLosses;

    CoreLossesOutput result;
    result.set_core_losses(volumetricLosses * effectiveVolume);
    result.set_eddy_current_core_losses((eddyCurrentsVolumetricLosses + excessEddyCurrentsVolumetricLosses) * effectiveVolume);
    result.set_hysteresis_core_losses(hysteresisVolumetricLosses * effectiveVolume);
    result.set_magnetic_flux_density(magneticFluxDensity);
    result.set_method_used("Roshen");
    result.set_origin(ResultOrigin::SIMULATION);
    result.set_temperature(temperature);
    result.set_volumetric_losses(volumetricLosses);

    return result;
} 
 
double CoreLossesRoshenModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                         const OperatingPointExcitation& excitation,
                                                         double temperature) {
    Core ringCore;
    ringCore.set_name("Dummy Ring Core");
    ringCore.get_mutable_functional_description().set_material(coreMaterial);
    ringCore.get_mutable_functional_description().set_shape("T 10/6/4");
    ringCore.get_mutable_functional_description().set_number_stacks(1);
    ringCore.get_mutable_functional_description().set_type(CoreType::TOROIDAL);
    ringCore.get_mutable_functional_description().set_gapping({});
    ringCore.process_data();

    auto losses = get_losses_densities(ringCore, coreMaterial, excitation, temperature);
    return losses.hysteresis + losses.eddyCurrent + losses.excess;
}

CoreLossesRoshenModel::LossesDensities CoreLossesRoshenModel::get_losses_densities(const Core& core, const CoreMaterial& coreMaterial,
                                                                                   const OperatingPointExcitation& excitation,
                                                                                   double temperature) {
    auto parameters = get_roshen_parameters(core, excitation, temperature);
    auto energy = get_measured_hysteresis_energy_density(coreMaterial, roshen_bh_loop_ac_peak(excitation), temperature);
    LossesDensities losses{};
    losses.hysteresis = energy ? energy.value() * excitation.get_frequency() : get_hysteresis_losses_density(parameters, excitation);
    losses.eddyCurrent = get_eddy_current_losses_density(core, excitation, parameters.at("resistivity"));
    if (auto smallSignalLosses = get_small_signal_losses_density(coreMaterial, excitation)) {
        losses.excess = smallSignalLosses.value();
    }
    else if (parameters.count("excessLossesCoefficient")) {
        losses.excess = get_excess_eddy_current_losses_density(excitation, parameters.at("resistivity"), parameters.at("excessLossesCoefficient"));
    }
    return losses;
}

namespace {
// Data sheets state eta_B at 25 C (IEC 60401-3); it is used on a curve measured at room temperature (TDK's N27: 20 C).
constexpr double hysteresisMaterialConstantTemperature = 25;

// A measured mu_a(B) curve at one temperature, B ascending, and the permeability it starts from at B = 0.
struct AmplitudePermeabilityCurve {
    double temperature;
    std::vector<std::pair<double, double>> points;
    double zeroFieldPermeability;
    double peakMagneticFluxDensity;
    // Below the first point, mu(H) = mu(0) + linear H + quadratic H^2 (get_amplitude_permeability_curves); without the
    // material's hysteresis constant, a straight line in B.
    struct LowFieldStretch {
        double linear;     // [m/A]
        double quadratic;  // [m2/A2]
    };
    std::optional<LowFieldStretch> lowFieldStretch;
};

double low_field_permeability(const AmplitudePermeabilityCurve& curve, double magneticFluxDensityPeak) {
    const auto& stretch = curve.lowFieldStretch.value();
    auto permeabilityAt = [&](double fieldStrength) {
        return curve.zeroFieldPermeability + (stretch.linear + stretch.quadratic * fieldStrength) * fieldStrength;
    };
    // B(H) = mu0 mu(H) H rises with H (both coefficients are positive): bisection between zero and the first point.
    double low = 0;
    double high = curve.points.front().first / (constants.vacuumPermeability * curve.points.front().second);
    for (int iteration = 0; iteration < 50; ++iteration) {
        double middle = (low + high) / 2;
        (constants.vacuumPermeability * permeabilityAt(middle) * middle < magneticFluxDensityPeak ? low : high) = middle;
    }
    return permeabilityAt((low + high) / 2);
}

double interpolate_amplitude_permeability(const AmplitudePermeabilityCurve& curve, double magneticFluxDensityPeak) {
    if (curve.lowFieldStretch && magneticFluxDensityPeak < curve.points.front().first) {
        return low_field_permeability(curve, magneticFluxDensityPeak);
    }
    std::pair<double, double> previous{0, curve.zeroFieldPermeability};
    for (const auto& point : curve.points) {
        if (magneticFluxDensityPeak <= point.first) {
            return std::lerp(previous.second, point.second, (magneticFluxDensityPeak - previous.first) / (point.first - previous.first));
        }
        previous = point;
    }
    return previous.second;
}

// Area of the Rayleigh loop whose tip lies on the curve [J/m3].
double rayleigh_loop_energy_density(const AmplitudePermeabilityCurve& curve, double magneticFluxDensityPeak) {
    double permeability = interpolate_amplitude_permeability(curve, magneticFluxDensityPeak);
    return 4.0 / 3 * magneticFluxDensityPeak * magneticFluxDensityPeak / (constants.vacuumPermeability * permeability) *
           (1 - curve.zeroFieldPermeability / permeability);
}

// The material's mu_a(B) curves, temperature ascending. Empty when permeability.amplitude is missing or states fewer
// than three flux densities per temperature (a single datasheet value, as TAK's grades carry, is no curve).
std::vector<AmplitudePermeabilityCurve> get_amplitude_permeability_curves(const CoreMaterial& coreMaterial) {
    const auto amplitude = coreMaterial.get_permeability().get_amplitude();
    if (!amplitude || !std::holds_alternative<std::vector<PermeabilityPoint>>(amplitude.value())) {
        return {};
    }
    std::map<double, std::map<double, double>> byTemperature;
    for (const auto& point : std::get<std::vector<PermeabilityPoint>>(amplitude.value())) {
        if (!point.get_magnetic_flux_density_peak() || !point.get_temperature()) {
            continue;  // a curve against peak H (Samwha), or without its temperature: not mu_a(B, T)
        }
        double magneticFluxDensityPeak = point.get_magnetic_flux_density_peak().value();
        if (!(magneticFluxDensityPeak > 0) || !(point.get_value() > 0)) {
            throw MaterialException(ErrorCode::MATERIAL_INVALID_PROPERTY,
                "Material " + coreMaterial.get_name() + ": its amplitude permeability has a point of " + format_significant(point.get_value()) +
                " at " + format_significant(magneticFluxDensityPeak) + " T; both must be positive", coreMaterial.get_name());
        }
        byTemperature[point.get_temperature().value()][magneticFluxDensityPeak] = point.get_value();
    }
    std::vector<AmplitudePermeabilityCurve> curves;
    for (const auto& [temperature, points] : byTemperature) {
        if (points.size() < 3) {
            continue;
        }
        AmplitudePermeabilityCurve curve{temperature, {points.begin(), points.end()}, 0, 0, std::nullopt};
        auto peak = std::max_element(curve.points.begin(), curve.points.end(),
                                     [](const auto& a, const auto& b) { return a.second < b.second; });
        curve.peakMagneticFluxDensity = peak->first;
        // mu(0) is the material's initial permeability, but makers measure it on another sample than mu_a (TDK N27 at
        // 100 C: mu_i 4700 over a curve of 3300 to 3800), and the loop's area lives on their difference. mu_a(H) bends
        // down from its Rayleigh line mu(0) + nu H, so the line through its two lowest points meets H = 0 at or above
        // the curve's own mu(0): that bounds the initial permeability.
        const auto& [lowB, lowPermeability] = curve.points[0];
        const auto& [highB, highPermeability] = curve.points[1];
        double lowH = lowB / lowPermeability;
        double highH = highB / highPermeability;
        double bound = lowPermeability - (highPermeability - lowPermeability) / (highH - lowH) * lowH;
        curve.zeroFieldPermeability = std::min(InitialPermeability::get_initial_permeability(coreMaterial, temperature), bound);
        if (!(curve.zeroFieldPermeability > 0) || !(curve.zeroFieldPermeability < peak->second)) {
            throw MaterialException(ErrorCode::MATERIAL_INVALID_PROPERTY,
                "Material " + coreMaterial.get_name() + ": its amplitude permeability at " + format_significant(temperature) +
                " C does not rise from a positive value at zero field (" + format_significant(curve.zeroFieldPermeability) + " to " +
                format_significant(peak->second) + "), so no hysteresis loss can be read from it", coreMaterial.get_name());
        }
        // The hysteresis constant is the Rayleigh loss at a few mT, W = pi eta_B B^3 / mu0, that is an initial slope
        // nu = 3 pi / 4 mu0 mu(0)^3 eta_B of mu(H); the H^2 term carries mu from there to the first point. Where that
        // slope alone passes over the first point, eta_B, an upper limit in most data sheets, adds nothing.
        if (coreMaterial.get_hysteresis_material_constant() && fabs(temperature - hysteresisMaterialConstantTemperature) <= 5) {
            double hysteresisConstant = resolve_dimensional_values(coreMaterial.get_hysteresis_material_constant().value());
            double firstFieldStrength = lowH / constants.vacuumPermeability;
            double linear = 3 * std::numbers::pi / 4 * constants.vacuumPermeability * pow(curve.zeroFieldPermeability, 3) * hysteresisConstant;
            double remainder = lowPermeability - curve.zeroFieldPermeability - linear * firstFieldStrength;
            if (remainder > 0) {
                curve.lowFieldStretch = {linear, remainder / (firstFieldStrength * firstFieldStrength)};
            }
        }
        curves.push_back(std::move(curve));
    }
    return curves;
}

// Area of the major loop [J/m3]: 4 Hc Bs, the area between two equal branches shifted by 2 Hc.
double major_loop_energy_density(const CoreMaterial& coreMaterial, double temperature) {
    return 4 * resolve_core_material_coercive_force(coreMaterial, temperature).value *
           Core::get_magnetic_flux_density_saturation(coreMaterial, temperature, false);
}

double measured_hysteresis_energy_density(const CoreMaterial& coreMaterial, const AmplitudePermeabilityCurve& curve, double magneticFluxDensityPeak) {
    double peak = curve.peakMagneticFluxDensity;
    if (magneticFluxDensityPeak <= peak) {
        return rayleigh_loop_energy_density(curve, magneticFluxDensityPeak);
    }
    double saturation = Core::get_magnetic_flux_density_saturation(coreMaterial, curve.temperature, false);
    double saturatedEnergy = major_loop_energy_density(coreMaterial, curve.temperature);
    if (magneticFluxDensityPeak >= saturation) {
        return saturatedEnergy;
    }
    double peakEnergy = rayleigh_loop_energy_density(curve, peak);
    return peakEnergy * pow(saturatedEnergy / peakEnergy, log(magneticFluxDensityPeak / peak) / log(saturation / peak));
}
}  // namespace

std::optional<double> CoreLossesRoshenModel::get_measured_hysteresis_energy_density(const CoreMaterial& coreMaterial,
                                                                                    double magneticFluxDensityPeak, double temperature) {
    auto curves = get_amplitude_permeability_curves(coreMaterial);
    if (curves.empty()) {
        return std::nullopt;
    }
    // Between two curves, linear in temperature. Outside them, the nearest curve scaled as the major loop's area is.
    auto upper = std::find_if(curves.begin(), curves.end(), [&](const auto& curve) { return curve.temperature >= temperature; });
    if (upper == curves.end() || upper == curves.begin()) {
        const auto& nearest = upper == curves.end() ? curves.back() : curves.front();
        double energy = measured_hysteresis_energy_density(coreMaterial, nearest, magneticFluxDensityPeak);
        return nearest.temperature == temperature ? energy
                                                  : energy * major_loop_energy_density(coreMaterial, temperature) /
                                                        major_loop_energy_density(coreMaterial, nearest.temperature);
    }
    const auto& lower = *(upper - 1);
    return std::lerp(measured_hysteresis_energy_density(coreMaterial, lower, magneticFluxDensityPeak),
                     measured_hysteresis_energy_density(coreMaterial, *upper, magneticFluxDensityPeak),
                     (temperature - lower.temperature) / (upper->temperature - lower.temperature));
}

double CoreLossesRoshenModel::get_hysteresis_losses_density(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation,
                                                            double temperature) {
    if (auto energy = get_measured_hysteresis_energy_density(coreMaterial, roshen_bh_loop_ac_peak(excitation), temperature)) {
        return energy.value() * excitation.get_frequency();
    }
    return get_hysteresis_losses_density(get_hysteresis_parameters(coreMaterial, temperature), excitation);
}

bool CoreLossesRoshenModel::has_small_signal_losses(const CoreMaterial& coreMaterial) {
    return mas_access::complex_ref(coreMaterial.get_permeability()).has_value();
}

std::vector<double> CoreLossesRoshenModel::get_dynamic_loss_factors(const CoreMaterial& coreMaterial, const std::vector<double>& frequencies) {
    ComplexPermeability model;
    auto lossFactor = [](const std::pair<double, double>& permeability) {
        const auto& [real, imaginary] = permeability;
        return imaginary / (real * real + imaginary * imaginary);
    };
    auto [minimumFrequency, maximumFrequency] = model.get_frequency_range(coreMaterial);
    std::vector<double> tabulatedFrequencies{minimumFrequency};
    const auto complexPermeability = coreMaterial.get_permeability().get_complex().value();
    for (const auto& point : std::get<std::vector<PermeabilityPoint>>(complexPermeability.get_imaginary())) {
        double frequency = point.get_frequency().value();
        if (frequency > minimumFrequency && frequency <= maximumFrequency) {
            tabulatedFrequencies.push_back(frequency);
        }
    }
    const auto tabulated = model.get_complex_permeabilities(coreMaterial, tabulatedFrequencies);
    // The floor lies below the relaxation, the peak of mu'', past which the loss factor may fall again; and above any
    // reading that is not positive: a passive material has none, so up to there the instrument did not resolve mu''.
    const auto relaxation = std::max_element(tabulated.begin(), tabulated.end(),
                                             [](const auto& a, const auto& b) { return a.second < b.second; });
    if (relaxation->second <= 0) {
        throw InvalidInputException(ErrorCode::MATERIAL_INVALID_PROPERTY,
                                    "The imaginary permeability of material " + coreMaterial.get_name() + " is never positive, so no loss can be read from it");
    }
    auto firstResolved = tabulated.begin();
    for (auto point = tabulated.begin(); point != relaxation; ++point) {
        if (point->second <= 0) {
            firstResolved = point + 1;
        }
    }
    auto lowest = std::min_element(firstResolved, relaxation + 1,
                                   [&](const auto& a, const auto& b) { return lossFactor(a) < lossFactor(b); });
    const double floor = lossFactor(*lowest);
    const double floorFrequency = tabulatedFrequencies[static_cast<size_t>(lowest - tabulated.begin())];
    // A dynamic loss per cycle does not grow as the frequency falls: up to the floor's frequency there is none.
    std::vector<double> frequenciesAboveFloor;
    std::copy_if(frequencies.begin(), frequencies.end(), std::back_inserter(frequenciesAboveFloor),
                 [&](double frequency) { return frequency > floorFrequency; });
    const auto permeabilities = model.get_complex_permeabilities(coreMaterial, frequenciesAboveFloor);
    std::vector<double> values;
    values.reserve(frequencies.size());
    size_t next = 0;
    for (double frequency : frequencies) {
        values.push_back(frequency > floorFrequency ? std::max(0.0, lossFactor(permeabilities[next++]) - floor) : 0);
    }
    return values;
}

std::optional<double> CoreLossesRoshenModel::get_small_signal_losses_density(const CoreMaterial& coreMaterial,
                                                                             const OperatingPointExcitation& excitation) {
    if (!has_small_signal_losses(coreMaterial)) {
        return std::nullopt;
    }
    double frequency = excitation.get_frequency();
    auto magneticFluxDensity = Inputs::standardize_waveform(excitation.get_magnetic_flux_density().value(), frequency);
    auto harmonics = Inputs::calculate_harmonics_data(magneticFluxDensity.get_waveform().value(), frequency);
    const auto& amplitudes = harmonics.get_amplitudes();
    const auto& frequencies = harmonics.get_frequencies();
    // Index 0 is the mean, which dissipates nothing.
    const auto lossFactors = get_dynamic_loss_factors(coreMaterial, {frequencies.begin() + 1, frequencies.end()});
    double losses = 0;
    for (size_t index = 1; index < amplitudes.size(); ++index) {
        losses += std::numbers::pi * frequencies[index] * amplitudes[index] * amplitudes[index] / constants.vacuumPermeability *
                  lossFactors[index - 1];
    }
    return losses;
} 
 
std::map<std::string, double> CoreLossesRoshenModel::get_hysteresis_parameters(const CoreMaterial& coreMaterial, double temperature) {
    std::map<std::string, double> parameters;
    parameters["coerciveForce"] = resolve_core_material_coercive_force(coreMaterial, temperature).value;
    parameters["remanence"] = resolve_core_material_remanence(coreMaterial, temperature).value;
    parameters["saturationMagneticFluxDensity"] = Core::get_magnetic_flux_density_saturation(coreMaterial, temperature, false);
    parameters["saturationMagneticFieldStrength"] = Core::get_magnetic_field_strength_saturation(coreMaterial, temperature);
    return parameters;
}

std::map<std::string, double> CoreLossesRoshenModel::get_roshen_parameters(Core core,
                                                                           OperatingPointExcitation excitation,
                                                                           double temperature) {
    std::map<std::string, double> roshenParameters;
    auto materialData =  core.resolve_material();

    auto roshenData = method_data_of(materialData, "roshen");

    roshenParameters = get_hysteresis_parameters(materialData, temperature);

    // The coefficients stand for the whole dynamic loss of the grade they were fitted on: its measured mu''(f), where MAS
    // has it, takes their place together with the grade's own resistivity (ABT #2272).
    if (roshenData.get_coefficients() && !has_small_signal_losses(materialData)) {
        auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
        double frequency = excitation.get_frequency();
        magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
        double magneticFluxDensityAcPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);

        auto roshenCoefficients = roshenData.get_coefficients().value();
        roshenParameters["excessLossesCoefficient"] = roshenCoefficients.get_excess_losses_coefficient();
        roshenParameters["resistivityFrequencyCoefficient"] =
            roshenCoefficients.get_resistivity_frequency_coefficient();
        roshenParameters["resistivityMagneticFluxDensityCoefficient"] =
            roshenCoefficients.get_resistivity_magnetic_flux_density_coefficient();
        roshenParameters["resistivityOffset"] = roshenCoefficients.get_resistivity_offset();
        roshenParameters["resistivityTemperatureCoefficient"] =
            roshenCoefficients.get_resistivity_temperature_coefficient();
        double resistivity = roshenParameters["resistivityOffset"] +
                             roshenParameters["resistivityTemperatureCoefficient"] * (temperature - 25) +
                             roshenParameters["resistivityMagneticFluxDensityCoefficient"] * magneticFluxDensityAcPeak +
                             roshenParameters["resistivityFrequencyCoefficient"] * frequency;
        // The linear fit (with typically negative temperature/frequency coefficients) can
        // produce a non-positive resistivity at high f/T; the classical eddy term is ~1/rho,
        // so that would silently yield negative/infinite eddy losses. Fail loudly instead.
        if (resistivity <= 0) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR,
                "Roshen resistivity fit produced a non-positive value (" + std::to_string(resistivity) +
                " Ohm*m) at " + std::to_string(temperature) + " degC / " + std::to_string(frequency) +
                " Hz — outside the fit's validity range");
        }
        roshenParameters["resistivity"] = resistivity;
    }
    else {
        auto resistivityModel = ResistivityModel::factory(ResistivityModels::CORE_MATERIAL);
        auto resistivity = (*resistivityModel).get_resistivity(materialData, temperature);
        roshenParameters["resistivity"] = resistivity;
    }

    return roshenParameters;
}

/**
 * @brief Calculates the parameters a1, b1, b2 for the analytical B-H curve model.
 * 
 * Based on: "Ferrite Core Loss for Power Magnetic Components Design"
 * by Waseem A. Roshen, IEEE Transactions on Magnetics, Vol. 27, No. 6, Nov. 1991
 * https://doi.org/10.1109/20.278777
 * 
 * The model uses a hyperbolic tangent-like function to describe the B-H curve:
 *   B = (H + Hc) / (a + b|H + Hc|)
 * 
 * Parameters a1, b1, b2 are derived from the material's characteristic points:
 * - Saturation point (Hs, Bs)
 * - Remanence point (0, Br)
 * - Coercive force (Hc, 0)
 * 
 * @param saturationMagneticFieldStrength Hs [A/m]
 * @param saturationMagneticFluxDensity Bs [T]
 * @param coerciveForce Hc [A/m]
 * @param remanence Br [T]
 * @return Map with a1, b1, b2 coefficients for B-H curve construction
 */
std::map<std::string, double> get_major_loop_parameters(double saturationMagneticFieldStrength,
                                                        double saturationMagneticFluxDensity,
                                                        double coerciveForce,
                                                        double remanence) {
    std::map<std::string, double> majorLoopParameters;
    double a1 = 0;
    double b1 = 0;
    double b2 = 0;
    double Hc = coerciveForce;
    double H0 = saturationMagneticFieldStrength;
    double B0 = saturationMagneticFluxDensity;
    double H1 = 0;
    double B1 = remanence;
    double H2 = -saturationMagneticFieldStrength;
    double B2 = -saturationMagneticFluxDensity;
    b1 = (H0 / B0 + Hc / B0 - H1 / B1 - Hc / B1) / (H0 - H1);
    a1 = (Hc - B1 * b1 * Hc) / B1;
    b2 = (H2 + Hc - B2 * a1) / (B2 * fabs(H2 + Hc));
    majorLoopParameters["a1"] = a1;
    majorLoopParameters["b1"] = b1;
    majorLoopParameters["b2"] = b2;
    return majorLoopParameters;
}

/**
 * @brief Analytically computes the vertical offset (delta) for Roshen minor B-H loop.
 * 
 * For a minor hysteresis loop reaching ±B_peak, the upper and lower branches of the
 * major loop must be shifted vertically to meet at the target flux density.
 * 
 * The crossing point (tip of the minor loop) occurs at H < -Hc where:
 *   B_upper(H) + B_lower(H) = -2*B_peak
 * 
 * Using substitution u = -(H + Hc) > 0:
 *   B_upper = -u / (a1 + b2*u)
 *   B_lower = -(2*Hc + u) / (a1 + b1*(2*Hc + u))
 * 
 * Solving the quadratic equation gives:
 *   u = (A + sqrt(D)) / C
 * 
 * Then delta = (B_upper - B_lower) / 2
 * 
 * This replaces the iterative approach with O(1) analytical computation.
 * 
 * @param Hc Coercive force [A/m]
 * @param a1 Roshen parameter a1
 * @param b1 Roshen parameter b1
 * @param b2 Roshen parameter b2
 * @param B_peak Target peak magnetic flux density [T]
 * @return The vertical offset delta to apply to the B-H curves
 */
static std::optional<double> roshen_compute_analytical_delta(double Hc, double a1, double b1, double b2, double B_peak) {
    // Coefficients for the quadratic solution
    // A = 2*B_peak*Hc*b1*b2 + B_peak*a1*(b1 + b2) - Hc*(b1 + b2) - a1
    double A = 2.0 * B_peak * Hc * b1 * b2 + B_peak * a1 * (b1 + b2) - Hc * (b1 + b2) - a1;
    
    // C = -2*B_peak*b1*b2 + b1 + b2
    double C = -2.0 * B_peak * b1 * b2 + b1 + b2;
    
    // D (discriminant)
    double D = 4.0 * B_peak * B_peak * Hc * Hc * b1 * b1 * b2 * b2
             - 4.0 * B_peak * B_peak * Hc * a1 * b1 * b1 * b2
             + 4.0 * B_peak * B_peak * Hc * a1 * b1 * b2 * b2
             + B_peak * B_peak * a1 * a1 * b1 * b1
             - 2.0 * B_peak * B_peak * a1 * a1 * b1 * b2
             + B_peak * B_peak * a1 * a1 * b2 * b2
             - 4.0 * B_peak * Hc * Hc * b1 * b1 * b2
             - 4.0 * B_peak * Hc * Hc * b1 * b2 * b2
             + 2.0 * B_peak * Hc * a1 * b1 * b1
             - 2.0 * B_peak * Hc * a1 * b2 * b2
             + Hc * Hc * b1 * b1
             + 2.0 * Hc * Hc * b1 * b2
             + Hc * Hc * b2 * b2
             + a1 * a1;
    
    if (D < 0) {
        return std::nullopt;
    }
    
    double sqrt_D = std::sqrt(D);
    
    // u = (A + sqrt(D)) / C (taking the solution that gives u > 0)
    double u = (A + sqrt_D) / C;
    
    if (u <= 0) {
        // Try the other solution
        u = (A - sqrt_D) / C;
    }
    
    if (u <= 0) {
        // The tip is not at H < -Hc: a small loop (see roshen_compute_minor_loop_delta).
        return std::nullopt;
    }
    
    // Compute B values at the crossing point
    double B_upper = -u / (a1 + b2 * u);
    double B_lower = -(2.0 * Hc + u) / (a1 + b1 * (2.0 * Hc + u));
    
    // delta = (B_upper - B_lower) / 2
    double delta = (B_upper - B_lower) / 2.0;
    
    return delta;
}

/**
 * @brief Vertical offset (delta) of the Roshen minor B-H loop reaching +-B_peak.
 *
 * The analytical root above assumes the tip of the minor loop lies at H < -Hc. A small
 * loop (B_peak below roughly the flux density the lower branch reaches at -Hc, ~73 mT
 * for PC95 at 25 C) has its tip at -Hc <= H <= 0, where neither root is positive. That
 * case used to return delta = 0: the unshifted branches coincide inside +-B_peak, the
 * loop area is 0, and the hysteresis term vanished — PC95 at 100 kHz, 25 C dropped from
 * 32.9 kW/m3 at 76 mT to 0.63 kW/m3 (eddy only, exactly B^2 f^2) at 61 mT (user report
 * 2026-10-09).
 *
 * For that region the tip is solved directly: upper(H) + lower(H) is strictly
 * increasing in H, equals -2*B_peak at the tip, is >= -2*B_peak at H = -Hc for a small
 * loop and is 0 at H = 0, so bisection on [-Hc, 0] brackets the single root.
 * At or above saturation there is no minor loop: the major loop is used (delta = 0).
 */
static double roshen_compute_minor_loop_delta(double Hc, double a1, double b1, double b2, double B_peak, double B_saturation) {
    auto analyticalDelta = roshen_compute_analytical_delta(Hc, a1, b1, b2, B_peak);
    if (analyticalDelta) {
        return analyticalDelta.value();
    }
    if (B_peak >= B_saturation) {
        // At or past saturation the loop IS the major loop: no vertical shift.
        return 0.0;
    }
    // Both branches on -Hc <= H <= 0: the upper uses b1 (H >= -Hc), the lower uses b1 (H < Hc).
    auto upper = [&](double H) { return (H + Hc) / (a1 + b1 * fabs(H + Hc)); };
    auto lower = [&](double H) { return -(-H + Hc) / (a1 + b1 * fabs(-H + Hc)); };
    auto tipResidual = [&](double H) { return upper(H) + lower(H) + 2.0 * B_peak; };
    double low = -Hc;
    double high = 0;
    if (!(tipResidual(low) <= 0 && tipResidual(high) >= 0)) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "Roshen minor loop: no tip for B_peak = " + std::to_string(B_peak) + " T (Hc = " + std::to_string(Hc) +
            " A/m, a1 = " + std::to_string(a1) + ", b1 = " + std::to_string(b1) + ", b2 = " + std::to_string(b2) + ")");
    }
    for (size_t iteration = 0; iteration < 200 && high - low > 1e-12 * std::max(1.0, Hc); ++iteration) {
        double middle = (low + high) / 2.0;
        if (tipResidual(middle) < 0) {
            low = middle;
        }
        else {
            high = middle;
        }
    }
    double tip = (low + high) / 2.0;
    return (upper(tip) - lower(tip)) / 2.0;
}

// The geometry factor of Roshen's classical eddy-current term, Pe = (k / rho) * f * integral (dB/dt)^2 dt:
// A / (8 pi) of the central column for a sintered/solid material, D^2 / 12 of the ribbon for a tape-wound one
// (ABT #1344). Shared by the loss and by the field of the dynamic loop (ABT #2202), so both use one k.
static double roshen_eddy_current_geometry_coefficient(const Core& core) {
    if (!core.get_processed_description()) {
        throw CoreNotProcessedException();
    }

    auto coreMaterial = core.resolve_material();
    bool isLaminatedMaterial = coreMaterial.get_material() == MAS::MaterialType::NANOCRYSTALLINE ||
                                coreMaterial.get_material() == MAS::MaterialType::AMORPHOUS ||
                                coreMaterial.get_material() == MAS::MaterialType::ELECTRICAL_STEEL;

    if (isLaminatedMaterial) {
        if (!coreMaterial.get_lamination_thickness()) {
            throw std::runtime_error(
                "Material " + coreMaterial.get_name() +
                " is a tape-wound material (nanocrystalline, amorphous or electrical steel) but "
                "carries no laminationThickness: classical eddy current losses need the ribbon "
                "thickness, not the core's bulk cross-section, and cannot be computed without it.");
        }
        double laminationThickness = resolve_dimensional_values(coreMaterial.get_lamination_thickness().value());
        return pow(laminationThickness, 2) / 12;
    }
    double centralColumnArea = core.get_processed_description().value().get_columns()[0].get_area();
    return centralColumnArea / 8 / std::numbers::pi;
}

// The static major loop of get_bh_loop on its field-strength grid, -Hs to Hs in steps of
// roshenMagneticFieldStrengthStep (accumulated, as the grid always was): both branches before the minor-loop shift.
// They depend on the four loop parameters only, while a line-cycle record asks for one minor loop per switching
// cycle at the same parameters (hundreds of B peaks), so the last ones built are kept per thread, keyed on the exact
// bits of the four parameters. A shifted branch is the same subtraction of delta from these values as before.
namespace {
struct RoshenMajorLoopBranches {
    double saturationMagneticFieldStrength;
    double saturationMagneticFluxDensity;
    double coerciveForce;
    double remanence;
    std::vector<double> fieldStrength;
    std::vector<double> upper;
    std::vector<double> lower;
};

bool same_double_bits(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

const RoshenMajorLoopBranches& roshen_major_loop_branches(double saturationMagneticFieldStrength, double saturationMagneticFluxDensity,
                                                          double coerciveForce, double remanence, double fieldStrengthStep) {
    // Two entries: a loss-temperature solve alternates between at most a few temperatures at a time.
    thread_local std::array<std::optional<RoshenMajorLoopBranches>, 2> entries;
    thread_local size_t nextEntry = 0;
    for (const auto& entry : entries) {
        if (entry && same_double_bits(entry->saturationMagneticFieldStrength, saturationMagneticFieldStrength) &&
            same_double_bits(entry->saturationMagneticFluxDensity, saturationMagneticFluxDensity) &&
            same_double_bits(entry->coerciveForce, coerciveForce) && same_double_bits(entry->remanence, remanence)) {
            return *entry;
        }
    }
    auto majorLoopParameters = get_major_loop_parameters(saturationMagneticFieldStrength, saturationMagneticFluxDensity,
                                                         coerciveForce, remanence);

    double a1 = majorLoopParameters["a1"];
    double b1 = majorLoopParameters["b1"];
    double b2 = majorLoopParameters["b2"];

    std::vector<double> magneticFieldStrengthPoints;
    for (double i = -saturationMagneticFieldStrength; i <= saturationMagneticFieldStrength; i += fieldStrengthStep) {
        magneticFieldStrengthPoints.push_back(i);
    }

    auto bh_curve_half_loop = [&](double magneticFieldStrength, double a, double b) {
        return (magneticFieldStrength + coerciveForce) / (a + b * fabs(magneticFieldStrength + coerciveForce));
    };

    auto calculate_magnetic_flux_density = [&](double magneticFieldStrength, bool loop_is_upper = true) {
        double magneticFluxDensity;
        if (loop_is_upper) {
            if (magneticFieldStrength < -coerciveForce) {
                magneticFluxDensity = bh_curve_half_loop(magneticFieldStrength, a1, b2);
            }
            else {
                magneticFluxDensity = bh_curve_half_loop(magneticFieldStrength, a1, b1);
            }
        }
        else {
            if (magneticFieldStrength < coerciveForce) {
                magneticFluxDensity = -bh_curve_half_loop(-magneticFieldStrength, a1, b1);
            }
            else {
                magneticFluxDensity = -bh_curve_half_loop(-magneticFieldStrength, a1, b2);
            }
        }

        return magneticFluxDensity;
    };

    RoshenMajorLoopBranches branches{saturationMagneticFieldStrength, saturationMagneticFluxDensity, coerciveForce, remanence,
                                     magneticFieldStrengthPoints, {}, {}};
    branches.upper.reserve(magneticFieldStrengthPoints.size());
    branches.lower.reserve(magneticFieldStrengthPoints.size());
    for (auto& magneticFieldStrength : magneticFieldStrengthPoints) {
        branches.upper.push_back(calculate_magnetic_flux_density(magneticFieldStrength, true));
    }
    for (auto& magneticFieldStrength : magneticFieldStrengthPoints) {
        branches.lower.push_back(calculate_magnetic_flux_density(magneticFieldStrength, false));
    }
    auto& slot = entries[nextEntry];
    nextEntry = (nextEntry + 1) % entries.size();
    slot = std::move(branches);
    return *slot;
}

// The minor-loop shift of get_bh_loop for these parameters at B peak.
double roshen_bh_loop_delta(const std::map<std::string, double>& parameters, double magneticFluxDensityAcPeak) {
    auto majorLoopParameters = get_major_loop_parameters(parameters.at("saturationMagneticFieldStrength"),
                                                         parameters.at("saturationMagneticFluxDensity"),
                                                         parameters.at("coerciveForce"), parameters.at("remanence"));
    return roshen_compute_minor_loop_delta(parameters.at("coerciveForce"), majorLoopParameters["a1"], majorLoopParameters["b1"],
                                           majorLoopParameters["b2"], magneticFluxDensityAcPeak,
                                           parameters.at("saturationMagneticFluxDensity"));
}

}  // namespace

std::pair<std::vector<double>, std::vector<double>> CoreLossesRoshenModel::get_bh_loop(std::map<std::string, double> parameters,
                                                            OperatingPointExcitation excitation) {
    double saturationMagneticFieldStrength = parameters["saturationMagneticFieldStrength"];
    double saturationMagneticFluxDensity = parameters["saturationMagneticFluxDensity"];
    double coerciveForce = parameters["coerciveForce"];
    double remanence = parameters["remanence"];
    double magneticFluxDensityAcPeak = roshen_bh_loop_ac_peak(excitation);
    const auto& branches = roshen_major_loop_branches(saturationMagneticFieldStrength, saturationMagneticFluxDensity,
                                                      coerciveForce, remanence, constants.roshenMagneticFieldStrengthStep);

    // Compute the analytical vertical offset (delta) to create the minor loop at B_peak
    double delta = roshen_bh_loop_delta(parameters, magneticFluxDensityAcPeak);

    // Apply the offset (upper branch down, lower branch up) and cut to the target B range
    std::vector<double> cutUpperMagneticFluxDensityWaveform;
    std::vector<double> cutLowerMagneticFluxDensityWaveform;
    for (double base : branches.upper) {
        double elem = base - delta;
        if (elem <= magneticFluxDensityAcPeak && elem >= -magneticFluxDensityAcPeak) {
            cutUpperMagneticFluxDensityWaveform.push_back(elem);
        }
    }

    for (double base : branches.lower) {
        double elem = base + delta;
        if (elem <= magneticFluxDensityAcPeak && elem >= -magneticFluxDensityAcPeak) {
            cutLowerMagneticFluxDensityWaveform.push_back(elem);
        }
    }

    return std::pair<std::vector<double>, std::vector<double>>(cutUpperMagneticFluxDensityWaveform, cutLowerMagneticFluxDensityWaveform);
}

// Field strength on one branch of the static Roshen minor loop at flux density B, measured from the loop's centre
// (ABT #2202). The falling branch is get_bh_loop's upper branch shifted down by delta,
//     B = (H + Hc) / (a1 + b * |H + Hc|) - delta,   b = b1 for H >= -Hc, b2 below,
// solved for H. The rising branch is get_bh_loop's lower branch shifted up by delta, which is the point reflection of
// the falling one: H_rising(B) = -H_falling(-B).
// Samples per period of get_dynamic_bh_loop: each flux density segment of the excitation is subdivided so that the
// static branch H(B) is resolved finely enough for a trapezoidal f * oint H dB over the returned samples to reproduce
// the Roshen hysteresis loss (whose own grid step is roshenMagneticFieldStrengthStep). The eddy-current and excess
// terms are exact at any subdivision: their field is constant along a segment.
static constexpr size_t roshenDynamicBhLoopMinimumNumberPoints = 4096;

static double roshen_static_branch_field_strength(double magneticFluxDensity, bool rising, double Hc, double a1,
                                                  double b1, double b2, double delta) {
    double branchMagneticFluxDensity = rising ? -magneticFluxDensity : magneticFluxDensity;
    double unshifted = branchMagneticFluxDensity + delta;
    double denominator = unshifted >= 0 ? 1.0 - b1 * unshifted : 1.0 + b2 * unshifted;
    double x = a1 * unshifted / denominator;
    if (!(denominator > 0) || (unshifted >= 0) != (x >= 0)) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "Roshen dynamic B-H loop: no field strength on the " + std::string(rising ? "rising" : "falling") +
            " branch of the static loop at " + std::to_string(magneticFluxDensity) + " T (Hc = " + std::to_string(Hc) +
            " A/m, a1 = " + std::to_string(a1) + ", b1 = " + std::to_string(b1) + ", b2 = " + std::to_string(b2) +
            ", delta = " + std::to_string(delta) + " T): the flux density is past the branch's saturation asymptote");
    }
    double fieldStrength = x - Hc;
    return rising ? -fieldStrength : fieldStrength;
}

RoshenMajorBhLoop CoreLossesRoshenModel::get_major_bh_loop(const CoreMaterial& coreMaterial, double temperature) {
    auto parameters = get_hysteresis_parameters(coreMaterial, temperature);
    const auto& branches = roshen_major_loop_branches(parameters.at("saturationMagneticFieldStrength"),
                                                      parameters.at("saturationMagneticFluxDensity"), parameters.at("coerciveForce"),
                                                      parameters.at("remanence"), constants.roshenMagneticFieldStrengthStep);
    if (branches.fieldStrength.empty()) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Roshen major B-H loop: material " + coreMaterial.get_name() + " at " + std::to_string(temperature) +
            " C has a saturation field strength of " + std::to_string(parameters.at("saturationMagneticFieldStrength")) +
            " A/m, which leaves the loop no field strength grid");
    }
    RoshenMajorBhLoop loop;
    loop.magneticFieldStrength = branches.fieldStrength;
    loop.upperMagneticFluxDensity = branches.upper;
    loop.lowerMagneticFluxDensity = branches.lower;
    return loop;
}

RoshenDcBiasPoint CoreLossesRoshenModel::get_dc_bias_point(const CoreMaterial& coreMaterial, double temperature,
                                                           double magneticFluxDensityDcBias) {
    if (!std::isfinite(magneticFluxDensityDcBias)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Roshen-Esguerra DC bias: the flux density bias is " + std::to_string(magneticFluxDensityDcBias) + " T");
    }
    auto parameters = get_hysteresis_parameters(coreMaterial, temperature);
    auto majorLoopParameters = get_major_loop_parameters(parameters.at("saturationMagneticFieldStrength"),
                                                         parameters.at("saturationMagneticFluxDensity"),
                                                         parameters.at("coerciveForce"), parameters.at("remanence"));
    double a1 = majorLoopParameters.at("a1");
    double b1 = majorLoopParameters.at("b1");
    if (!(a1 > 0) || !(b1 > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "Roshen-Esguerra DC bias: material " + coreMaterial.get_name() + " at " + std::to_string(temperature) +
            " C gives a Roshen major loop with a1 = " + std::to_string(a1) + " A/m/T and b1 = " + std::to_string(b1) +
            " 1/T; the law needs both positive (a hyperbolic branch with a saturation asymptote)");
    }
    double x = b1 * fabs(magneticFluxDensityDcBias);
    if (!(x < 1)) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "Roshen-Esguerra DC bias: B_dc = " + std::to_string(magneticFluxDensityDcBias) + " T reaches the Roshen "
            "saturation asymptote 1 / b1 = " + std::to_string(1 / b1) + " T of material " + coreMaterial.get_name() +
            " at " + std::to_string(temperature) + " C (b1 |B_dc| = " + std::to_string(x) + " >= 1): the core is "
            "saturated and the law has no reversible permeability there");
    }
    double initialPermeability = InitialPermeability::get_initial_permeability(coreMaterial, temperature);
    double r = Constants().vacuumPermeability * initialPermeability * a1;
    RoshenDcBiasPoint point;
    point.magneticFieldStrength = std::copysign(a1 * fabs(magneticFluxDensityDcBias) / (1 - x), magneticFluxDensityDcBias);
    point.hysteresisFactor = r / ((1 - x) * (1 - x)) + (1 - r) / (1 - x * x);
    return point;
}

RoshenDynamicBhLoop CoreLossesRoshenModel::get_dynamic_bh_loop(const Core& core,
                                                               const OperatingPointExcitation& excitation,
                                                               double temperature,
                                                               std::optional<double> magneticFieldStrengthDcBias) {
    if (!excitation.get_magnetic_flux_density()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Roshen dynamic B-H loop: the excitation has no magnetic flux density");
    }
    double frequency = excitation.get_frequency();
    if (!(frequency > 0) || !std::isfinite(frequency)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Roshen dynamic B-H loop: the excitation's frequency is " + std::to_string(frequency) + " Hz");
    }
    auto magneticFluxDensity = Inputs::standardize_waveform(excitation.get_magnetic_flux_density().value(), frequency);
    if (!magneticFluxDensity.get_processed() || !magneticFluxDensity.get_processed()->get_peak()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Roshen dynamic B-H loop: the excitation's magnetic flux density has no processed peak and offset, which the "
            "Roshen hysteresis loop is built from");
    }
    // Copies: the MAS getters return by value, so a reference into them would dangle.
    const auto waveform = magneticFluxDensity.get_waveform().value();
    const auto data = waveform.get_data();
    const auto time = waveform.get_time().value();
    if (data.size() < 2 || data.size() != time.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Roshen dynamic B-H loop: the flux density waveform has " + std::to_string(data.size()) + " samples and " +
            std::to_string(time.size()) + " time points");
    }
    double period = 1.0 / frequency;
    double duration = time.back() - time.front();
    // The same one-period threshold as the Roshen eddy-current and excess integrations (ABT #118).
    if (duration > 1.5 * period) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Roshen dynamic B-H loop: the flux density waveform spans " + std::to_string(duration * frequency) +
            " periods; the loop is built over one period, pass one");
    }

    double minimumMagneticFluxDensity = std::numeric_limits<double>::max();
    double maximumMagneticFluxDensity = std::numeric_limits<double>::lowest();
    for (double value : data) {
        minimumMagneticFluxDensity = std::min(minimumMagneticFluxDensity, value);
        maximumMagneticFluxDensity = std::max(maximumMagneticFluxDensity, value);
    }
    // A DC bias (ABT #1737): the threshold is the one below which MKF treats a flux density as unbiased
    // (calculate_dc_bias_factor). An unbiased excitation takes exactly the path it always took.
    const double unbiasedMagneticFluxDensityLimit = 1e-6;
    // The loop's DC point is the centre of the swing (below). Since ABT #2718 the processed offset is the waveform's
    // MEAN, which is not that centre: a sampled 66-point cell flux swinging +-0.334 T about 0 has a mean of 2.2e-5 T, and
    // reading it here flagged an unbiased transformer's loop as biased (a DC point drawn at the origin). The centre
    // decides, as it did when the offset was the midpoint.
    double waveformCentre = (maximumMagneticFluxDensity + minimumMagneticFluxDensity) / 2;
    const bool biased = std::abs(waveformCentre) > unbiasedMagneticFluxDensityLimit;

    // Biased, the loop is the unbiased Roshen loop of the AC part, B - B_dc with B_dc the waveform's centre, moved to
    // (B_dc, H_dc) and widened by F (the Roshen-Esguerra law, get_dc_bias_point). The Roshen terms are priced on that
    // AC excitation: its peak is half the swing (the processed peak is the largest |B|, so peak - offset is not the
    // AC amplitude of a negative bias). PLOTTING MODEL: compute_core_losses does not apply F (ABT #1737).
    OperatingPointExcitation acExcitation = excitation;
    double loopCentre = 0;
    RoshenDcBiasPoint dcBiasPoint{0, 1};
    if (biased) {
        loopCentre = waveformCentre;
        dcBiasPoint = get_dc_bias_point(core.resolve_material(), temperature, loopCentre);
        // H_dc is the core's load-line H at the DC point, fixed by the excitation's DC ampere-turns (ABT #2227;
        // N I_dc / l_e without a gap), not the major-loop fit's a1 B_dc / (1 - b1 B_dc): a1 is the steep slope of
        // the descending branch, which put H_dc at about a third of N I_dc / l_e for 3C90. A flux density alone
        // does not fix it.
        if (!magneticFieldStrengthDcBias) {
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "Roshen dynamic B-H loop: the flux density carries a DC bias of " + std::to_string(loopCentre) +
                " T but no DC field strength was given; H_dc is the load line of the DC ampere-turns sum N I_dc, so it needs the "
                "winding currents (use the Magnetic overload, or pass H_dc)");
        }
        if (!std::isfinite(magneticFieldStrengthDcBias.value())) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Roshen dynamic B-H loop: the DC field strength is " + std::to_string(magneticFieldStrengthDcBias.value()) + " A/m");
        }
        dcBiasPoint.magneticFieldStrength = magneticFieldStrengthDcBias.value();
        auto acWaveform = waveform;
        for (auto& datum : acWaveform.get_mutable_data()) {
            datum -= loopCentre;
        }
        double acPeak = (maximumMagneticFluxDensity - minimumMagneticFluxDensity) / 2;
        auto acProcessed = magneticFluxDensity.get_processed().value();
        acProcessed.set_offset(0);
        acProcessed.set_average(std::nullopt);
        acProcessed.set_peak(acPeak);
        acProcessed.set_peak_to_peak(2 * acPeak);
        acProcessed.set_positive_peak(maximumMagneticFluxDensity - loopCentre);
        acProcessed.set_negative_peak(minimumMagneticFluxDensity - loopCentre);
        acProcessed.set_rms(std::nullopt);
        acProcessed.set_effective_frequency(std::nullopt);
        acProcessed.set_ac_effective_frequency(std::nullopt);
        acProcessed.set_thd(std::nullopt);
        SignalDescriptor acMagneticFluxDensity;
        acMagneticFluxDensity.set_waveform(acWaveform);
        acMagneticFluxDensity.set_processed(acProcessed);
        acExcitation.set_magnetic_flux_density(acMagneticFluxDensity);
    }

    // The losses, exactly as compute_core_losses prices them (of the AC part, under a bias).
    auto parameters = get_roshen_parameters(core, acExcitation, temperature);
    const auto coreMaterial = core.resolve_material();
    auto [hysteresisVolumetricLosses, eddyCurrentVolumetricLosses, excessVolumetricLosses] =
        get_losses_densities(core, coreMaterial, acExcitation, temperature);
    double resistivity = parameters.at("resistivity");
    const bool smallSignalLosses = has_small_signal_losses(coreMaterial);
    double excessFieldCoefficient = 0;
    if (!smallSignalLosses && parameters.count("excessLossesCoefficient")) {
        excessFieldCoefficient = sqrt(parameters.at("excessLossesCoefficient") / resistivity);
    }
    // The static loop is Roshen's; where the hysteresis loss comes from the measured mu_a(B) its two branches are moved
    // apart or together about their mean by one factor, so that its area is that loss (ABT #2272).
    double staticLoopWidthFactor = 1;
    if (get_measured_hysteresis_energy_density(coreMaterial, roshen_bh_loop_ac_peak(acExcitation), temperature)) {
        staticLoopWidthFactor = hysteresisVolumetricLosses / get_hysteresis_losses_density(parameters, acExcitation);
    }
    // Pe = (k / rho) f integral (dB/dt)^2 dt  <=  H_eddy = (k / rho) dB/dt
    // Pex = sqrt(alpha N0 / rho) f integral |dB/dt|^(3/2) dt  <=  H_excess = sqrt(alpha N0 / rho) sign(dB/dt) |dB/dt|^(1/2)
    double eddyFieldCoefficient = roshen_eddy_current_geometry_coefficient(core) / resistivity;

    // The static loop of get_bh_loop: the same major-loop parameters and minor-loop shift.
    double coerciveForce = parameters.at("coerciveForce");
    double magneticFluxDensityAcPeak = biased ? (maximumMagneticFluxDensity - minimumMagneticFluxDensity) / 2
                                              : magneticFluxDensity.get_processed()->get_peak().value() - waveformCentre;
    auto majorLoopParameters = get_major_loop_parameters(parameters.at("saturationMagneticFieldStrength"),
                                                         parameters.at("saturationMagneticFluxDensity"),
                                                         coerciveForce, parameters.at("remanence"));
    double a1 = majorLoopParameters.at("a1");
    double b1 = majorLoopParameters.at("b1");
    double b2 = majorLoopParameters.at("b2");
    double delta = roshen_compute_minor_loop_delta(coerciveForce, a1, b1, b2, magneticFluxDensityAcPeak,
                                                   parameters.at("saturationMagneticFluxDensity"));

    // The flux density segments the eddy-current and excess integrations run over (a repeated sample is no segment).
    struct Segment {
        size_t index;
        double duration;
        double magneticFluxDensityChange;
    };
    std::vector<Segment> segments;
    for (size_t i = 0; i + 1 < data.size(); ++i) {
        double segmentDuration = flux_density_segment_duration(data, time, i, "Roshen dynamic B-H loop");
        if (segmentDuration == 0) {
            continue;
        }
        segments.push_back({i, segmentDuration, data[i + 1] - data[i]});
    }

    // One loop per period: B rises once and falls once (flat stretches allowed). The Roshen hysteresis term prices the
    // single loop of the AC peak, so a waveform with minor reversals has no loop whose area is that loss.
    std::vector<int> directions;
    for (const auto& segment : segments) {
        if (segment.magneticFluxDensityChange != 0) {
            directions.push_back(segment.magneticFluxDensityChange > 0 ? 1 : -1);
        }
    }
    size_t numberReversals = 0;
    for (size_t i = 0; i < directions.size(); ++i) {
        if (directions[i] != directions[(i + 1) % directions.size()]) {
            ++numberReversals;
        }
    }
    if (directions.empty() || numberReversals != 2) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Roshen dynamic B-H loop: the flux density reverses " + std::to_string(numberReversals) +
            " times per period; the Roshen hysteresis term prices one loop (one maximum and one minimum per period), "
            "minor loops are not modelled");
    }

    // The field that dissipates the small-signal loss: per harmonic of B, the part of B_n / (mu0 mu) in phase with
    // dB_n/dt, of amplitude B_n x / mu0 (get_dynamic_loss_factors). The harmonics are those of the straight segments, integrated exactly.
    struct FieldHarmonic {
        double angularFrequency;
        double cosine;  // [A/m]
        double sine;    // [A/m]
    };
    std::vector<FieldHarmonic> smallSignalField;
    if (smallSignalLosses) {
        const auto numberHarmonics = Inputs::calculate_harmonics_data(waveform, frequency).get_frequencies().size();
        std::vector<double> harmonicFrequencies;
        for (size_t harmonic = 1; harmonic < numberHarmonics; ++harmonic) {
            harmonicFrequencies.push_back(frequency * static_cast<double>(harmonic));
        }
        const auto lossFactors = get_dynamic_loss_factors(coreMaterial, harmonicFrequencies);
        for (size_t harmonic = 1; harmonic < numberHarmonics; ++harmonic) {
            double angularFrequency = 2 * std::numbers::pi * frequency * static_cast<double>(harmonic);
            // Fourier coefficients of dB/dt, constant along each segment.
            double cosine = 0;
            double sine = 0;
            for (const auto& segment : segments) {
                double slope = segment.magneticFluxDensityChange / segment.duration;
                double start = angularFrequency * (time[segment.index] - time.front());
                double end = start + angularFrequency * segment.duration;
                cosine += slope * (sin(end) - sin(start));
                sine += slope * (cos(start) - cos(end));
            }
            double scale = 2 * frequency / angularFrequency;
            double fieldPerDerivative = lossFactors[harmonic - 1] / constants.vacuumPermeability / angularFrequency;
            smallSignalField.push_back({angularFrequency, cosine * scale * fieldPerDerivative, sine * scale * fieldPerDerivative});
        }
    }
    auto smallSignalFieldStrength = [&](double elapsedTime) {
        double fieldStrength = 0;
        for (const auto& harmonic : smallSignalField) {
            fieldStrength += harmonic.cosine * cos(harmonic.angularFrequency * elapsedTime) + harmonic.sine * sin(harmonic.angularFrequency * elapsedTime);
        }
        return fieldStrength;
    };

    // A flat segment keeps the branch B last moved on (cyclically: the period wraps).
    int lastDirection = directions.back();
    size_t numberSubdivisions = static_cast<size_t>(
        std::ceil(static_cast<double>(roshenDynamicBhLoopMinimumNumberPoints) / static_cast<double>(segments.size())));

    RoshenDynamicBhLoop loop;
    loop.frequency = frequency;
    for (const auto& segment : segments) {
        if (segment.magneticFluxDensityChange != 0) {
            lastDirection = segment.magneticFluxDensityChange > 0 ? 1 : -1;
        }
        bool rising = lastDirection > 0;
        double magneticFluxDensityDerivative = segment.magneticFluxDensityChange / segment.duration;
        double dynamicFieldStrength = eddyFieldCoefficient * magneticFluxDensityDerivative +
                                      excessFieldCoefficient * std::copysign(sqrt(fabs(magneticFluxDensityDerivative)), magneticFluxDensityDerivative);
        for (size_t j = 0; j <= numberSubdivisions; ++j) {
            double fraction = static_cast<double>(j) / static_cast<double>(numberSubdivisions);
            double sampleTime = j == numberSubdivisions ? time[segment.index + 1] : time[segment.index] + fraction * segment.duration;
            double sampleMagneticFluxDensity = j == numberSubdivisions ? data[segment.index + 1]
                                                                       : data[segment.index] + fraction * segment.magneticFluxDensityChange;
            double staticFieldStrength = roshen_static_branch_field_strength(sampleMagneticFluxDensity - loopCentre, rising,
                                                                             coerciveForce, a1, b1, b2, delta);
            if (staticLoopWidthFactor != 1) {
                double otherBranch = roshen_static_branch_field_strength(sampleMagneticFluxDensity - loopCentre, !rising,
                                                                         coerciveForce, a1, b1, b2, delta);
                staticFieldStrength = (staticFieldStrength + otherBranch) / 2 + staticLoopWidthFactor * (staticFieldStrength - otherBranch) / 2;
            }
            // Zero harmonics (no measured mu''(f)) leave the field as it was.
            double sampleDynamicFieldStrength = smallSignalLosses ? dynamicFieldStrength + smallSignalFieldStrength(sampleTime - time.front())
                                                                  : dynamicFieldStrength;
            double sampleFieldStrength = biased ? dcBiasPoint.magneticFieldStrength + dcBiasPoint.hysteresisFactor * staticFieldStrength + sampleDynamicFieldStrength
                                                : staticFieldStrength + sampleDynamicFieldStrength;
            // The first sample of a segment repeats the last of the previous one unless the field steps there.
            if (j == 0 && !loop.time.empty() && loop.time.back() == sampleTime &&
                loop.magneticFluxDensity.back() == sampleMagneticFluxDensity && loop.magneticFieldStrength.back() == sampleFieldStrength) {
                continue;
            }
            loop.time.push_back(sampleTime);
            loop.magneticFluxDensity.push_back(sampleMagneticFluxDensity);
            loop.magneticFieldStrength.push_back(sampleFieldStrength);
        }
    }

    // Biased, the loop's own hysteresis: F times the static loop's area (a plotting model, see the header).
    if (biased) {
        hysteresisVolumetricLosses *= dcBiasPoint.hysteresisFactor;
    }
    loop.hysteresisVolumetricLosses = hysteresisVolumetricLosses;
    loop.eddyCurrentVolumetricLosses = eddyCurrentVolumetricLosses;
    loop.excessVolumetricLosses = excessVolumetricLosses;
    loop.totalVolumetricLosses = hysteresisVolumetricLosses + eddyCurrentVolumetricLosses + excessVolumetricLosses;
    loop.magneticFluxDensityDcBias = biased ? loopCentre : 0;
    loop.magneticFieldStrengthDcBias = dcBiasPoint.magneticFieldStrength;
    loop.hysteresisDcBiasFactor = dcBiasPoint.hysteresisFactor;
    return loop;
}

RoshenDynamicBhLoop CoreLossesRoshenModel::get_dynamic_bh_loop(const Magnetic& magnetic, OperatingPoint operatingPoint, double temperature) {
    if (operatingPoint.get_excitations_per_winding().empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Roshen dynamic B-H loop: the operating point has no excitations");
    }
    OperatingPointExcitation excitation = operatingPoint.get_excitations_per_winding()[0];
    // The reluctances of MagnetizingInductance's solve, when it derives the flux density below.
    std::optional<MagnetizingInductanceOutput> magnetizingInductanceOutput;
    if (!excitation.get_magnetic_flux_density()) {
        // A winding current whose DC would not reach the flux density: the loop would be drawn unbiased for a biased
        // excitation (the DEEPPULSE studio's call on 53fb6c9e, ABT #1737).
        size_t numberWindings = magnetic.get_coil().get_functional_description().size();
        const auto excitations = operatingPoint.get_excitations_per_winding();
        for (size_t excitationIndex = 0; excitationIndex < excitations.size(); ++excitationIndex) {
            const auto& windingExcitation = excitations[excitationIndex];
            if (!windingExcitation.get_current()) {
                continue;
            }
            auto current = windingExcitation.get_current().value();
            std::string where = "Roshen dynamic B-H loop: the current of excitation " + std::to_string(excitationIndex) +
                                (windingExcitation.get_name() ? " (" + windingExcitation.get_name().value() + ")" : std::string());
            if (!current.get_waveform() && current.get_processed()) {
                auto processed = current.get_processed().value();
                auto drawn = Inputs::create_waveform(processed, windingExcitation.get_frequency());
                double drawnOffset = Inputs::calculate_basic_processed_data(drawn).get_offset();
                double scale = std::max({fabs(processed.get_offset()), processed.get_peak_to_peak().value_or(0.0), std::numeric_limits<double>::min()});
                if (fabs(drawnOffset - processed.get_offset()) > 1e-9 * scale) {
                    json labelJson;
                    to_json(labelJson, processed.get_label());
                    throw InvalidInputException(ErrorCode::INVALID_INPUT,
                        where + " has a processed offset of " + std::to_string(processed.get_offset()) + " A, but the waveform its label " +
                        labelJson.get<std::string>() + " draws has an offset of " + std::to_string(drawnOffset) + " A: that label cannot carry "
                        "the DC, which would be lost from the flux density. A label MKF does not know (such as the pre-1.0 spelling "
                        "\"Triangular\", MAS 1.0 \"triangular\") parses as bipolarRectangular");
                }
            }
            if (excitations.size() < numberWindings) {
                auto standardized = Inputs::standardize_waveform(current, windingExcitation.get_frequency());
                const auto data = standardized.get_waveform()->get_data();
                double peak = 0;
                for (double value : data) {
                    peak = std::max(peak, fabs(value));
                }
                double average = Inputs::calculate_waveform_average(standardized.get_waveform().value());
                if (fabs(average) > 1e-6 * peak) {
                    throw InvalidInputException(ErrorCode::INVALID_INPUT,
                        where + " carries " + std::to_string(average) + " A of DC, but the operating point excites " +
                        std::to_string(excitations.size()) + " of the coil's " + std::to_string(numberWindings) + " windings: MKF reads "
                        "the windings as a transformer whose DC is load current, so the DC would not reach the flux density. Give "
                        "every winding's excitation (an open winding with zero current)");
                }
            }
        }
        MagnetizingInductance magnetizingInductance;
        auto inductanceAndFluxDensity = magnetizingInductance.calculate_inductance_and_magnetic_flux_density(magnetic, &operatingPoint);
        magnetizingInductanceOutput = inductanceAndFluxDensity.first;
        excitation = operatingPoint.get_excitations_per_winding()[0];
        excitation.set_magnetic_flux_density(inductanceAndFluxDensity.second);
    }
    // The DC field strength (ABT #2227): the core's own load-line H at the DC operating point, the crossing of
    // sum_k N_k I_dc,k = H l_e + B(H) A_e R_gap with the material's magnetisation curve, I_dc,k the time average of
    // winding k's current. It is MagnetizingInductance's own solve for B_dc (the same call and the same gap
    // reluctance, R_gap = R_total - R_ungapped), so H_dc and B_dc sit on one point; without a gap it is Ampere's
    // N I_dc / l_e. Left empty when a winding has no excitation or no current; get_dynamic_bh_loop(Core, ...) then
    // throws if the flux density is biased (an unbiased loop does not use it).
    std::optional<double> magneticFieldStrengthDcBias;
    {
        const auto windings = magnetic.get_coil().get_functional_description();
        const auto excitations = operatingPoint.get_excitations_per_winding();
        bool everyWindingHasCurrent = excitations.size() == windings.size();
        for (const auto& windingExcitation : excitations) {
            everyWindingHasCurrent = everyWindingHasCurrent && windingExcitation.get_current().has_value();
        }
        if (everyWindingHasCurrent) {
            double magnetomotiveForceDcBias = 0;
            for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
                const auto& windingExcitation = excitations[windingIndex];
                auto standardized = Inputs::standardize_waveform(windingExcitation.get_current().value(), windingExcitation.get_frequency());
                magnetomotiveForceDcBias += static_cast<double>(windings[windingIndex].get_number_turns()) *
                                            Inputs::calculate_waveform_average(standardized.get_waveform().value(), windingExcitation.get_frequency());
            }
            const auto& core = magnetic.get_core();
            const auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
            if (!magnetizingInductanceOutput) {
                // The flux density came with the excitation: the gaps' reluctance from MagnetizingInductance's own
                // reluctance model, evaluated as its solve starts (the gaps' reluctance does not depend on the
                // permeability).
                ReluctanceModels reluctanceModelEnum;
                from_json(MagnetizingInductance().get_models()["gapReluctance"], reluctanceModelEnum);
                auto reluctanceModel = ReluctanceModel::factory(reluctanceModelEnum);
                double initialPermeability = InitialPermeability::get_initial_permeability(core.resolve_material(), temperature, std::nullopt, excitation.get_frequency());
                magnetizingInductanceOutput = reluctanceModel->get_core_reluctance(core, initialPermeability);
            }
            if (!magnetizingInductanceOutput->get_ungapped_core_reluctance()) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Roshen dynamic B-H loop: the magnetizing inductance's reluctance has no ungapped core reluctance, so the gaps' "
                    "reluctance for the DC load line is unknown");
            }
            double totalReluctance = magnetizingInductanceOutput->get_core_reluctance();
            double ungappedCoreReluctance = magnetizingInductanceOutput->get_ungapped_core_reluctance().value();
            double gapReluctance = totalReluctance - ungappedCoreReluctance;
            if (gapReluctance < 0) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Roshen dynamic B-H loop: the total reluctance " + std::to_string(totalReluctance) +
                    " 1/H is below the ungapped core's " + std::to_string(ungappedCoreReluctance) + " 1/H");
            }
            auto loadLine = InitialPermeability::get_dc_operating_point_for_magnetomotive_force(
                core.resolve_material(), fabs(magnetomotiveForceDcBias), effectiveParameters.get_effective_length(),
                effectiveParameters.get_effective_area(), gapReluctance, temperature, excitation.get_frequency());
            magneticFieldStrengthDcBias = std::copysign(loadLine.first, magnetomotiveForceDcBias);
        }
    }
    return get_dynamic_bh_loop(magnetic.get_core(), excitation, temperature, magneticFieldStrengthDcBias);
}

/**
 * @brief Calculates hysteresis losses density by integrating the B-H loop area.
 * 
 * Based on: "Ferrite Core Loss for Power Magnetic Components Design"
 * by Waseem A. Roshen, IEEE Transactions on Magnetics, Vol. 27, No. 6, Nov. 1991
 * https://doi.org/10.1109/20.278777
 * 
 * From Eq. (1)-(3): The hysteresis loss per cycle equals the area enclosed by
 * the B-H loop. For a minor loop at operating flux density Bm:
 * 
 *   Ph = f * ∮ H dB = f * (Area of B-H loop)
 * 
 * The implementation:
 * 1. Constructs the upper and lower branches of the minor hysteresis loop
 * 2. Integrates the area between them: ΔH * (B_upper - B_lower)
 * 3. Multiplies by frequency to get power loss density [W/m³]
 * 
 * @param parameters Material parameters (Hc, Br, Bs, Hs)
 * @param excitation Operating point with flux density waveform
 * @return Hysteresis volumetric losses [W/m³]
 */
double CoreLossesRoshenModel::get_hysteresis_losses_density(std::map<std::string, double> parameters,
                                                            OperatingPointExcitation excitation) {
    double frequency = excitation.get_frequency();
    
    // Use the proven iterative method from the original implementation
    // This has been validated against experimental data
    auto [cutUpperMagneticFluxDensityWaveform, cutLowerMagneticFluxDensityWaveform] = get_bh_loop(parameters, excitation);
    size_t minimum_length =
        std::min(cutUpperMagneticFluxDensityWaveform.size(), cutLowerMagneticFluxDensityWaveform.size());
    double bhArea = 0;
    for (size_t i = 0; i < minimum_length; i++) {
        bhArea += fabs(cutUpperMagneticFluxDensityWaveform[i] - cutLowerMagneticFluxDensityWaveform[i]) *
                  constants.roshenMagneticFieldStrengthStep;
    }

    double hysteresisLossesDensity = bhArea * frequency;

    if (bhArea < 0) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_INPUT, "Negative hysteresis losses");
    }

    return hysteresisLossesDensity;
}

/**
 * @brief Calculates classical eddy current losses density.
 *
 * Based on: "Ferrite Core Loss for Power Magnetic Components Design"
 * by Waseem A. Roshen, IEEE Transactions on Magnetics, Vol. 27, No. 6, Nov. 1991
 * https://doi.org/10.1109/20.278777
 *
 * For a solid/sintered material (ferrite, powder), from Eq. (5) - classical eddy
 * current losses:
 *
 *   Pe = (A / 8πρ) * f * ∫₀^T (dB/dt)² dt
 *
 * where:
 * - A = cross-sectional area of the central column [m²]
 * - ρ = effective resistivity of the core material [Ω·m]
 * - f = frequency [Hz]
 * - dB/dt = rate of change of magnetic flux density [T/s]
 *
 * For a laminated/tape-wound material (nanocrystalline, amorphous, electrical
 * steel), the eddy-current-limiting dimension is the ribbon thickness D, not the
 * core's bulk cross-section: they differ by 2-3 orders of magnitude, and using A
 * here would be wrong. The classical laminated-eddy formula (e.g. TI SLUP124,
 * "Magnetic Core Characteristics") is:
 *
 *   Pe = (π² D² f² Bpk²) / (6ρ)
 *
 * which is algebraically the same integral form as Eq. (5) above with A/(8π)
 * replaced by D²/12 (both reduce to the same expression for a sinusoidal B(t)).
 *
 * Either way, the (dB/dt)² integral captures the effect of arbitrary waveform
 * shapes.
 *
 * @param core Core with geometry and material data
 * @param excitation Operating point with flux density waveform
 * @param resistivity Effective core material resistivity [Ω·m]
 * @return Classical eddy current volumetric losses [W/m³]
 */
double CoreLossesRoshenModel::get_eddy_current_losses_density(Core core,
                                                              OperatingPointExcitation excitation,
                                                              double resistivity) {
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = excitation.get_frequency();
    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }
    double eddyCurrentGeometryCoefficient = roshen_eddy_current_geometry_coefficient(core);

    double volumetricLossesIntegration = 0;
    double timeDifference;

    // ABT #118: limit the integration to a single switching period (same guard as
    // iGSE/Albach/MSE). The integral is multiplied by `frequency` below, so an
    // imported multi-cycle (SPICE) waveform over-counted the eddy losses ~N-fold.
    size_t eddyNumberPoints = magneticFluxDensityWaveform.size();
    if (!magneticFluxDensityTime.empty() && eddyNumberPoints > 1) {
        double waveformDuration = magneticFluxDensityTime[eddyNumberPoints - 1] - magneticFluxDensityTime[0];
        double switchingPeriod = 1.0 / frequency;
        if (waveformDuration > 1.5 * switchingPeriod) {
            double numCycles = waveformDuration * frequency;
            eddyNumberPoints = std::max(static_cast<size_t>(2), static_cast<size_t>(round(eddyNumberPoints / numCycles)));
        }
    }

    // Whether the waveform has a time axis, read once: the plain getters copy the whole waveform.
    const bool magneticFluxDensityHasTime = magneticFluxDensity.get_waveform().value().get_time().has_value();
    for (size_t i = 0; i < eddyNumberPoints - 1; ++i) {
        if (magneticFluxDensityHasTime) {
            timeDifference = flux_density_segment_duration(magneticFluxDensityWaveform, magneticFluxDensityTime, i, "Roshen eddy-current");
            if (timeDifference == 0) {
                continue;  // a repeated sample: a zero-length segment adds nothing to the integral
            }
        }
        else {
            timeDifference = 1 / frequency / settings.get_inputs_number_points_sampled_waveforms();
        }
        volumetricLossesIntegration +=
            pow((magneticFluxDensityWaveform[i + 1] - magneticFluxDensityWaveform[i]) / timeDifference, 2) *
            timeDifference;
    }

    double eddyCurrentLossesDensity =
        eddyCurrentGeometryCoefficient / resistivity * frequency * volumetricLossesIntegration;

    return eddyCurrentLossesDensity;
}

/**
 * @brief Calculates excess (anomalous) eddy current losses density.
 * 
 * Based on: "Ferrite Core Loss for Power Magnetic Components Design"
 * by Waseem A. Roshen, IEEE Transactions on Magnetics, Vol. 27, No. 6, Nov. 1991
 * https://doi.org/10.1109/20.278777
 * 
 * From Eq. (8) - excess eddy current losses:
 * 
 *   Pex = √(α*N₀/ρ) * f * ∫₀^T |dB/dt|^(3/2) dt
 * 
 * where:
 * - α*N₀ = excess losses coefficient (material parameter)
 * - ρ = effective resistivity [Ω·m]
 * - dB/dt = rate of change of magnetic flux density [T/s]
 * 
 * Excess losses arise from the non-uniform motion of magnetic domain walls
 * and become significant at higher frequencies. The 3/2 power law comes from
 * the statistical theory of domain wall dynamics.
 * 
 * @param excitation Operating point with flux density waveform
 * @param resistivity Effective core material resistivity [Ω·m]
 * @param alphaTimesN0 Excess losses coefficient α*N₀
 * @return Excess eddy current volumetric losses [W/m³]
 */
double CoreLossesRoshenModel::get_excess_eddy_current_losses_density(OperatingPointExcitation excitation,
                                                                     double resistivity,
                                                                     double alphaTimesN0) {
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = excitation.get_frequency();
    magneticFluxDensity = Inputs::standardize_waveform(magneticFluxDensity, frequency);
    auto magneticFluxDensityWaveform = magneticFluxDensity.get_waveform().value().get_data();
    std::vector<double> magneticFluxDensityTime;
    if (magneticFluxDensity.get_waveform().value().get_time()) {
        magneticFluxDensityTime = magneticFluxDensity.get_waveform().value().get_time().value();
    }

    double volumetricLossesIntegration = 0;
    double timeDifference;

    // ABT #118: same single-period guard as the eddy integration above — the
    // integral is multiplied by `frequency`, so a multi-cycle waveform over-counts.
    size_t excessNumberPoints = magneticFluxDensityWaveform.size();
    if (!magneticFluxDensityTime.empty() && excessNumberPoints > 1) {
        double waveformDuration = magneticFluxDensityTime[excessNumberPoints - 1] - magneticFluxDensityTime[0];
        double switchingPeriod = 1.0 / frequency;
        if (waveformDuration > 1.5 * switchingPeriod) {
            double numCycles = waveformDuration * frequency;
            excessNumberPoints = std::max(static_cast<size_t>(2), static_cast<size_t>(round(excessNumberPoints / numCycles)));
        }
    }

    // Whether the waveform has a time axis, read once: the plain getters copy the whole waveform.
    const bool magneticFluxDensityHasTime = magneticFluxDensity.get_waveform().value().get_time().has_value();
    for (size_t i = 0; i < excessNumberPoints - 1; ++i) {
        if (magneticFluxDensityHasTime) {
            timeDifference = flux_density_segment_duration(magneticFluxDensityWaveform, magneticFluxDensityTime, i, "Roshen excess eddy-current");
            if (timeDifference == 0) {
                continue;  // a repeated sample: a zero-length segment adds nothing to the integral
            }
        }
        else {
            timeDifference = 1 / frequency / settings.get_inputs_number_points_sampled_waveforms();
        }
        volumetricLossesIntegration +=
            pow(fabs(magneticFluxDensityWaveform[i + 1] - magneticFluxDensityWaveform[i]) / timeDifference, 1.5) *
            timeDifference;
    }

    double excessEddyCurrentLossesDensity = sqrt(alphaTimesN0 / resistivity) * frequency * volumetricLossesIntegration;

    return excessEddyCurrentLossesDensity;
}

// The proprietary loss models below dispatch on the loss METHOD declared by the material
// (matching how CoreLossesModel::get_methods detects availability), NOT on the manufacturer
// name. The method field is intrinsic to the material's loss data; the manufacturer name is a
// display attribute that a downstream consumer may rewrite (e.g. El Choker's supplier-obfuscation
// renames every manufacturer to a single brand), which must not change which physics runs.
static std::optional<VolumetricCoreLossesMethodType> get_proprietary_volumetric_method(const CoreMaterial& coreMaterial) {
    // Scan ALL variant keys, exactly like CoreLossesModel::get_methods does when it
    // advertises PROPRIETARY availability — filtering on "default" here would make a
    // material advertised as PROPRIETARY-capable throw MATERIAL_DATA_MISSING at dispatch.
    for (const auto& variant : coreMaterial.get_volumetric_losses()) {
        for (const auto& method : variant.second) {
            if (std::holds_alternative<CoreLossesMethodData>(method)) {
                auto methodType = std::get<CoreLossesMethodData>(method).get_method();
                if (methodType == VolumetricCoreLossesMethodType::MICROMETALS ||
                    methodType == VolumetricCoreLossesMethodType::MAGNETICS ||
                    methodType == VolumetricCoreLossesMethodType::POCO ||
                    methodType == VolumetricCoreLossesMethodType::TDG) {
                    return methodType;
                }
            }
        }
    }
    return std::nullopt;
}

static bool has_magnetec_mass_method(const CoreMaterial& coreMaterial) {
    if (!coreMaterial.get_mass_losses()) {
        return false;
    }
    // Copy the optional's value into a local: get_mass_losses() returns by value, so
    // iterating .value() directly binds to a temporary destroyed before the loop runs.
    auto massLossesVariants = coreMaterial.get_mass_losses().value();
    for (const auto& variant : massLossesVariants) {
        for (const auto& method : variant.second) {
            if (std::holds_alternative<MagnetecCoreLossesMethodData>(method)) {
                return true;
            }
        }
    }
    return false;
}

double CoreLossesProprietaryModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                             const OperatingPointExcitation& excitation,
                                                             double temperature) {

    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    // AC amplitude: subtract the DC offset (Steinmetz convention; the raw peak
    // inflated the pow(B_main, beta-2) factor for DC-biased excitations)
    double mainHarmonicMagneticFluxDensityPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);

    double magneticFluxDensityAcPeak = Inputs::get_magnetic_flux_density_ac_amplitude(excitation, frequency);

    return get_volumetric_losses_parts(coreMaterial, frequency, mainHarmonicMagneticFluxDensityPeak, magneticFluxDensityAcPeak).total;
}

ProprietaryVolumetricLossesParts CoreLossesProprietaryModel::get_volumetric_losses_parts(const CoreMaterial& coreMaterial, double frequency,
                                                                                        double mainHarmonicMagneticFluxDensityPeak, double magneticFluxDensityAcPeak) {
    auto volumetricMethod = get_proprietary_volumetric_method(coreMaterial);
    if (!volumetricMethod) {
        // -1 was an in-band sentinel that passed the isfinite guard downstream
        // and propagated as negative losses
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "No proprietary volumetric losses method for material: " + coreMaterial.get_name());
    }
    ProprietaryVolumetricLossesParts parts;
    parts.method = volumetricMethod.value();

    if (volumetricMethod == VolumetricCoreLossesMethodType::MICROMETALS) {
        auto micrometalsData = method_data_of(coreMaterial, "micrometals");
        double a = micrometalsData.get_a().value();
        double b = micrometalsData.get_b().value();
        double c = micrometalsData.get_c().value();
        double d = micrometalsData.get_d().value();
        double hysteresis = frequency / (a / pow(magneticFluxDensityAcPeak, 3) + b / pow(magneticFluxDensityAcPeak, 2.3) + c / pow(magneticFluxDensityAcPeak, 1.65));
        double eddy = d * pow(magneticFluxDensityAcPeak, 2) * pow(frequency, 2);
        parts.hysteresis = hysteresis;
        parts.eddy = eddy;
        parts.total = hysteresis + eddy;
    }

    else if (volumetricMethod == VolumetricCoreLossesMethodType::MAGNETICS) {
        auto magneticsData = method_data_of(coreMaterial, "magnetics");
        double a = magneticsData.get_a().value();
        double b = magneticsData.get_b().value();
        double c = magneticsData.get_c().value();
        if (b > 2) {
            parts.total = a * pow(mainHarmonicMagneticFluxDensityPeak, b - 2) * pow(frequency, c) * pow(magneticFluxDensityAcPeak, 2);
        }
        else {
            parts.total = a * pow(magneticFluxDensityAcPeak, b) * pow(frequency, c);
        }
    }
    else if (volumetricMethod == VolumetricCoreLossesMethodType::POCO) {
        auto magneticsData = method_data_of(coreMaterial, "poco");
        double a = magneticsData.get_a().value();
        double b = magneticsData.get_b().value();
        double c = magneticsData.get_c().value();
        double hysteresis = 1000 * (a * pow(magneticFluxDensityAcPeak * 10, b) * frequency / 1000);
        double eddy = 1000 * (c * pow(magneticFluxDensityAcPeak * 10 * frequency / 1000, 2));
        parts.hysteresis = hysteresis;
        parts.eddy = eddy;
        parts.total = hysteresis + eddy;
    }

    else if (volumetricMethod == VolumetricCoreLossesMethodType::TDG) {
        auto magneticsData = method_data_of(coreMaterial, "tdg");
        double a = magneticsData.get_a().value();
        double b = magneticsData.get_b().value();
        double c = magneticsData.get_c().value();
        double d = magneticsData.get_d().value();
        parts.total = 1000 * pow(magneticFluxDensityAcPeak * 10, a) * (b * frequency / 1000 + c * pow(frequency / 1000, d));
    }
    else {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "No proprietary volumetric losses method for material: " + coreMaterial.get_name());
    }

    return parts;
}

std::map<std::string, std::string> CoreLossesProprietaryModel::get_core_volumetric_losses_equations(CoreMaterial coreMaterial) {
    std::map<std::string, std::string> equations;
    auto volumetricMethod = get_proprietary_volumetric_method(coreMaterial);
    if (volumetricMethod == VolumetricCoreLossesMethodType::MICROMETALS) {
        equations["volumetricCoreLosses"] = "f / (a / B^3 + b / B^2.3 + c / B^1.65) + d * B^2 * f^2";
    }
    else if (volumetricMethod == VolumetricCoreLossesMethodType::MAGNETICS) {
        equations["volumetricCoreLosses"] = "a * B^b * f^c";
    }
    else if (volumetricMethod == VolumetricCoreLossesMethodType::POCO) {
        equations["volumetricCoreLosses"] = "1000 * (a * f / 1000 * (B * 10)^b + c * (B * 10 * f / 1000)^2)";
    }
    else if (volumetricMethod == VolumetricCoreLossesMethodType::TDG) {
        equations["volumetricCoreLosses"] = "1000 * ((B * 10)^a) * (b * f / 1000 + c * (f / 1000)^d)";
    }
    else {
        throw std::invalid_argument("No volumetric losses method for material: " + coreMaterial.get_name());
    }

    return equations;
}

std::map<std::string, std::string> CoreLossesProprietaryModel::get_core_volumetric_losses_equations(CoreLossesMethodData coreLossesMethodData) {
    std::map<std::string, std::string> equations;
    if (coreLossesMethodData.get_method() == VolumetricCoreLossesMethodType::MICROMETALS) {
        equations["volumetricCoreLosses"] = "f / (a / B^3 + b / B^2.3 + c / B^1.65) + d * B^2 * f^2";
    }
    else if (coreLossesMethodData.get_method() == VolumetricCoreLossesMethodType::MAGNETICS) {
        equations["volumetricCoreLosses"] = "a * B^b * f^c";
    }
    else if (coreLossesMethodData.get_method() == VolumetricCoreLossesMethodType::POCO) {
        equations["volumetricCoreLosses"] = "1000 * (a * f / 1000 * (B * 10)^b + c * (B * 10 * f / 1000)^2)";
    }
    else if (coreLossesMethodData.get_method() == VolumetricCoreLossesMethodType::TDG) {
        equations["volumetricCoreLosses"] = "1000 * ((B * 10)^a) * (b * f / 1000 + c * (f / 1000)^d)";
    }
    else {
        throw std::invalid_argument("No volumetric losses method for method: " + to_string(coreLossesMethodData.get_method()));
    }

    return equations;
}

double CoreLossesProprietaryModel::compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                                             const OperatingPointExcitation& excitation,
                                                             double temperature) {

    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double frequency = Inputs::get_switching_frequency(excitation);
    double magneticFluxDensityAcPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);

    CoreLossesOutput result;
    double massLosses = -1;

    if (has_magnetec_mass_method(coreMaterial)) {
        // Anchored at 0.3 T PEAK / 100 kHz / sine, the point Magnetec's NANOPERM data sheet bounds at
        // < 110 W/kg. The old 2*Bpk (peak-to-peak) against that peak anchor read every Nanoperm loss 4x
        // high: 320 W/kg at the data sheet's own point (ABT #1491). The 80 W/kg constant and the 1.8 / 2
        // exponents are not stated by any Magnetec document found.
        massLosses = 80 * pow(frequency / 100000, 1.8) * pow(magneticFluxDensityAcPeak / 0.3, 2);
    }
    else {
        // -1 was an in-band sentinel that propagated as negative losses
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "No proprietary mass losses method for material: " + coreMaterial.get_name());
    }
    return massLosses;
}
 
double CoreLossesSteinmetzModel::get_frequency_from_core_losses(Core core,
                                                                SignalDescriptor magneticFluxDensity,
                                                                double temperature,
                                                                double coreLosses) {
    double magneticFluxDensityAcPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);
    double effectiveVolume = core.get_processed_description().value().get_effective_parameters().get_effective_volume();

    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;
    // Initial guess of the fixed-point iteration: 100 kHz when the material's Steinmetz fit covers it,
    // otherwise the geometric middle of the fitted span (ABT #1456: the coefficients are only defined
    // there; a frequency the iteration drives out of the span throws MaterialFrequencyOutOfSpanException).
    auto [spanMinimum, spanMaximum] = get_steinmetz_fitted_span(resolve_loss_material(core));
    double frequency = 100000;
    if (frequency < spanMinimum || frequency > spanMaximum) {
        frequency = sqrt(spanMinimum * spanMaximum);
    }

    steinmetzDatum = get_steinmetz_coefficients(resolve_loss_material(core), frequency);
    double alpha = steinmetzDatum.get_alpha();
    double convergeAlpha = 0;

    // Fixed-point iteration: recompute frequency from the Steinmetz coefficients
    // of the current frequency range, then re-look-up the coefficients. The old
    // `while (convergeAlpha != alpha)` exit could loop forever when the
    // recomputed frequency straddles a Steinmetz range boundary and alpha
    // toggles between two ranges (verified hang on catalog materials). Bound the
    // loop, accept either alpha-stability OR relative-frequency convergence, and
    // throw (never hang / never return a non-finite frequency).
    constexpr size_t maximumIterations = 50;
    constexpr double frequencyRelativeTolerance = 1e-6;
    size_t iteration = 0;
    while (true) {
        double k = steinmetzDatum.get_k();
        alpha = steinmetzDatum.get_alpha();
        double beta = steinmetzDatum.get_beta();
        double volumetricLosses = coreLosses / effectiveVolume / CoreLossesModel::apply_temperature_coefficients(1, steinmetzDatum, temperature);

        double previousFrequency = frequency;
        frequency = pow(volumetricLosses / (k * pow(magneticFluxDensityAcPeak, beta)), 1 / alpha);
        if (!std::isfinite(frequency)) {
            throw InvalidInputException(ErrorCode::CALCULATION_NAN_RESULT,
                "Steinmetz get_frequency_from_core_losses produced a non-finite frequency");
        }
        steinmetzDatum = get_steinmetz_coefficients(resolve_loss_material(core), frequency);
        convergeAlpha = steinmetzDatum.get_alpha();

        // Converged: the recomputed frequency stays in the same Steinmetz range
        // (alpha stable) or the frequency itself has settled.
        if (convergeAlpha == alpha) {
            break;
        }
        if (previousFrequency > 0 &&
            std::abs(frequency - previousFrequency) / previousFrequency < frequencyRelativeTolerance) {
            break;
        }
        if (++iteration >= maximumIterations) {
            throw CalculationException(ErrorCode::CALCULATION_DIVERGED,
                "Steinmetz get_frequency_from_core_losses did not converge in " +
                std::to_string(maximumIterations) + " iterations (frequency oscillating across a "
                "Steinmetz range boundary near " + std::to_string(frequency) + " Hz)");
        }
    }

    return frequency;
}

SignalDescriptor CoreLossesSteinmetzModel::get_magnetic_flux_density_from_core_losses(Core core,
                                                                                              double frequency,
                                                                                              double temperature,
                                                                                              double coreLosses) {
    SignalDescriptor magneticFluxDensity;
    ProcessedWaveform processed;
    processed.set_label(WaveformLabel::SINUSOIDAL);
    processed.set_offset(0);
    magneticFluxDensity.set_processed(processed);

    double effectiveVolume = core.get_processed_description().value().get_effective_parameters().get_effective_volume();

    SteinmetzCoreLossesMethodRangeDatum steinmetzDatum;

    steinmetzDatum = get_steinmetz_coefficients(resolve_loss_material(core), frequency);

    double k = steinmetzDatum.get_k();
    double alpha = steinmetzDatum.get_alpha();
    double beta = steinmetzDatum.get_beta();
    double volumetricLosses = coreLosses / effectiveVolume / CoreLossesModel::apply_temperature_coefficients(1, steinmetzDatum, temperature);

    double magneticFluxDensityAcPeak = pow(volumetricLosses / (k * pow(frequency, alpha)), 1 / beta);

    processed.set_peak(magneticFluxDensityAcPeak);
    processed.set_peak_to_peak(magneticFluxDensityAcPeak * 2);
    magneticFluxDensity.set_processed(processed);
    return magneticFluxDensity;
}

double CoreLossesLossFactorModel::calculate_magnetizing_inductance_from_excitation(Core core, OperatingPointExcitation excitation, double temperature) {
    auto coreMaterial = core.resolve_material();
    std::string materialName = coreMaterial.get_name();

    if (!excitation.get_magnetizing_current()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Core material " + materialName + " (loss-factor model): missing magnetizing current in excitation");
    }
    if (!excitation.get_magnetizing_current()->get_processed()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Core material " + materialName + " (loss-factor model): magnetizing current has not been processed");
    }
    if (!excitation.get_magnetizing_current()->get_processed()->get_peak()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Core material " + materialName + " (loss-factor model): magnetizing current's processed data has no peak");
    }
    if (!excitation.get_magnetic_flux_density()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Core material " + materialName + " (loss-factor model): missing magnetic flux density in excitation");
    }
    if (!excitation.get_magnetic_flux_density()->get_processed()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Core material " + materialName + " (loss-factor model): magnetic flux density has not been processed");
    }
    if (!excitation.get_magnetic_flux_density()->get_processed()->get_peak()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Core material " + materialName + " (loss-factor model): magnetic flux density's processed data has no peak");
    }

    auto currentPeak = excitation.get_magnetizing_current()->get_processed()->get_peak().value();
    auto magneticFluxDensityPeak = excitation.get_magnetic_flux_density()->get_processed()->get_peak().value();
    double effectiveArea = core.get_processed_description().value().get_effective_parameters().get_effective_area();

    double initialPermeability = InitialPermeability::get_initial_permeability(coreMaterial, temperature);
    auto reluctanceModel = ReluctanceModel::factory();
    auto reluctance = reluctanceModel->get_core_reluctance(core, initialPermeability).get_core_reluctance();
    int64_t numberTurns = round(ceilFloat(magneticFluxDensityPeak / currentPeak * reluctance * effectiveArea, 0));

    double magnetizingInductance = numberTurns * numberTurns / reluctance;
    return magnetizingInductance;
}

// The loss factor is small-signal data (ABT #2006): above its flux bound it leaves out the hysteresis
// loss, so the loss it gives is not the material's. The bound is on the AC amplitude of the excitation.
std::exception_ptr CoreLossesLossFactorModel::not_valid_at(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation) const {
    if (!excitation.get_magnetic_flux_density()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Core material " + coreMaterial.get_name() +
            " (loss-factor model): missing magnetic flux density in excitation, needed to check the small-signal range");
    }
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    if (!magneticFluxDensity.get_processed() || !magneticFluxDensity.get_processed()->get_peak_to_peak()) {
        if (!magneticFluxDensity.get_waveform()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Core material " + coreMaterial.get_name() +
                " (loss-factor model): magnetic flux density has neither a processed peak-to-peak nor a waveform");
        }
        magneticFluxDensity.set_processed(Inputs::calculate_processed_data(magneticFluxDensity.get_waveform().value(), excitation.get_frequency()));
    }
    double amplitude = magneticFluxDensity.get_processed()->get_peak_to_peak().value() / 2;
    double maximum = Defaults().lossFactorMaximumMagneticFluxDensity;
    if (amplitude > maximum) {
        return std::make_exception_ptr(LossFactorAboveSmallSignalFluxException(coreMaterial.get_name(), amplitude, maximum));
    }
    return nullptr;
}

static void throw_if_loss_factor_above_small_signal_flux(const CoreLossesLossFactorModel& model, const CoreMaterial& coreMaterial,
                                                         const OperatingPointExcitation& excitation) {
    auto notValid = model.not_valid_at(coreMaterial, excitation);
    if (!notValid) {
        return;
    }
    try {
        std::rethrow_exception(notValid);
    }
    catch (const LossFactorAboveSmallSignalFluxException& aboveSmallSignal) {
        // Settings::allowMaterialDataExtrapolation (explicit opt-in): evaluate the loss factor there anyway, with a
        // WARNING naming the material and the bound, and the flux as detail.
        if (material_data_extrapolation_allowed(
                "Material " + aboveSmallSignal.material_name() + ": its loss factor (tan(delta)/mu_i) is small-signal data, "
                    "defined up to " + format_quantity(aboveSmallSignal.maximum_magnetic_flux_density(), "T") +
                    "; core losses at a larger flux are computed from it anyway and leave out the hysteresis loss",
                {MaterialDataAskedQuantity::MAGNETIC_FLUX_DENSITY_AMPLITUDE, aboveSmallSignal.magnetic_flux_density_amplitude(), ""})) {
            return;
        }
        throw;
    }
}

CoreLossesOutput CoreLossesLossFactorModel::compute_core_losses(const Core& core,
                                                        const OperatingPointExcitation& excitationIn,
                                                        double temperature) {
    OperatingPointExcitation excitation = excitationIn;  // completes the magnetizing current's processed data below
    if (!excitation.get_magnetizing_current()) {
        throw InvalidInputException("Missing magnetizing current in excitation");
    }
    if (!excitation.get_magnetizing_current()->get_processed()) {
        throw InvalidInputException("Magnetizing current not processed");
    }
    if (!excitation.get_magnetizing_current()->get_processed()->get_rms()) {
        auto magnetizingCurrent = excitation.get_magnetizing_current().value();
        magnetizingCurrent.set_processed(Inputs::calculate_processed_data(excitation.get_magnetizing_current()->get_waveform().value(), excitation.get_frequency()));
        excitation.set_magnetizing_current(magnetizingCurrent);

        // throw std::runtime_error("Missing RMS value in magnetizing current");
    }
    double effectiveVolume = core.get_processed_description().value().get_effective_parameters().get_effective_volume();
    auto coreMaterial = core.resolve_material();
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    double magnetizingInductance = calculate_magnetizing_inductance_from_excitation(core, excitation, temperature);

    // R_series * Irms^2 is the TOTAL dissipated power in watts (R already
    // encodes the geometry through L); it was previously stored as W/m^3 and
    // multiplied by the volume a second time.
    auto totalLosses = compute_core_volumetric_losses(coreMaterial, excitation, temperature, magnetizingInductance);

    CoreLossesOutput result;
    result.set_core_losses(totalLosses);
    result.set_magnetic_flux_density(magneticFluxDensity);
    result.set_method_used(_modelName);
    result.set_origin(ResultOrigin::SIMULATION);
    result.set_temperature(temperature);
    result.set_volumetric_losses(totalLosses / effectiveVolume);

    return result;
}

double CoreLossesLossFactorModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                                             const OperatingPointExcitation& excitationIn,
                                                             double temperature,
                                                             double magnetizingInductance) {
    OperatingPointExcitation excitation = excitationIn;  // completes the magnetizing current's processed data below
    
    if (!excitation.get_magnetizing_current()) {
        throw InvalidInputException("Missing magnetizing current in excitation");
    }
    if (!excitation.get_magnetizing_current()->get_processed()) {
        throw InvalidInputException("Magnetizing current not processed");
    }
    if (!excitation.get_magnetizing_current()->get_processed()->get_rms()) {
        auto magnetizingCurrent = excitation.get_magnetizing_current().value();
        magnetizingCurrent.set_processed(Inputs::calculate_processed_data(excitation.get_magnetizing_current()->get_waveform().value(), excitation.get_frequency()));
        excitation.set_magnetizing_current(magnetizingCurrent);
        // throw std::runtime_error("Missing RMS value in magnetizing current");
    }
    throw_if_loss_factor_above_small_signal_flux(*this, coreMaterial, excitation);
    auto currentRms = excitation.get_magnetizing_current()->get_processed()->get_rms().value();
    double frequency = Inputs::get_switching_frequency(excitation);

    auto seriesResistance = get_core_losses_series_resistance(coreMaterial, frequency, temperature, magnetizingInductance);
    double volumetricLosses = seriesResistance * pow(currentRms, 2);

    return volumetricLosses;
}

// The loss factor above its table (ABT #3633; Alf, 2026-12-29: "Measured, else extrapolate").
struct LossFactorAboveTable {
    // log(f) -> log(loss factor) of the material's own measured complex permeability, from the last point at or below the
    // table's end. Empty when the material has none or it disagrees with the table.
    std::vector<double> measuredLogFrequencies;
    std::vector<double> measuredLogValues;
    // The power law through the table's end with the table's last slope.
    double endLogFrequency = 0;
    double endLogValue = 0;
    double slope = 0;
};
static thread_local std::map<std::string, LossFactorAboveTable> lossFactorsAboveTable;

static double interpolate_linearly(const std::vector<double>& x, const std::vector<double>& y, double at) {
    size_t upper = std::upper_bound(x.begin(), x.end(), at) - x.begin();
    upper = std::clamp<size_t>(upper, 1, x.size() - 1);
    return std::lerp(y[upper - 1], y[upper], (at - x[upper - 1]) / (x[upper] - x[upper - 1]));
}

// tableLogFrequencies / tableLogValues: the material's table, two points or more.
static LossFactorAboveTable make_loss_factor_above_table(const CoreMaterial& coreMaterial, const std::vector<double>& tableLogFrequencies,
                                                         const std::vector<double>& tableLogValues) {
    LossFactorAboveTable above;
    above.endLogFrequency = tableLogFrequencies.back();
    above.endLogValue = tableLogValues.back();
    // The last slope over at least 10 % of frequency: neighbouring points of a dense table are too close to give one.
    size_t start = tableLogFrequencies.size() - 2;
    while (start > 0 && tableLogFrequencies[start] > above.endLogFrequency - std::log(1.1)) {
        --start;
    }
    above.slope = (above.endLogValue - tableLogValues[start]) / (above.endLogFrequency - tableLogFrequencies[start]);

    const auto complexPermeability = mas_access::complex_ref(coreMaterial.get_permeability());
    if (!complexPermeability || !std::holds_alternative<std::vector<PermeabilityPoint>>(complexPermeability->get_imaginary())) {
        return above;
    }
    ComplexPermeability model;
    const auto [measuredMinimum, measuredMaximum] = model.get_frequency_range(coreMaterial);
    const double tableEnd = std::exp(above.endLogFrequency);
    if (measuredMaximum <= tableEnd) {
        return above;
    }
    // Both state tan(delta)/mu: they must agree, on average within 10 % over the table's last octave (three points or
    // more), for the measured permeability to continue the table. There the table is mu''/mu'^2, its small-angle form.
    std::vector<double> comparedFrequencies, comparedLogValues;
    for (size_t index = 0; index < tableLogFrequencies.size(); ++index) {
        const double frequency = std::exp(tableLogFrequencies[index]);
        if (frequency >= tableEnd / 2 && frequency > measuredMinimum) {
            comparedFrequencies.push_back(std::min(frequency, tableEnd));
            comparedLogValues.push_back(tableLogValues[index]);
        }
    }
    if (comparedFrequencies.size() < 3) {
        return above;
    }
    const auto compared = model.get_complex_permeabilities(coreMaterial, comparedFrequencies);
    double disagreement = 0;
    for (size_t index = 0; index < compared.size(); ++index) {
        const auto& [real, imaginary] = compared[index];
        if (real <= 0 || imaginary <= 0) {
            return above;
        }
        disagreement += std::abs(comparedLogValues[index] - std::log(imaginary / (real * real))) / compared.size();
    }
    if (disagreement > std::log(1.1)) {
        return above;
    }
    // Above the table the full form mu''/(mu'^2 + mu''^2), what the loss of a flux density is: near the resonance
    // mu' vanishes and the small-angle form grows without bound (ABT #2251).
    std::vector<double> frequencies{tableEnd};
    for (const auto& point : std::get<std::vector<PermeabilityPoint>>(complexPermeability->get_imaginary())) {
        if (!point.get_frequency()) {
            return above;
        }
        const double frequency = point.get_frequency().value();
        if (frequency > tableEnd && frequency < measuredMaximum) {
            frequencies.push_back(frequency);
        }
    }
    frequencies.push_back(measuredMaximum);
    std::sort(frequencies.begin(), frequencies.end());
    frequencies.erase(std::unique(frequencies.begin(), frequencies.end()), frequencies.end());
    const auto measured = model.get_complex_permeabilities(coreMaterial, frequencies);
    for (size_t index = 0; index < measured.size(); ++index) {
        const auto& [real, imaginary] = measured[index];
        if (imaginary <= 0) {
            break;  // a passive material has none: from here on the instrument did not resolve it
        }
        above.measuredLogFrequencies.push_back(std::log(frequencies[index]));
        above.measuredLogValues.push_back(std::log(imaginary / (real * real + imaginary * imaginary)));
    }
    if (above.measuredLogFrequencies.size() < 2) {
        above.measuredLogFrequencies.clear();
        above.measuredLogValues.clear();
    }
    return above;
}

double CoreLossesLossFactorModel::get_loss_factor(const CoreMaterial& coreMaterial, double frequency) {
    if (!lossFactorInterps.contains(coreMaterial.get_name())) {

        auto lossFactorData = method_data_of(coreMaterial, "lossFactor");
        auto lossFactorPoints = lossFactorData.get_factors().value();

        // Sort by frequency so spline x values are strictly increasing
        std::sort(lossFactorPoints.begin(), lossFactorPoints.end(),
            [](const auto& a, const auto& b) {
                return *a.get_frequency() < *b.get_frequency();
            });

        int n = lossFactorPoints.size();
        std::vector<double> x, y;

        for (int i = 0; i < n; i++) {
            if (x.size() == 0 || (*lossFactorPoints[i].get_frequency()) > x.back()) {
                x.push_back(*lossFactorPoints[i].get_frequency());
                y.push_back(lossFactorPoints[i].get_value());
            }
        }

        if (!x.empty()) {
            lossFactorSpans[coreMaterial.get_name()] = {x.front(), x.back()};
        }
        if (x.size() == 0) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "No loss factor points for material: " + coreMaterial.get_name());
        }
        // ABT #118: never extrapolate beyond the measured frequency band — the spline
        // (and the 2-point linear form) extrapolated freely and could go NEGATIVE,
        // yielding a negative series resistance / negative core losses. Outside the
        // band the interpolant returns the endpoint value; whether that may be used at all is decided below
        // (Alf, 2026-11-04), like every other material data used outside its range (ABT #2235).
        // Inside it, piecewise linear in log(f)-log(tan delta / mu): the loss factor is positive and spans
        // decades, and near the material's resonance it climbs steeply (N4: 2.5 at 2.11 MHz, 357 at 2.14 MHz),
        // where a cubic spline through the points swung below zero just before the jump (N4 -22 at 2.1 MHz,
        // N10 -1.7 at 3.0 MHz). Linear in log-log stays between neighbouring points and never goes negative.
        else if (x.size() >= 2) {
            std::vector<double> logF, logY;
            for (size_t i = 0; i < x.size(); ++i) {
                if (y[i] <= 0) {
                    throw InvalidInputException(ErrorCode::INVALID_INPUT,
                        "Material " + coreMaterial.get_name() + ": loss factor " + std::to_string(y[i]) + " at " +
                        std::to_string(x[i]) + " Hz is not positive");
                }
                logF.push_back(std::log(x[i]));
                logY.push_back(std::log(y[i]));
            }
            lossFactorsAboveTable[coreMaterial.get_name()] = make_loss_factor_above_table(coreMaterial, logF, logY);
            lossFactorInterps[coreMaterial.get_name()] = [logF, logY](double f) {
                double lf = std::clamp(std::log(f), logF.front(), logF.back());
                size_t i = std::upper_bound(logF.begin(), logF.end(), lf) - logF.begin();
                if (i == 0) return std::exp(logY.front());
                if (i >= logF.size()) return std::exp(logY.back());
                double t = (lf - logF[i - 1]) / (logF[i] - logF[i - 1]);
                return std::exp(logY[i - 1] + t * (logY[i] - logY[i - 1]));
            };
        }
        else {
            double c = y[0];
            lossFactorInterps[coreMaterial.get_name()] =
                [c](double) { return c; };
        }
    }
    // Outside its tabulated frequencies a loss factor is extrapolated with a WARNING (DEBUG under an adviser), and refused
    // only when the caller switched extrapolation off (Settings::allowMaterialDataExtrapolation). An adviser used to refuse
    // it whatever the setting, and then found no choke at all: a choke's current has harmonics just above its material's
    // table, and its line-frequency operating point lies below it (Alf, 2026-12-29, ABT #3633).
    // A loss factor given at ONE frequency (363 materials: a datasheet's tan(delta)/mu_i, mostly at 100 kHz) is used at
    // every frequency, as before, with a WARNING naming the frequency it was given at (DEBUG under an adviser, which
    // keeps considering these materials); Alf, 2026-11-04.
    const auto& [minimumFrequency, maximumFrequency] = lossFactorSpans.at(coreMaterial.get_name());
    const auto refusal = [&, minimum = minimumFrequency, maximum = maximumFrequency](const std::string& side) {
        return MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
            "Material " + coreMaterial.get_name() + ": its loss factor is tabulated from " + format_quantity(minimum, "Hz") + " to " +
            format_quantity(maximum, "Hz") + "; " + format_quantity(frequency, "Hz") + " is " + side +
            " that range, where its core losses are unknown. Choose a material whose loss data covers this "
            "frequency, or allow material data extrapolation");
    };
    if (minimumFrequency == maximumFrequency) {
        warn_if_material_frequency_outside_data(coreMaterial.get_name(), "loss factor", minimumFrequency, maximumFrequency,
                                                frequency);
    }
    // Above the table: the material's own measured permeability where it agrees with the table (data, so whatever the
    // setting), else the table's last slope continued. Where a measurement exists the slope overstates the loss: 5 to 16
    // times for ACME A05 and A07 up to 1.35 MHz.
    else if (frequency > maximumFrequency) {
        const auto& above = lossFactorsAboveTable.at(coreMaterial.get_name());
        const double logFrequency = std::log(frequency);
        if (!above.measuredLogFrequencies.empty() && logFrequency <= above.measuredLogFrequencies.back()) {
            return std::exp(interpolate_linearly(above.measuredLogFrequencies, above.measuredLogValues, logFrequency));
        }
        if (!settings.get_allow_material_data_extrapolation_as_set()) {
            throw refusal("above");
        }
        warn_if_material_frequency_outside_data(coreMaterial.get_name(), "loss factor", minimumFrequency, maximumFrequency,
                                                frequency);
        return std::exp(above.endLogValue + above.slope * (logFrequency - above.endLogFrequency));
    }
    // Below the table: held at its lowest tabulated value.
    else if (frequency < minimumFrequency) {
        if (!settings.get_allow_material_data_extrapolation_as_set()) {
            throw refusal("below");
        }
        warn_if_material_frequency_outside_data(coreMaterial.get_name(), "loss factor", minimumFrequency, maximumFrequency,
                                                frequency);
    }
    double lossFactorValue = lossFactorInterps[coreMaterial.get_name()](frequency);
    // A negative loss factor inside the measured band means corrupt data or spline
    // overshoot between sparse points — either way the result is unphysical.
    if (lossFactorValue < 0) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "Loss factor interpolation produced a negative value (" + std::to_string(lossFactorValue) +
            ") for material " + coreMaterial.get_name() + " at " + std::to_string(frequency) + " Hz");
    }

    return lossFactorValue;
}

double CoreLossesLossFactorModel::get_core_losses_series_resistance(CoreMaterial coreMaterial,
                                                                    double frequency,
                                                                    double temperature,
                                                                    double magnetizingInductance) {

    CoreLossesOutput result;
    double initialPermeability = InitialPermeability::get_initial_permeability(coreMaterial, temperature);

    double lossFactorValue = get_loss_factor(coreMaterial, frequency);
    auto lossTangent = lossFactorValue * initialPermeability;
    auto seriesResistance = lossTangent * 2 * std::numbers::pi * frequency * magnetizingInductance;

    return seriesResistance;
}

double CoreLossesLossFactorHysteresisModel::get_linear_losses_density(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation) {
    if (!excitation.get_magnetic_flux_density()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Core material " + coreMaterial.get_name() +
            " (loss-factor + hysteresis model): missing magnetic flux density in excitation");
    }
    auto magneticFluxDensity = excitation.get_magnetic_flux_density().value();
    Harmonics harmonics;
    if (magneticFluxDensity.get_harmonics()) {
        harmonics = magneticFluxDensity.get_harmonics().value();
    }
    else {
        if (!magneticFluxDensity.get_waveform()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Core material " + coreMaterial.get_name() +
                " (loss-factor + hysteresis model): magnetic flux density has neither harmonics nor a waveform");
        }
        harmonics = Inputs::calculate_harmonics_data(magneticFluxDensity.get_waveform().value(), excitation.get_frequency());
    }
    auto amplitudes = harmonics.get_amplitudes();
    auto frequencies = harmonics.get_frequencies();
    // Index 0 is the DC offset, which dissipates nothing.
    double linearLosses = 0;
    for (size_t index = 1; index < amplitudes.size(); ++index) {
        if (amplitudes[index] == 0) {
            continue;
        }
        double lossFactor = CoreLossesLossFactorModel::get_loss_factor(coreMaterial, frequencies[index]);
        linearLosses += std::numbers::pi * frequencies[index] * amplitudes[index] * amplitudes[index] * lossFactor / constants.vacuumPermeability;
    }
    return linearLosses;
}

double CoreLossesLossFactorHysteresisModel::get_hysteresis_losses_density(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature) {
    return CoreLossesRoshenModel().get_hysteresis_losses_density(coreMaterial, excitation, temperature);
}

double CoreLossesLossFactorHysteresisModel::compute_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature) {
    return get_linear_losses_density(coreMaterial, excitation) + get_hysteresis_losses_density(coreMaterial, excitation, temperature);
}

CoreLossesOutput CoreLossesLossFactorHysteresisModel::compute_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature) {
    double effectiveVolume = core.get_processed_description().value().get_effective_parameters().get_effective_volume();
    std::optional<CoreMaterial> materialStorage;
    double volumetricLosses = compute_core_volumetric_losses(core.resolve_material_unstored(materialStorage), excitation, temperature);

    CoreLossesOutput result;
    result.set_core_losses(volumetricLosses * effectiveVolume);
    result.set_magnetic_flux_density(excitation.get_magnetic_flux_density().value());
    result.set_method_used(_modelName);
    result.set_origin(ResultOrigin::SIMULATION);
    result.set_temperature(temperature);
    result.set_volumetric_losses(volumetricLosses);
    return result;
}

double CoreLossesProprietaryModel::get_frequency_from_core_losses(Core core,
                                                                    SignalDescriptor magneticFluxDensity,
                                                                    [[maybe_unused]]double temperature,
                                                                    double coreLosses) {

    double frequency = -1;
    double magneticFluxDensityAcPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);
    double effectiveVolume = core.get_processed_description().value().get_effective_parameters().get_effective_volume();
    auto materialData = resolve_loss_material(core);
    double volumetricLosses = coreLosses / effectiveVolume;

    // Dispatch on the declared loss method (obfuscation-safe), not the manufacturer name.
    auto volumetricMethod = get_proprietary_volumetric_method(materialData);

    if (volumetricMethod == VolumetricCoreLossesMethodType::MICROMETALS) {
        auto micrometalsData = method_data_of(materialData, "micrometals");
        double a = micrometalsData.get_a().value();
        double b = micrometalsData.get_b().value();
        double c = micrometalsData.get_c().value();
        double d = micrometalsData.get_d().value();
        double equation_a = d * pow(magneticFluxDensityAcPeak, 2);
        double equation_b = 1 / (a / pow(magneticFluxDensityAcPeak, 3) + b / pow(magneticFluxDensityAcPeak, 2.3) + c / pow(magneticFluxDensityAcPeak, 1.65));
        double equation_c = -volumetricLosses;
        frequency = (-equation_b + sqrt(pow(equation_b, 2) - 4 * equation_a * equation_c)) / (2 * equation_a);
    }

    if (volumetricMethod == VolumetricCoreLossesMethodType::MAGNETICS) {
        auto magneticsData = method_data_of(materialData, "magnetics");
        double a = magneticsData.get_a().value();
        double b = magneticsData.get_b().value();
        double c = magneticsData.get_c().value();
        frequency = pow(volumetricLosses / (a * pow(magneticFluxDensityAcPeak, b)), 1. / c);
    }

    if (volumetricMethod == VolumetricCoreLossesMethodType::POCO) {
        auto magneticsData = method_data_of(materialData, "poco");
        double a = magneticsData.get_a().value();
        double b = magneticsData.get_b().value();
        double c = magneticsData.get_c().value();
        double auxA = c * pow(magneticFluxDensityAcPeak * 10, 2);
        double auxB = a * pow(magneticFluxDensityAcPeak * 10, b);
        double auxC = -volumetricLosses / 1000;
        frequency = 1000 * (-auxB + sqrt(pow(auxB, 2) - 4 * auxA * auxC)) / (2 * auxA);
    }

    if (volumetricMethod == VolumetricCoreLossesMethodType::TDG) {
        throw NotImplementedException("Not implemented for TDG");
    }

    // Only fall back to the mass-losses inverse when no volumetric proprietary method
    // matched: a material carrying BOTH must not have its volumetric result overwritten.
    if (!volumetricMethod && has_magnetec_mass_method(materialData)) {
        double mass = core.get_mass();
        double massLosses = coreLosses / mass;
        // Inverse of get_core_mass_losses: peak anchor (ABT #1491)
        frequency = pow(massLosses / 80 / pow(magneticFluxDensityAcPeak / 0.3, 2), 1.0 / 1.8) * 100000;
    }

    if (frequency < 0) {
        // -1 was an in-band sentinel that propagated as a negative frequency
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "No proprietary method to invert core losses to frequency for material: " + materialData.get_name());
    }

    return frequency;
}

double CoreLossesModel::_get_frequency_from_core_losses(Core core,
                                                       SignalDescriptor magneticFluxDensity,
                                                       double temperature,
                                                       double coreLosses) {
    double minimumError = DBL_MAX;
    double frequencyMinimumError = -1;
    OperatingPointExcitation operatingPointExcitation;
    operatingPointExcitation.set_magnetic_flux_density(magneticFluxDensity);


    // Brute-force sweep 10 kHz..2 MHz in 5 kHz steps. Models built on the Steinmetz ranges are only defined
    // over the material's fitted span, so for them the sweep is restricted to it (ABT #1456) and it
    // throws when fewer than two sweep points remain.
    double sweepMinimum = 10000;
    double sweepMaximum = 2000000;
    // With Settings::allowMaterialDataExtrapolation on, the whole sweep runs and every point outside the
    // span is evaluated (and warned about) by get_steinmetz_coefficients.
    if (dynamic_cast<const CoreLossesSteinmetzModel*>(this) != nullptr && !settings.get_allow_material_data_extrapolation()) {
        auto [spanMinimum, spanMaximum] = CoreLossesModel::get_steinmetz_fitted_span(resolve_loss_material(core));
        sweepMinimum = std::max(sweepMinimum, 5000 * ceil(spanMinimum / 5000));
        sweepMaximum = std::min(sweepMaximum, spanMaximum + 1);
        if (sweepMaximum - sweepMinimum < 5000) {
            throw CalculationException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
                "Material " + core.resolve_material().get_name() + ": its Steinmetz span [" + std::to_string(spanMinimum) +
                ", " + std::to_string(spanMaximum) + "] Hz leaves no point of the 10 kHz-2 MHz frequency search");
        }
    }

    for (double frequency = sweepMinimum; frequency < sweepMaximum; frequency += 5000)
    {
        operatingPointExcitation.set_frequency(frequency);

        auto coreLossesCalculated = get_core_losses(core, operatingPointExcitation, temperature);
        double error = fabs(coreLossesCalculated.get_core_losses() - coreLosses) / coreLosses;
        if (error < minimumError) {
            minimumError = error;
            frequencyMinimumError = frequency;
        }
    }
    return frequencyMinimumError;
}

SignalDescriptor CoreLossesModel::_get_magnetic_flux_density_from_core_losses(Core core,
                                                                                     double frequency,
                                                                                     double temperature,
                                                                                     double coreLosses) {

    OperatingPointExcitation operatingPointExcitation;
    SignalDescriptor magneticFluxDensity;
    ProcessedWaveform processed;
    operatingPointExcitation.set_frequency(frequency);
    processed.set_label(WaveformLabel::SINUSOIDAL);
    processed.set_offset(0);

    double previousMinimumError = DBL_MAX;
    double minimumError = DBL_MAX;
    SignalDescriptor magneticFluxDensityMinimumError;


    for (int i = 5; i < 1000; i+=5)
    {
        processed.set_peak(double(i) / 1000);
        processed.set_peak_to_peak(2 * double(i) / 1000);
        magneticFluxDensity.set_processed(processed);
        operatingPointExcitation.set_magnetic_flux_density(magneticFluxDensity);

        auto coreLossesCalculated = get_core_losses(core, operatingPointExcitation, temperature);
        double error = fabs(coreLossesCalculated.get_core_losses() - coreLosses) / coreLosses;
        if (error < minimumError) {
            minimumError = error;
            magneticFluxDensityMinimumError = magneticFluxDensity;
        }
        if (previousMinimumError < error) {
            break;
        }
        else {
            previousMinimumError = error;
        }
    }
    return magneticFluxDensityMinimumError;
}

// NOTE: the ~740-line RoshenHysteresisModel (cached B-H loops, analytical minor-loop
// scaling) was dead code — never instantiated by any factory or caller — and contained
// unresolved physics issues (double temperature correction, linear-in-B minor-loop
// scaling). Removed in the July 2026 health pass; recover from git history if needed.

} // namespace OpenMagnetics
