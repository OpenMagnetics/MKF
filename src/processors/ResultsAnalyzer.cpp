#include "processors/ResultsAnalyzer.h"
#include "constructive_models/Core.h"
#include "constructive_models/Insulation.h"
#include "constructive_models/Wire.h"
#include "physical_models/InitialPermeability.h"
#include "physical_models/MagnetizingInductance.h"
#include "processors/MagneticSimulator.h"
#include "support/Exceptions.h"
#include "support/Utils.h"
#include "support/NumberFormat.h"
#include "support/RideOverCoreRefusal.h"
#include "physical_models/WindingOhmicLosses.h"

#include <magic_enum.hpp>

#include <algorithm>
#include <map>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace OpenMagnetics {

namespace {

// A core that encloses the winding but states no lead exit (a catalogue drumRing: no base plate M)
// gives its terminal leads no route: Coil::get_connection_layout throws that refusal. Every judgement
// that lays the leads out checks this FIRST, from the core's own dimensions, and does not lay them
// out; analyze_unmodelled_leads reports it.
std::optional<std::string> core_lead_exit_refusal(const Magnetic& magnetic) {
    OpenMagnetics::Core core = magnetic.get_core();
    return core.get_lead_exit_refusal();
}

}  // namespace

std::string to_string(ResultFindingCode code) {
    switch (code) {
        case ResultFindingCode::CORE_SATURATES: return "CORE_SATURATES";
        case ResultFindingCode::VOLT_SECOND_IMBALANCE: return "VOLT_SECOND_IMBALANCE";
        case ResultFindingCode::CORE_TEMPERATURE_ABOVE_LIMIT: return "CORE_TEMPERATURE_ABOVE_LIMIT";
        case ResultFindingCode::CORE_TEMPERATURE_LIMIT_NOT_STATED: return "CORE_TEMPERATURE_LIMIT_NOT_STATED";
        case ResultFindingCode::CORE_ABOVE_MATERIAL_DATA_LIMIT: return "CORE_ABOVE_MATERIAL_DATA_LIMIT";
        case ResultFindingCode::WINDING_TEMPERATURE_ABOVE_LIMIT: return "WINDING_TEMPERATURE_ABOVE_LIMIT";
        case ResultFindingCode::WINDING_TEMPERATURE_LIMIT_NOT_STATED: return "WINDING_TEMPERATURE_LIMIT_NOT_STATED";
        case ResultFindingCode::NO_THERMAL_OPERATING_POINT: return "NO_THERMAL_OPERATING_POINT";
        case ResultFindingCode::LEAD_COLLIDES_WITH_TURNS: return "LEAD_COLLIDES_WITH_TURNS";
        case ResultFindingCode::LEAD_ROUTE_NOT_MODELLED: return "LEAD_ROUTE_NOT_MODELLED";
        case ResultFindingCode::TURNS_OVERLAP: return "TURNS_OVERLAP";
        case ResultFindingCode::LEADS_COLLIDE: return "LEADS_COLLIDE";
        case ResultFindingCode::TURNS_OUTSIDE_WINDOW: return "TURNS_OUTSIDE_WINDOW";
        case ResultFindingCode::TURN_RIDE_MEETS_CORE: return "TURN_RIDE_MEETS_CORE";
        case ResultFindingCode::TURN_OUTLINES_NOT_EVALUABLE: return "TURN_OUTLINES_NOT_EVALUABLE";
        case ResultFindingCode::LEAD_EXIT_CLASHES: return "LEAD_EXIT_CLASHES";
        case ResultFindingCode::EDGEWISE_BEND_BELOW_COATING_MANDREL: return "EDGEWISE_BEND_BELOW_COATING_MANDREL";
        case ResultFindingCode::OUTSIDE_MODEL_VALIDITY: return "OUTSIDE_MODEL_VALIDITY";
        case ResultFindingCode::WINDING_TEMPERATURE_BEYOND_INSULATION_CLASSES: return "WINDING_TEMPERATURE_BEYOND_INSULATION_CLASSES";
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT, "Unknown result finding code " + std::to_string(static_cast<int>(code)));
}

std::string to_string(ModelValidityLimit limit) {
    switch (limit) {
        case ModelValidityLimit::FLUX_DENSITY_BEYOND_PHYSICAL_CEILING: return "FLUX_DENSITY_BEYOND_PHYSICAL_CEILING";
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT, "Unknown model validity limit " + std::to_string(static_cast<int>(limit)));
}

void to_json(nlohmann::json& j, const ResultFinding& finding) {
    j = nlohmann::json::object();
    if (finding.operatingPointIndex) {
        j["operatingPointIndex"] = finding.operatingPointIndex.value();
    }
    if (finding.operatingPointName) {
        j["operatingPointName"] = finding.operatingPointName.value();
    }
    j["code"] = to_string(finding.code);
    j["message"] = finding.message;
    if (finding.details) {
        j["details"] = finding.details.value();
    }
    if (finding.validityLimit) {
        j["validityLimit"] = to_string(finding.validityLimit.value());
    }
}

void to_json(nlohmann::json& j, const std::vector<ResultFinding>& findings) {
    j = nlohmann::json::array();
    for (const auto& finding : findings) {
        nlohmann::json entry;
        to_json(entry, finding);
        j.push_back(entry);
    }
}

namespace {

// ABT #1908: the ceiling the loss <-> temperature solve kept this operating point's core below
// (MagneticSimulator::get_core_data_ceiling), on the excitation it priced: the operating point's first
// winding with the flux density the output's core losses carry, from the point's ambient up, with the
// core-loss models the Settings select (as the simulator's).
std::optional<CoreDataCeiling> get_solved_core_data_ceiling(const Magnetic& magnetic, const OperatingPoint& operatingPoint,
                                                           const CoreLossesOutput& coreLosses) {
    if (operatingPoint.get_excitations_per_winding().empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: an operating point has no excitation");
    }
    if (!coreLosses.get_magnetic_flux_density()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: the core losses carry no magnetic flux density");
    }
    OperatingPointExcitation excitation = operatingPoint.get_excitations_per_winding()[0];
    excitation.set_magnetic_flux_density(coreLosses.get_magnetic_flux_density().value());
    CoreLosses coreLossesModel;
    return MagneticSimulator::get_core_data_ceiling(magnetic.get_core(), excitation,
                                                    operatingPoint.get_conditions().get_ambient_temperature(), coreLossesModel);
}

std::string describe_operating_point(const OperatingPoint& operatingPoint, size_t operatingPointIndex) {
    std::string description = "operating point " + std::to_string(operatingPointIndex);
    if (operatingPoint.get_name()) {
        description += " ('" + operatingPoint.get_name().value() + "')";
    }
    return description;
}

ResultFinding make_finding(const OperatingPoint& operatingPoint, size_t operatingPointIndex, ResultFindingCode code, const std::string& message) {
    ResultFinding finding;
    finding.operatingPointIndex = operatingPointIndex;
    finding.operatingPointName = operatingPoint.get_name();
    finding.code = code;
    // Every finding reads as whole sentences (ABT #2001).
    finding.message = (!message.empty() && message.back() != '.') ? message + "." : message;
    return finding;
}

// A number in a message: three significant figures, all integer digits kept (2474.39 C -> "2474") (ABT #2001).
std::string format_number(double value) {
    return format_significant(value, 3);
}

// A temperature limit a part states, and where it states it.
struct StatedTemperatureLimit {
    double temperature;
    std::string source;
};

} // namespace

SaturationVerdict ResultsAnalyzer::check_saturation(const CoreMaterial& coreMaterial, double peakFluxDensity, double temperature, double margin,
                                                    std::optional<DcBiasPoint> dcBiasPoint, std::optional<double> fluxDensityCeiling) {
    if (!std::isfinite(peakFluxDensity)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Saturation check: the peak flux density must be finite, not " + format_number(peakFluxDensity) + " T");
    }
    if (!(margin >= 1)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Saturation check: the margin multiplies the peak flux density and must be at least 1, not " + format_number(margin));
    }
    SaturationVerdict verdict;
    verdict.peakFluxDensity = peakFluxDensity;
    verdict.temperature = temperature;
    verdict.margin = margin;
    verdict.saturationFluxDensity = Core::get_magnetic_flux_density_saturation(coreMaterial, temperature, false);
    verdict.fluxDensityAboveSaturation = peakFluxDensity * margin > verdict.saturationFluxDensity;
    verdict.permeabilityCollapsed = false;

    // Criterion 2 (Alf, 2026-10-14): the material's permeability model, at the DC point the magnetizing
    // model converged on, has fallen to or below the vacuum's while the same material without the bias is
    // above it: the bias has driven the material past its knee and the magnetizing model took mu_r = 1
    // (MagnetizingInductance, InitialPermeability::get_initial_permeability). Until ABT #1855 this was the
    // throw condition (SaturationException). It is needed beside criterion 1 because a material's B_sat,
    // its magnetisation curve and its permeability model need not agree: 3C95 without its B-H loop (ABT #2470)
    // goes air-core under DC bias from 44.6 A while its integrated curve's B stays at 0.49 T against B_sat
    // 0.53 T. The margin scales B and does not apply here; the permeability is read at the bias point's own
    // temperature and frequency.
    std::optional<double> unbiasedPermeability;
    if (dcBiasPoint && dcBiasPoint->magneticFieldDcBias > 0) {
        verdict.biasedPermeability = InitialPermeability::get_initial_permeability_model_value(
            coreMaterial, dcBiasPoint->temperature, dcBiasPoint->magneticFieldDcBias, dcBiasPoint->frequency);
        if (verdict.biasedPermeability.value() <= 1) {
            unbiasedPermeability = InitialPermeability::get_initial_permeability_model_value(
                coreMaterial, dcBiasPoint->temperature, std::nullopt, dcBiasPoint->frequency);
            verdict.permeabilityCollapsed = unbiasedPermeability.value() > 1;
        }
    }
    // Criterion 3 (ABT #1942, Alf 2026-10-18): where the magnetizing model read B on the magnetisation curve
    // sample by sample, the B peak is the curve's, which past the knee rises only on the vacuum slope and can stay
    // under B_sat while the core is driven deep into saturation. The field strength says it: its peak against the
    // material's H_sat at the check's temperature (the one B_sat is read at), times the same margin as B.
    // A powder has no knee there (Alf, 2026-10-27): its permeability rolls off gradually and powder chokes run past
    // the field its saturation entry is tabulated at (MAS lists 294 powder entries at 100 Oe, a convention, not a
    // measured knee), so a powder is judged on criteria 1, 2 and 4 only.
    verdict.fieldStrengthAboveSaturation = false;
    if (dcBiasPoint && dcBiasPoint->peakMagneticFieldStrength && coreMaterial.get_material() != MAS::MaterialType::POWDER) {
        verdict.peakFieldStrength = dcBiasPoint->peakMagneticFieldStrength.value();
        verdict.saturationFieldStrength = Core::get_magnetic_field_strength_saturation(coreMaterial, temperature);
        verdict.fieldStrengthAboveSaturation = verdict.peakFieldStrength.value() * margin > verdict.saturationFieldStrength.value();
    }
    // Criterion 4 (Alf, 2026-10-24): the DC solve closed on a jump of the biased permeability, not on a root, and
    // took the saturated mu_r = 1 (MagnetizingInductance). The bias at mu_r = 1 can sit inside the material's
    // DC-bias table, where criterion 2 does not see it, so the solve's own mark says it.
    verdict.noDcOperatingPoint = dcBiasPoint && dcBiasPoint->noDcOperatingPoint;
    verdict.saturates = verdict.fluxDensityAboveSaturation || verdict.permeabilityCollapsed || verdict.fieldStrengthAboveSaturation ||
                        verdict.noDcOperatingPoint;
    // ABT #2118 (Alf, 2026-11-25/27): a B peak above the physical ceiling is the linear model's flux in a core that
    // cannot carry it (8 T in a ferrite): no state of the part. The messages name the ceiling and B_sat instead.
    if (verdict.fluxDensityAboveSaturation && fluxDensityCeiling && peakFluxDensity > fluxDensityCeiling.value()) {
        verdict.beyondPhysicalCeiling = true;
        verdict.fluxDensityCeiling = fluxDensityCeiling;
    }

    // ABT #2001: the first sentence says the problem with rounded numbers; the explanation follows.
    std::ostringstream message;
    std::string marginNote = margin != 1 ? " (" + format_number(peakFluxDensity * margin) + " T with the " + format_number(margin) + " margin)" : "";
    if (verdict.saturates) {
        // One clause per criterion that fired, joined into the first sentence.
        std::vector<std::string> clauses;
        if (verdict.fluxDensityAboveSaturation && verdict.beyondPhysicalCeiling) {
            std::ostringstream clause;
            clause << "its flux density is above " << format_number(verdict.fluxDensityCeiling.value())
                   << " T, the most the core can carry here (B_sat = " << format_number(verdict.saturationFluxDensity) << " T of "
                   << coreMaterial.get_name() << " at " << format_number(temperature)
                   << " C, plus the field its windings drive): the flux density computed there is not one the core can carry";
            clauses.push_back(clause.str());
        }
        else if (verdict.fluxDensityAboveSaturation) {
            std::ostringstream clause;
            clause << "B peak = " << format_number(peakFluxDensity) << " T" << marginNote << " is above B_sat = "
                   << format_number(verdict.saturationFluxDensity) << " T of " << coreMaterial.get_name() << " at "
                   << format_number(temperature) << " C";
            clauses.push_back(clause.str());
        }
        if (verdict.permeabilityCollapsed) {
            std::ostringstream clause;
            clause << "its DC bias of " << format_quantity(dcBiasPoint->magneticFieldDcBias, "A/m") << " (at "
                   << format_number(dcBiasPoint->temperature) << " C and " << format_quantity(dcBiasPoint->frequency, "Hz")
                   << ") drives " << coreMaterial.get_name() << " past its knee, where its permeability collapses (from "
                   << format_number(unbiasedPermeability.value()) << " without bias to " << format_number(verdict.biasedPermeability.value())
                   << ") and the core is taken as fully saturated";
            clauses.push_back(clause.str());
        }
        if (verdict.fieldStrengthAboveSaturation) {
            std::ostringstream clause;
            clause << "its peak field strength, H = " << format_quantity(verdict.peakFieldStrength.value(), "A/m");
            if (margin != 1) {
                clause << " (" << format_quantity(verdict.peakFieldStrength.value() * margin, "A/m") << " with the " << format_number(margin) << " margin)";
            }
            clause << ", is above H_sat = " << format_quantity(verdict.saturationFieldStrength.value(), "A/m") << " of "
                   << coreMaterial.get_name() << " at " << format_number(temperature) << " C";
            clauses.push_back(clause.str());
        }
        if (verdict.noDcOperatingPoint) {
            std::ostringstream clause;
            clause << "under its DC bias (at " << format_number(dcBiasPoint->temperature) << " C and " << format_quantity(dcBiasPoint->frequency, "Hz")
                   << ") " << coreMaterial.get_name() << " has no stable operating point: the bias drives it past the end of its"
                   << " DC-bias data, into full saturation";
            clauses.push_back(clause.str());
        }
        message << "The core saturates: ";
        for (size_t index = 0; index < clauses.size(); ++index) {
            if (index > 0) {
                message << (index + 1 == clauses.size() ? ", and " : ", ");
            }
            message << clauses[index];
        }
        message << ".";
        if (!verdict.fluxDensityAboveSaturation) {
            message << " B peak = " << format_number(peakFluxDensity) << " T is still below B_sat = " << format_number(verdict.saturationFluxDensity)
                    << " T at " << format_number(temperature) << " C";
            if (verdict.fieldStrengthAboveSaturation) {
                message << " because, past the knee, the flux density rises only as slowly as in air.";
            }
            else if (verdict.permeabilityCollapsed) {
                message << ": the saturation data and the permeability data of the material disagree here.";
            }
            else {
                message << ": the DC bias, not the flux density, saturates the core.";
            }
        }
        verdict.messageWithoutRemedy = message.str();
        message << " The results of this operating point are those of a saturated core. Add turns, add or widen the gap, choose a"
                << " larger core, or lower the volt-seconds";
    }
    else {
        message << "B peak = " << format_number(peakFluxDensity) << " T" << marginNote << " is within B_sat = "
                << format_number(verdict.saturationFluxDensity) << " T of " << coreMaterial.get_name() << " at " << format_number(temperature) << " C";
        if (verdict.peakFieldStrength) {
            message << ", and its peak field strength on the magnetisation curve, H = " << format_quantity(verdict.peakFieldStrength.value(), "A/m")
                    << ", within H_sat = " << format_quantity(verdict.saturationFieldStrength.value(), "A/m");
        }
    }
    verdict.message = message.str();
    return verdict;
}

double ResultsAnalyzer::get_peak_flux_density(const SignalDescriptor& magneticFluxDensity) {
    if (magneticFluxDensity.get_processed() && magneticFluxDensity.get_processed()->get_peak()) {
        return std::fabs(magneticFluxDensity.get_processed()->get_peak().value());
    }
    if (magneticFluxDensity.get_waveform() && !magneticFluxDensity.get_waveform()->get_data().empty()) {
        // get_waveform() returns the optional by value: bind it before reading its data.
        auto waveform = magneticFluxDensity.get_waveform().value();
        const auto& data = waveform.get_data();
        return std::max(std::fabs(*std::max_element(data.begin(), data.end())), std::fabs(*std::min_element(data.begin(), data.end())));
    }
    throw InvalidInputException(ErrorCode::MISSING_DATA, "The magnetic flux density has neither a processed peak nor a waveform");
}

// What to change on a core that saturates (ABT #3920), from what drives its flux density. A swing set by the volt-seconds is
// V t / (N Ae): more turns lower it. A bias set by the direct current grows with N I: more turns raise it, so the advice that
// serves a transformer sends an inductor deeper into saturation. A toroid has no gap to widen (as ABT #2739).
static std::string saturation_remedy(const Core& core, bool biasDominates) {
    const bool toroid = core.get_shape_family() == CoreShapeFamily::T;
    if (biasDominates) {
        return std::string("The direct current drives it there, and more turns would raise its flux density. Use fewer turns, ") +
               (toroid ? "choose a lower-permeability material" : "add or widen the gap") +
               " (each lowers the inductance), choose a larger core, or lower the direct current";
    }
    return std::string("Add turns, ") + (toroid ? "choose a lower-permeability material" : "add or widen the gap") +
           ", choose a larger core, or lower the volt-seconds";
}

// Whether the flux density's bias is larger than its swing about it: then the peak grows with the turns, else it falls with
// them (d(peak)/d(ln N) = bias - swing). A transformer reset every cycle (a forward converter's) swings from zero to its peak,
// so its bias equals its swing though its volt-seconds set both: there the bias must be clearly the larger, by a tenth.
static bool flux_density_bias_dominates(const SignalDescriptor& magneticFluxDensity, bool transformer) {
    const double margin = transformer ? 1.1 : 1;
    if (!magneticFluxDensity.get_waveform() || magneticFluxDensity.get_waveform()->get_data().empty()) {
        if (!magneticFluxDensity.get_processed() || !magneticFluxDensity.get_processed()->get_peak_to_peak()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "The magnetic flux density has neither a waveform nor a processed peak-to-peak");
        }
        const auto processed = magneticFluxDensity.get_processed().value();
        return std::fabs(processed.get_offset()) > margin * processed.get_peak_to_peak().value() / 2;
    }
    const auto data = magneticFluxDensity.get_waveform()->get_data();
    const auto [lowest, highest] = std::minmax_element(data.begin(), data.end());
    return std::fabs(*highest + *lowest) > margin * (*highest - *lowest);
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_saturation(const Magnetic& magnetic, const OperatingPoint& operatingPoint,
                                                               const Outputs& output, size_t operatingPointIndex,
                                                               std::optional<Topology> topology) {
    std::string where = describe_operating_point(operatingPoint, operatingPointIndex);
    if (!output.get_core_losses()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: the output of the " + describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " has no core losses, which carry its flux density");
    }
    auto coreLosses = output.get_core_losses().value();
    if (!coreLosses.get_magnetic_flux_density()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: the core losses of the " + describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " carry no magnetic flux density");
    }
    double peakFluxDensity = get_peak_flux_density(coreLosses.get_magnetic_flux_density().value());
    const auto coreMaterial = magnetic.get_core().resolve_material();
    const double coreTemperature = coreLosses.get_temperature();
    // The DC point of criterion 2: the result does not carry it, so the magnetizing model is run again at the
    // temperature the core losses were evaluated at, as the loss solve ran it. A core the loss solve held at
    // its Curie temperature was magnetized there as a paramagnetic core (mu_r = 1, MagneticSimulator::
    // make_paramagnetic_magnetic), which has no knee to be driven past: only criterion 1 applies to it.
    std::optional<DcBiasPoint> dcBiasPoint;
    const auto dataCeiling = get_solved_core_data_ceiling(magnetic, operatingPoint, coreLosses);
    const bool heldAtCurie = dataCeiling && dataCeiling->source == CoreDataCeilingSource::CURIE_TEMPERATURE &&
                             coreTemperature > dataCeiling->temperature - MagneticSimulator::kOperatingTemperatureTolerance;
    if (!heldAtCurie) {
        OperatingPoint operatingPointAtCoreTemperature = operatingPoint;
        operatingPointAtCoreTemperature.get_mutable_conditions().set_ambient_temperature(coreTemperature);
        MagnetizingInductance magnetizingInductanceModel;
        magnetizingInductanceModel.set_topology(topology);
        magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(magnetic, &operatingPointAtCoreTemperature);
        dcBiasPoint = magnetizingInductanceModel.get_last_dc_bias_point();
    }
    // The physical ceiling (ABT #2118): B_sat at the core's temperature plus mu0 H with H at most the windings' summed peak
    // MMF over the core's effective length (a gap only lowers it). A winding without an excitation carries no current.
    double magnetomotiveForce = 0;
    const auto& windingsForCeiling = magnetic.get_coil().get_functional_description();
    const auto& excitationsForCeiling = operatingPoint.get_excitations_per_winding();
    for (size_t windingIndex = 0; windingIndex < std::min(windingsForCeiling.size(), excitationsForCeiling.size()); ++windingIndex) {
        const auto& current = excitationsForCeiling[windingIndex].get_current();
        if (!current) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: winding '" + windingsForCeiling[windingIndex].get_name() + "' of the " +
                describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " has an excitation with no current, which bounds its flux density");
        }
        magnetomotiveForce += static_cast<double>(windingsForCeiling[windingIndex].get_number_turns()) * get_peak_flux_density(current.value());
    }
    const double fluxDensityCeiling = Core::get_magnetic_flux_density_saturation(coreMaterial, coreTemperature, false) +
                                      Constants().vacuumPermeability * magnetomotiveForce / magnetic.get_core().get_effective_length();
    auto verdict = check_saturation(coreMaterial, peakFluxDensity, coreTemperature, 1.0, dcBiasPoint, fluxDensityCeiling);
    if (!verdict.saturates) {
        return {};
    }
    const bool transformer = magnetic.get_coil().get_functional_description().size() > 1 && topology &&
                             topology_magnetic_role(topology.value()) == MagneticRole::TRANSFORMER;
    std::vector<ResultFinding> findings{make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::CORE_SATURATES, "At " + where + ": " + verdict.messageWithoutRemedy +
        " The results of this operating point are those of a saturated core. " +
        saturation_remedy(magnetic.get_core(), flux_density_bias_dominates(coreLosses.get_magnetic_flux_density().value(), transformer)))};
    if (verdict.beyondPhysicalCeiling) {
        auto finding = make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::OUTSIDE_MODEL_VALIDITY,
            "At " + where + ": the core's flux density is above " + format_number(verdict.fluxDensityCeiling.value()) +
            " T, the most it can carry under this operating point (B_sat of " + coreMaterial.get_name() + " at " + format_number(coreTemperature) +
            " C plus the field its windings drive). The flux density, magnetizing inductance and core losses given for this operating "
            "point are those of a core that cannot carry that flux, not of this part");
        finding.validityLimit = ModelValidityLimit::FLUX_DENSITY_BEYOND_PHYSICAL_CEILING;
        findings.push_back(finding);
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_volt_second_balance(const OperatingPoint& operatingPoint, size_t operatingPointIndex,
                                                                        std::optional<std::vector<double>> windingDcResistances,
                                                                        std::optional<double> resistanceTemperature) {
    if (windingDcResistances.has_value() != resistanceTemperature.has_value()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "analyze_volt_second_balance: the windings' DC resistances and the temperature they were computed at go together");
    }
    std::vector<ResultFinding> findings;
    const auto& excitations = operatingPoint.get_excitations_per_winding();
    for (size_t windingIndex = 0; windingIndex < excitations.size(); ++windingIndex) {
        const auto& excitation = excitations[windingIndex];
        if (!excitation.get_voltage() || !excitation.get_voltage()->get_waveform()) {
            continue;
        }
        double frequency = excitation.get_frequency();
        auto voltage = Inputs::standardize_waveform(excitation.get_voltage().value(), frequency);
        auto sampledVoltage = Inputs::calculate_sampled_waveform(voltage.get_waveform().value(), frequency);
        // The winding as the web names it; an excitation without a name is the winding's place, counted from 1.
        std::string context = "At " + describe_operating_point(operatingPoint, operatingPointIndex) + ", " +
                              (excitation.get_name() ? "winding '" + excitation.get_name().value() + "'"
                                                     : "winding " + std::to_string(windingIndex + 1));
        // ABT #2112: a voltage that is volt-second balanced as given stays balanced. The I*R drop is not
        // taken out of it: an ideal V = 0 at a DC current, or a common-mode choke's balanced common-mode
        // voltage with the line current through each winding, would get a mean of -R*mean(i) it does not have.
        auto asGiven = Inputs::calculate_volt_second_balance(sampledVoltage, context);
        auto asGivenImbalance = Inputs::describe_volt_second_imbalance(asGiven, context);
        if (!asGivenImbalance) {
            continue;
        }
        // ABT #2002: a winding's terminal voltage is R_dc i(t) + N dPhi/dt, so the winding's own resistive drop
        // can explain a mean that is not flux drift. Without a resistance (no wound coil) or a current, the
        // voltage is judged as given.
        if (!windingDcResistances || windingIndex >= windingDcResistances->size() || !excitation.get_current()) {
            findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::VOLT_SECOND_IMBALANCE,
                                            asGivenImbalance.value()));
            continue;
        }
        double dcResistance = windingDcResistances->at(windingIndex);
        auto currentWaveform = Inputs::standardize_waveform(excitation.get_current().value(), frequency).get_waveform().value();
        double meanResistiveDrop = dcResistance * Inputs::calculate_waveform_average(currentWaveform, frequency);
        std::string drop = "own resistive drop (" + format_quantity(dcResistance, "Ohm") + " at " +
                           format_number(resistanceTemperature.value()) + " C, " + format_quantity(meanResistiveDrop, "V") + " on average)";
        auto corrected = Inputs::remove_resistive_drop(excitation, dcResistance);
        auto correctedVoltage = Inputs::standardize_waveform(corrected.get_voltage().value(), frequency);
        auto correctedSampledVoltage = Inputs::calculate_sampled_waveform(correctedVoltage.get_waveform().value(), frequency);
        // v - R i is a difference: it is judged negligible against the larger of the voltage and the drop it took out.
        double peakVoltage = 0;
        for (double value : sampledVoltage.get_data()) {
            peakVoltage = std::max(peakVoltage, std::fabs(value));
        }
        double peakDrop = 0;
        for (double value : currentWaveform.get_data()) {
            peakDrop = std::max(peakDrop, dcResistance * std::fabs(value));
        }
        auto withoutDrop = Inputs::calculate_volt_second_balance(correctedSampledVoltage, context, std::max(peakVoltage, peakDrop));
        if (std::fabs(withoutDrop.meanVoltage) >= std::fabs(asGiven.meanVoltage)) {
            // The drop does not explain the imbalance (taking it out leaves the mean no smaller): judged as given.
            findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::VOLT_SECOND_IMBALANCE,
                asGivenImbalance.value() + ". The winding's " + drop + " does not explain it: without that drop "
                "the mean is still " + format_quantity(withoutDrop.meanVoltage, "V")));
            continue;
        }
        auto withoutDropImbalance = Inputs::describe_volt_second_imbalance(withoutDrop, context);
        if (!withoutDropImbalance) {
            // ABT #2002: the mean is the winding's own drop, not flux drift.
            continue;
        }
        findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::VOLT_SECOND_IMBALANCE,
            withoutDropImbalance.value() + ". The winding's " + drop +
            " was taken out of the voltage before this check"));
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_volt_second_balance(const Magnetic& magnetic, const OperatingPoint& operatingPoint,
                                                                        const Outputs& output, size_t operatingPointIndex) {
    // The resistance at the temperature the output's winding losses were evaluated at (the solved one),
    // or, for an output without them, at the operating point's own temperature.
    double temperature = operatingPoint.get_conditions().get_ambient_temperature();
    if (output.get_winding_losses() && output.get_winding_losses()->get_temperature()) {
        temperature = output.get_winding_losses()->get_temperature().value();
    }
    auto windingDcResistances = Inputs::get_winding_dc_resistances(magnetic.get_coil(), temperature);
    return analyze_volt_second_balance(operatingPoint, operatingPointIndex, windingDcResistances,
                                       windingDcResistances ? std::optional<double>(temperature) : std::nullopt);
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_winding_temperature_validity(const OperatingPoint& operatingPoint, const Outputs& output,
                                                                                size_t operatingPointIndex) {
    if (!output.get_winding_losses() ||
        !MagneticSimulator::is_winding_temperature_beyond_insulation_classes(output)) {
        return {};
    }
    const double windingTemperature = MagneticSimulator::get_hottest_winding_temperature(output);
    const double highestClass = InsulationCoordinator::get_highest_insulation_temperature_class();
    auto finding = make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::WINDING_TEMPERATURE_BEYOND_INSULATION_CLASSES,
        "At " + describe_operating_point(operatingPoint, operatingPointIndex) + ": the losses heat the hottest turn of the winding to " +
        format_number(windingTemperature) + " C, above the " + format_number(highestClass) + " C of the highest insulation "
        "class. No insulated winding runs there, so the losses "
        "and temperatures shown for this operating point describe no part that works. Lower the losses or improve the cooling");
    return {finding};
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_temperature(const Magnetic& magnetic, const OperatingPoint& operatingPoint,
                                                                const Outputs& output, size_t operatingPointIndex) {
    // ABT #3528: the result evaluated at a winding temperature above every insulation class says so first.
    std::vector<ResultFinding> findings = analyze_winding_temperature_validity(operatingPoint, output, operatingPointIndex);
    std::string where = describe_operating_point(operatingPoint, operatingPointIndex);

    // The core: its temperature (the one its losses were evaluated at) against the limits its material states.
    if (!output.get_core_losses()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: the output of the " + describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " has no core losses, which carry the core's temperature");
    }
    double coreTemperature = output.get_core_losses()->get_temperature();
    auto coreMaterial = magnetic.get_core().resolve_material();
    if (!output.get_temperature()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: the output of the " + describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " has no temperature (simulated in fast mode?)");
    }
    double hottestTemperature = output.get_temperature()->get_maximum_temperature();

    // The core held at its material's data limit by the loss solve (ABT #1855, Alf 2026-10-14).
    // The ceiling covers the mu_i(T) / Curie data and the evaluated Steinmetz ranges' ct(T) (ABT #1908).
    const auto dataCeiling = get_solved_core_data_ceiling(magnetic, operatingPoint, output.get_core_losses().value());
    if (MagneticSimulator::is_core_held_at_data_ceiling(dataCeiling, coreTemperature, hottestTemperature)) {
        double ceiling = dataCeiling->temperature;
        std::string limit;
        std::string magnetized;
        switch (dataCeiling->source) {
            case CoreDataCeilingSource::CURIE_TEMPERATURE:
                limit = "the Curie temperature of " + coreMaterial.get_name();
                magnetized = ", with the core no longer magnetic";
                break;
            case CoreDataCeilingSource::PERMEABILITY_TABLE_END:
                limit = "the last temperature of " + coreMaterial.get_name() + "'s measured permeability data";
                magnetized = ", with its last measured permeability";
                break;
            case CoreDataCeilingSource::STEINMETZ_TEMPERATURE_FACTOR_END:
                limit = "the highest temperature " + coreMaterial.get_name() + "'s core-loss data at this frequency is valid for";
                magnetized = "";
                break;
        }
        findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::CORE_ABOVE_MATERIAL_DATA_LIMIT,
            "At " + where + ": the losses heat the core above " + limit + " (" + format_number(ceiling) +
            " C), where its material data ends. Its core losses were calculated at " + format_number(coreTemperature) +
            " C, the last temperature the data covers" + magnetized + ", so the temperatures shown for this operating point "
            "(hottest point " + format_number(hottestTemperature) + " C) are too low: the core's real temperature is higher. "
            "Lower the losses or improve the cooling"));
    }
    std::vector<StatedTemperatureLimit> coreLimits;
    if (coreMaterial.get_curie_temperature()) {
        coreLimits.push_back({coreMaterial.get_curie_temperature().value(), "Curie temperature"});
    }
    if (coreMaterial.get_recommendations() && coreMaterial.get_recommendations()->get_maximum_operating_temperature()) {
        coreLimits.push_back({coreMaterial.get_recommendations()->get_maximum_operating_temperature().value(),
                              "maximum recommended operating temperature"});
    }
    if (coreLimits.empty()) {
        findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::CORE_TEMPERATURE_LIMIT_NOT_STATED,
            "At " + where + ": the core runs at " + format_number(coreTemperature) + " C, and its material " + coreMaterial.get_name() +
            " states no temperature limit (no Curie temperature, no maximum operating temperature), so its temperature is not checked"));
    }
    else {
        std::vector<std::string> exceeded;
        for (const auto& limit : coreLimits) {
            if (coreTemperature > limit.temperature) {
                exceeded.push_back("the " + format_number(limit.temperature) + " C " + limit.source);
            }
        }
        if (!exceeded.empty()) {
            std::string message = "At " + where + ": the core runs at " + format_number(coreTemperature) + " C, above ";
            for (size_t index = 0; index < exceeded.size(); ++index) {
                message += (index > 0 ? " and " : "") + exceeded[index];
            }
            message += " of its material " + coreMaterial.get_name() + ". Lower the core losses or improve the cooling";
            findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::CORE_TEMPERATURE_ABOVE_LIMIT, message));
        }
    }

    // The windings: the design's hottest point against the limits each winding's wire coating states.
    // ABT #2302: the hottest point is one number for the whole coil, so the windings it exceeds are named in ONE
    // finding per operating point, not one finding per winding repeating the same temperature.
    std::vector<std::string> windingsAboveLimit;
    const auto& windings = magnetic.get_coil().get_functional_description();
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        auto wire = Coil::resolve_wire(windings[windingIndex]);
        std::string windingLabel = "winding '" + windings[windingIndex].get_name() + "'";
        std::vector<StatedTemperatureLimit> windingLimits;
        auto coating = Wire::resolve_coating(wire);
        if (coating) {
            if (coating->get_temperature_rating()) {
                windingLimits.push_back({coating->get_temperature_rating().value(), "temperature rating of the wire coating"});
            }
            // Only a material the coating names: an unnamed one is not assumed (Wire::resolve_coating_insulation_material
            // would take the default enamel).
            if (coating->get_material()) {
                auto insulationMaterial = Wire::resolve_coating_insulation_material(coating.value());
                if (insulationMaterial.get_temperature_class()) {
                    windingLimits.push_back({InsulationCoordinator::temperature_class_to_celsius(insulationMaterial.get_temperature_class().value()),
                                             "thermal class of the coating material (" + insulationMaterial.get_name() + ")"});
                }
            }
        }
        if (windingLimits.empty()) {
            findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::WINDING_TEMPERATURE_LIMIT_NOT_STATED,
                "At " + where + ": the hottest point is " + format_number(hottestTemperature) + " C, and the wire of " +
                windingLabel + " states no temperature limit (" + (coating ? "its coating has no temperature rating and no rated material"
                                                                            : "it has no coating") +
                "), so its temperature is not checked"));
            continue;
        }
        std::vector<std::string> exceeded;
        for (const auto& limit : windingLimits) {
            if (hottestTemperature > limit.temperature) {
                exceeded.push_back("the " + format_number(limit.temperature) + " C " + limit.source);
            }
        }
        if (!exceeded.empty()) {
            std::string limits;
            for (size_t index = 0; index < exceeded.size(); ++index) {
                limits += (index > 0 ? " and " : "") + exceeded[index];
            }
            windingsAboveLimit.push_back(limits + " of " + windingLabel);
        }
    }
    if (!windingsAboveLimit.empty()) {
        std::string message = "At " + where + ": the hottest point, " + format_number(hottestTemperature) + " C, is above ";
        for (size_t index = 0; index < windingsAboveLimit.size(); ++index) {
            if (index > 0) {
                message += (index + 1 == windingsAboveLimit.size()) ? "; and " : "; ";
            }
            message += windingsAboveLimit[index];
        }
        message += ". Lower the losses, improve the cooling, or use a wire rated for a higher temperature";
        findings.push_back(make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::WINDING_TEMPERATURE_ABOVE_LIMIT, message));
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_missing_temperature(const OperatingPoint& operatingPoint, const Outputs& output,
                                                                        size_t operatingPointIndex) {
    std::string where = describe_operating_point(operatingPoint, operatingPointIndex);
    if (!output.get_core_losses()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "analyze_results: the output of the " + describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " has neither a "
            "temperature nor core losses, which record why a point has no thermal operating point");
    }
    // ABT #2075: the reason simulate recorded, not a second solve.
    auto reason = MagneticSimulator::get_no_thermal_operating_point_reason(output.get_core_losses().value());
    if (!reason) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "analyze_results: the output of the " + describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " has no temperature, and its core losses record no reason for "
            "having no thermal operating point: it was simulated in fast mode (or edited after simulate), which publishes "
            "no temperature; analyze_results needs simulate's full output");
    }
    auto finding = make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::NO_THERMAL_OPERATING_POINT,
        "At " + where + ": " + reason.value() + " The losses shown for this operating point are those at the ambient "
        "temperature (" + format_number(operatingPoint.get_conditions().get_ambient_temperature()) + " C), and it has no "
        "temperatures to check. Lower its losses or improve its cooling");
    finding.details = MagneticSimulator::get_no_thermal_operating_point_details(output.get_core_losses().value());
    return {finding};
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_flux_density_past_magnetisation_curve(const Magnetic& magnetic,
                                                                                          const OperatingPoint& operatingPoint,
                                                                                          size_t operatingPointIndex,
                                                                                          std::optional<Topology> topology) {
    std::string where = describe_operating_point(operatingPoint, operatingPointIndex);
    // The magnetizing model as simulate ran it on this point, at its ambient temperature.
    OperatingPoint operatingPointAtAmbient = operatingPoint;
    MagnetizingInductance magnetizingInductanceModel;
    magnetizingInductanceModel.set_topology(topology);
    std::string reason;
    try {
        magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(magnetic, &operatingPointAtAmbient);
    }
    catch (const SaturationException& error) {
        reason = error.message();
    }
    catch (const MagnetisationCurveExhaustedException& error) {
        reason = error.message();
    }
    if (reason.empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "analyze_results: the output of the " + describe_operating_point_for_people(operatingPoint, operatingPointIndex) + " has no core losses, yet its flux density reads on the magnetisation "
            "curve at its ambient temperature: it was edited after simulate, which gives every other point its core losses");
    }
    return {make_finding(operatingPoint, operatingPointIndex, ResultFindingCode::CORE_SATURATES,
        "At " + where + ": the core saturates. " + reason + ". Its magnetizing inductance, flux density, core losses and "
        "temperatures are not calculated for this operating point (its winding losses are those of its currents at the ambient "
        "temperature, " + format_number(operatingPoint.get_conditions().get_ambient_temperature()) + " C). " +
        (magnetic.get_core().get_shape_family() == CoreShapeFamily::T ? "Choose a lower-permeability material" : "Add or widen the gap") +
        ", choose a larger core, or lower the current and the volt-seconds")};
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_lead_collisions(const Magnetic& magnetic) {
    // A copy: judging resolves the coil's bobbin and column frames, and the magnetic is const here.
    OpenMagnetics::Coil coil = magnetic.get_coil();
    // Three significant figures in mm, as every finding's numbers (ABT #2001).
    auto millimetres = [](double metres) {
        return format_significant(metres * 1000, 3);
    };
    std::vector<ResultFinding> findings;
    if (core_lead_exit_refusal(magnetic)) {
        // No lead is laid out, so none crosses a turn; analyze_unmodelled_leads reports why.
        return findings;
    }
    for (const auto& lead : coil.judge_lead_collisions()) {
        const auto worst = std::max_element(lead.collisions.begin(), lead.collisions.end(),
                                            [](const LeadTurnCollision& a, const LeadTurnCollision& b) { return a.overlap < b.overlap; });
        std::string message = "The " + describe_lead_for_people(coil, lead.leadName) +
                              " is drawn across " + describe_turn_for_people(coil, worst->turnName) + ": " +
                              millimetres(worst->distanceOut) + " mm out along the lead, that turn runs at a height of " +
                              millimetres(worst->turnHeight) + " mm and the lead at " + millimetres(worst->leadHeight) +
                              " mm, so their copper overlaps by " + millimetres(worst->overlap) + " mm";
        if (lead.collisions.size() > 1) {
            message += " (the worst of " + std::to_string(lead.collisions.size()) + " turns it crosses)";
        }
        message += ". The lead collides with the winding there: route it another way, or wind the coil again.";
        ResultFinding finding;
        finding.code = ResultFindingCode::LEAD_COLLIDES_WITH_TURNS;
        finding.message = message;
        findings.push_back(finding);
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_unmodelled_leads(const Magnetic& magnetic) {
    // A copy: judging resolves the coil's bobbin and column frames, and the magnetic is const here.
    OpenMagnetics::Coil coil = magnetic.get_coil();
    auto millimetres = [](double metres) {
        return format_significant(metres * 1000, 3);
    };
    std::vector<ResultFinding> findings;
    if (auto refusal = core_lead_exit_refusal(magnetic)) {
        // The leads are judged only where real winding lays them out, as every lead judgement below.
        if (coil.is_real_winding_blocking_applied() && coil.get_turns_description()) {
            ResultFinding finding;
            finding.code = ResultFindingCode::LEAD_ROUTE_NOT_MODELLED;
            finding.message = "The terminal leads of this coil are not laid out: " + refusal.value() +
                              " Its magnetics are computed, but no lead route, lead collision or lead bend is checked.";
            findings.push_back(finding);
        }
        return findings;
    }
    for (const auto& lead : coil.judge_unmodelled_tangent_leads()) {
        std::string message = "The " + describe_lead_for_people(coil, lead.leadName) + " is planned for a " +
                              millimetres(lead.plannedBendRadius) + " mm bend, which does not fit on the " +
                              millimetres(lead.connectionFaceHalfStraight) +
                              " mm straight half of its connection face, so it leaves tangentially off the side face, on a route "
                              "that is not modelled in full: ";
        std::vector<std::string> conditions;
        for (const auto& condition : lead.conditions) {
            switch (condition.condition) {
                case TangentLeadCondition::DRAGBACK_RIDE:
                    conditions.push_back("a dragback lane rides " + millimetres(condition.rideHeight) +
                                         " mm over its connection face, which displaces that face and lengthens the lateral "
                                         "face by as much; the lead is drawn leaving where the unridden lateral face straight ends");
                    break;
                case TangentLeadCondition::LATERAL_COLUMN:
                    conditions.push_back("it is wound on a lateral column, " + millimetres(condition.columnAxisX) +
                                         " mm from the main one; the lead is drawn in that column's own frame with the main "
                                         "column's winding sense, which is not modelled for a lateral column");
                    break;
                case TangentLeadCondition::PIN_RUN:
                    conditions.push_back("it is run to " + (condition.pinName ? "pin '" + condition.pinName.value() + "'" : std::string("its pin")) +
                                         ", from the tangent lead's end on the window border as a level run; the lead's climb "
                                         "is not carried into it");
                    break;
                case TangentLeadCondition::LAYER_CHANGING_REVOLUTION:
                    conditions.push_back("the turn it shortens, from " + describe_turn_for_people(coil, condition.revolutionFrom) +
                                         " to " + describe_turn_for_people(coil, condition.revolutionTo) +
                                         ", changes layer and carries no pitch; the lead is drawn level at that turn's height");
                    break;
                case TangentLeadCondition::SINGLE_REVOLUTION:
                    conditions.push_back("its conductor has a single turn and no pitch; the lead is drawn level at that turn's "
                                         "height, and both leads shorten that one turn");
                    break;
            }
        }
        for (size_t k = 0; k < conditions.size(); ++k) {
            message += (k == 0 ? "" : "; and ") + conditions[k];
        }
        message += ". The coil is drawn as routed; check that lead on the real part.";
        ResultFinding finding;
        finding.code = ResultFindingCode::LEAD_ROUTE_NOT_MODELLED;
        finding.message = message;
        findings.push_back(finding);
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_copper_overlaps(const Magnetic& magnetic) {
    // A copy: judging resolves the coil's bobbin and column frames, and the magnetic is const here.
    OpenMagnetics::Coil coil = magnetic.get_coil();
    auto millimetres = [](double metres) {
        return format_significant(metres * 1000, 3);
    };
    const auto overlaps = coil.judge_copper_overlaps();
    std::vector<ResultFinding> findings;

    // The turn stations, all in one finding.
    std::vector<const CopperOverlap*> turnOverlaps;
    for (const auto& overlap : overlaps) {
        if (overlap.kind == CopperOverlapKind::TURN_TURN) {
            turnOverlaps.push_back(&overlap);
        }
    }
    if (!turnOverlaps.empty()) {
        const auto worst = *std::max_element(turnOverlaps.begin(), turnOverlaps.end(),
                                             [](const CopperOverlap* a, const CopperOverlap* b) { return a->overlap < b->overlap; });
        size_t numberOverlapping = 0;
        const auto turns = coil.get_turns_description().value();   // bound: never range over a temporary
        for (const auto& turn : turns) {
            const bool overlapping = std::any_of(turnOverlaps.begin(), turnOverlaps.end(), [&](const CopperOverlap* overlap) {
                return overlap->first == turn.get_name() || overlap->second == turn.get_name();
            });
            if (overlapping) {
                ++numberOverlapping;
            }
        }
        ResultFinding finding;
        finding.code = ResultFindingCode::TURNS_OVERLAP;
        finding.message = std::to_string(numberOverlapping) + " turns of the coil overlap one another, in " +
                          std::to_string(turnOverlaps.size()) + " place" + (turnOverlaps.size() == 1 ? "" : "s") +
                          "; the worst, " + describe_turn_for_people(coil, worst->first) + " and " +
                          describe_turn_for_people(coil, worst->second) + ", overlap by " + millimetres(worst->overlap) +
                          " mm (coating included). The turns do not fit where they are laid: wind the coil again, or use "
                          "fewer turns, a thinner wire or a core with a larger winding window.";
        findings.push_back(finding);
    }

    // A radial lead across turns: one per lead, with the worst turn it crosses.
    std::vector<std::string> leadOrder;
    std::map<std::string, std::vector<const CopperOverlap*>> byLead;
    for (const auto& overlap : overlaps) {
        if (overlap.kind != CopperOverlapKind::LEAD_TURN || overlap.tangentLead) {
            continue;
        }
        const std::string key = overlap.firstWinding + "\n" + overlap.first;
        if (!byLead.count(key)) {
            leadOrder.push_back(key);
        }
        byLead[key].push_back(&overlap);
    }
    for (const auto& key : leadOrder) {
        const auto& crossings = byLead.at(key);
        const auto worst = *std::max_element(crossings.begin(), crossings.end(),
                                             [](const CopperOverlap* a, const CopperOverlap* b) { return a->overlap < b->overlap; });
        std::string message = "The " + describe_lead_for_people(coil, worst->first) +
                              " is drawn across " + describe_turn_for_people(coil, worst->second) +
                              " in the winding window, where their copper overlaps by " + millimetres(worst->overlap) + " mm";
        if (crossings.size() > 1) {
            message += " (the worst of " + std::to_string(crossings.size()) + " turns it crosses)";
        }
        message += ". The lead collides with the winding there: route it another way, or wind the coil again.";
        ResultFinding finding;
        finding.code = ResultFindingCode::LEAD_COLLIDES_WITH_TURNS;
        finding.message = message;
        findings.push_back(finding);
    }

    for (const auto& overlap : overlaps) {
        if (overlap.kind != CopperOverlapKind::LEAD_LEAD) {
            continue;
        }
        ResultFinding finding;
        finding.code = ResultFindingCode::LEADS_COLLIDE;
        finding.message = "The " + describe_lead_for_people(coil, overlap.first) + " and the " +
                          describe_lead_for_people(coil, overlap.second) +
                          " run through each other, overlapping by " + millimetres(overlap.overlap) +
                          " mm. The two leads collide there: route one of them another way.";
        findings.push_back(finding);
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_lead_exit_clashes(const Magnetic& magnetic) {
    // A copy: judging resolves the coil's bobbin and column frames, and the magnetic is const here.
    OpenMagnetics::Coil coil = magnetic.get_coil();
    std::vector<ResultFinding> findings;
    for (const auto& clash : coil.judge_lead_exit_clashes()) {
        ResultFinding finding;
        finding.code = ResultFindingCode::LEAD_EXIT_CLASHES;
        if (clash.leads.empty()) {
            throw std::logic_error("A lead-exit clash of winding '" + clash.winding + "' names no lead");
        }
        std::string subject;
        for (size_t index = 0; index < clash.leads.size(); ++index) {
            subject += (index == 0 ? "The " : " and the ") + describe_lead_for_people(coil, clash.leads[index]);
        }
        const bool several = clash.leads.size() > 1;
        finding.message = subject + " " + clash.description + ". " + (several ? "The leads are" : "The lead is") +
                          " drawn where the core's lead exit lays " + (several ? "them" : "it") + ", and " +
                          (several ? "collide" : "collides") + " there: wind the coil another way, or choose a core whose "
                          "lead exit has room for " + (several ? "them." : "it.");
        findings.push_back(finding);
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_turns_outside_window(const Magnetic& magnetic) {
    // A copy: judging resolves the coil's bobbin, and the magnetic is const here.
    OpenMagnetics::Coil coil = magnetic.get_coil();
    auto millimetres = [](double metres) {
        return format_significant(metres * 1000, 3);
    };
    auto side = [](TurnOutsideWindow::Side which) {
        switch (which) {
            case TurnOutsideWindow::Side::OUTER: return std::string("radially outward, past the outer side of the window");
            case TurnOutsideWindow::Side::INNER: return std::string("radially inward, past the inner side of the window");
            case TurnOutsideWindow::Side::TOP: return std::string("axially, past the top of the window");
            case TurnOutsideWindow::Side::BOTTOM: return std::string("axially, past the bottom of the window");
        }
        throw std::logic_error("Unknown winding window side");
    };
    const auto outside = coil.judge_turns_outside_window();
    std::vector<std::string> windingOrder;
    std::map<std::string, std::vector<const TurnOutsideWindow*>> byWinding;
    for (const auto& turn : outside) {
        if (!byWinding.count(turn.winding)) {
            windingOrder.push_back(turn.winding);
        }
        byWinding[turn.winding].push_back(&turn);
    }
    std::vector<ResultFinding> findings;
    for (const auto& winding : windingOrder) {
        const auto& turns = byWinding.at(winding);
        const auto worst = *std::max_element(turns.begin(), turns.end(),
                                             [](const TurnOutsideWindow* a, const TurnOutsideWindow* b) { return a->overrun < b->overrun; });
        ResultFinding finding;
        finding.code = ResultFindingCode::TURNS_OUTSIDE_WINDOW;
        finding.message = "Winding '" + winding + "' has " + std::to_string(turns.size()) + " turn" +
                          (turns.size() == 1 ? "" : "s") + " outside its winding window; the worst, " +
                          describe_turn_for_people(coil, worst->turn) + ", reaches " + millimetres(worst->overrun) + " mm " +
                          side(worst->side) + ". These turns do not fit in the window: wind the coil again, or use fewer turns, "
                          "a thinner wire or a core with a larger winding window.";
        findings.push_back(finding);
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_ride_over_core(const Magnetic& magnetic) {
    if (core_lead_exit_refusal(magnetic)) {
        return {};   // its leads are not laid out (analyze_unmodelled_leads reports it)
    }
    // A copy: judging resolves the coil's bobbin, and the magnetic is const here.
    OpenMagnetics::Coil coil = magnetic.get_coil();
    const auto judgement = judge_ride_over_core(coil);
    if (judgement.verdict != RideOverCoreVerdict::MEETS_CORE) {
        return {};
    }
    ResultFinding finding;
    finding.code = ResultFindingCode::TURN_RIDE_MEETS_CORE;
    finding.message = "The turns that pass over a winding's return wire are pushed into the core, so this coil does not fit: use "
                      "fewer turns, a thinner wire or a core with a larger winding window.";
    finding.details = judgement.reason;
    return {finding};
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_winding_bends(const Magnetic& magnetic) {
    // A copy: judging resolves the coil's bobbin and column frames, and the magnetic is const here.
    OpenMagnetics::Coil coil = magnetic.get_coil();
    // A round or flatwise bend below its wire's limit is a layout real winding refuses (ABT #1290).
    // Reaching here with one means the coil was not wound by MKF under these settings; it is refused
    // the same way, never turned into a finding.
    coil.refuse_turns_bent_tighter_than_the_wire_allows();
    const auto judgement = coil.judge_corners_against_wire_flexibility();
    // The leads are judged only when the core gives them a route (analyze_unmodelled_leads reports
    // a core that does not); the turns always are.
    std::vector<WindingLeadsBelowFlexibility> leadJudgement;
    if (!core_lead_exit_refusal(magnetic)) {
        leadJudgement = coil.judge_leads_against_wire_flexibility();
    }

    // Three significant figures in mm, as every finding's numbers (ABT #2001).
    auto millimetres = [](double metres) {
        return format_significant(metres * 1000, 3);
    };
    auto describe = [&](const OpenMagnetics::Wire& wire) {
        std::string description = "rectangular";
        if (wire.get_name()) {
            description += " '" + wire.get_name().value() + "'";
        }
        if (wire.get_standard()) {
            description += ", " + std::string(magic_enum::enum_name(wire.get_standard().value()));
        }
        const double conductingWidth = resolve_dimensional_values(wire.get_conducting_width().value());
        const double conductingHeight = resolve_dimensional_values(wire.get_conducting_height().value());
        return description + ", conducting " + millimetres(conductingWidth) + " x " + millimetres(conductingHeight) + " mm";
    };
    // The limit a bend is held to, and how the mandrel's own centreline radius follows from it:
    // IEC 60851-3 5.1.1 winds the wire on the mandrel, so its centreline sits half the wire's outer
    // width beyond the mandrel's surface.
    auto limit = [&](const WoundCorner& asLaid) {
        return millimetres(asLaid.flexibilityRadius) + " mm its coating was qualified at on the " +
               millimetres(asLaid.mandrelDiameterUsed) + " mm mandrel of IEC 60317-0-2 Table 6";
    };
    auto derivation = [&](const WoundCorner& asLaid, const OpenMagnetics::Wire& wire) {
        const double outerWidth = OpenMagnetics::Wire::calculate_outer_width(wire);
        return "IEC 60851-3 5.1.1 winds the wire on that mandrel: centreline radius mandrel/2 + outer width/2 = " +
               millimetres(0.5 * asLaid.mandrelDiameterUsed) + " + " + millimetres(0.5 * outerWidth) + " = " +
               millimetres(asLaid.flexibilityRadius) + " mm";
    };
    const std::string trailer =
        " Edgewise winding is a forming process of its own and the mandrel is a coating test, not a forming limit, but the "
        "coating's integrity at this bend is outside the IEC qualification: check it with the wire's maker, or use a wider bend.";

    // One finding per winding, in the order the windings are met: its turns first, then its leads.
    std::vector<std::string> windingOrder;
    for (const auto& winding : judgement.windingsBelowFlexibility) {
        if (winding.axis != BendAxis::EDGEWISE) {
            // Unreachable after the refusal above, which throws for every non-edgewise winding here.
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "analyze_winding_bends: winding '" + winding.windingName + "' is bent below its wire's flexibility radius "
                "on a non-edgewise axis, which real winding refuses");
        }
        windingOrder.push_back(winding.windingName);
    }
    for (const auto& winding : leadJudgement) {
        if (std::find(windingOrder.begin(), windingOrder.end(), winding.windingName) == windingOrder.end()) {
            windingOrder.push_back(winding.windingName);
        }
    }

    std::vector<ResultFinding> findings;
    for (const auto& windingName : windingOrder) {
        const auto turns = std::find_if(judgement.windingsBelowFlexibility.begin(), judgement.windingsBelowFlexibility.end(),
                                        [&](const WindingBendBelowFlexibility& winding) { return winding.windingName == windingName; });
        const auto leads = std::find_if(leadJudgement.begin(), leadJudgement.end(),
                                        [&](const WindingLeadsBelowFlexibility& winding) { return winding.windingName == windingName; });
        const bool hasTurns = turns != judgement.windingsBelowFlexibility.end();
        const bool hasLeads = leads != leadJudgement.end() && !leads->leads.empty();
        if (!hasTurns && !hasLeads) {
            throw std::logic_error("analyze_winding_bends: winding '" + windingName + "' was listed with no turn and no lead below its mandrel");
        }
        std::string message;
        if (hasTurns) {
            message += "Winding '" + windingName + "' is bent edgewise to a " + millimetres(turns->bendRadius) +
                       " mm centreline radius, tighter than the " + limit(turns->asLaid) + ".";
        }
        if (hasLeads) {
            const auto describedWireName = hasTurns ? turns->wire.get_name() : leads->leads.front().wire.get_name();
            for (const auto& lead : leads->leads) {
                message += (message.empty() ? "The " : " The ") + describe_lead_for_people(coil, lead.leadName);
                if (lead.wire.get_name() != describedWireName) {
                    message += " (" + describe(lead.wire) + ")";   // a lead conductor of its own
                }
                message += " is planned for edgewise bends of " + millimetres(lead.plannedBendRadius) +
                           " mm centreline radius, tighter than the " + limit(lead.asLaid) + ".";
            }
        }
        const OpenMagnetics::Wire& wire = hasTurns ? turns->wire : leads->leads.front().wire;
        const WoundCorner& asLaid = hasTurns ? turns->asLaid : leads->leads.front().asLaid;
        message += " The wire is " + describe(wire);
        if (hasTurns) {
            message += "; the tightest bend is on " + describe_turn_for_people(coil, turns->turnName) + ", of " +
                       std::to_string(turns->numberTightCorners) + " such turns";
        }
        message += " (" + derivation(asLaid, wire) + ")." + trailer;

        ResultFinding finding;
        finding.code = ResultFindingCode::EDGEWISE_BEND_BELOW_COATING_MANDREL;
        finding.message = message;
        findings.push_back(finding);
    }
    return findings;
}

std::vector<ResultFinding> ResultsAnalyzer::analyze_results(const Mas& mas) {
    const auto& operatingPoints = mas.get_inputs().get_operating_points();
    const auto& outputs = mas.get_outputs();
    if (outputs.size() != operatingPoints.size()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "analyze_results: the MAS has " + std::to_string(operatingPoints.size()) + " operating points and " +
            std::to_string(outputs.size()) + " outputs; it needs one simulated output per operating point");
    }
    std::vector<ResultFinding> findings;
    for (size_t index = 0; index < operatingPoints.size(); ++index) {
        if (!outputs[index].get_core_losses()) {
            // ABT #2052: simulate leaves the core losses (and the temperature) of a point whose flux density lies past
            // the end of the magnetisation curve at ambient unset; there is no flux density or temperature to check.
            for (auto& finding : analyze_flux_density_past_magnetisation_curve(mas.get_magnetic(), operatingPoints[index], index,
                                                                               mas.get_inputs().get_design_requirements().get_topology())) {
                findings.push_back(finding);
            }
            for (auto& finding : analyze_volt_second_balance(operatingPoints[index], index)) {
                findings.push_back(finding);
            }
            continue;
        }
        for (auto& finding : analyze_saturation(mas.get_magnetic(), operatingPoints[index], outputs[index], index,
                                                     mas.get_inputs().get_design_requirements().get_topology())) {
            findings.push_back(finding);
        }
        for (auto& finding : analyze_volt_second_balance(mas.get_magnetic(), operatingPoints[index], outputs[index], index)) {
            findings.push_back(finding);
        }
        if (!outputs[index].get_temperature()) {
            for (auto& finding : analyze_missing_temperature(operatingPoints[index], outputs[index], index)) {
                findings.push_back(finding);
            }
            continue;
        }
        for (auto& finding : analyze_temperature(mas.get_magnetic(), operatingPoints[index], outputs[index], index)) {
            findings.push_back(finding);
        }
    }
    for (auto& finding : analyze_winding_bends(mas.get_magnetic())) {
        findings.push_back(finding);
    }
    for (auto& finding : analyze_lead_collisions(mas.get_magnetic())) {
        findings.push_back(finding);
    }
    for (auto& finding : analyze_unmodelled_leads(mas.get_magnetic())) {
        findings.push_back(finding);
    }
    // A closed core's lead-exit clashes are recorded by the lead-exit plan, which needs no turn outline:
    // they are reported whether or not the outlines below can be judged.
    for (auto& finding : analyze_lead_exit_clashes(mas.get_magnetic())) {
        findings.push_back(finding);
    }
    // The overlap and outside-window judges draw every turn with its outline. When a turn's is unknown
    // (it stores no cross-section and its wire gives none either), neither is judged: ONE finding says
    // so, with the reason, and every other finding stands (ABT #2109).
    OpenMagnetics::Coil coil = mas.get_magnetic().get_coil();
    const auto outlinesUnknown = coil.turn_outlines_unknown_reason();
    if (outlinesUnknown) {
        ResultFinding finding;
        finding.code = ResultFindingCode::TURN_OUTLINES_NOT_EVALUABLE;
        finding.message = "Whether the turns of the coil overlap one another, or lie outside the winding window, cannot be "
                          "checked for this design: the outline of " + outlinesUnknown.value() +
                          ". Overlapping copper and copper outside the window are not reported.";
        findings.push_back(finding);
        return findings;
    }
    for (auto& finding : analyze_copper_overlaps(mas.get_magnetic())) {
        findings.push_back(finding);
    }
    for (auto& finding : analyze_turns_outside_window(mas.get_magnetic())) {
        findings.push_back(finding);
    }
    for (auto& finding : analyze_ride_over_core(mas.get_magnetic())) {
        findings.push_back(finding);
    }
    return findings;
}

} // namespace OpenMagnetics
