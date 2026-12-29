#pragma once
#include "support/NumberFormat.h"
#include "Constants.h"
#include "Models.h"

#include "constructive_models/Core.h"
#include "processors/Inputs.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numbers>
#include <streambuf>
#include <functional>
#include <array>
#include <optional>
#include <vector>
#include "support/Exceptions.h"

using namespace MAS;

namespace OpenMagnetics {

// ABT #113: per-thread memo cache (lazily built from the frozen material
// catalog; per-thread copies are lock-free and semantically transparent).
// Declared here, defined once in CoreLosses.cpp: Apple's linker rejects an inline thread_local
// used from several translation units (duplicate thread-local initialization routine).
extern thread_local std::map<std::string, std::function<double(double)>> lossFactorInterps;
// Frequency span of each material's loss-factor data, keyed like lossFactorInterps.
inline thread_local std::map<std::string, std::pair<double, double>> lossFactorSpans;

// ============================================================================
// Core Losses Models
// ============================================================================

// ABT #1636: an excitation whose waveform is a record of many switching cycles, e.g. a boost PFC or
// Vienna inductor over one line period. The record repeats once per line period, but the flux
// reverses once per switching cycle, thousands of times per record. Every loss model here describes
// one periodic flux loop at one frequency, so such a record is split into its switching cycles (one
// closed minor loop each, at its own frequency 1/T_k and with its own local DC flux), and the envelope
// those cycles ride on (the cycle-averaged flux, at the record's own frequency 1 / duration).
struct SwitchingCyclesRecord {
    std::vector<OperatingPointExcitation> cycles;
    std::vector<double> durations;
    OperatingPointExcitation envelope;
    double envelopePeakToPeak;
};

class CoreLossesModel {
  private:
  protected:
    double _get_frequency_from_core_losses(Core core,
                                           SignalDescriptor magneticFluxDensity,
                                           double temperature,
                                           double coreLosses);
    SignalDescriptor _get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses);

  public:
    std::vector<double> _hysteresisMajorLoopTop;
    std::vector<double> _hysteresisMajorLoopBottom;
    std::vector<double> _hysteresisMajorH;
    std::vector<double> _hysteresisMinorLoopTop;
    std::vector<double> _hysteresisMinorLoopBottom;
    std::vector<double> _hysteresisMinorH;
    SteinmetzCoreLossesMethodRangeDatum _steinmetzDatum;
    bool _steinmetzDatumSet = false;
  protected:
    std::string _modelName = "Unknown";
  public:
    CoreLossesModel() = default;
    virtual ~CoreLossesModel() = default;
    std::string get_model_name() const { return _modelName; }
    // The definition of a record of repeated switching cycles lives with the waveforms (Inputs).
    static constexpr size_t minimumSwitchingCyclesInRecord = Inputs::minimumSwitchingCyclesInRecord;
    // Splits a record of many switching cycles (see SwitchingCyclesRecord); nullopt for a periodic
    // excitation, which the models evaluate as it is.
    static std::optional<SwitchingCyclesRecord> split_into_switching_cycles(const OperatingPointExcitation& excitation);
    // The same split, shared and read-only: it is memoised (CoreLosses.cpp) and MKF's own callers read it in place
    // (nullptr where split_into_switching_cycles gives nullopt).
    static std::shared_ptr<const SwitchingCyclesRecord> split_into_switching_cycles_shared(const OperatingPointExcitation& excitation);
    // The record's losses: the time average of the cycles' losses, sum_k P_k T_k / sum_k T_k, plus the
    // losses of the envelope's own (line-frequency) loop. `evaluate` prices one periodic excitation.
    static CoreLossesOutput combine_switching_cycles(const SwitchingCyclesRecord& record,
                                                     const OperatingPointExcitation& excitation,
                                                     const std::function<CoreLossesOutput(const OperatingPointExcitation&)>& evaluate);
    static double combine_switching_cycles(const SwitchingCyclesRecord& record,
                                           const std::function<double(const OperatingPointExcitation&)>& evaluate);
    // The losses of the envelope's own loop: the cycle-averaged flux, traced once per record (the line
    // period), priced by `evaluate` at the record's frequency 1 / duration through the model's
    // standard coefficient lookup (get_steinmetz_coefficients and its fitted-span check). A material
    // whose loss fit starts above that frequency (e.g. a ferrite fitted from 25 kHz) throws
    // MaterialFrequencyOutOfSpanException naming the material and its span (ABT #1456): the envelope is
    // not extrapolated silently. The opt-in to extrapolate it (with a warning) is the Settings flag
    // allowMaterialDataExtrapolation, which hooks that same span check. The envelope policy lives only in
    // these two functions. nullopt when the envelope does not move (no loop).
    static std::optional<CoreLossesOutput> price_line_envelope(const SwitchingCyclesRecord& record,
                                                               const std::function<CoreLossesOutput(const OperatingPointExcitation&)>& evaluate);
    static std::optional<double> price_line_envelope(const SwitchingCyclesRecord& record,
                                                     const std::function<double(const OperatingPointExcitation&)>& evaluate);

    // Entry points: a record of switching cycles is priced cycle by cycle (ABT #1636); a periodic
    // excitation goes straight to the model's compute_* evaluation.
    CoreLossesOutput get_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature);
    double get_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature);
    double get_core_mass_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature);
    virtual CoreLossesOutput compute_core_losses(const Core& core,
                                             const OperatingPointExcitation& excitation,
                                             double temperature) = 0;
    virtual double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                             const OperatingPointExcitation& excitation,
                                             double temperature) = 0;
    virtual double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                             const OperatingPointExcitation& excitation,
                                             double temperature) = 0;
    virtual double get_frequency_from_core_losses(Core core,
                                                  SignalDescriptor magneticFluxDensity,
                                                  double temperature,
                                                  double coreLosses) = 0;
    virtual SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                                double frequency,
                                                                                double temperature,
                                                                                double coreLosses) = 0;
    static std::shared_ptr<CoreLossesModel> factory(CoreLossesModels modelName);
    static std::shared_ptr<CoreLossesModel> factory(std::map<std::string, std::string> models);
    static std::shared_ptr<CoreLossesModel> factory(json models);
    // Span [lowest minimumFrequency, highest maximumFrequency] over which the material's Steinmetz ranges
    // were fitted. Throws when the material has no Steinmetz method (ABT #1456).
    static std::pair<double, double> get_steinmetz_fitted_span(CoreMaterialDataOrNameUnion material);
    static bool is_frequency_in_steinmetz_span(CoreMaterialDataOrNameUnion material, double frequency);
    // True when the model evaluates the material's fitted Steinmetz ranges (Steinmetz family), and so
    // is bounded by their span. The proprietary closed forms derive from the Steinmetz class but
    // evaluate the maker's own formula with no declared span (ABT #1456).
    static bool evaluates_steinmetz_ranges(const CoreLossesModel* model);
    // The model's validity domain at an excitation: why it does not describe the material there, as the
    // exception its evaluation throws, or nullptr when it does. Only the loss factor declares one: it is
    // small-signal data (ABT #2006). The default cascade runs the first supported model valid at the
    // excitation (CoreLosses::get_core_losses_model).
    virtual std::exception_ptr not_valid_at(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation) const {
        return nullptr;
    }
    static SteinmetzCoreLossesMethodRangeDatum get_steinmetz_coefficients(
        CoreMaterialDataOrNameUnion material,
        double frequency);
    bool is_steinmetz_datum_loaded() { return _steinmetzDatumSet; }
    static CoreLossesMethodData get_method_data(CoreMaterial materialData, std::string method);
    // The core's material with the loss data its maker states for the core's shape (ABT #4248). Makers press the same
    // powder to another density in another shape and fit it apart: MAS keys volumetricLosses by shape family next to
    // "default" ("E", "PQ", "E/ER/U"; the key grammar of InitialPermeability::resolve_modifier). The matching entry's
    // methods are returned as "default", ahead of the "default" methods it does not state. A family no key names reads
    // the family it is built like: ETD, EC, EER and planar ER (round post) "ER", then "E"; EF, EFD and planar E "E"
    // (Alf, 2026-12-29). Else, and for a material with "default" data only, the material as it is, not copied. Every
    // reader of the loss data of a CORE goes through here; a material judged without a core reads "default".
    static const CoreMaterial& resolve_loss_material(const Core& core, std::optional<CoreMaterial>& storage);
    static CoreMaterial resolve_loss_material(const Core& core);
    // Writes resolve_loss_material into a core the caller owns, so that evaluating it many times copies no material.
    static void store_loss_material(Core& core);
    static std::vector<VolumetricLossesPoint> get_volumetric_losses_data(CoreMaterial materialData);
    SteinmetzCoreLossesMethodRangeDatum get_steinmetz_datum() { return _steinmetzDatum; }
    void set_steinmetz_datum(SteinmetzCoreLossesMethodRangeDatum steinmetzDatum) {
        _steinmetzDatumSet = true;
        _steinmetzDatum = steinmetzDatum;
    }

    double get_core_losses_series_resistance(Core core,
                                             double frequency,
                                             double temperature,
                                             double magnetizingInductance);

    bool usesVolumetricLosses(const CoreMaterial& material) {
        if (material.get_volumetric_losses().size() != 0) {
            return true;
        }
        else {
            if (!material.get_mass_losses()) {
                throw std::runtime_error("Material is missing voluemtric and massic losses");
            }
            return false;
        }
    }

    // The coefficients {ct0, ct1, ct2} of a range's temperature factor, each missing one at its schema default
    // (ct0 = 1, ct1 = 0, ct2 = 0). Every reader of ct(T) takes them from here.
    static std::array<double, 3> get_temperature_factor_coefficients(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum) {
        return {steinmetzDatum.get_ct0() ? steinmetzDatum.get_ct0().value() : 1.0,
                steinmetzDatum.get_ct1() ? steinmetzDatum.get_ct1().value() : 0.0,
                steinmetzDatum.get_ct2() ? steinmetzDatum.get_ct2().value() : 0.0};
    }
    // The temperatures (C) where the range's ct(T) is zero, ascending: none, one or two. Between and beyond
    // them ct(T) keeps one sign, so they are where get_temperature_factor starts or stops refusing (ABT #1911).
    static std::vector<double> get_temperature_factor_roots(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum);

    // Steinmetz temperature factor ct(T) = ct2*T^2 - ct1*T + ct0 (ABT #1456). Each missing coefficient takes
    // its schema default (ct0 = 1, ct1 = 0, ct2 = 0; MAS schemas/magnetic/core/material.json), so a range
    // carrying only ct0/ct1 keeps its temperature dependence. A factor <= 0 is not a loss scale: throw.
    static double get_temperature_factor(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum, double temperature) {
        auto [ct0, ct1, ct2] = get_temperature_factor_coefficients(steinmetzDatum);
        double scale = ct2 * pow(temperature, 2) - ct1 * temperature + ct0;
        if (!(scale > 0)) {
            throw CalculationException(ErrorCode::INVALID_LOSS_DATA,
                "The core-loss data of the material is not valid at " + format_significant(temperature) + " C: its Steinmetz "
                "temperature factor there is " + format_significant(scale) + ", and a loss factor must be positive (ct0 = " +
                format_significant(ct0) + ", ct1 = " + format_significant(ct1) + ", ct2 = " + format_significant(ct2) + ", for " +
                (steinmetzDatum.get_minimum_frequency() ? format_quantity(steinmetzDatum.get_minimum_frequency().value(), "Hz") : std::string("any frequency")) +
                " to " + (steinmetzDatum.get_maximum_frequency() ? format_quantity(steinmetzDatum.get_maximum_frequency().value(), "Hz") : std::string("any frequency")) +
                "). Lower the core temperature (fewer losses or better cooling), or choose another material");
        }
        return scale;
    }

    // ABT #1908: the lowest temperature at or above `fromTemperature` at which the range's ct(T)
    // (get_temperature_factor, coefficients and schema defaults alike) is no longer positive, where
    // get_temperature_factor refuses; `fromTemperature` itself when ct is not positive there already; none
    // when ct stays positive above it. A property of the range's fitted coefficients.
    static std::optional<double> get_temperature_factor_data_end(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum, double fromTemperature);

    double get_magnetic_flux_density_from_volumetric_losses(SteinmetzCoreLossesMethodRangeDatum steinmetzDatum, double volumetricLosses, double frequency, double temperature) {
        double k = steinmetzDatum.get_k();
        double alpha = steinmetzDatum.get_alpha();
        double beta = steinmetzDatum.get_beta();
        double temperatureTerm = get_temperature_factor(steinmetzDatum, temperature);
        return pow(volumetricLosses / k / pow(frequency, alpha) / temperatureTerm, 1 / beta);
    }

    static double apply_temperature_coefficients(double volumetricLosses,
                                                 SteinmetzCoreLossesMethodRangeDatum steinmetzDatum,
                                                 double temperature) {
        return volumetricLosses * get_temperature_factor(steinmetzDatum, temperature);
    }

    static std::vector<std::string> get_methods_string(CoreMaterialDataOrNameUnion material) {
        std::vector<std::string> methodsString;
        auto methods = get_methods(material);
        for (auto method : methods) {
            json methodString;
            to_json(methodString, method);
            methodsString.push_back(methodString);
        }
        return methodsString;
    }
    static std::vector<CoreLossesModels> get_methods(CoreMaterialDataOrNameUnion material);

    static std::map<std::string, std::string> get_models_information() {
        std::map<std::string, std::string> information;
        information["Steinmetz"] = R"(Based on "On the law of hysteresis" by Charles Proteus Steinmetz)";
        information["iGSE"] =
            R"(Based on "Accurate Prediction of Ferrite Core Loss with Nonsinusoidal Waveforms Using Only Steinmetz Parameters" by Charles R. Sullivan)";
        information["ciGSE"] =
            R"msg(Based on "Core Loss Prediction under Asymmetric Excitations using Composite Improved Generalized Steinmetz Equation (ciGSE)" by Asier Arruti)msg";
        information["Barg"] =
            R"(Based on "Core Loss Calculation of Symmetric Trapezoidal Magnetic Flux Density Waveform" by Sobhi Barg)";
        information["Roshen"] =
            R"(Based on "Ferrite Core Loss for Power Magnetic Components Design" and "A Practical, Accurate and Very General Core Loss Model for Nonsinusoidal Waveforms" by Waseem Roshen)";
        information["Albach"] =
            R"(Based on "Calculating Core Losses in Transformers for Arbitrary Magnetizing Currents A Comparison of Different Approaches" by Manfred Albach)";
        information["NSE"] =
            R"(Based on "Measurement and Loss Model of Ferrites with Non-sinusoidal Waveforms" by Alex Van den Bossche)";
        information["MSE"] =
            R"(Based on "Calculation of Losses in Ferro- and Ferrimagnetic Materials Based on the Modified Steinmetz Equation" by Jürgen Reinert)";
        return information;
    }
    static std::map<std::string, double> get_models_errors() {
        // This are taken manually from running the tests. Yes, a pain in the ass
        // TODO: Automate it somehow
        std::map<std::string, double> errors;
        errors["Steinmetz"] = 0.39353;
        errors["iGSE"] = 0.358237;
        errors["ciGSE"] = 0.358237;  // Same error as iGSE since it uses same formula
        errors["Barg"] = 0.374326;
        errors["Roshen"] = 0.487881;
        errors["Albach"] = 0.357267;
        errors["NSE"] = 0.358237;
        errors["MSE"] = 0.357267;
        return errors;
    }
    static std::map<std::string, std::string> get_models_external_links() {
        std::map<std::string, std::string> external_links;
        external_links["Steinmetz"] = "https://ieeexplore.ieee.org/document/1457110";
        external_links["iGSE"] = "http://inductor.thayerschool.org/papers/IGSE.pdf";
        external_links["ciGSE"] = "";
        external_links["Barg"] = "https://miun.diva-portal.org/smash/get/diva2:1622559/FULLTEXT01.pdf";
        external_links["Roshen"] = "https://ieeexplore.ieee.org/document/4052433";
        external_links["Albach"] = "https://ieeexplore.ieee.org/iel3/3925/11364/00548774.pdf";
        external_links["NSE"] = "http://web.eecs.utk.edu/~dcostine/ECE482/Spring2015/materials/magnetics/NSE.pdf";
        external_links["MSE"] = "https://www.mikrocontroller.net/attachment/129490/Modified_Steinmetz.pdf";
        return external_links;
    }
    static std::map<std::string, std::string> get_models_internal_links() {
        std::map<std::string, std::string> internal_links;
        internal_links["Steinmetz"] = "";
        internal_links["iGSE"] = "";
        internal_links["ciGSE"] = "";
        internal_links["Barg"] = "";
        internal_links["Roshen"] = "/musings/4_roshen_method_core_losses";
        internal_links["Albach"] = "";
        internal_links["NSE"] = "";
        internal_links["MSE"] = "";
        return internal_links;
    }
};

// Based on On the law of hysteresis by Charles Proteus Steinmetz
// https://sci-hub.st/10.1109/proc.1984.12842
class CoreLossesSteinmetzModel : public CoreLossesModel {
  public:
    CoreLossesSteinmetzModel() { _modelName = "Steinmetz"; }
    CoreLossesOutput compute_core_losses(const Core& core,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses);

    static std::pair<std::vector<SteinmetzCoreLossesMethodRangeDatum>, std::vector<double>> calculate_steinmetz_coefficients(std::vector<VolumetricLossesPoint> volumetricLosses, std::vector<std::pair<double, double>> ranges);
    // The Steinmetz volumetric loss of one range datum, W/m^3: k f^alpha B^beta (beta > 2: k f^alpha B_main^(beta-2) B_ac^2),
    // with the datum's temperature coefficients. compute_core_volumetric_losses evaluates it; the circuit exporters
    // (ABT #2522) call it with B_main = B_ac for a sinusoidal flux.
    static double get_volumetric_losses(const SteinmetzCoreLossesMethodRangeDatum& steinmetzDatum, double frequency,
                                        double mainHarmonicMagneticFluxDensityAcPeak, double magneticFluxDensityAcPeak, double temperature);

    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses);
};

// Based on Accurate Prediction of Ferrite Core Loss with Nonsinusoidal Waveforms Using Only Steinmetz Parameters by
// Charles R. Sullivan http://inductor.thayerschool.org/papers/IGSE.pdf
class CoreLossesIGSEModel : public CoreLossesSteinmetzModel {
  public:
    CoreLossesIGSEModel() { _modelName = "iGSE"; }
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
    double get_ki(SteinmetzCoreLossesMethodRangeDatum steinmetzDatum);
};

// Based on "The Composite Improved Generalized Steinmetz Equation (ciGSE): An Accurate Model
// Combining the Composite Waveform Hypothesis With Classical Approaches" by Asier Arruti et al.
// IEEE Transactions on Power Electronics, vol. 39, no. 1, pp. 1162-1173, Jan. 2024
// DOI: 10.1109/TPEL.2023.3323577
//
// The ciGSE uses the Composite Waveform Hypothesis (CWH) to calculate losses for each segment
// of the waveform separately using an "expanded loss space" - a 5th degree polynomial surface
// fitted to experimental data in log(|dB/dt|) vs log(ΔB) vs log(Pv) coordinates.
//
// Key equations from the paper:
// - Eq. (6): P_AB = D * P_AA + (1-D) * P_BB  (Composite Waveform Hypothesis)
// - Eq. (7): Pv = exp([ln(|dB/dt|)^0 ... ln(|dB/dt|)^n] * P * [ln(ΔB)^0 ... ln(ΔB)^n]^T)
// - Eq. (11): Pv = Σ D_n * ki_n * |dB/dt|^αn * ΔB^(βn-αn)  (ciGSE for triangular waveforms)

// Structure to hold 5th degree polynomial coefficients for expanded loss space
// The polynomial is evaluated as: ln(Pv) = [X^0 X^1 ... X^5] * P * [Y^0 Y^1 ... Y^5]^T
// where X = ln(|dB/dt|), Y = ln(ΔB)
struct ciGSECoefficients {
    std::string materialName;
    double temperature;
    double p[6][6];  // 6x6 matrix for 5th degree polynomial (p_ij where i,j = 0..5)
};

class CoreLossesciGSEModel : public CoreLossesSteinmetzModel {
  private:
    // Cache for loaded coefficients
    static thread_local std::vector<ciGSECoefficients> _coefficientsCache;  // ABT #113: per-thread memo
    static bool _coefficientsLoaded;
    
    // Load coefficients from JSON file
    static void load_coefficients();
    
    // Get the expanded loss space coefficients for a material at a given temperature
    static const ciGSECoefficients* get_expanded_loss_space_coefficients(
        const std::string& materialName, double temperature);
    
    // Evaluate the expanded loss space to get volumetric losses for a segment
    // dBdt: rate of change of magnetic flux density [T/s]
    // deltaB: peak-to-peak flux density [T]
    // Returns: volumetric losses [W/m³]
    static double evaluate_expanded_loss_space(const ciGSECoefficients& coeffs,
                                               double dBdt, double deltaB);
    
  public:
    CoreLossesciGSEModel() { _modelName = "ciGSE"; }
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }

    // Check if ciGSE coefficients are available for a material
    static bool has_cigse_coefficients(const std::string& materialName, double temperature);
};

// Based on Core Loss Calculation of Symmetric Trapezoidal Magnetic Flux Density Waveform by Sobhi Barg
// https://miun.diva-portal.org/smash/get/diva2:1622559/FULLTEXT01.pdf
class CoreLossesBargModel : public CoreLossesSteinmetzModel {
  public:
    CoreLossesBargModel() { _modelName = "Barg"; }
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
};

// Based on Ferrite Core Loss for Power Magnetic Components Design and
// A Practical, Accurate and Very General Core Loss Model for Nonsinusoidal Waveforms by Waseem Roshen
// https://sci-hub.st/10.1109/20.278656
// https://sci-hub.st/10.1109/TPEL.2006.886608
// One period of the DYNAMIC Roshen B-H loop (CoreLossesRoshenModel::get_dynamic_bh_loop, ABT #2202), as time
// waveforms. Its area f * oint H dB is the Roshen total volumetric loss: hysteresis + eddy current + excess.
struct RoshenDynamicBhLoop {
    double frequency;                           // [Hz]
    std::vector<double> time;                   // [s], non-decreasing, from the excitation's t0 to t0 + 1/f
    std::vector<double> magneticFluxDensity;    // [T]
    std::vector<double> magneticFieldStrength;  // [A/m]
    double hysteresisVolumetricLosses;          // [W/m3]
    double eddyCurrentVolumetricLosses;         // [W/m3]
    double excessVolumetricLosses;              // [W/m3]
    double totalVolumetricLosses;               // [W/m3]
    double magneticFluxDensityDcBias;           // [T], the loop's centre B_dc (0 for an unbiased excitation)
    double magneticFieldStrengthDcBias;         // [A/m], the loop's centre H_dc on the Roshen mean curve
    double hysteresisDcBiasFactor;              // F = mu_i / mu_rev(B_dc) that widens the static loop (1 unbiased)
};

// The static MAJOR loop of the Roshen model (the branches get_bh_loop shifts into its minor loops), on its field strength
// grid from -Hs to Hs in steps of roshenMagneticFieldStrengthStep: the descending (upper) and ascending (lower) branch's
// B at every H. Drawn behind an operating loop (Painter::paint_bh_loop).
struct RoshenMajorBhLoop {
    std::vector<double> magneticFieldStrength;     // [A/m]
    std::vector<double> upperMagneticFluxDensity;  // [T], the descending branch
    std::vector<double> lowerMagneticFluxDensity;  // [T], the ascending branch
};

// The DC operating point of the Roshen-Esguerra bias law (ABT #1737), for the PLOTTING of a biased dynamic loop.
// Roshen's major loop H = a1 B / (1 - b1 B) -+ Hc is Esguerra's loop (M. Esguerra, "DC-bias specifications of gapped
// ferrites", Power Electronics Technology, Oct. 2003, Eq. 3) with squareness a = 1, mu_c = 1 / (mu0 a1) and
// Bs = 1 / b1. With x = b1 |B_dc| and r = mu0 mu_i(T) a1:
//     H_dc = sign(B_dc) a1 |B_dc| / (1 - x)                           (mean curve, Esguerra Eq. 5)
//     F = mu_i / mu_rev(B_dc) = r / (1 - x)^2 + (1 - r) / (1 - x^2)    (Esguerra Eq. 4 with a0 Bs = 1)
// and the hysteresis energy at a fixed swing scales as 1 / mu_rev (Snelling, Soft Ferrites, 1969), so the biased loop
// is F times wider.
struct RoshenDcBiasPoint {
    double magneticFieldStrength;  // H_dc of the major-loop fit's mean curve [A/m]; NOT the loop's H_dc, which is
                                   // the core's load-line H at the DC point (ABT #2227: this one is ~1/3 of it for 3C90)
    double hysteresisFactor;       // F, 1 at B_dc = 0
};

class Magnetic;

class CoreLossesRoshenModel : public CoreLossesModel {
  public:
    CoreLossesRoshenModel() { _modelName = "Roshen"; }
    CoreLossesOutput compute_core_losses(const Core& core,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }

    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
    std::pair<std::vector<double>, std::vector<double>> get_bh_loop(std::map<std::string, double> parameters, OperatingPointExcitation excitation);
    // The DYNAMIC B-H loop over one period of the excitation (ABT #2202). The field is the static Roshen loop
    // (get_bh_loop's branches: rising B on the lower branch, falling B on the upper one) plus the fields that
    // dissipate Roshen's own eddy-current and excess terms, from the same parameters:
    //     H = H_static(B, branch) + (k_eddy / rho) * dB/dt + sqrt(alpha*N0 / rho) * sign(dB/dt) * |dB/dt|^(1/2)
    // so that f * oint H dB = hysteresis + get_eddy_current_losses_density + get_excess_eddy_current_losses_density by
    // construction (both integrate over the same flux density segments). At a sample where dB/dt jumps, the sample
    // is repeated at the same time with the field on either side (a step in H at constant B, no area).
    // A DC-biased flux density (B_dc = the waveform's centre) gives a loop centred at (B_dc, H_dc) whose static field
    // is F times the unbiased one (get_dc_bias_point): H = H_dc + F * H_static(B - B_dc) + H_eddy + H_excess, and the
    // loop reports its own hysteresis F * P_h(AC peak), so f * oint H dB is its totalVolumetricLosses.
    // PLOTTING MODEL: under a bias that area is NOT what compute_core_losses returns (Roshen there ignores the bias
    // and the DC-bias factor, CoreLosses::calculate_dc_bias_factor, scales it instead); ABT #1737 tracks bringing the law into the loss and inductance paths.
    // Unbiased, the loop and its losses are exactly the Roshen model's.
    // Throws when the excitation has no flux density, spans more than one period, or has more than one maximum and
    // one minimum per period (the Roshen hysteresis term prices one loop, no minor loops), when a bias reaches
    // Roshen's saturation asymptote (b1 |B_dc| >= 1), and whenever the material lacks the loop's inputs.
    // Under a bias the loop's H_dc is the given magneticFieldStrengthDcBias [A/m], the core's load-line H at the DC
    // point (Ampere's sum N I_dc / l_e without a gap, ABT #2227); a biased flux density without it throws. Unbiased,
    // it is not used.
    RoshenDynamicBhLoop get_dynamic_bh_loop(const Core& core, const OperatingPointExcitation& excitation, double temperature,
                                            std::optional<double> magneticFieldStrengthDcBias = std::nullopt);
    // The same loop for a magnetic under the operating point's first excitation: its flux density is the excitation's
    // own, else MagnetizingInductance derives it from the voltage or current on the magnetic. H_dc is the core's own
    // load-line H at the DC point, sum_k N_k I_dc,k = H l_e + B(H) A_e R_gap over every winding's current, the same
    // solve MagnetizingInductance makes for B_dc; Ampere's N I_dc / l_e without a gap (ABT #2227). Throws, instead of
    // drawing an unbiased loop for a biased excitation, when a winding current's DC cannot reach the flux density:
    // its processed offset is not in the waveform its label draws (an unknown label, such as the pre-1.0 spelling
    // "Triangular", parses as bipolarRectangular, which carries no offset), or the operating point excites fewer
    // windings than the coil has while a current carries DC (MKF then reads the coil as a transformer whose DC is
    // load current; give every winding's excitation, an open one with zero current).
    RoshenDynamicBhLoop get_dynamic_bh_loop(const Magnetic& magnetic, OperatingPoint operatingPoint, double temperature);
    // The Roshen-Esguerra DC operating point at flux density bias B_dc [T] and `temperature` [C] (see
    // RoshenDcBiasPoint). Hc, Br, Bsat, Hsat as get_hysteresis_parameters resolves them; mu_i(T) unbiased from
    // InitialPermeability. Throws when b1 |B_dc| >= 1.
    static RoshenDcBiasPoint get_dc_bias_point(const CoreMaterial& coreMaterial, double temperature, double magneticFluxDensityDcBias);
    // The material's static major loop at `temperature` (see RoshenMajorBhLoop), from the parameters
    // get_hysteresis_parameters resolves. Throws when the material lacks them.
    static RoshenMajorBhLoop get_major_bh_loop(const CoreMaterial& coreMaterial, double temperature);
    double get_hysteresis_losses_density(std::map<std::string, double> parameters, OperatingPointExcitation excitation);
    // The hysteresis loss of a material (ABT #2272). With a measured amplitude permeability curve mu_a(B) in MAS
    // (permeability.amplitude), from that curve: the area of the Rayleigh loop through its tip (B, H = B / (mu0 mu_a)),
    //     W = 4/3 B^2 / (mu0 mu_a) (1 - mu(0) / mu_a),
    // up to the curve's peak, and past it, where mu_a falls because the material saturates, the power law through W at
    // the peak and the area of the full loop, 4 Hc Bs, at saturation. Below the curve's first point the material's
    // hysteresis constant eta_B (hysteresisMaterialConstant, 25 C) sets how mu_a leaves mu(0). Without a curve, the area of the major loop's branches
    // shifted to the B peak (the function above), which overshoots small loops of some grades (3C94: 4.6x measured).
    double get_hysteresis_losses_density(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature);
    // The energy per cycle W [J/m3] of that curve at a B peak; none when the material has no such curve.
    static std::optional<double> get_measured_hysteresis_energy_density(const CoreMaterial& coreMaterial, double magneticFluxDensityPeak,
                                                                        double temperature);
    // The dynamic loss beyond the classical eddy currents of a material with a measured mu''(f): its small-signal loss,
    // sum over the harmonics of pi f_n B_n^2 x(f_n) / mu0, with x the loss factor mu'' / |mu|^2 above its floor
    // (ABT #2272). The floor, the table's lowest value below the relaxation, is a loss per cycle that does not depend on the frequency:
    // static hysteresis, which the hysteresis term already holds. None when MAS has no mu''(f): then the material's
    // fitted excess coefficient, if any, is that loss.
    static std::optional<double> get_small_signal_losses_density(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation);
    static bool has_small_signal_losses(const CoreMaterial& coreMaterial);
    // x at each frequency, for a material with a measured mu''(f).
    static std::vector<double> get_dynamic_loss_factors(const CoreMaterial& coreMaterial, const std::vector<double>& frequencies);
    struct LossesDensities {
        double hysteresis;     // [W/m3]
        double eddyCurrent;    // [W/m3], classical, over the core's section
        double excess;         // [W/m3], every other dynamic loss
    };
    LossesDensities get_losses_densities(const Core& core, const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation,
                                         double temperature);
    double get_eddy_current_losses_density(Core core, OperatingPointExcitation excitation, double resistivity);
    double get_excess_eddy_current_losses_density(OperatingPointExcitation excitation,
                                                  double resistivity,
                                                  double alphaTimesN0);
    std::map<std::string, double> get_roshen_parameters(Core core,
                                                        OperatingPointExcitation excitation,
                                                        double temperature);
    // The major-loop parameters get_hysteresis_losses_density reads (coercive force, remanence,
    // saturation flux density and field strength) at `temperature`. Coercive force and remanence come from
    // resolve_core_material_coercive_force / _remanence (ABT #1951): the material's own value, else a flagged
    // class estimate, else they throw. Read raw, a missing one was NaN and the hysteresis loss silently zero
    // (ABT #2014).
    static std::map<std::string, double> get_hysteresis_parameters(const CoreMaterial& coreMaterial, double temperature);
};

// Based on Calculating Core Losses in Transformers for Arbitrary Magnetizing Currents A Comparison of Different
// Approaches by Manfred Albach https://sci-hub.st/10.1109/PESC.1996.548774
class CoreLossesAlbachModel : public CoreLossesSteinmetzModel {
  public:
    CoreLossesAlbachModel() { _modelName = "Albach"; }
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
};

// Based on Measurement and Loss Model of Ferrites with Non-sinusoidal Waveforms by Alex Van den Bossche
// http://web.eecs.utk.edu/~dcostine/ECE482/Spring2015/materials/magnetics/NSE.pdf
class CoreLossesNSEModel : public CoreLossesSteinmetzModel {
  public:
    CoreLossesNSEModel() { _modelName = "NSE"; }
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
    double get_kn(SteinmetzCoreLossesMethodRangeDatum steinmetzDatum);
};

// Based on Calculation of Losses in Ferro- and Ferrimagnetic Materials Based on the Modified Steinmetz Equation by
// Jürgen Reinert https://sci-hub.st/10.1109/28.936396
class CoreLossesMSEModel : public CoreLossesSteinmetzModel {
  public:
    CoreLossesMSEModel() { _modelName = "MSE"; }
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
};

// NOTE: the un-instantiable CoreLossesGSEModel declaration (its get_core_volumetric_losses
// was never defined anywhere, and no factory created it) was removed in the July 2026
// health pass; recover from git history if a GSE model is ever implemented.

// A vendor loss formula evaluated at one frequency and flux (ABT #2522), W/m^3. `total` is what
// CoreLossesProprietaryModel returns. Where the formula separates a term that scales exactly with f^2 B^2 (the eddy
// current loss: Micrometals d f^2 B^2, POCO 1000 c (10 B f / 1000)^2), `eddy` is that term and `hysteresis` the rest;
// a formula with one flux exponent (Magnetics a B^b f^c, TDG) separates nothing and leaves both empty.
struct ProprietaryVolumetricLossesParts {
    VolumetricCoreLossesMethodType method;
    double total = 0;
    std::optional<double> hysteresis;
    std::optional<double> eddy;
};

// Based on the formula provided by the manufacturer
class CoreLossesProprietaryModel : public CoreLossesSteinmetzModel {
  public:
    CoreLossesProprietaryModel() { _modelName = "Proprietary"; }
    // The material's vendor formula (get_proprietary_volumetric_method) at `frequency`, its parts where it separates
    // them. B_main is the main harmonic's AC peak, B_ac the waveform's (equal for a sinusoid); both in T.
    static ProprietaryVolumetricLossesParts get_volumetric_losses_parts(const CoreMaterial& coreMaterial, double frequency,
                                                                       double mainHarmonicMagneticFluxDensityAcPeak, double magneticFluxDensityAcPeak);
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          [[maybe_unused]]double temperature,
                                          double coreLosses);
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
    static std::map<std::string, std::string> get_core_volumetric_losses_equations(CoreMaterial coreMaterial);
    static std::map<std::string, std::string> get_core_volumetric_losses_equations(CoreLossesMethodData coreLossesMethodData);

};

// Based on the formula provided by the manufacturer
class CoreLossesLossFactorModel : public CoreLossesModel {
  public:
    CoreLossesLossFactorModel() { _modelName = "Loss Factor"; }
    CoreLossesOutput compute_core_losses(const Core& core,
                                     const OperatingPointExcitation& excitation,
                                     double temperature);
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature) {
        // REFERENCE INDUCTANCE: the loss-factor formula needs the real
        // magnetizing inductance for ABSOLUTE losses (use the 4-argument
        // overload). With L = 1 H the returned number is only meaningful for
        // RELATIVE comparisons between materials at the same excitation (the
        // cross-referencer use case) — never treat it as physical W/m^3.
        return compute_core_volumetric_losses(coreMaterial, excitation, temperature, 1);
    }
    double compute_core_mass_losses(const CoreMaterial& coreMaterial,
                                      const OperatingPointExcitation& excitation,
                                      double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }

    double get_core_losses_series_resistance(CoreMaterial coreMaterial,
                                             double frequency,
                                             double temperature,
                                             double magnetizingInductance);

    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial,
                                     const OperatingPointExcitation& excitation,
                                     double temperature,
                                     double magnetizingInductance);
    // Above lossFactorMaximumMagneticFluxDensity of AC amplitude: LossFactorAboveSmallSignalFluxException.
    std::exception_ptr not_valid_at(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation) const override;

    double get_frequency_from_core_losses(Core core,
                                          SignalDescriptor magneticFluxDensity,
                                          double temperature,
                                          double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }

    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core,
                                                                        double frequency,
                                                                        double temperature,
                                                                        double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }

    static double calculate_magnetizing_inductance_from_excitation(Core core, OperatingPointExcitation excitation, double temperature);
    // The material's tan(delta)/mu_i at `frequency`, interpolated over its loss-factor points (the endpoint
    // value outside their band, ABT #118).
    static double get_loss_factor(const CoreMaterial& coreMaterial, double frequency);

};

// ABT #2006: the loss factor beyond small signal. tan(delta)/mu_i is measured at B <= 0.25 mT, where the
// hysteresis loss is negligible, so it gives the linear (eddy-current and residual) loss, which scales with B^2
// at any flux: per flux harmonic k, P_v = pi f_k B_k^2 (tan(delta)/mu_i)(f_k) / mu_0. The hysteresis loss
// it leaves out grows faster with the flux; it is added from the material's own major loop (coercive force,
// remanence, saturation) through the Roshen hysteresis loop. Needs loss-factor points; the loop's coercive
// force and remanence are the material's own or its class's estimate (ABT #1951). Checked against the Steinmetz fits of 82 MAS ferrites that also carry complex permeability
// (2026-10-23): model/Steinmetz median 1.16 at 5 mT, 1.02 at 20 mT, 1.25 at 100 mT; 45-67% within x2.
class CoreLossesLossFactorHysteresisModel : public CoreLossesModel {
  public:
    CoreLossesLossFactorHysteresisModel() { _modelName = "Loss Factor + Hysteresis"; }
    CoreLossesOutput compute_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature);
    double compute_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature);
    double compute_core_mass_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature) {
        throw std::runtime_error("Mass losses is only valid for Proprietary models from Magnetec");
    }
    // The two terms, W/m^3.
    double get_linear_losses_density(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation);
    double get_hysteresis_losses_density(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature);

    double get_frequency_from_core_losses(Core core, SignalDescriptor magneticFluxDensity, double temperature, double coreLosses) {
        return _get_frequency_from_core_losses(core, magneticFluxDensity, temperature, coreLosses);
    }
    SignalDescriptor get_magnetic_flux_density_from_core_losses(Core core, double frequency, double temperature, double coreLosses) {
        return _get_magnetic_flux_density_from_core_losses(core, frequency, temperature, coreLosses);
    }
};

// Where a DC-bias core-loss factor came from (CoreLosses::calculate_dc_bias_factor; ABT #2208/#2467).
enum class CoreLossesDcBiasFactorSource {
    DISABLED,            // Settings::coreLossesDcBiasEnabled is off: 1 for every material
    UNBIASED,            // the excitation carries no DC flux density: 1
    REVERSIBLE,          // the material's MAS permeability.reversible mu(H_dc) curve
    INCREMENTAL,         // the material's MAS permeability.incremental mu(H_dc) curve
    MAKER_ESTIMATE,      // a MnZn ferrite without a curve, made by a maker with curves: that maker's law (ESTIMATE)
    UNIVERSAL_ESTIMATE,  // a MnZn ferrite without a curve, from any other maker: the universal law (ESTIMATE)
    NOT_COVERED          // a NiZn or MgZn ferrite without a curve, or a material that is not a ferrite: 1 (bias ignored)
};

// The DC-bias core-loss factor F = mu(0)/mu(H_dc) multiplying the whole core loss, and its provenance.
struct CoreLossesDcBiasFactor {
    double value;                        // the factor applied: unboundedValue held to [1, 10]
    double unboundedValue;               // mu(0)/mu(H_dc) before that bound
    CoreLossesDcBiasFactorSource source;
    double magneticFluxDensityDcBias = 0;              // |B_dc| of the excitation, T
    std::optional<double> magneticFieldDcBias;         // H_dc the curve was read at, A/m (curve sources only)
    std::optional<double> saturationFluxDensityRatio;  // b = |B_dc| / B_sat(T) (estimate sources only)
    // Human-readable: the curve and how it was read, the law and its constants, or why the bias is ignored.
    std::string method;
    bool is_estimated() const {
        return source == CoreLossesDcBiasFactorSource::MAKER_ESTIMATE || source == CoreLossesDcBiasFactorSource::UNIVERSAL_ESTIMATE;
    }
    bool is_bounded() const { return value != unboundedValue; }
};

class CoreLosses {
    private:
        // The default preference cascade: the first of these the material supports is run.
        std::vector<std::pair<CoreLossesModels, std::shared_ptr<CoreLossesModel>>> _coreLossesModels;
        // An explicitly requested model (ABT #1497): when present it is the only model run, and a
        // material that cannot run it throws RequestedCoreLossesModelNotAvailableException.
        std::optional<std::pair<CoreLossesModels, std::shared_ptr<CoreLossesModel>>> _requestedCoreLossesModel;
    public:

    CoreLosses() {
        for (auto modelName : settings.get_core_losses_model_names()) {
            _coreLossesModels.push_back(std::pair<CoreLossesModels, std::shared_ptr<CoreLossesModel>>{modelName, CoreLossesModel::factory(modelName)});
        }
        auto requestedModel = settings.get_core_losses_requested_model();
        if (requestedModel) {
            _requestedCoreLossesModel = std::pair<CoreLossesModels, std::shared_ptr<CoreLossesModel>>{requestedModel.value(), CoreLossesModel::factory(requestedModel.value())};
        }
    }
    virtual ~CoreLosses() = default;

    // Default preference: `model` heads the cascade and a material without it is evaluated with the
    // next model it supports (reported in CoreLossesOutput.method_used). Withdraws any explicit request.
    void set_core_losses_model_name(CoreLossesModels model) {
        settings.set_core_losses_preferred_model_name(model);
        _requestedCoreLossesModel = std::nullopt;
        _coreLossesModels.clear();
        for (auto modelName : settings.get_core_losses_model_names()) {
            _coreLossesModels.push_back(std::pair<CoreLossesModels, std::shared_ptr<CoreLossesModel>>{modelName, CoreLossesModel::factory(modelName)});
        }
    }

    // Explicit request (ABT #1497): exactly `model` is run; a material that cannot be evaluated with
    // it throws RequestedCoreLossesModelNotAvailableException naming the model, the material and why.
    // Like the preference, it is stored in the Settings so the advisers' filters judge the same model.
    void set_core_losses_requested_model_name(CoreLossesModels model) {
        settings.set_core_losses_requested_model(model);
        _requestedCoreLossesModel = std::pair<CoreLossesModels, std::shared_ptr<CoreLossesModel>>{model, CoreLossesModel::factory(model)};
    }
    // The preference cascade, in order.
    std::vector<CoreLossesModels> get_core_losses_model_names() const {
        std::vector<CoreLossesModels> names;
        for (const auto& [name, model] : _coreLossesModels) {
            names.push_back(name);
        }
        return names;
    }
    std::optional<CoreLossesModels> get_core_losses_requested_model_name() const {
        if (!_requestedCoreLossesModel) {
            return std::nullopt;
        }
        return _requestedCoreLossesModel->first;
    }

    // Throws RequestedCoreLossesModelNotAvailableException when `model` is not among the models
    // `material`'s data supports (CoreLossesModel::get_methods).
    static void throw_if_requested_model_not_available(CoreLossesModels model, const CoreMaterial& material);
    // Whether an explicit request for `model` can run on a material whose data supports
    // `availableMethodsForMaterial` (CoreLossesModel::get_methods, plus NSE on Steinmetz data).
    static bool can_run_requested_model(CoreLossesModels model, const std::vector<CoreLossesModels>& availableMethodsForMaterial);

    CoreLossesOutput calculate_core_losses(Core core, OperatingPointExcitation excitation, double temperature);
    // ABT #1908: the lowest temperature at or above `fromTemperature` at which a Steinmetz range that
    // calculate_core_losses(core, excitation, .) evaluates has its ct(T) no longer positive
    // (CoreLossesModel::get_temperature_factor_data_end): the ranges of the core's material(s) that the
    // model this object runs on each of them reads, at the switching frequency of each loop it prices (a
    // record of switching cycles: each cycle, and its line envelope when it moves). None when no
    // evaluated range runs out of positive ct above `fromTemperature`, or when the model reads no Steinmetz
    // range (loss factor, Roshen, proprietary, ...). A semi-shielded drum's shell material is not included.
    // Throws what calculate_core_losses throws for a material or frequency it cannot price.
    std::optional<double> get_temperature_factor_data_end(Core core, const OperatingPointExcitation& excitation, double fromTemperature);

    // ABT #362: semi-shielded drums cross TWO materials (ferrite drum + magnetic-epoxy shell),
    // so pricing the drum's loss density over the whole effective volume — shell included —
    // overcounts. This splits the circuit per material, each priced over ITS OWN volume at ITS
    // OWN flux density. Routed automatically from calculate_core_losses for DRUM_SEMISHIELDED.
    CoreLossesOutput calculate_semishielded_core_losses(Core core, OperatingPointExcitation excitation, double temperature);
    // ABT #1002: a moulded body pressed from more than one powder. Each region (post, cover,
    // base) is priced with ITS grade over ITS volume at ITS flux density; a region declared "air"
    // dissipates nothing, and a grade with no published loss model is disclosed in the method
    // name rather than silently priced at zero. Routed automatically from calculate_core_losses
    // for MOLDED cores whose material list resolves to more than one region.
    CoreLossesOutput calculate_molded_core_losses(Core core, OperatingPointExcitation excitation, double temperature);
    // The model for a library material, looked up by name.
    std::shared_ptr<CoreLossesModel> get_core_losses_model(std::string materialName);
    // The model for `material`'s own loss data (its methods, CoreLossesModel::get_methods), whatever its
    // name: a user's material or a renamed copy is not looked up in the library (ABT #1911).
    std::shared_ptr<CoreLossesModel> get_core_losses_model(const CoreMaterial& material);
    // The model run at `excitation`: as above, but the default cascade passes over a supported model that
    // is not valid there (CoreLossesModel::not_valid_at) to the next one. When none is valid, the first
    // supported model is returned, and its evaluation throws why (or, with allowMaterialDataExtrapolation,
    // evaluates with a WARNING). An explicitly requested model is never passed over (ABT #2006).
    std::shared_ptr<CoreLossesModel> get_core_losses_model(const CoreMaterial& material, const OperatingPointExcitation& excitation);
    double get_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature);
    double get_core_losses_series_resistance(Core core, double frequency, double temperature, double magnetizingInductance);

    // The DC-bias core-loss factor F = mu(0)/mu(H_dc) (n = 1) that calculate_core_losses and
    // get_core_volumetric_losses multiply the WHOLE loss of every model by (Alf, 2026-11-21, ABT #2208/#2467).
    // 1 when Settings::coreLossesDcBiasEnabled is off or the excitation is unbiased. Otherwise, first that applies:
    //  1. the material's MAS permeability.reversible points that carry magneticFieldDcBias;
    //  2. else its permeability.incremental ones;
    //     read at H_dc, the field strength of |B_dc| on the material's magnetisation curve: the point of the DC
    //     load line MagnetizingInductance solves (ABT #2227) for the flux density it hands to the core losses.
    //     mu(H) is interpolated log-linearly in H; mu(0) is the curve's value at its lowest tabulated H (0 where
    //     tabulated), held below it; an H_dc above the curve's last point THROWS (no extrapolation). Curves at
    //     several temperatures are interpolated linearly in T; outside their span the nearest one is used.
    //  3. else, a MnZn ferrite: an ESTIMATE mu/mu(0) = 1/(1 + (b/b0)^c)^k with b = |B_dc|/B_sat(T), fitted on the
    //     manufacturers' own curves: its maker's law (TDK, Ferroxcube, Magnetics, DMEGC, Fair-Rite) or the
    //     universal one; logged once per material as a WARNING. B_sat(T) missing throws;
    //  4. else (a NiZn or MgZn ferrite without a curve, or not a ferrite): 1, the bias ignored.
    // A ferrite without materialComposition throws. The factor is held to [1, 10] (value; unboundedValue keeps
    // the ratio).
    static CoreLossesDcBiasFactor calculate_dc_bias_factor(const CoreMaterial& material, const OperatingPointExcitation& excitation, double temperature);

  private:
    // The first model of the cascade (or the requested one) among `availableMethodsForMaterial`;
    // throws when none can run.
    std::shared_ptr<CoreLossesModel> select_core_losses_model(const std::string& materialName, const std::vector<CoreLossesModels>& availableMethodsForMaterial);
    // ABT #1636: calculate_core_losses / get_core_volumetric_losses split a record of switching
    // cycles once; each cycle and the envelope are then one periodic loop, priced by these without
    // being split again (the models' compute_* evaluations, then the DC-bias correction).
    CoreLossesOutput calculate_periodic_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature);
    double get_periodic_core_volumetric_losses(const CoreMaterial& coreMaterial, const OperatingPointExcitation& excitation, double temperature);
    // Settings coreLossesFluxDensityDistribution DISTRIBUTED: the core's flux density map (CoreMagneticFluxDensity) spreads
    // the excitation's B(t) (read over MagnetizingInductance::get_flux_density_reference_area) over the core, and every
    // cell's own B(t) is priced by get_periodic_core_volumetric_losses over the cell's volume. Throws for a core the map
    // does not cover and for an excitation without a sampled flux density waveform.
    CoreLossesOutput calculate_distributed_core_losses(const Core& core, const OperatingPointExcitation& excitation, double temperature);
};

} // namespace OpenMagnetics