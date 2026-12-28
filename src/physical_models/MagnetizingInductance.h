#pragma once
#include "Constants.h"
#include "Defaults.h"
#include "support/Utils.h"

#include "constructive_models/Core.h"
#include "processors/Inputs.h"
#include "constructive_models/Magnetic.h"
#include <MAS.hpp>
#include "constructive_models/Coil.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numbers>
#include <streambuf>
#include <vector>

using namespace MAS;

namespace OpenMagnetics {

// The DC point the DC-bias fixed point of MagnetizingInductance converged on (ABT #1855): the bias field
// strength it read the material's permeability at, with the temperature and frequency of that reading.
// ResultsAnalyzer::check_saturation asks the material's permeability model there whether it has collapsed
// to the vacuum's (Alf, 2026-10-14: the second saturation criterion, main's old throw condition).
// When the model read B on the magnetisation curve sample by sample (a unipolar DCM magnetizing current, ABT
// #1942), its B peak sits on the curve and rises only on the vacuum slope past the knee, so B_sat alone does not
// see a core driven past it: the point then also carries the peak field strength the curve gave, which
// check_saturation holds against the material's H_sat (Alf, 2026-10-18). Empty on every other path.
struct DcBiasPoint {
    double magneticFieldDcBias;
    double temperature;
    double frequency;
    std::optional<double> peakMagneticFieldStrength;
    // The DC solve found no operating point: its bracket closed on a jump of the biased permeability (a DC-bias
    // table that ends in the step to the saturated mu_r = 1), not on a root, and the model took the saturated
    // mu_r = 1. The bias above is the one at mu_r = 1, which need not lie past the knee; check_saturation flags
    // the point saturated on this mark (Alf, 2026-10-24).
    bool noDcOperatingPoint = false;
};

// The target a turns solve meets, for calculate_number_turns_from_gapping_and_inductance's
// TurnsTarget overload. Each names one bound of the magnetizing inductance requirement, which must be
// present in it (the solve throws when it is not), and the turn count that meets it at every operating point:
//  - AT_LEAST_MINIMUM: the SMALLEST count whose inductance is at or above the minimum;
//  - NEAREST_NOMINAL: the count whose inductance is nearest the nominal (with several operating
//    points, whose largest deviation over them is smallest);
//  - AT_MOST_MAXIMUM: the LARGEST count whose inductance is at or below the maximum.
// The DimensionalValues overload is the solve without it: the requirement resolved at the preferred
// value (resolve_dimensional_values, which falls back to another bound), and a nominal-preferred
// target answered with the nearest count even when that bound is the requirement's minimum.
enum class TurnsTarget : int {
    AT_LEAST_MINIMUM,
    NEAREST_NOMINAL,
    AT_MOST_MAXIMUM
};

// The turns calculate_number_turns_for_targets solves for every bound the requirement carries; a
// bound the requirement does not carry is empty.
struct TurnsForTargets {
    std::optional<int> atLeastMinimum;
    std::optional<int> nearestNominal;
    std::optional<int> atMostMaximum;
};

class MagnetizingInductance {
  private:
    std::map<std::string, std::string> _models;
    // Set by every calculate_inductance_and_magnetic_flux_density(Core, Coil, ...): the DC point of its
    // last evaluation of the DC-bias fixed point, empty when that calculation did not run one (no
    // operating point, or a branch that models its bias otherwise: drums, moulded bodies, rods, open cores).
    std::optional<DcBiasPoint> _lastDcBiasPoint;
    // The design's topology (designRequirements.topology). A multi-winding differential-mode
    // choke and a common-mode choke both carry matching currents on every winding, so the
    // operating point alone cannot tell them apart; the topology decides which magnetizing
    // current drives the core.
    std::optional<Topology> _topology;
    // The design's turns ratios (designRequirements.turnsRatios, resolved: magnetizing_model_turns_ratios). A coil
    // with fewer windings than the circuit (the core adviser's one-winding stand-in) has no turns for the windings it
    // lacks, and the balance test of the magnetizing current's DC (Inputs::is_ampere_turn_current_balanced, ABT #2560)
    // reads them from here (Alf, 2026-11-25: "use the requirements' ratios"). A coil with every winding uses its own.
    std::optional<std::vector<double>> _requiredTurnsRatios;
    // Sets _requiredTurnsRatios from an Inputs for the life of a calculation that is given one, and restores the
    // previous value after it, so the Inputs-taking methods below need no setter call from their caller.
    struct RequiredTurnsRatiosScope {
        MagnetizingInductance& model;
        std::optional<std::vector<double>> previous;
        RequiredTurnsRatiosScope(MagnetizingInductance& magnetizingInductance, const Inputs& inputs)
            : model(magnetizingInductance), previous(magnetizingInductance._requiredTurnsRatios) {
            model._requiredTurnsRatios = magnetizing_model_turns_ratios(inputs);
        }
        ~RequiredTurnsRatiosScope() { model._requiredTurnsRatios = std::move(previous); }
        RequiredTurnsRatiosScope(const RequiredTurnsRatiosScope&) = delete;
        RequiredTurnsRatiosScope& operator=(const RequiredTurnsRatiosScope&) = delete;
    };

    // The turns solve of calculate_number_turns_from_gapping_and_inductance at ONE operating point of
    // inputs (its frequency, temperature and DC bias), verified there (finite, not saturated, meets the
    // target). The public solve combines it over every operating point.
    // fewestTurnsAtMinimum (TurnsTarget::AT_LEAST_MINIMUM only): with a MINIMUM preferred value, step the
    // count that clears the floor down to the fewest turns that still clear it.
    int calculate_number_turns_at_operating_point(Core core, Coil coil, Inputs* inputs, size_t operatingPointIndex,
                                                  DimensionalValues preferredValue, bool fewestTurnsAtMinimum);
    // The solve of both public overloads: the DimensionalValues one passes fewestTurnsAtMinimum false.
    int solve_number_turns_from_gapping_and_inductance(Core core, Coil coil, Inputs* inputs, DimensionalValues preferredValue,
                                                       bool fewestTurnsAtMinimum);

  protected:
  public:
    // Callers that hold the design's Inputs set the topology before calculating, for every
    // design, so an object reused across designs never keeps a previous design's value.
    void set_topology(std::optional<Topology> topology) { _topology = topology; }
    // Set beside the topology, for every design: the design requirements' turns ratios (magnetizing_model_turns_ratios),
    // read only for a coil with fewer windings than the operating point (see _requiredTurnsRatios).
    void set_required_turns_ratios(std::optional<std::vector<double>> turnsRatios) { _requiredTurnsRatios = std::move(turnsRatios); }

    MagnetizingInductance() {
        _models["gapReluctance"] = to_string(Defaults().reluctanceModelDefault);
    }

    MagnetizingInductance(ReluctanceModels model) {
        _models["gapReluctance"] = to_string(model);
    }

    MagnetizingInductance(std::string model) {
        _models["gapReluctance"] = model;
    }
    std::map<std::string, std::string> get_models() const { return _models; }
    // The DC point of the last calculate_inductance_and_magnetic_flux_density (see _lastDcBiasPoint).
    std::optional<DcBiasPoint> get_last_dc_bias_point() const { return _lastDcBiasPoint; }
    // The DC-bias flux density of a flux density signal: the one definition the inductance model and the gap solve
    // read the material's biased permeability at (ABT #2394).
    //  - A line-cycle record (switching cycles riding on a slower swing: the signal's fundamental lies below
    //    switchingFrequency and its waveform is a record of repeated switching cycles,
    //    Inputs::find_switching_cycle_valleys): the peak magnitude of its low-frequency envelope, the largest
    //    |cycle-averaged B| over the record (Inputs::calculate_switching_cycles_envelope, the envelope the core
    //    losses price). The amplitude of a sine line swing (an active front end), the peak of a rectified one (a
    //    PFC choke), whose time average is only 2/pi of it.
    //  - Any other signal: the magnitude of its time average, its zero-frequency harmonic.
    // switchingFrequency is Inputs::get_switching_frequency of the excitation the flux density belongs to. Throws
    // when the signal has no harmonics, or when a line-cycle record has no waveform with a time axis.
    static double calculate_bias_flux_density(const SignalDescriptor& magneticFluxDensity, double switchingFrequency);

    MagnetizingInductanceOutput calculate_inductance_from_number_turns_and_gapping(Core core,
                                                                                   Coil coil,
                                                                                   OperatingPoint* operatingPoint = nullptr);

    MagnetizingInductanceOutput calculate_inductance_from_number_turns_and_gapping(Magnetic magnetic,
                                                                                   OperatingPoint* operatingPoint = nullptr);

    std::vector<CoreGap> calculate_gapping_from_number_turns_and_inductance(Core core,
                                                                      Coil coil,
                                                                      Inputs* inputs,
                                                                      GappingType gappingType,
                                                                      size_t decimals = 4);

    // Turns of coil's first winding that give core the required magnetizing inductance, the exact
    // inverse of the inductance model the inductance filter checks. With several operating points the
    // turns are solved at each point (its own DC bias, frequency and temperature), and combined so the
    // answer holds at every point, as the filter checks every point:
    //  - MINIMUM (a floor): the largest of the per-point turns, so the inductance clears the minimum at
    //    every point (the most biased point needs the most turns);
    //  - NOMINAL: the count, between the fewest and the most turns any point asks for, whose largest
    //    deviation from the target over all points is smallest;
    //  - MAXIMUM (a ceiling): the LARGEST turn count whose inductance is at or below the maximum at
    //    every point (with one point, the largest at or below it there); throws when not even one
    //    turn keeps it there.
    // The combined count is then checked for saturation at every point (SaturationException carrying it,
    // as the single-point solve does) and, for MINIMUM, for meeting the floor at every point.
    int calculate_number_turns_from_gapping_and_inductance(Core core, Coil coil, Inputs* inputs, DimensionalValues preferredValue = DimensionalValues::NOMINAL);

    // The same solve against the bound target names (see TurnsTarget): the requirement must carry that
    // bound (InvalidInputException MISSING_DATA when it does not, INVALID_ARGUMENT when it is not
    // positive), and the answer meets it at every operating point. Fails as the DimensionalValues solve
    // does: SaturationException when the count saturates the core, CalculationException when no count
    // meets the bound.
    int calculate_number_turns_from_gapping_and_inductance(Core core, Coil coil, Inputs* inputs, TurnsTarget target);

    // The TurnsTarget solve for each bound the requirement carries (minimum, nominal, maximum); a bound it
    // does not carry is left empty. A bound that cannot be met throws, as its single solve does.
    TurnsForTargets calculate_number_turns_for_targets(Core core, Coil coil, Inputs* inputs);

    // The saturation check calculate_number_turns_from_gapping_and_inductance refuses its answer on
    // (ABT #1855), for numberTurns of coil's first winding on core: every operating point of inputs,
    // each at its ambient temperature, margin 1, with the DC point of the converged magnetizing
    // model. Returns {saturates at any point, the check's message for the first point that does}. Throws when inputs has no operating point:
    // without one there is no flux to check. A caller that changes the gap after a refusal (the
    // core adviser's re-gap, ABT #1875) asks this whether the changed design still saturates.
    std::pair<bool, std::string> check_sizing_saturation(Core core, Coil coil, int64_t numberTurns, Inputs* inputs,
                                                         std::string* messageWithoutRemedy = nullptr);

    // Flux density a winding of numberTurns imposes when the magnetic has exactly
    // magnetizingInductance: flux from the operating point's magnetizing current through the
    // driving-point reluctance N^2 / L, divided by the flux-carrying area. The same
    // construction every inductance path here returns its flux density with. Throws when the
    // operating point carries no magnetizing current (call
    // calculate_inductance_and_magnetic_flux_density on it first to derive one).
    static SignalDescriptor calculate_magnetic_flux_density_from_inductance(double magnetizingInductance,
                                                                            double numberTurns,
                                                                            double fluxCarryingArea,
                                                                            OperatingPoint* operatingPoint);

    // Legacy 3-argument entry point (the pre-coil signature). Kept ONLY for
    // binding backward-compatibility (PyOM / WASM callers that never passed a
    // coil). It synthesizes the single-primary-winding coil the old coil-less
    // implementation implicitly assumed and forwards to the canonical
    // coil-aware overload above — which every internal caller should use, since
    // magnetizing inductance referred to a real multi-winding coil needs the
    // actual winding. New code: prefer the coil-taking overload.
    int calculate_number_turns_from_gapping_and_inductance(Core core, Inputs* inputs, DimensionalValues preferredValue = DimensionalValues::NOMINAL);

    /**
     * @brief Calculate gap length to prevent saturation given current and target B-field
     * 
     * Iteratively determines the gap length required to keep B-field below target
     * for given operating current. Similar structure to calculate_number_turns_from_gapping_and_inductance.
     * 
     * @param core The core to gap
     * @param inputs Design inputs with operating points
     * @param targetMagneticFluxDensity Maximum allowed B-field (e.g., 0.9 * Bsat)
     * @param magnetizingCurrentPeak Peak magnetizing current from operating point
     * @return double The calculated gap length in meters
     */
    double calculate_gap_from_saturation_constraint(Core core,
                                                   Inputs* inputs,
                                                   double targetMagneticFluxDensity,
                                                   double magnetizingCurrentPeak);

    // Bare drum magnetizing inductance: the air around the drum and in its groove, in series with the ferrite
    // (ABT #331); routed automatically for CoreShapeFamily::DRUM. Throws on gapped cores and on
    // missing drum dimensions.
    static double calculate_open_core_magnetizing_inductance(Core core, double numberTurns, double temperature);
    // The area the flux density calculate_inductance_and_magnetic_flux_density returns is over, so that B times it is the
    // wound column's flux: the post's for the cores a family model prices (drums, rods, semi-shielded drums, a drum ring
    // whose ring is its own grade, a moulded body of more than one grade), the effective area for every other core. The
    // routing in calculate_inductance_and_magnetic_flux_density reads this same function.
    static double get_flux_density_reference_area(Core core);
    static bool is_priced_by_family_model(Core core);

        // Rod (bare cylinder) magnetizing inductance via the same demagnetising-factor bracket
        // (ABT #933); routed automatically for CoreShapeFamily::ROD. Unlike a drum, a rod has no
        // groove, so the axial length of the WINDING is a separate required input — the caller
        // takes it from the coil. Throws on gapped cores, on a missing A/B, and on a winding
        // longer than the rod.
        static double calculate_rod_magnetizing_inductance(Core core, double numberTurns,
                                                           double windingLength, double temperature);

    // Semi-shielded drum (ABT #362, #4222): the bare drum's circuit with the magnetic-epoxy shell in parallel to its air;
    // routed automatically for CoreShapeFamily::DRUM_SEMISHIELDED. The shell material is functionalDescription.material[1], a
    // magneticEpoxy grade (Core::resolve_semishielded_shell_material; the deprecated magneticEpoxy coating is still read);
    // throws when the shell is missing, contradictory, or its material record is not found.
    struct SemishieldedShellPath {
        double area;        // m2, across the flux
        double length;      // m, along it
        double fluxShare;   // the shell's part of the wound post's flux; the air carries the rest
        double reluctance;  // 1/H, of the whole drum with its shell
    };
    static SemishieldedShellPath get_semishielded_shell_path(Core core, double temperature);
    static double calculate_semishielded_drum_magnetizing_inductance(Core core, double numberTurns, double temperature);

    // Shielded drum whose ring is a DIFFERENT grade from the drum (ABT #576): the drum sections
    // take the drum mu and the ring sections the ring mu, via the piece's c1 split, with the two
    // structural annular clearances added on top unchanged. Routed only when a distinct ring
    // grade is declared as a geometricalDescription piece; single-material drumRing cores keep
    // the existing path exactly.
    static double calculate_drum_ring_magnetizing_inductance(Core core, CoreMaterial ringMaterial,
                                                             double numberTurns, double temperature);

    // Moulded body pressed from more than one powder (ABT #1002): each region of the body (post,
    // cover, base -- CorePiece::get_region_shape_constants) takes ITS grade's permeability at ITS
    // DC-bias field, R = sum c1_r / (mu0 mu_r(H_r)), and the per-region fields are iterated to
    // convergence against the DC magnetizing current when one is given -- a powder's L(I) IS its
    // mu(H), so a body whose post saturates before its cover must be modelled region by region.
    // A region declared "air" (a coil on a plastic bobbin, no composite post) takes mu = 1 and
    // never saturates. Routed automatically for CoreShapeFamily::MOLDED whenever
    // functionalDescription.material lists more than one grade; single-grade moulded cores keep
    // the standard path exactly. Throws when the DC-bias iteration does not converge.
    static double calculate_molded_magnetizing_inductance(Core core, double numberTurns, double temperature,
                                                          std::optional<double> frequency = std::nullopt,
                                                          std::optional<double> magnetizingCurrentDcBias = std::nullopt);

    std::pair<MagnetizingInductanceOutput, SignalDescriptor> calculate_inductance_and_magnetic_flux_density(
        Core core,
        Coil coil,
        OperatingPoint* operatingPoint = nullptr);

    std::pair<MagnetizingInductanceOutput, SignalDescriptor> calculate_inductance_and_magnetic_flux_density(
        Magnetic magnetic,
        OperatingPoint* operatingPoint = nullptr);

    double calculate_inductance_air_solenoid(
        Magnetic magnetic);

    double calculate_inductance_air_solenoid(
        Core core,
        Coil coil);

    /**
     * @brief Calculate optimal gap and turns simultaneously (Option 1: Direct Analytical)
     * 
     * Solves the coupled gap/turns equations analytically to find the optimal
     * combination that meets inductance and saturation constraints.
     * 
     * The key insight is:
     *   - From saturation: N_min = (L * I_peak) / (B_max * A_core)
     *   - From inductance: N² = L * R_total(gap)
     * 
     * These are solved together to find (gap, turns) in one pass.
     * 
     * @param core The core (not modified)
     * @param inputs Design inputs with inductance requirement and operating points
     * @param maxFluxDensity Maximum allowed B-field (typically 0.7 * Bsat)
     * @param peakCurrent Peak magnetizing current
     * @return std::pair<double, double> {gap_length, number_turns}, or {-1, -1} if no valid solution
     */
    std::pair<double, double> calculate_optimal_gap_and_turns(
        const Core& core,
        Inputs* inputs,
        double maxFluxDensity,
        double peakCurrent);

    /**
     * @brief Calculate turns required for a given gap to achieve target inductance
     * 
     * Simple analytical calculation: N = sqrt(L * R_total)
     * Accounts for permeability variation with DC bias if operating point is provided.
     * 
     * @param core Core with gap already set
     * @param targetInductance Target magnetizing inductance in Henries
     * @param temperature Operating temperature for permeability calculation
     * @param frequency Operating frequency for permeability calculation
     * @return double Number of turns (rounded to nearest integer)
     */
    double calculate_turns_for_gap(
        Core& core,
        double targetInductance,
        double temperature = 25.0,
        double frequency = 100000.0);

    /**
     * @brief Calculate peak flux density for given turns, current, and core
     * 
     * B_peak = (N * I_peak) / (R_total * A_effective)
     *        = L * I_peak / (N * A_effective)
     * 
     * @param core Core with gap set
     * @param numberTurns Number of primary turns
     * @param peakCurrent Peak magnetizing current
     * @param temperature Operating temperature
     * @param frequency Operating frequency
     * @return double Peak magnetic flux density in Tesla
     */
    double calculate_flux_density_peak(
        Core& core,
        double numberTurns,
        double peakCurrent,
        double temperature = 25.0,
        double frequency = 100000.0);

    /**
     * @brief Calculate peak flux density from voltage using Faraday's Law
     * 
     * For transformers where B is determined by applied voltage, not current.
     * B_peak = V_peak / (N * Ae * ω)
     * 
     * This method does NOT iterate on permeability since transformers
     * ideally have minimal magnetizing current and no DC bias.
     * 
     * @param core Core with effective area
     * @param numberTurns Number of primary turns
     * @param voltagePeak Peak voltage applied to primary
     * @param frequency Operating frequency
     * @return double Peak magnetic flux density in Tesla
     */
    double calculate_flux_density_peak_from_voltage(
        Core& core,
        double numberTurns,
        double voltagePeak,
        double frequency = 100000.0);

    /**
     * @brief Calculate peak magnetic flux density from a volt-second
     *        excursion (non-sinusoidal-safe).
     *
     * Faraday's law: B_peak = λ_pk / (N · A_e), λ_pk = half the peak-to-peak of ∫V dt. Use this when the
     * voltage waveform is non-sinusoidal (DAB square wave, CLLLC trapezoid,
     * …) — the sinusoidal `calculate_flux_density_peak_from_voltage`
     * underestimates B_peak by ~36 % on those because it assumes
     * V·t = V_peak/ω. Pair with `Inputs::calculate_max_volt_seconds` to
     * get the V·s peak from an operating point's voltage waveform.
     *
     * @param core            Core with effective area
     * @param numberTurns     Number of primary turns
     * @param maxVoltSeconds  Peak flux linkage (half the peak-to-peak of the
     *                        running ∫V dt over a period), in volt-seconds
     * @return double         Peak magnetic flux density in Tesla, or 0 if
     *                        N or A_e is zero/missing
     */
    double calculate_flux_density_peak_from_volt_seconds(
        Core& core,
        double numberTurns,
        double maxVoltSeconds);

    /**
     * @brief Inverse of `calculate_flux_density_peak_from_volt_seconds`:
     *        N = ceil(max|∫V dt| / (B_max · A_e)).
     *
     * Saturation-floor turn count for a non-sinusoidal voltage. Returns
     * 0 if A_e or B_max is non-positive; otherwise rounds up to the
     * smallest integer N that keeps B_peak ≤ B_max for the given V·s.
     *
     * @param core            Core with effective area
     * @param maxVoltSeconds  Peak flux linkage (half the peak-to-peak of ∫V dt), in volt-seconds
     * @param maxFluxDensity  Maximum allowed B_peak in Tesla (typically
     *                        defaults.maximumProportionMagneticFluxDensitySaturation
     *                        × B_sat at operating temperature)
     */
    double calculate_turns_from_volt_seconds_and_max_flux_density(
        Core& core,
        double maxVoltSeconds,
        double maxFluxDensity);

    /**
     * @brief Calculate minimum turns to avoid saturation from voltage
     * 
     * For transformers, calculates minimum turns needed to keep B below max.
     * N_min = V_peak / (Ae * ω * B_max)
     * 
     * @param core Core with effective area
     * @param voltagePeak Peak voltage applied to primary
     * @param frequency Operating frequency
     * @param maxFluxDensity Maximum allowed flux density (typically 0.7 * Bsat)
     * @return double Minimum number of turns (rounded up)
     */
    double calculate_turns_from_voltage_and_max_flux_density(
        Core& core,
        double voltagePeak,
        double frequency,
        double maxFluxDensity);
};

} // namespace OpenMagnetics