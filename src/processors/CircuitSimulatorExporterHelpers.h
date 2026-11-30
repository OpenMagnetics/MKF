#pragma once

#include "processors/CircuitSimulatorInterface.h"

#include <string>
#include <vector>

namespace OpenMagnetics {

// Saturation model parameters for circuit simulation
struct SaturationParameters {
    double Bsat;           // Saturation flux density [T]
    double mu_r;           // Relative permeability (initial)
    double Ae;             // Effective core area [m²]
    double le;             // Effective magnetic path length [m]
    double primaryTurns;   // Number of primary turns
    double Lmag;           // Magnetizing inductance [H]
    double Isat;           // Saturation current [A] — from Magnetic::calculate_saturation_current
                           // (gapped B_sat·N·A_e/L). NOT recomputed here: the previous local
                           // formula Bsat/(mu0*mu_r)*le/N used the UNGAPPED core path and
                           // under-reported I_sat by the gap factor (~10×), collapsing the
                           // exported saturable inductor above the bogus value (ABT #40).
    bool valid;            // Whether parameters are valid

    double fluxLinkageSat() const {
        return primaryTurns * Ae * Bsat;
    }
};

// Extract saturation parameters from a magnetic component (shared across vendors).
SaturationParameters get_saturation_parameters(const Magnetic& magnetic, double temperature);

// The two SPICE dialects the subcircuit export writes (ABT #2522). One model, two spellings: see export_spice_subcircuit.
enum class SpiceDialect { NGSPICE, LTSPICE };

// The statement of an export's core-loss model (ABT #2522, Alf's design of 2026-11-25), one line each, without a
// comment marker: the network's CoreLossNetworkSource and CoreLossNetworkStatus with its window (and, for a power law,
// the reference flux density, the flux exponent and the factor R_s would change by at 10 mT and 300 mT), and the
// behavioural element's BehaviouralCoreLossStatus with its part and local power law. Every exporter writes them in
// its own comment syntax.
std::vector<std::string> core_loss_model_comment_lines(const CoreLossModel& model, Magnetic magnetic);

// The SPICE-family subcircuit of a magnetic (ABT #2522): MKF's DC-bias flux-linkage curve (saturation on), the winding
// AC-resistance network, the core network fitted to MKF's magnetizing branch, coupling, mutual resistance and stray
// capacitance, computed once and written in the given dialect. The ngspice and LTspice exporters are this function.
std::string export_spice_subcircuit(Magnetic magnetic, double frequency, double temperature,
                                    CircuitSimulatorExporterCurveFittingModes mode, SpiceDialect dialect,
                                    std::optional<CoreLossReferenceFlux> coreLossReference = std::nullopt);

// The saturating magnetizing inductance of the SPICE subcircuit from MKF's DC-bias curve (ABT #2522): a flux
// integrator node and a B-source I(lambda) over the curve's table, ngspice pwl() or LTspice table() with the same
// linear end extrapolation.
std::string emit_saturating_inductor_spice(const FluxLinkageCurve& curve, const std::string& windingIndex,
                                           const std::string& nodeIn, const std::string& nodeOut, SpiceDialect dialect);

// Element values are written with this many significant digits (to_string_significant; ABT #2522, Alf's decision of
// 2026-11-29): a relative rounding of at most 5e-12 whatever the magnitude.
constexpr int elementSignificantDigits = 12;
std::string to_string_significant(double d, int significantDigits = elementSignificantDigits);
// The same digits without an exponent, for the NL5 and SIMBA files (written positionally since their first version).
std::string to_string_significant_positional(double d, int significantDigits = elementSignificantDigits);

// Shared SPICE-like circuit fragment emitters used by both Ngspice and Ltspice exporters.
std::string emit_core_ladder_spice(
    const std::vector<double>& coeffs, size_t numWindings);

std::string emit_core_rosano_spice(
    const std::vector<double>& coeffs, size_t numWindings);

std::string emit_winding_rosano_spice(
    const std::vector<double>& coeffs,
    const std::string& is,
    double dcResistance);

// A ladder rung whose inductance is below this fraction of the DC resistance at the top of the fit window
// (topAngularFrequency * L_k < fraction * R_dc) is a short over that window (ABT #2522).
inline constexpr double windingLadderShortFraction = 1e-9;

// The LADDER winding AC-resistance network of the SPICE subcircuit (ABT #2522), the network ladder_model fits:
// Z = Rdc + L1 || (R1 + L2 || (R2 + ...)), coefficients [R1, L1, ..., Rn, Ln]. Rdc runs from topNode to
// Node_Lladder_<is>_0 with the value {Rdc_<is>_Value}; each rung's L ties its node to Node_R_Lmag_<is> and its R leads
// to the next rung (the last one to Node_R_Lmag_<is>). Every value is printed round-trip (a 12-decimal print emitted
// a fitted 4e-18 H as 0 H, which LTspice integrates to NaN). The fit leaves rungs of 1e-18 .. 1e-55 H when the sweep
// needs fewer stages; such a rung k >= 1 (windingLadderShortFraction) shorts the ladder behind it, so the emitted
// ladder ends there, with a netlist comment naming it. Throws for a coefficient list that is not [R, L] pairs.
std::string emit_winding_ladder_spice(const std::vector<double>& coefficients, const std::string& is,
                                      const std::string& topNode, double topAngularFrequency, double dcResistance);

std::string emit_mutual_resistance_network_spice(
    const std::vector<CircuitSimulatorExporter::MutualResistanceCoefficients>& mutualCoeffs,
    double magnetizingInductance,
    size_t numWindings);

// PD-safe behavioural realization of the mutual (cross-coupling) resistance loss for
// n>=2 windings (abt #50/#72/#76): grounded uncoupled ladders + sense/behavioural sources,
// adding NO magnetically coupled inductors, so the Lmag coupled-L matrix stays
// positive-definite. For n==2 it replaces the old auxiliary-winding ladder whose emitted
// topology did not reproduce its own fitted model (abt #76). Requires the winding series
// path to be routed through the Node_Wtop_<k> nodes (see export_magnetic_as_subcircuit,
// LADDER mode).
std::string emit_mutual_resistance_behavioural_spice(
    const std::vector<CircuitSimulatorExporter::MutualResistanceCoefficients>& mutualCoeffs,
    size_t numWindings,
    double frequency);

// Behavioural large-signal (Generalized Steinmetz) core-loss element in parallel with the
// magnetizing inductance (nodeIn->nodeOut). Emits a flux-integrator node plus an eps-smoothed
// dissipative current source realizing p = k1*|dB/dt|^alpha*|B|^(beta-alpha). Shared by the
// ngspice and LTspice exporters (both accept the same B/G/C constructs); quoteExpression wraps
// the B-source expression in single quotes for ngspice and leaves it bare for LTspice.
std::string emit_gse_core_loss_spice(
    const GseCoreLossParams& params,
    const std::string& windingIndex,
    const std::string& nodeIn,
    const std::string& nodeOut,
    bool quoteExpression);

// Stray/parasitic capacitance network (positive 3-capacitor / pi-model): one self-capacitance
// across each winding (P<i>+ -> P<i>-, self-resonance) + one inter-winding capacitance between
// each winding pair (P<i>+ -> P<j>+, common-mode coupling), as plain positive terminal caps from
// StrayCapacitance's energy method (capacitance_among_windings). Standard SPICE `C…` syntax, so it
// is shared verbatim by the ngspice and LTspice exporters. Gated by
// circuit_simulator_include_stray_capacitance and only emitted when the coil is wound (turns
// description present); returns "" otherwise.
//
// ABT #948: the CORE is required, not optional. StrayCapacitance's self term is the turn-to-turn
// CHAIN plus the turns' energy against the floating core, and the second half is only computed
// when a core is supplied (StrayCapacitance::calculate_winding_to_core_self_energy, ABT #848).
// This emitter used to call calculate_capacitance(coil) with no core, so every exported subcircuit
// carried the chain alone -- which shrinks as 1/(N-1) while the real term grows with N. Measured
// against RedExpert's equivalent-circuit Cp for 1884 shipped Wurth inductors, eight independent
// wound-round-wire drum families all sat at Cp_model/Cp_measured = 0.09-0.14: one missing term,
// not scatter. magnetizingInductance is used only to place the second pass' core image factor at
// the self-resonance the first pass implies (the same two-pass Impedance does); it never enters
// the capacitance itself.
std::string emit_stray_capacitance_spice(const Coil& coil, const Core& core,
                                         double magnetizingInductance, size_t numWindings);

} // namespace OpenMagnetics
