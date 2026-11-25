#include "processors/CircuitSimulatorInterface.h"
#include "processors/CircuitSimulatorExporterHelpers.h"
#include "physical_models/LeakageInductance.h"
#include "physical_models/ExtendedCantilever.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingLosses.h"
#include "physical_models/StrayCapacitance.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "Defaults.h"

#include <cmath>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

namespace OpenMagnetics {

// Forward declarations for free functions defined in CircuitSimulatorInterface.cpp.
std::string to_string(double d, size_t precision);
std::string to_string_round_trip(double d);
std::vector<std::string> to_string(std::vector<double> v, size_t precision);

// Emit the saturating magnetizing inductance subcircuit fragment (ABT #2522), in the ngspice or the LTspice dialect.
//
// The constitutive law is MKF's own DC-bias model: the flux-linkage table lambda(I) integrates the
// incremental inductance MagnetizingInductance gives at each bias (the curve
// Sweeper::sweep_magnetizing_inductance_over_dc_bias draws, with the material's permeability-against-field
// roll-off and, past the knee, the air-core inductance). It replaces a generic L0/(1+(I/Isat)^2) law (ngspice) and
// a lambda_sat*tanh(I/Isat) + L_gap*I law (LTspice) that read only B_sat*N*A_e/L and missed the roll-off by 14-19 %
// at a powder choke's peak current.
//
// Realization (numerically stable flux-integral form, NOT V = L*dI/dt, whose ddt(I) inside a B-source
// ngspice cannot start): a VCCS integrates the winding voltage into a 1 F node, so V(flux) = lambda, and a
// B-source drives the winding current I(lambda) from the table, mirrored for negative currents. Both dialects
// emit the same elements and the same table; only the table function differs:
//  * ngspice: pwl(V(flux), ...) interpolates linearly inside the table and extrapolates the end segments linearly
//    outside it.
//  * LTspice: table(V(flux), ...) interpolates linearly inside the table but HOLDS the end values outside it, which
//    would pin the current (an infinite inductance) past the table. The end segments' linear extrapolation is
//    therefore written out: + (max(lambda - lambda_N, 0) + min(lambda + lambda_N, 0)) / L_N, with L_N the last
//    segment's slope, which is exactly ngspice's pwl() extrapolation.
// The table runs past the knee, so its end segments are the air-core inductance.
std::string emit_saturating_inductor_spice(
    const FluxLinkageCurve& curve,
    const std::string& windingIndex,
    const std::string& nodeIn,
    const std::string& nodeOut,
    SpiceDialect dialect) {

    const auto& currents = curve.currents;
    const auto& fluxLinkages = curve.fluxLinkages;
    if (currents.size() < 3 || currents.size() != fluxLinkages.size() || currents.front() != 0 || fluxLinkages.front() != 0) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Saturating inductor export: the flux-linkage table must start at (0 A, 0 Wb) and hold at least 3 points");
    }
    for (size_t i = 1; i < currents.size(); ++i) {
        if (!(currents[i] > currents[i - 1]) || !(fluxLinkages[i] > fluxLinkages[i - 1])) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Saturating inductor export: the flux-linkage table is not strictly increasing at point " + std::to_string(i));
        }
    }

    std::string s;
    s += "* Saturating magnetizing inductance (winding " + windingIndex + "): I = " +
         std::string(dialect == SpiceDialect::LTSPICE ? "table" : "pwl") + "(flux linkage) from MKF's DC-bias model\n";
    s += "* L(0 A)=" + to_string(curve.inductances.front(), 6) + " H, core saturated from " + to_string(curve.kneeCurrent, 6) +
         " A, table to " + to_string(currents.back(), 6) + " A (air-core L there " + to_string(curve.inductances.back(), 6) + " H)\n";

    std::string fluxName = "Lmag_flux_" + windingIndex;
    // lambda = integral(V(nodeIn,nodeOut)) dt : a VCCS of the winding voltage into a 1 F capacitor.
    s += "Gflux_" + windingIndex + " 0 " + fluxName + " " + nodeIn + " " + nodeOut + " 1\n";
    s += "Cflux_" + windingIndex + " " + fluxName + " 0 1\n";
    s += "Rflux_" + windingIndex + " " + fluxName + " 0 1e12\n";  // DC leak: keep the flux node non-floating

    // (lambda, I) pairs, odd-symmetric: -last .. -first(excluded 0) , 0 , first .. last.
    std::vector<std::pair<double, double>> pairs;
    for (size_t i = currents.size() - 1; i >= 1; --i) {
        pairs.push_back({-fluxLinkages[i], -currents[i]});
    }
    for (size_t i = 0; i < currents.size(); ++i) {
        pairs.push_back({fluxLinkages[i], currents[i]});
    }
    std::string table;
    for (size_t k = 0; k < pairs.size(); ++k) {
        table += (k % 4 == 0) ? "\n+ ," : " ,";
        table += to_string_round_trip(pairs[k].first) + "," + to_string_round_trip(pairs[k].second);
    }
    std::string flux = "V(" + fluxName + ")";
    if (dialect == SpiceDialect::NGSPICE) {
        s += "Bind_" + windingIndex + " " + nodeIn + " " + nodeOut + " I='pwl(" + flux + table + ")'\n";
    }
    else {
        size_t last = currents.size() - 1;
        double endInductance = (fluxLinkages[last] - fluxLinkages[last - 1]) / (currents[last] - currents[last - 1]);
        std::string endFlux = to_string_round_trip(fluxLinkages[last]);
        s += "* Past +-" + to_string(fluxLinkages[last], 6) + " Wb the end segments continue linearly (L " +
             to_string(endInductance, 6) + " H): table() holds its end values, so the extrapolation is written out\n";
        s += "Bind_" + windingIndex + " " + nodeIn + " " + nodeOut + " I=table(" + flux + table + ")" +
             "\n+ +(max(" + flux + "-" + endFlux + ",0)+min(" + flux + "+" + endFlux + ",0))/" +
             to_string_round_trip(endInductance) + "\n";
    }
    return s;
}

// Behavioural large-signal core loss (Generalized Steinmetz Equation) is emitted by the shared
// emit_gse_core_loss_spice (CircuitSimulatorInterface.cpp); ngspice quotes the B-source expression.

std::string CircuitSimulatorExporterNgspiceModel::export_magnetic_as_subcircuit(Magnetic magnetic, double frequency, double temperature, std::optional<std::string> filePathOrFile, CircuitSimulatorExporterCurveFittingModes mode) {
    return export_spice_subcircuit(magnetic, frequency, temperature, mode, SpiceDialect::NGSPICE);
}

// The SPICE-family subcircuit (ABT #2522): ONE model -- MKF's DC-bias flux-linkage curve, the winding AC-resistance
// network, the core network fitted to MKF's magnetizing branch, coupling, mutual resistance, stray capacitance --
// computed once here and written in the ngspice or the LTspice dialect. Only the emission of the elements the two
// simulators spell differently depends on the dialect (the saturating inductor's table function, the B-source
// quoting, the K statement, the LTspice-only Laplace element of ANALYTICAL mode).
std::string export_spice_subcircuit(Magnetic magnetic, double frequency, double temperature, CircuitSimulatorExporterCurveFittingModes mode, SpiceDialect dialect) {
    const std::string dialectName = dialect == SpiceDialect::LTSPICE ? "LTspice" : "ngspice";
    std::string headerString = "* Magnetic model made with OpenMagnetics\n";
    headerString += "* " + require_single_line_text(magnetic.get_reference(), "magnetic reference") + "\n\n";
    headerString += ".subckt " + fix_filename(magnetic.get_reference());
    std::string circuitString = "";
    std::string parametersString = "";
    std::string footerString = ".ends " + fix_filename(magnetic.get_reference());

    auto coil = magnetic.get_coil();

    // ABT #2522: the export is evaluated at `frequency`; past the material's declared data its models do not hold.
    double materialMaximumFrequency = CircuitSimulatorExporter::material_data_maximum_frequency(magnetic);
    if (frequency > materialMaximumFrequency) {
        throw MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
            "Material " + magnetic.get_core().resolve_material().get_name() + ": the circuit export is requested at " +
            std::to_string(frequency) + " Hz, above the " + std::to_string(materialMaximumFrequency) +
            " Hz its declared frequency data reach");
    }

    double magnetizingInductance = resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(magnetic).get_magnetizing_inductance());

    // Resolve AUTO mode from settings before computing coefficients so we use the right model
    auto resolvedMode = CircuitSimulatorExporter::resolve_curve_fitting_mode(mode);
    auto acResistanceCoefficientsPerWinding = CircuitSimulatorExporter::calculate_ac_resistance_coefficients_per_winding(magnetic, temperature, resolvedMode);
    auto leakageInductances = LeakageInductance().calculate_leakage_inductance_all_windings(magnetic, Defaults().measurementFrequency).get_leakage_inductance_per_winding();

    std::vector<FractionalPoleNetwork> fracpoleNets;
    if (resolvedMode == CircuitSimulatorExporterCurveFittingModes::FRACPOLE) {
        fracpoleNets = CircuitSimulatorExporter::calculate_fracpole_networks_per_winding(magnetic, temperature);
        // NOTE: the core fracpole network used to be computed here too, swallowed
        // failures with catch(...){}, and was never emitted by anyone (the emitter is
        // #if 0). Removed: an expensive sweep whose result was always discarded.
    }

    parametersString += ".param MagnetizingInductance_Value=" + to_string(magnetizingInductance, 15) + "\n";
    parametersString += ".param Permeance=MagnetizingInductance_Value/NumberTurns_1**2\n";

    // Check if saturation modeling is enabled
    auto& settings = Settings::GetInstance();
    bool includeSaturation = settings.get_circuit_simulator_include_saturation();
    FluxLinkageCurve fluxLinkageCurve;
    if (includeSaturation) {
        // Saturation only supported for single winding (inductor) - K coupling doesn't work with behavioral sources
        if (coil.get_functional_description().size() > 1) {
            // For transformers, fall back to linear model with warning comment
            circuitString += "* WARNING: Saturation modeling not supported for multi-winding transformers in " + dialectName + "\n";
            circuitString += "* K coupling requires linear inductors. Using linear model.\n";
            includeSaturation = false;
        }
        else {
            // ABT #2522: the saturating inductor's L(I) is MKF's DC-bias model, tabulated as lambda(I).
            fluxLinkageCurve = CircuitSimulatorExporter::calculate_flux_linkage_curve(magnetic, temperature);
        }
    }

    // Store coupling coefficients for each pair (indexed from winding 1)
    std::vector<double> couplingCoeffs;
    size_t numWindings = coil.get_functional_description().size();

    // For 3+ windings the historical pairwise-K approach computed each coupling from an
    // independently-measured leakage and then CAPPED it at 0.98 — a fallback that is neither
    // self-consistent nor physical. Instead build the full inductance matrix L = M + Λ once
    // (Erickson/Maksimovic extended-cantilever foundation); it is positive-definite, so each
    // self-inductance L_ii and coupling k_ij = L_ij/sqrt(L_ii·L_jj) is consistent and |k_ij| < 1
    // with no cap. Two windings use the same matrix (one source of truth with
    // Inductance::calculate_coupling_coefficient), emitted as a single K statement below.
    std::vector<std::vector<double>> inductanceMatrix;
    if (numWindings >= 2) {
        inductanceMatrix = ExtendedCantilever::calculate_inductance_matrix(magnetic, Defaults().measurementFrequency);
    }
    auto magnetizingInductorValue = [&](size_t windingIdx, const std::string& is) -> std::string {
        if (numWindings >= 2) {
            return to_string(inductanceMatrix[windingIdx][windingIdx], 12);  // full self-inductance L_ii
        }
        return "NumberTurns_" + is + "**2*Permeance";
    };

    // Mutual (cross-coupling) resistance — the off-diagonal Hesterman winding-loss
    // term. The old auxiliary-winding realization is skipped for n>=3 because its
    // shared-but-uncoupled auxiliaries make the coupled-L matrix non-positive-definite
    // in ngspice (abt #50). We now use a PD-SAFE BEHAVIOURAL realization for n>=2
    // (grounded uncoupled ladders + sense/behavioural sources; no coupled inductors),
    // which routes each winding's P{k}+ through a series sense+drop node — so it must
    // be decided BEFORE the windings are emitted. For n==2 this REPLACES the auxiliary
    // ladder, whose emitted topology did not reproduce its own fitted mutual-resistance
    // model (its DC impedance was the last-stage R, not dcMutualResistance — abt #76);
    // the behavioural Hmut CCVS realizes the fitted R_ij(f_export) exactly. Wired for
    // LADDER mode only (the default); the other curve-fit modes emit the winding series
    // path through fixed P{k}+ nodes and keep the historical auxiliary/skip path (abt #72).
    bool includeMutualResistance = settings.get_circuit_simulator_include_mutual_resistance();
    std::vector<CircuitSimulatorExporter::MutualResistanceCoefficients> mutualResistanceCoeffs;
    if (includeMutualResistance && numWindings >= 2) {
        mutualResistanceCoeffs = CircuitSimulatorExporter::calculate_mutual_resistance_coefficients(magnetic, temperature);
    }
    bool behaviouralMutualResistance =
        includeMutualResistance && numWindings >= 2 && !mutualResistanceCoeffs.empty() &&
        resolvedMode == CircuitSimulatorExporterCurveFittingModes::LADDER;
    auto windingTopNode = [&](const std::string& is) -> std::string {
        return behaviouralMutualResistance ? ("Node_Wtop_" + is) : ("P" + is + "+");
    };

    for (size_t index = 0; index < numWindings; index++) {
        auto effectiveResistanceThisWinding = WindingLosses::calculate_effective_resistance_of_winding(magnetic, index, 0.1, temperature);
        std::string is = std::to_string(index + 1);
        parametersString += ".param Rdc_" + is + "_Value=" + std::to_string(effectiveResistanceThisWinding) + "\n";
        parametersString += ".param NumberTurns_" + is + "=" + std::to_string(coil.get_functional_description()[index].get_number_turns()) + "\n";
        if (index > 0) {
            double leakageInductance = resolve_dimensional_values(leakageInductances[index]);
            if (leakageInductance < 0 || leakageInductance >= magnetizingInductance) {
                throw std::runtime_error("Unphysical leakage inductance (" + std::to_string(leakageInductance) + " H vs Lmag " + std::to_string(magnetizingInductance) + " H) for winding " + is);
            }
            // Coupling to winding 1 from the same inductance matrix the inductors are emitted
            // from (L = M + Λ, the matrix Inductance::calculate_coupling_coefficient reads):
            // k = L_1i/sqrt(L_11·L_ii). It used to be sqrt((Lm − Llk)/Lm) on inductors of Lm,
            // which reproduces the short-circuit leakage but drops the self-leakage Λ_ii from
            // the open-circuit inductances and the mutual leakage from the coupling.
            double selfPrimary = inductanceMatrix[0][0];
            double selfThis = inductanceMatrix[index][index];
            if (!(selfPrimary > 0) || !(selfThis > 0)) {
                throw std::runtime_error("Non-positive self-inductance building coupling for windings 1-" + is);
            }
            double matrixCoupling = inductanceMatrix[0][index] / std::sqrt(selfPrimary * selfThis);
            if (std::abs(matrixCoupling) >= 1.0) {
                throw std::runtime_error("Inconsistent coupling coefficient (|k|=" + std::to_string(std::abs(matrixCoupling)) + " >= 1) for windings 1-" + is + "; inductance matrix is not positive-definite");
            }
            // No clamp: L is positive definite, so |k| < 1 strictly (checked above), and the
            // value is printed round-trip exact so it cannot round up to a singular 1.
            double couplingCoefficient = matrixCoupling;
            couplingCoeffs.push_back(couplingCoefficient);
            parametersString += ".param Llk_" + is + "_Value=" + to_string(leakageInductance, 15) + "\n";
            parametersString += ".param CouplingCoefficient_1" + is + "_Value=" + to_string_round_trip(couplingCoefficient) + "\n";
        }

        std::vector<std::string> c = to_string(acResistanceCoefficientsPerWinding[index], 12);

        // FRACPOLE mode: emit fracpole-based winding subcircuit
        if (resolvedMode == CircuitSimulatorExporterCurveFittingModes::FRACPOLE) {
            if (index < fracpoleNets.size()) {
                circuitString += emit_fracpole_winding_spice(fracpoleNets[index], index, is, effectiveResistanceThisWinding);
            } else {
                circuitString += "Rdc" + is + " P" + is + "+ Node_R_Lmag_" + is + " {Rdc_" + is + "_Value}\n";
            }
            // Emit magnetizing inductance (saturating or linear)
            if (includeSaturation) {
                circuitString += emit_saturating_inductor_spice(fluxLinkageCurve, is, "Node_R_Lmag_" + is, "P" + is + "-", dialect);
            } else {
                circuitString += "Lmag_" + is + " Node_R_Lmag_" + is + " P" + is + "- {" + magnetizingInductorValue(index, is) + "}\n";
            }
        }
        else if (resolvedMode == CircuitSimulatorExporterCurveFittingModes::ANALYTICAL) {
            if (dialect == SpiceDialect::NGSPICE) {
                throw std::invalid_argument("Analytical mode not supported in NgSpice");
            }
            // ABT #120.2: G-element (VCCS), not an E-source. A self-referenced VCCS
            // with I = Y(s)·V(across itself) IS a two-terminal impedance Z = 1/Y —
            // the standard LTspice behavioural-impedance idiom. The previous E-source
            // (VCVS with output nodes equal to its control nodes) was an algebraic
            // self-loop, not a series impedance. The Laplace expression is already
            // the admittance of Z(f) = c0 + c1*sqrt(f) + c2*f (skin-effect fit).
            circuitString += "G" + is + " P" + is + "+ Node_R_Lmag_" + is + " P" + is + "+ Node_R_Lmag_" + is + " Laplace = 1 /(" + c[0] + " + " + c[1] + " * sqrt(abs(s)/(2*pi)) + " + c[2] + " * abs(s)/(2*pi))\n";
            if (includeSaturation) {
                circuitString += emit_saturating_inductor_spice(fluxLinkageCurve, is, "P" + is + "-", "Node_R_Lmag_" + is, dialect);
            } else {
                circuitString += "Lmag_" + is + " P" + is + "- Node_R_Lmag_" + is + " {" + magnetizingInductorValue(index, is) + "}\n";
            }
        }
        else if (resolvedMode == CircuitSimulatorExporterCurveFittingModes::ROSANO ||
                 resolvedMode == CircuitSimulatorExporterCurveFittingModes::ROSANO_RLC) {
            // Rosano winding model: Rdc + (R1||L1) + ... + (Rn||Ln) flat series.
            // ROSANO_RLC additionally allows the last stage to be R||(L+C
            // series). The fitter encodes which topology was selected via a
            // trailing marker flag in the coefficient vector;
            // emit_winding_rosano_spice decodes and emits the right network.
            const auto& rosanoCoeffs = acResistanceCoefficientsPerWinding[index];
            if (!rosanoCoeffs.empty()) {
                circuitString += emit_winding_rosano_spice(rosanoCoeffs, is, effectiveResistanceThisWinding);
            } else {
                // ABT #2522: a failed fit is an export error, never a silent DC-resistance-only winding.
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Winding " + is + " Rosano AC-resistance fit found no positive coefficients; the winding's AC losses cannot be exported");
            }
            if (includeSaturation) {
                circuitString += emit_saturating_inductor_spice(fluxLinkageCurve, is, "Node_R_Lmag_" + is, "P" + is + "-", dialect);
            } else {
                circuitString += "Lmag_" + is + " Node_R_Lmag_" + is + " P" + is + "- {" + magnetizingInductorValue(index, is) + "}\n";
            }
        }
        else {
            // LADDER mode (default). calculate_ac_resistance_coefficients_per_winding_ladder throws when its
            // fit misses MKF's resistance sweep or breaks ladder_model's constraints (positive coefficients,
            // stage settling bound); what it returns is emitted. The old absolute range check here (L in
            // 1e-7..0.1 H, R in 1e-3..100 Ohm) dropped the ladder WITHOUT an error and left a DC resistance
            // only -- for every low-resistance winding, whose stages legitimately sit below 1 mOhm (ABT #2522).
            const auto& ladderCoefficients = acResistanceCoefficientsPerWinding[index];
            if (ladderCoefficients.size() < 2 || ladderCoefficients.size() % 2 != 0) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Winding " + is + " AC-resistance ladder has " + std::to_string(ladderCoefficients.size()) +
                    " coefficients; it needs [R, L] pairs");
            }
            {
                // The fit window of calculate_ac_resistance_coefficients_per_winding_ladder: 0.1 Hz up to the material's
                // data limit. emit_winding_ladder_spice ends the ladder at a rung that is a short over it.
                const double topAngularFrequency = 2 * std::numbers::pi * CircuitSimulatorExporter::capped_sweep_stop(magnetic, 0.1, 10000000);
                circuitString += emit_winding_ladder_spice(ladderCoefficients, is, windingTopNode(is), topAngularFrequency,
                                                           effectiveResistanceThisWinding);
            }
            // Emit magnetizing inductance (saturating or linear)
            if (includeSaturation) {
                circuitString += emit_saturating_inductor_spice(fluxLinkageCurve, is, "Node_R_Lmag_" + is, "P" + is + "-", dialect);
            } else {
                circuitString += "Lmag_" + is + " Node_R_Lmag_" + is + " P" + is + "- {" + magnetizingInductorValue(index, is) + "}\n";
            }
        }

        headerString += " P" + is + "+ P" + is + "-";
    }

    // Generate pairwise K statements for magnetic coupling
    // ngspice has a bug with 3+ inductor K statements inside subcircuits - the third inductor
    // doesn't get the proper hierarchical path prefix. Use pairwise K statements as workaround.
    // Each K statement gets a unique name (K12, K13, K23, etc.)
    // Use per-pair leakage inductance calculation for accurate coupling coefficients
    if (numWindings == 2) {
        // Simple 2-winding case - use the coupling computed from the inductance matrix above.
        // Earlier this was hard-capped at 0.98 "for stability", which injected ~2% ARTIFICIAL
        // leakage: for a low-leakage transformer the real K is ~0.9998, and forcing it to 0.98
        // adds a large series leakage reactance that strangles power transfer (AHB vout capped
        // ~3 V instead of 12 V; PSFB/PSHB decks transferred ~0 power — abt #56/#61). ngspice only
        // needs K strictly below 1 (k=1.0 is a singular coupling matrix): the matrix coupling is,
        // and the round-trip print keeps it so.
        if (dialect == SpiceDialect::NGSPICE) {
            circuitString += "K Lmag_1 Lmag_2 " + to_string_round_trip(couplingCoeffs.at(0)) + "\n";
        } else {
            circuitString += "K2 Lmag_1 Lmag_2 {CouplingCoefficient_12_Value}\n";
        }
    } else if (numWindings >= 3) {
        // Consistent coupling from the full inductance matrix L = M + Λ (positive-definite):
        //   k_ij = L_ij / sqrt(L_ii · L_jj),  with the inductors emitted as L_ii above.
        // This is self-consistent across all pairs and yields |k_ij| < 1 inherently, so no
        // stability cap is applied. (ngspice still needs pairwise K statements rather than a
        // single coupling matrix because of its 3+-inductor-in-subckt path-prefix bug.)
        for (size_t i = 0; i < numWindings; i++) {
            for (size_t j = i + 1; j < numWindings; j++) {
                double Lii = inductanceMatrix[i][i];
                double Ljj = inductanceMatrix[j][j];
                double Mij = inductanceMatrix[i][j];
                if (Lii <= 0 || Ljj <= 0) {
                    throw std::runtime_error("Non-positive self-inductance building coupling for windings " + std::to_string(i) + "-" + std::to_string(j));
                }
                double kij = Mij / std::sqrt(Lii * Ljj);
                if (std::abs(kij) >= 1.0) {
                    throw std::runtime_error("Inconsistent coupling coefficient (|k|=" + std::to_string(std::abs(kij)) + " >= 1) for windings " + std::to_string(i) + "-" + std::to_string(j) + "; inductance matrix is not positive-definite");
                }
                std::string kName = "K" + std::to_string(i + 1) + std::to_string(j + 1);
                circuitString += kName + " Lmag_" + std::to_string(i + 1) + " Lmag_" + std::to_string(j + 1) + " " + to_string_round_trip(kij) + "\n";
            }
        }
    }

    // Core losses. Two mutually-exclusive models in parallel with Lmag:
    //  * LARGE-SIGNAL behavioural GSE (opt-in): tracks instantaneous dB/dt + flux, so the loss
    //    follows Steinmetz f^alpha*B^beta under any waveform/amplitude. ngspice/LTspice/NL5 only
    //    (needs a behavioural source); injected on the MAIN winding's magnetizing branch.
    //  * SMALL-SIGNAL mu(f) resistance network (default): a frequency-dependent R-L(-C) ladder.
    GseCoreLossParams gseParams;
    if (settings.get_circuit_simulator_include_steinmetz_core_loss()) {
        gseParams = CircuitSimulatorExporter::calculate_gse_core_loss_params(magnetic, frequency, temperature);
    }
    if (gseParams.valid) {
        circuitString += emit_gse_core_loss_spice(gseParams, "1", "Node_R_Lmag_1", "P1-", /*quote=*/dialect == SpiceDialect::NGSPICE);
    }

    // Core losses: frequency-dependent network in parallel with Lmag (ABT #2522). The network is fitted so that
    // Lmag in parallel with it reproduces MKF's magnetizing branch, R_s(f) + j w L_t(f) (core series resistance and
    // causal magnetizing inductance), with as many stages as the window needs; the emitted network is checked
    // against that branch across the fit window. A network that fails is an export error naming the check; the old
    // "network impedance > 10x w*Lmag" test, applied to a SERIES resistance fit, failed for every real core and
    // dropped the losses without a word.
    auto coreLossTopology = static_cast<CoreLossTopology>(settings.get_circuit_simulator_core_loss_topology());
    if (!gseParams.valid) {
        auto coreNetwork = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, coreLossTopology);
        if (coreNetwork.coefficients.empty()) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss network: the " + std::string(coreLossTopology == CoreLossTopology::ROSANO ? "Rosano" : "Ridley") +
                " fit of the core's magnetizing branch returned no network; the core losses cannot be exported");
        }
        auto [fitStart, fitStop] = CircuitSimulatorExporter::core_resistance_fit_window(magnetic);
        CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, coreNetwork);
        // Rosano: 4 + 2n coefficients (n RL cells and the RLC stage), or 1 + 2n (n RL cells: the RLC stage's capacitor
        // at its bound, emitted as an RL cell).
        size_t numberStages = coreLossTopology == CoreLossTopology::ROSANO
            ? (coreNetwork.coefficients.size() % 2 == 0 ? (coreNetwork.coefficients.size() - 4) / 2 + 1 : (coreNetwork.coefficients.size() - 1) / 2)
            : coreNetwork.coefficients.size() / 2;
        circuitString += "* Core-loss network fitted over " + std::to_string(fitStart) + " Hz to " +
                         std::to_string(fitStop) + " Hz (the material's fitted Steinmetz span; 1 kHz to 300 kHz for a material without one), " +
                         std::to_string(numberStages) + " frequency-dependent stages\n";
        if (coreLossTopology == CoreLossTopology::ROSANO) {
            circuitString += emit_core_rosano_spice(coreNetwork.coefficients, numWindings);
        } else {
            circuitString += emit_core_ladder_spice(coreNetwork.coefficients, numWindings);
        }
    }

    // Mutual resistance cross-coupling loss (Hesterman 2020). In LADDER mode (default)
    // n>=2 uses the PD-safe BEHAVIOURAL realization (keeps the cross term, adds no
    // coupled inductors, and — unlike the old n==2 auxiliary ladder — reproduces the
    // fitted R_ij(f) at DC and HF, abt #76). Other (non-LADDER) modes fall through to
    // the network helper: n==2 emits the auxiliary ladder (also used by LTspice), n>=3
    // takes the historical loud skip. The coefficients were computed once, before the
    // winding loop, so the winding series path could be routed through the behavioural
    // sense/drop nodes.
    if (includeMutualResistance && numWindings >= 2 && !mutualResistanceCoeffs.empty()) {
        if (behaviouralMutualResistance) {
            circuitString += emit_mutual_resistance_behavioural_spice(mutualResistanceCoeffs, numWindings, frequency);
        } else {
            circuitString += emit_mutual_resistance_network_spice(mutualResistanceCoeffs, magnetizingInductance, numWindings);
        }
    }

    // Stray / parasitic capacitance: per-winding SELF capacitance (sets the winding
    // self-resonance with Lmag/leakage) and INTER-winding capacitance (the common-mode /
    // HF coupling path). Lumped positive scalars from StrayCapacitance's energy method
    // (capacitance_among_windings), placed across each winding (Cself, P<i>+ -> P<i>-) and
    // between winding pairs (Cwind, P<i>+ -> P<j>+). These are linear passive caps, so they
    // add no convergence risk and behave identically in AC and transient; being terminal-
    // referenced they need no core/ground pin. Gated (default off) like the saturation and
    // mutual-resistance terms; only wired when the coil is wound.
    circuitString += emit_stray_capacitance_spice(coil, magnetic.get_core(), magnetizingInductance, numWindings);

    return headerString + "\n" + circuitString + "\n" + parametersString + "\n" + footerString;
}

} // namespace OpenMagnetics
