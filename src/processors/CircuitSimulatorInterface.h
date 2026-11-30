#pragma once
#include "json.hpp"
#include "MAS.hpp"
#include "constructive_models/Magnetic.h"
#include "support/Utils.h"
#include <random>
#include <chrono>
#include <complex>
#include <optional>
#include "support/Exceptions.h"

using ordered_json = nlohmann::ordered_json;

using namespace MAS;


// ============================================================================
// SECTION: NonlinearLeastSquares
// Eigen-based Levenberg-Marquardt solver replacing levmar (no Fortran/LAPACK).
// ============================================================================

#include "support/EigenPrivate.h"
#include <vector>
#include <cmath>
#include <limits>

namespace OpenMagnetics {

struct MKF_EIGEN_PRIVATE LMFunctorWrapper : Eigen::DenseFunctor<double> {
    using LevmarFunc = void (*)(double *p, double *x, int m, int n, void *data);

    LevmarFunc _func;
    const double* _measurements;
    void* _data;

    LMFunctorWrapper(int nParams, int nResiduals, LevmarFunc func,
                     const double* measurements, void* data)
        : Eigen::DenseFunctor<double>(nParams, nResiduals)
        , _func(func)
        , _measurements(measurements)
        , _data(data) {}

    int operator()(const Eigen::VectorXd& x, Eigen::VectorXd& fvec) const {
        std::vector<double> modelOutput(static_cast<size_t>(values()));
        std::vector<double> paramsCopy(x.data(), x.data() + inputs());

        _func(paramsCopy.data(), modelOutput.data(), static_cast<int>(inputs()), static_cast<int>(values()), _data);

        for (int i = 0; i < values(); ++i) {
            fvec[i] = modelOutput[static_cast<size_t>(i)] - _measurements[i];
        }
        return 0;
    }
};

// How eigen_levmar_dif differentiates the residuals.
// RELATIVE is Eigen's NumericalDiff: a forward step h = sqrt(eps) |p_j| (sqrt(eps) where p_j is exactly 0). It suits
// parameters on a physical scale. A parameter on a LOG or LOGIT scale has no scale of its own and can pass through 0:
// there |p_j| ~ 1e-16 gives h ~ 1e-24, the residuals do not move in double precision, the Jacobian column is zero and
// the parameter is frozen for the rest of the fit (ABT #2522: the winding ladder's stages start at logit 0, and two
// rev9 designs ended every start at a non-minimum, 3.8 % / 6.1 % mean error, Eigen status FtolTooSmall; the same fit
// differentiated with a unit floor reaches 0.54 % / 0.67 %). RELATIVE_WITH_UNIT_FLOOR steps h = sqrt(eps) max(|p_j|, 1).
enum class LevmarDifferenceStep { RELATIVE, RELATIVE_WITH_UNIT_FLOOR };

struct MKF_EIGEN_PRIVATE LMFunctorUnitFloorDiff : LMFunctorWrapper {
    using LMFunctorWrapper::LMFunctorWrapper;
    using JacobianType = Eigen::MatrixXd;

    // Forward differences, h = sqrt(eps) max(|p_j|, 1), taken as the representable (p_j + h) - p_j.
    int df(const Eigen::VectorXd& x, Eigen::MatrixXd& jacobian) const {
        const double relativeStep = std::sqrt(std::numeric_limits<double>::epsilon());
        Eigen::VectorXd base(values());
        Eigen::VectorXd stepped(values());
        (*this)(x, base);
        Eigen::VectorXd probe = x;
        for (int j = 0; j < inputs(); ++j) {
            probe[j] = x[j] + relativeStep * std::max(std::fabs(x[j]), 1.0);
            const double step = probe[j] - x[j];
            (*this)(probe, stepped);
            jacobian.col(j) = (stepped - base) / step;
            probe[j] = x[j];
        }
        return 0;
    }
};

template <typename Functor>
inline int eigen_levmar_run(Functor& functor, double *p, int m, int n, int itmax, double *opts, double *info) {
    Eigen::LevenbergMarquardt<Functor> lm(functor);

    // Set parameters using the public member directly
    lm.setMaxfev(itmax * (m + 1));
    if (opts != nullptr) {
        lm.setFtol(opts[1]);
        lm.setXtol(opts[2]);
        lm.setGtol(opts[3]);
    } else {
        lm.setFtol(1e-25);
        lm.setXtol(1e-25);
        lm.setGtol(1e-25);
    }

    Eigen::VectorXd params(m);
    for (int i = 0; i < m; ++i) {
        params[i] = p[i];
    }

    double initialNorm = 0.0;
    if (info != nullptr) {
        Eigen::VectorXd initialResiduals(n);
        functor(params, initialResiduals);
        initialNorm = initialResiduals.squaredNorm();
    }

    auto status = lm.minimize(params);

    for (int i = 0; i < m; ++i) {
        p[i] = params[i];
    }

    if (info != nullptr) {
        info[0] = initialNorm;
        info[1] = lm.fvec().squaredNorm();
        info[2] = 0;
        info[3] = 0;
        info[4] = 0;
        info[5] = static_cast<double>(lm.iterations());
        info[6] = static_cast<double>(static_cast<int>(status));
        info[7] = static_cast<double>(lm.nfev());
        info[8] = static_cast<double>(lm.njev());
        info[9] = 0;
    }

    return static_cast<int>(lm.iterations());
}

inline int eigen_levmar_dif(
    void (*func)(double *p, double *x, int m, int n, void *data),
    double *p, double *x, int m, int n, int itmax,
    double *opts, double *info,
    [[maybe_unused]] double *work,
    [[maybe_unused]] double *covar,
    void *data,
    LevmarDifferenceStep differenceStep = LevmarDifferenceStep::RELATIVE)
{
    if (differenceStep == LevmarDifferenceStep::RELATIVE_WITH_UNIT_FLOOR) {
        LMFunctorUnitFloorDiff functor(m, n, func, x, data);
        return eigen_levmar_run(functor, p, m, n, itmax, opts, info);
    }
    LMFunctorWrapper functor(m, n, func, x, data);
    Eigen::NumericalDiff<LMFunctorWrapper> numDiff(functor);
    return eigen_levmar_run(numDiff, p, m, n, itmax, opts, info);
}

} // namespace OpenMagnetics


// ============================================================================
// SECTION: core-loss network types
// ============================================================================

#include <vector>
#include <string>
#include <cmath>
#include <stdexcept>
#include <numbers>
#include <sstream>
#include <iomanip>

namespace OpenMagnetics {


// Where the flux density a circuit export evaluates a non-square-law core loss at comes from (ABT #2522, Alf's decision
// of 2026-11-26: no global default). A material whose loss is not proportional to B^2 (a Magnetics, TDG or Steinmetz
// flux exponent b with |b - 2| > 0.05, the Micrometals hysteresis term) has no flux-independent linear network, so its
// network R_s and its behavioural element's local power law are taken at the design's own flux:
//  - OPERATING_POINT: the export was given the design's operating point; the flux is the AC peak (peak minus offset)
//    of MKF's magnetizing flux density for it (MagnetizingInductance::calculate_inductance_and_magnetic_flux_density,
//    at the DC-biased permeability), the quantity MKF's core-loss models read.
//  - CALLER: the caller passed the flux density explicitly.
// Without either, those materials throw MissingCoreLossReferenceFluxException; square-law and small-signal sources
// need neither.
enum class CoreLossReferenceFluxOrigin : int {
    OPERATING_POINT = 0,
    CALLER = 1
};

struct CoreLossReferenceFlux {
    CoreLossReferenceFluxOrigin origin = CoreLossReferenceFluxOrigin::CALLER;
    double magneticFluxDensityAcPeak = 0;          // T
    std::optional<double> frequency;               // OPERATING_POINT: its switching frequency, Hz
    std::optional<double> magneticFluxDensityDcBias;  // OPERATING_POINT: MKF's flux density offset, T
    // OPERATING_POINT, line-cycle record only (switching cycles riding on a line-frequency swing, e.g. an active front
    // end: CoreLossesModel::split_into_switching_cycles): the record's line frequency, Hz. The flux above is then the
    // switching ripple of the cycle at the line-current peak (half its peak-to-peak) and its DC bias that cycle's offset
    // (Alf, 2026-11-26), not the line envelope; its frequency is the record's mean cycle frequency (Alf, 2026-11-27).
    std::optional<double> lineFrequency;
};

// Which part of a material's loss a behavioural (large-signal) core-loss element carries (ABT #2522).
//  - FULL: the whole loss (no linear network carries any of it).
//  - HYSTERESIS: the vendor formula's hysteresis part only, the eddy part being in the linear network
//    (CoreLossNetworkSource MICROMETALS_EDDY / POCO_EDDY), so no loss is counted twice.
enum class GseCoreLossPart : int {
    FULL = 0,
    HYSTERESIS = 1
};

// Why calculate_gse_core_loss_params did or did not give an element (ABT #2522: these were silent invalid returns).
//  - VALID: gc, alpha, beta hold.
//  - NO_LARGE_SIGNAL_DATA: the material has no large-signal loss form for the requested part (Steinmetz, Magnetics,
//    Micrometals, POCO, TDG; a loss factor or a complex permeability is small-signal only).
//  - NOT_A_POWER_LAW: the local power law of the loss at (f, B_ref) has a non-finite or non-positive k, alpha or beta.
//  - BETA_BELOW_ALPHA: beta < alpha makes |B|^(beta - alpha) singular at B = 0.
enum class GseCoreLossStatus : int {
    VALID = 0,
    NO_LARGE_SIGNAL_DATA = 1,
    NOT_A_POWER_LAW = 2,
    BETA_BELOW_ALPHA = 3
};

// Parameters for a behavioural GSE (Generalized Steinmetz Equation) core-loss element.
// The instantaneous volumetric loss is p(t) = k1 * |dB/dt|^alpha * |B|^(beta-alpha); realized as
// a current in parallel with the magnetizing inductance, I_loss(t) = gc * sgn(V_L) *
// |V_L|^(alpha-1) * |lambda|^(beta-alpha), where V_L is the winding voltage and lambda its flux
// linkage (integral of V_L). gc folds in k1, the core effective volume, the turns and effective
// area: gc = V_e * k1 / (N*A_e)^beta. k, alpha, beta are the local power law k f^alpha B^beta of MKF's loss
// model (the part requested) at the export frequency and the reference flux density: exactly the material's
// coefficients for a Steinmetz or Magnetics law, the tangent at (f, B_ref) for the Micrometals and POCO forms.
// See CircuitSimulatorExporter::calculate_gse_core_loss_params.
struct GseCoreLossParams {
    GseCoreLossStatus status = GseCoreLossStatus::NO_LARGE_SIGNAL_DATA;
    GseCoreLossPart part = GseCoreLossPart::FULL;
    VolumetricCoreLossesMethodType method = VolumetricCoreLossesMethodType::STEINMETZ;  // the loss form used (VALID only)
    double frequency = 0;              // where the local power law was taken, Hz
    double referenceFluxDensity = 0;   // and at which flux density, T
    std::optional<CoreLossReferenceFlux> reference;  // the reference passed to the export, if any
    double gc = 0.0;      // A / (V^(alpha-1) * (V*s)^(beta-alpha))
    double k = 0.0;       // W/m^3 at 1 Hz, 1 T
    double alpha = 0.0;   // Steinmetz frequency exponent
    double beta = 0.0;    // Steinmetz flux-density exponent
    double nTurns = 0.0;  // main-winding turns (B = lambda / (N*A_e))
    double effectiveArea = 0.0;
    // The element's sign(V) is written V / sqrt(V^2 + V0^2) (times |V|^(alpha-1) as V^2 + V0^2 powers): V0 is 1 % of
    // the peak winding voltage of a sinusoidal flux of the reference amplitude at the reference frequency,
    // V0 = smoothingFraction * N * A_e * 2 pi f B_ref (Alf, 2026-11-26; an alpha = 1 element is a current step at
    // every voltage zero without it). Set for a VALID element exported with a reference flux; without one there is
    // no design voltage to scale it by and emitting the element throws MissingCoreLossReferenceFluxException.
    static constexpr double smoothingFraction = 0.01;
    std::optional<double> smoothingVoltage;   // V0, V
    std::optional<double> referencePeakVoltage;  // N * A_e * 2 pi f B_ref, V
    bool is_valid() const { return status == GseCoreLossStatus::VALID; }
};

// Whether an export carries the behavioural core-loss element, and which part of the loss (ABT #2522).
//  - HYSTERESIS_PART: on (default), carrying the hysteresis part; the linear network carries the eddy part.
//  - FULL_LOSS: on (default), carrying the whole loss, because no linear network is emitted.
//  - FULL_LOSS_BY_SETTING: on, carrying the whole loss, because circuitSimulatorIncludeSteinmetzCoreLoss asks for it;
//    the linear network is then not emitted (it would count the loss twice).
//  - OFF_NETWORK_CARRIES_THE_LOSS: off (default), the linear network carries the whole loss (small-signal data, or a
//    power law at the reference flux).
//  - OFF_BY_SETTING: off, circuitSimulatorAutomaticBehaviouralCoreLoss is false.
//  - NOT_BUILT: it would be on, but calculate_gse_core_loss_params gives no element (its GseCoreLossStatus says why:
//    no large-signal loss form, or its local power law is not usable).
//  - UNSUPPORTED_BY_SIMULATOR: the exporter's simulator format has no element it can be written as (NL5, SIMBA, PLECS
//    exports): the netlist's core loss is the linear network's alone, and the netlist says which part that misses.
enum class BehaviouralCoreLossStatus : int {
    HYSTERESIS_PART = 0,
    FULL_LOSS = 1,
    FULL_LOSS_BY_SETTING = 2,
    OFF_NETWORK_CARRIES_THE_LOSS = 3,
    OFF_BY_SETTING = 4,
    NOT_BUILT = 5,
    UNSUPPORTED_BY_SIMULATOR = 6
};


} // namespace OpenMagnetics

namespace OpenMagnetics {


enum class CircuitSimulatorExporterModels : int {
    SIMBA,
    NGSPICE,
    LTSPICE,
    NL5,
    PLECS
};

void from_json(const json & j, CircuitSimulatorExporterModels & x);
void to_json(json & j, const CircuitSimulatorExporterModels & x);

inline void from_json(const json & j, CircuitSimulatorExporterModels & x) {
    if (j == "SIMBA") x = CircuitSimulatorExporterModels::SIMBA;
    else if (j == "NgSpice") x = CircuitSimulatorExporterModels::NGSPICE;
    else if (j == "LtSpice") x = CircuitSimulatorExporterModels::LTSPICE;
    else if (j == "NL5") x = CircuitSimulatorExporterModels::NL5;
    else if (j == "PLECS") x = CircuitSimulatorExporterModels::PLECS;
    else { throw std::runtime_error("Input JSON does not conform to schema!"); }
}

inline void to_json(json & j, const CircuitSimulatorExporterModels & x) {
    switch (x) {
        case CircuitSimulatorExporterModels::SIMBA: j = "SIMBA"; break;
        case CircuitSimulatorExporterModels::NGSPICE: j = "NgSpice"; break;
        case CircuitSimulatorExporterModels::LTSPICE: j = "LtSpice"; break;
        case CircuitSimulatorExporterModels::NL5: j = "NL5"; break;
        case CircuitSimulatorExporterModels::PLECS: j = "PLECS"; break;
        default: throw std::runtime_error("Unexpected value in enumeration \"[object Object]\": " + std::to_string(static_cast<int>(x)));
    }
}


// The values are stored as ints (Settings circuitSimulatorCurveFittingMode). 2 was FRACPOLE, removed with ABT #2522 (Alf,
// 2026-11-27); the others keep their numbers, and resolve_curve_fitting_mode throws UNSUPPORTED_CURVE_FITTING_MODE for 2.
enum class CircuitSimulatorExporterCurveFittingModes : int {
    ANALYTICAL = 0,
    LADDER = 1,
    ROSANO = 3,
    ROSANO_RLC = 4,  // Rosano with one terminal R||(L+C series) stage for high-frequency fit
    AUTO = 5
};

// Core loss ladder topology selection
// RIDLEY: RL, RL, RL nested stages (Ridley model)
// ROSANO: R || (R+L) || (R+L+C) parallel branches (Rosano model)
enum class CoreLossTopology : int {
    RIDLEY = 0,
    ROSANO = 1
};

// The data a circuit export's LINEAR core-loss network is built from (ABT #2522, Alf's design of 2026-11-25). The
// network needs no operating point; which data it comes from depends on the form of the material's loss data in MAS,
// chosen in this order (CircuitSimulatorExporter::core_loss_network_plan). The exporters write the value into the
// netlist as a comment naming it ("CoreLossNetworkSource::MICROMETALS_EDDY"); a reader decides on the enum.
//  - COMPLEX_PERMEABILITY: the tabulated mu'(f), mu''(f) (small-signal data), through MKF's magnetizing branch.
//  - LOSS_FACTOR: the tan(delta)/mu_i points (small-signal data), as mu'' = mu' tan(delta), tan(delta) = (tan(delta)/mu_i) mu_i
//    (CoreLossesLossFactorModel), through the same branch.
//  - MICROMETALS_EDDY / POCO_EDDY: the vendor formula's term that scales exactly with f^2 B^2 (the eddy-current loss),
//    which is a linear series resistance at every flux. The rest of the formula (hysteresis, faster than B^2 at small
//    flux) is the behavioural element's (BehaviouralCoreLossStatus::HYSTERESIS_PART).
//  - <METHOD>_SQUARE_LAW: a loss with one flux exponent b, |b - 2| <= squareLawFluxExponentTolerance: R_s from P/B^2 at
//    the reference flux density, within (B/B_ref)^(b-2) of it at any flux; the netlist states b.
//  - <METHOD>_AT_REFERENCE_FLUX: a loss with one flux exponent b farther from 2: R_s at the reference flux density
//    (CoreLossReferenceFlux: the design's or the caller's), scaled by (B/B_ref)^(b-2) elsewhere; the netlist states
//    B_ref, b and that factor at 10 mT and 300 mT.
//  - NONE: no network (CoreLossNetworkStatus says why).
enum class CoreLossNetworkSource : int {
    COMPLEX_PERMEABILITY = 0,
    LOSS_FACTOR = 1,
    MICROMETALS_EDDY = 2,
    POCO_EDDY = 3,
    MAGNETICS_SQUARE_LAW = 4,
    MAGNETICS_AT_REFERENCE_FLUX = 5,
    TDG_SQUARE_LAW = 6,
    TDG_AT_REFERENCE_FLUX = 7,
    STEINMETZ_SQUARE_LAW = 8,
    STEINMETZ_AT_REFERENCE_FLUX = 9,
    NONE = 10
};

// Whether an export carries a linear core-loss network, and why not (ABT #2522).
//  - FITTED: the network was fitted to its source and checked (check_core_shunt_network).
//  - NO_LOSS_DATA: the material has no loss data at all.
//  - FITTED_ONE_FREQUENCY: its only loss data are a loss factor at one frequency f0 (Alf, 2026-11-26): the network is
//    ONE resistor in parallel with Lmag dissipating the loss factor's loss at f0, valid near f0 only (no frequency
//    dependence is assumed); coefficients = {R_p}.
//  - UNSUPPORTED_LOSS_FORM: its loss data have a form the network does not build from (Roshen coefficients alone,
//    measured volumetric-loss points alone).
enum class CoreLossNetworkStatus : int {
    FITTED = 0,
    NO_LOSS_DATA = 1,
    FITTED_ONE_FREQUENCY = 2,
    UNSUPPORTED_LOSS_FORM = 3
};

// The source a material's network is built from, and what the netlist states about it (ABT #2522).
struct CoreLossNetworkPlan {
    CoreLossNetworkSource source = CoreLossNetworkSource::NONE;
    CoreLossNetworkStatus status = CoreLossNetworkStatus::NO_LOSS_DATA;
    // *_SQUARE_LAW and *_AT_REFERENCE_FLUX: the flux density R_s is evaluated at (T) and the flux exponents b of the
    // loss over the network window (one value for Magnetics/TDG; the lowest and highest of the Steinmetz ranges).
    // The flux density R_s was evaluated at: the reference's, or, for a square law without a reference, 1 T (the law
    // taken as exactly B^2; the netlist states b and the drift factors).
    std::optional<double> referenceFluxDensity;
    // The reference passed to the export, if any (CoreLossReferenceFlux).
    std::optional<CoreLossReferenceFlux> reference;
    double minimumFluxExponent = 2;
    double maximumFluxExponent = 2;
};

// MKF's small-signal magnetizing branch over the core network's window (ABT #2522, Alf's decision of 2026-11-25):
// Z_m(f) = j w N^2 / (R_core(mu=1)/mu(f) + R_gap) with mu = mu' - j mu'' the material's TABULATED complex permeability
// (Impedance::build_magnetizing_branch_model, tabulated only). In SERIES form, the form the network in parallel with
// Lmag is fitted against: seriesResistances = Re Z_m (= w L0 mu'' for an ungapped core, L0 = N^2/R_core(mu=1)),
// inductances = Im Z_m / w (= L0 mu'); both times anchorScale = Lmag / (Im Z_m(f0) / w), which puts the branch at the
// emitted inductance at the window start and keeps the material's loss tangent mu''/mu'.
// The magnetizing branch a loss-derived core network reproduces, in series form R_s(f) + j w L_t(f)
// (CircuitSimulatorExporter::core_network_target_branch, ABT #2522: the core loss through the complex reluctance).
struct CoreLossTargetBranch {
    std::vector<double> seriesResistances;
    std::vector<double> inductances;
};

struct SmallSignalCoreBranch {
    std::vector<double> frequencies;
    std::vector<double> seriesResistances;
    std::vector<double> inductances;
    double magnetizingInductance = 0;
    double anchorScale = 0;
    double windowStart = 0;
    double windowStop = 0;
};

// The core network the exporters place IN PARALLEL with the magnetizing inductance (ABT #2522): fitted so that Lmag in
// parallel with it reproduces MKF's small-signal magnetizing branch R_s(f) + j w L_t(f)
// (CircuitSimulatorExporter::small_signal_core_branch, calculate_core_shunt_network).
struct CoreShuntNetwork {
    CoreLossTopology topology = CoreLossTopology::RIDLEY;
    // RIDLEY: [R1, L1, ..., Rn, Ln, R0], Z = R0 + L1 || (R1 + L2 || (R2 + ... Ln || Rn)), n >= 1 (emit_core_ladder_spice).
    // ROSANO: [R1, R2, L1, ..., R(n+1), Ln, Rc, Lc, Cc], Z = R1 + sum_k (Lk || R(k+1)) + Lc || (Rc + 1/(j w Cc)),
    //         n >= 1 RL cells (emit_core_rosano_spice; n = 1 is the classic [R1, R2, L1, R3, L2, C1]); or, when the fit
    //         holds Cc at its bound (it no longer acts in the fit window), the RL network [R1, R2, L1, ..., R(n+1), Ln],
    //         Z = R1 + sum_k (Lk || R(k+1)), n >= 1 (odd size).
    // When the fit left the series resistance (ROSANO R1, RIDLEY R0) undetermined, it keeps
    // CircuitSimulatorExporter::coreNetworkSeriesResistanceResidualShare of the total and the rest moved into a cell
    // that is a flat resistor over the window (the canonical twin, coreNetworkFlatCellCornerFraction). Every element is
    // positive; the exporters write every one.
    std::vector<double> coefficients;
    // Its source and status (calculate_core_shunt_network); FITTED unless built otherwise.
    CoreLossNetworkPlan plan = CoreLossNetworkPlan{CoreLossNetworkSource::NONE, CoreLossNetworkStatus::FITTED};
    // The window the network was fitted over (FITTED only).
    double windowStart = 0;
    double windowStop = 0;
};

// How far Lmag in parallel with a core network misses MKF's magnetizing branch over the fit window (ABT #2522).
struct CoreShuntNetworkErrors {
    double meanResistanceError = 0;   // mean |Re Z - R_s| / R_s
    double worstReactanceError = 0;   // worst |Im Z / w - L_t| / L_t
    double worstFrequency = 0;
};

// The stage search of the core network fit (ABT #2522): the network found and, for each stage count tried in order,
// the best combined score max(mean R_s error / 10 %, worst inductance error / 5 %); a score <= 1 meets the export's
// tolerances. The search stops at the first network that meets them, or when a stage count improves the best score
// by less than 1 % relative.
// For each stage count it also keeps every start's fit error (the sum of squared residuals of core_shunt_log_func, in
// the fixed start order; infinity for a start that did not converge to a finite network) and the start the fit chose
// (empty when none converged): the first start, in that order, whose error ties with the smallest
// (CircuitSimulatorExporter::coreNetworkStartTieTolerance, coreNetworkStartTieResidual).
struct CoreShuntNetworkSearch {
    CoreShuntNetwork network;
    std::vector<size_t> stageCounts;
    std::vector<double> scores;
    std::vector<std::vector<double>> startErrors;
    std::vector<std::optional<size_t>> chosenStarts;
    bool meetsTolerances = false;
};

// The whole core-loss model of an export (ABT #2522): the linear network (empty unless emitted), the behavioural
// element (status VALID only when emitted) and why. One calculation (CircuitSimulatorExporter::calculate_core_loss_model)
// for all five exporters.
struct CoreLossModel {
    CoreShuntNetwork network;
    bool emitNetwork = false;
    GseCoreLossParams behavioural;
    BehaviouralCoreLossStatus behaviouralStatus = BehaviouralCoreLossStatus::OFF_BY_SETTING;
    bool emitBehavioural() const { return behavioural.is_valid() && (behaviouralStatus == BehaviouralCoreLossStatus::HYSTERESIS_PART ||
                                                                      behaviouralStatus == BehaviouralCoreLossStatus::FULL_LOSS ||
                                                                      behaviouralStatus == BehaviouralCoreLossStatus::FULL_LOSS_BY_SETTING); }
};

// MKF's DC-bias inductance tabulated for a circuit simulator (ABT #2522): the currents and the incremental
// inductances are Sweeper::sweep_magnetizing_inductance_over_dc_bias, the flux linkages their integral
// (lambda(0) = 0). The table runs past kneeCurrent, the first current the sweep reports saturated, so its
// last segment is the air-core inductance the model takes beyond the knee.
struct FluxLinkageCurve {
    std::vector<double> currents;
    std::vector<double> fluxLinkages;
    std::vector<double> inductances;
    double kneeCurrent = 0;
};

class CircuitSimulatorExporterModel {
    private:
    protected:
        CircuitSimulatorExporterCurveFittingModes _acResistanceMode = CircuitSimulatorExporterCurveFittingModes::LADDER;
    public:
        std::string programName = "Default";
        virtual std::string export_magnetic_as_symbol(Magnetic magnetic, std::optional<std::string> filePathOrFile = std::nullopt) = 0;
        virtual std::string export_magnetic_as_subcircuit(Magnetic magnetic, double frequency = defaults.measurementFrequency, double temperature = defaults.ambientTemperature, std::optional<std::string> filePathOrFile = std::nullopt, CircuitSimulatorExporterCurveFittingModes mode=CircuitSimulatorExporterCurveFittingModes::LADDER, std::optional<CoreLossReferenceFlux> coreLossReference = std::nullopt) = 0;
        static std::shared_ptr<CircuitSimulatorExporterModel> factory(CircuitSimulatorExporterModels programName);

};

class CircuitSimulatorExporter {
    private:
    protected:
        std::shared_ptr<CircuitSimulatorExporterModel> _model;
    public:
        CircuitSimulatorExporter(CircuitSimulatorExporterModels program);
        CircuitSimulatorExporter();

        // Canonical twin of the core network fit (ABT #2522, Alf's decision of 2026-11-29, option A): a cell acts as a
        // flat resistor over the fit window when its corner frequency is at or below this fraction of the window's
        // lowest frequency (Rosano RL cell R || L: R / (2 pi L) <= fraction * f_min), and as a short when its impedance
        // stays at or below this fraction of the series resistance at every window frequency. Derivation in
        // CircuitSimulatorInterface.cpp (canonicalize_core_network_series_resistance).
        static constexpr double coreNetworkFlatCellCornerFraction = 0.01;
        // The share of the total resistance (series + flat cell) that the canonical twin leaves in the series
        // resistance (Rosano R1, Ridley R0; Alf's decision of 2026-11-29). It cannot be 0: without R1 the magnetizing
        // inductance and the cell inductors form an inductor-only loop, which ngspice reports as a singular matrix at the
        // DC operating point (agent 20, ABT #2522: 1 singular and 22 timestep/timeout failures among the 27 decks without
        // R1). 1e-6 is the smallest share that breaks that loop while changing the network by about 1e-6: the window
        // impedance moves by about that relative amount, far inside the start tie tolerance (coreNetworkStartTieTolerance)
        // and the error limits of check_core_shunt_network, while the resistor stays ten decades above double round-off
        // of the total, a real element to the simulator. Agent 18's prototype with this share ran 60/60 decks at peak current and at 1e4 A.
        static constexpr double coreNetworkSeriesResistanceResidualShare = 1e-6;
        // Deterministic choice among the starts of a core network fit (ABT #2522, Alf's decision of 2026-11-29): a start
        // ties with the best when its fit error E (sum of squared log residuals) is within this RELATIVE tolerance of the
        // smallest, E - E_min <= coreNetworkStartTieTolerance * E_min, or within the error of a fit whose RMS log residual
        // (a relative error) is coreNetworkStartTieResidual; the first tied start in the fixed start order wins.
        // Derivation in CircuitSimulatorInterface.cpp (fit_core_shunt_network_with).
        static constexpr double coreNetworkStartTieTolerance = 1e-4;
        static constexpr double coreNetworkStartTieResidual = 1e-9;

        static double analytical_model(double x[], double frequency);
        static void analytical_func(double *p, double *x, int m, int n, void *data);
        static double ladder_model(double x[], double frequency, double dcResistance);
        static void ladder_func(double *p, double *x, int m, int n, void *data);
        static double core_ladder_model(double x[], double frequency, double dcResistance);
        static void core_ladder_func(double *p, double *x, int m, int n, void *data);
        static double core_rosano_model(double x[], double frequency);
        static void core_rosano_func(double *p, double *x, int m, int n, void *data);

        // Rosano winding model: Z = Rdc + sum_k(Rk || jwLk)  [flat series of parallel R||L cells]
        // coefficients: [R1, L1, R2, L2, ..., R6, L6]  (12 unknowns, 6 stages)
        static double winding_rosano_model(double x[], double frequency, double dcResistance);
        static void winding_rosano_func(double *p, double *x, int m, int n, void *data);

        // Rosano RLC winding model: Z = Rdc + (R1||L1) + ... + (R(n-1)||L(n-1)) + (Rn||(Ln+Cn))
        // Extends Rosano model with one RLC stage for better high-frequency accuracy
        // coefficients: [R1, L1, ..., Rn-1, Ln-1, Rn, Ln, Cn]  (2*n+1 unknowns, n stages with last being RLC)
        // nStages: total number of parallel stages
        // nRLCStages: number of RLC stages (currently 0 or 1 supported)
        static double winding_rosano_rlc_model(double x[], int nStages, int nRLCStages, double frequency, double dcResistance);
        static void winding_rosano_rlc_func(double *p, double *x, int m, int n, void *data);

        static std::vector<std::vector<double>> calculate_ac_resistance_coefficients_per_winding(Magnetic magnetic, double temperature, CircuitSimulatorExporterCurveFittingModes mode = CircuitSimulatorExporterCurveFittingModes::LADDER);
        
        /**
         * @brief Structure to hold mutual resistance ladder coefficients for a winding pair.
         * 
         * Based on Hesterman (2020) "Mutual Resistance" paper.
         * The mutual resistance R_ij represents the cross-coupling loss between windings.
         * 
         * Power dissipation: P = R11*I1² + R22*I2² + 2*R12*I1*I2*cos(θ)
         * where θ is the phase angle between currents.
         * 
         * For transformers, currents are typically ~180° out of phase, so:
         * - Positive R12: reduces total losses (cancellation)
         * - Negative R12: increases total losses (reinforcement)
         */
        struct MutualResistanceCoefficients {
            size_t windingIndex1;           // First winding index
            size_t windingIndex2;           // Second winding index
            std::vector<double> coefficients;  // R-L ladder coefficients [R1, L1, R2, L2, ...]
            double dcMutualResistance;      // DC value of mutual resistance
        };
        
        /**
         * @brief Calculate mutual resistance ladder coefficients for all winding pairs.
         * 
         * Returns a vector of MutualResistanceCoefficients, one for each unique pair.
         * For N windings, returns N*(N-1)/2 coefficient sets.
         * 
         * @param magnetic The magnetic component
         * @param temperature Operating temperature in Celsius
         * @return Vector of mutual resistance coefficients for each winding pair
         */
        static std::vector<MutualResistanceCoefficients> calculate_mutual_resistance_coefficients(
            Magnetic magnetic, double temperature);
        static CircuitSimulatorExporterCurveFittingModes resolve_curve_fitting_mode(CircuitSimulatorExporterCurveFittingModes mode);
        [[noreturn]] static void throw_unsupported_curve_fitting_mode(int mode, const std::string& where);
        // Window the core-resistance network is fitted over: the material's fitted Steinmetz span, or
        // 1 kHz..300 kHz for a material with no Steinmetz method (ABT #1456).
        static std::pair<double, double> core_resistance_fit_window(Magnetic magnetic);
        // Highest frequency the material's declared data reach (tabulated complex permeability, Steinmetz fits,
        // recommendations.maximumFrequency); throws when the material declares none of them (ABT #2522).
        static double material_data_maximum_frequency(Magnetic magnetic);
        // stop, or the material's data limit when that is lower; throws when the limit is not above start (ABT #2522).
        static double capped_sweep_stop(Magnetic magnetic, double start, double stop);
        static std::vector<double> calculate_core_resistance_coefficients(Magnetic magnetic, double temperature = defaults.ambientTemperature, CoreLossTopology topology = CoreLossTopology::RIDLEY);
        // true when the core material has a tabulated complex permeability (both mu' and mu'' as frequency points).
        static bool has_small_signal_core_data(Magnetic magnetic);
        // The source of the material's linear core-loss network (CoreLossNetworkSource, ABT #2522), first of: tabulated
        // complex permeability; loss factor at two or more frequencies; Micrometals or POCO formula (their eddy term);
        // Magnetics, TDG, Steinmetz power law (square law when every flux exponent b over the window has
        // |b - 2| <= squareLawFluxExponentTolerance, else at the reference flux density). Without any: status
        // NO_LOSS_DATA or UNSUPPORTED_LOSS_FORM; a loss factor at one frequency alone is FITTED_ONE_FREQUENCY. A power law
        // that is not a square law needs the reference (MissingCoreLossReferenceFluxException without it); a square law
        // uses it when given, else 1 T (b taken as 2).
        static CoreLossNetworkPlan core_loss_network_plan(Magnetic magnetic, std::optional<CoreLossReferenceFlux> reference = std::nullopt);
        // The export's core-loss reference flux (CoreLossReferenceFlux, Alf's decision of 2026-11-26): from the design's
        // operating point (MKF's magnetizing flux density AC peak, at the DC-biased permeability) or the caller's value;
        // nullopt when neither is given; throws when both are, or when the value or the operating point's AC flux is not positive.
        static std::optional<CoreLossReferenceFlux> core_loss_reference_flux(Magnetic magnetic, const std::optional<OperatingPoint>& operatingPoint,
                                                                             std::optional<double> magneticFluxDensityAcPeak);
        // MKF's magnetizing branch R_s(f) + j w L_t(f) the network is fitted against, at numberPoints log-spaced
        // frequencies over the network window, for the plan's source:
        //  - COMPLEX_PERMEABILITY, LOSS_FACTOR: Z_m(f) of the small-signal permeability (Impedance::build_magnetizing_branch_model,
        //    tabulated only; for LOSS_FACTOR a complex permeability built from the loss factor), over core_resistance_fit_window
        //    clipped to the data, starting at the first frequency where the data give a loss and ending before the first
        //    frequency where the branch inductance rises above (1 + maximumCoreNetworkWindowInductanceRise, half the 5 %
        //    inductance tolerance) times its start value or stops being positive or lossy (Lmag in parallel with an RL(C) network cannot raise the inductance);
        //    the branch is scaled to Lmag at the window start, keeping the loss tangent.
        //  - the loss-derived sources: MKF's volumetric loss P_v(f, B) (the source's term) at the flux B, over
        //    core_resistance_fit_window, as the branch's imaginary reluctance R'' = 2 P_v V_e / (w (B A_e)^2), and the
        //    causal real reluctance of that loss (core_network_target_branch); R_s and L_t of Z = j w N^2 / R.
        // Throws for a plan that is not FITTED, and when the window is empty.
        static SmallSignalCoreBranch core_loss_branch(Magnetic magnetic, double temperature, const CoreLossNetworkPlan& plan, size_t numberPoints = 20);
        // core_loss_branch for the tabulated complex permeability (kept for its tests).
        static SmallSignalCoreBranch small_signal_core_branch(Magnetic magnetic, double temperature, size_t numberPoints = 20);
        // The core network in parallel with Lmag (ABT #2522, Alf's design of 2026-11-25): fitted so that Lmag in
        // parallel with it reproduces core_loss_branch for the material's plan, with as many stages as the window
        // needs; no operating point is involved. A plan that is not FITTED gives that status and no coefficients.
        // Returns the best network found; check_core_shunt_network decides whether it may be emitted.
        static CoreShuntNetwork calculate_core_shunt_network(Magnetic magnetic, double temperature = defaults.ambientTemperature, CoreLossTopology topology = CoreLossTopology::RIDLEY,
                                                             std::optional<CoreLossReferenceFlux> reference = std::nullopt);
        // The export's whole core-loss model (CoreLossModel): the network, checked, and the behavioural element at
        // `frequency` (the GSE local power law is taken there and at the reference flux density), on by default where
        // the material has no network or the network carries only the eddy part (BehaviouralCoreLossStatus).
        static CoreLossModel calculate_core_loss_model(Magnetic magnetic, double frequency, double temperature, CoreLossTopology topology,
                                                       std::optional<CoreLossReferenceFlux> reference = std::nullopt, bool behaviouralSupported = true);
        // The fit behind calculate_core_shunt_network on given data: Lmag in parallel with the network against
        // R_s(f) + j w L_t(f). Stage counts from the historical network (Ridley 3 RL stages, Rosano 1 RL cell + RLC)
        // up to one per decade of the window plus one. Throws unless every L_t is positive: Lmag in parallel with an
        // RL network is inductive at every frequency.
        static CoreShuntNetworkSearch search_core_shunt_network(const std::vector<double>& frequencies, const std::vector<double>& seriesResistances,
                                                                double magnetizingInductance, const std::vector<double>& targetInductances, CoreLossTopology topology);
        // Impedance of the network exactly as the ngspice exporter emits it (ladder or Rosano).
        static std::complex<double> core_shunt_network_impedance(const CoreShuntNetwork& network, double frequency);
        // Errors of Lmag in parallel with `network` against R_s(f) + j w L_t(f) at `frequencies` (L_t > 0, else throws).
        static CoreShuntNetworkErrors core_shunt_network_errors(const CoreShuntNetwork& network, const std::vector<double>& frequencies,
                                                                const std::vector<double>& seriesResistances, double magnetizingInductance,
                                                                const std::vector<double>& targetInductances);
        // The magnetizing branch the core network in parallel with Lmag must reproduce at each of `frequencies` for a
        // loss-derived source (ABT #2522; Alf's decisions of 2026-11-23, 2026-11-25 and 2026-11-27): the CAUSAL branch of
        // MKF's core loss, through the flux path's complex reluctance R' + j R''. seriesResistances are MKF's core series
        // resistance with the magnetizing current through Lmag, R_s,in = 2 P_v V_e Lmag^2 / (B N A_e)^2, which fixes
        // R'' = N^2 R_s,in / (w Lmag^2) (the loss at fixed flux); R' follows by Kramers-Kronig in its local power-law form
        // dR'/d ln w = q cot(q pi/2) R'' (q the log-slope of R'', exact for a piecewise power law; 0 at q = 1, so a loss
        // in f^2 is one constant resistor in parallel with Lmag), anchored so that N^2 / R' = Lmag at frequencies.front().
        // The gap is real and lossless and drops out. Returns R_s = Re Z and L_t = Im Z / w of Z = j w N^2 / R.
        // It can differ from MKF's permeability model (ComplexPermeability): the loss is the reference, mu' is not.
        // Throws when |q| >= 2 or R' stops being positive.
        static CoreLossTargetBranch core_network_target_branch(Magnetic magnetic, const std::vector<double>& frequencies, const std::vector<double>& seriesResistances,
                                                               double magnetizingInductance, double temperature = defaults.ambientTemperature);
        // Throws unless the magnetizing inductance in parallel with the core network reproduces MKF's
        // magnetizing branch R_s(f) + j w L_t(f) (core_loss_branch) across its window (core_shunt_network_errors
        // within the tolerances), or, for a status other than FITTED, unless the network is empty and the plan
        // of the material gives that status (ABT #2522).
        static void check_core_shunt_network(Magnetic magnetic, double temperature, const CoreShuntNetwork& network);
        // MKF's DC-bias curve as a flux-linkage table for the saturating inductor of the circuit exports (ABT #2522).
        static FluxLinkageCurve calculate_flux_linkage_curve(Magnetic magnetic, double temperature = defaults.ambientTemperature, size_t numberPoints = 101);
        // The behavioural element's parameters for `part` of the loss at `frequency` and the reference flux density
        // (the reference flux; without one at 1 T for a loss that is an exact power law in B, otherwise
        // MissingCoreLossReferenceFluxException). The status
        // says why there is no element (GseCoreLossStatus); missing core geometry or turns throw.
        static GseCoreLossParams calculate_gse_core_loss_params(Magnetic magnetic, double frequency, double temperature = defaults.ambientTemperature,
                                                                GseCoreLossPart part = GseCoreLossPart::FULL, std::optional<CoreLossReferenceFlux> reference = std::nullopt);
        std::string export_magnetic_as_symbol(Magnetic magnetic, std::optional<std::string> outputFilename = std::nullopt, std::optional<std::string> filePathOrFile = std::nullopt);
        std::string export_magnetic_as_subcircuit(Magnetic magnetic, double frequency = defaults.measurementFrequency, double temperature = defaults.ambientTemperature, std::optional<std::string> outputFilename = std::nullopt, std::optional<std::string> filePathOrFile = std::nullopt, CircuitSimulatorExporterCurveFittingModes mode=CircuitSimulatorExporterCurveFittingModes::LADDER,
                                                 std::optional<OperatingPoint> operatingPoint = std::nullopt, std::optional<double> coreLossReferenceFluxDensity = std::nullopt);
};

class CircuitSimulatorExporterSimbaModel : public CircuitSimulatorExporterModel {
    public:
        std::string programName = "Simba";
        double _scale;
        double _modelSize = 50;
        size_t _precision = 12;

        std::string generate_id();
        std::mt19937 _gen;
        CircuitSimulatorExporterSimbaModel();
        // No Simba symbol exporter exists. Returning a "Not supported" string here was written to
        // the caller's file as if it were a symbol (ABT #1647): fail loudly, like NL5.
        std::string export_magnetic_as_symbol(
            [[maybe_unused]] Magnetic magnetic,
            [[maybe_unused]] std::optional<std::string> filePathOrFile = std::nullopt) override {
            throw NotImplementedException("Simba exporter does not support symbol export");
        }
        std::string export_magnetic_as_subcircuit(Magnetic magnetic, double frequency = defaults.measurementFrequency, double temperature = defaults.ambientTemperature, std::optional<std::string> filePathOrFile = std::nullopt, CircuitSimulatorExporterCurveFittingModes mode=CircuitSimulatorExporterCurveFittingModes::LADDER, std::optional<CoreLossReferenceFlux> coreLossReference = std::nullopt) override;
        ordered_json create_device(std::string libraryName, std::vector<int> coordinates, int angle, std::string name);
        ordered_json create_air_gap(std::vector<int> coordinates, double area, double length, int angle, std::string name);
        ordered_json create_core(double initialPermeability, std::vector<int> coordinates, double area, double length, int angle, std::string name);
        ordered_json create_winding(size_t numberTurns, std::vector<int> coordinates, int angle, std::string name);
        ordered_json create_pin(std::vector<int> coordinates, int angle, std::string name);
        ordered_json create_resistor(double resistance, std::vector<int> coordinates, int angle, std::string name);
        ordered_json create_inductor(double inductance, std::vector<int> coordinates, int angle, std::string name);
        ordered_json create_capacitor(double capacitance, std::vector<int> coordinates, int angle, std::string name);
        std::pair<std::vector<ordered_json>, std::vector<ordered_json>> create_ladder(std::vector<double> ladderCoefficients, std::vector<int> coordinates, std::string name);
        std::pair<std::vector<ordered_json>, std::vector<ordered_json>> create_rosano_ladder(std::vector<double> coefficients, std::vector<int> coordinates, std::string name);
        ordered_json create_magnetic_ground(std::vector<int> coordinates, int angle, std::string name);
        ordered_json create_connector(std::vector<int> startingCoordinates, std::vector<int> endingCoordinates, std::string name);
        ordered_json merge_connectors(ordered_json connectors);
};

class CircuitSimulatorExporterNgspiceModel : public CircuitSimulatorExporterModel {
    public:
        std::string programName = "Ngspice";
        // NgSpice has no symbol files; see the Simba note above (ABT #1647).
        std::string export_magnetic_as_symbol(
            [[maybe_unused]] Magnetic magnetic,
            [[maybe_unused]] std::optional<std::string> filePathOrFile = std::nullopt) override {
            throw NotImplementedException("NgSpice exporter does not support symbol export");
        }
        std::string export_magnetic_as_subcircuit(Magnetic magnetic, double frequency = defaults.measurementFrequency, double temperature = defaults.ambientTemperature, std::optional<std::string> filePathOrFile = std::nullopt, CircuitSimulatorExporterCurveFittingModes mode=CircuitSimulatorExporterCurveFittingModes::LADDER, std::optional<CoreLossReferenceFlux> coreLossReference = std::nullopt) override;
};

class CircuitSimulatorExporterLtspiceModel : public CircuitSimulatorExporterModel {
    public:
        std::string programName = "Ltspice";
        std::string export_magnetic_as_subcircuit(Magnetic magnetic, double frequency = defaults.measurementFrequency, double temperature = defaults.ambientTemperature, std::optional<std::string> filePathOrFile = std::nullopt, CircuitSimulatorExporterCurveFittingModes mode=CircuitSimulatorExporterCurveFittingModes::LADDER, std::optional<CoreLossReferenceFlux> coreLossReference = std::nullopt) override;
        std::string export_magnetic_as_symbol(Magnetic magnetic, std::optional<std::string> filePathOrFile = std::nullopt);
};

class CircuitSimulatorExporterPlecsModel : public CircuitSimulatorExporterModel {
    public:
        std::string programName = "PLECS";
        double _modelSize = 400;
        size_t _precision = 6;

        CircuitSimulatorExporterPlecsModel() = default;

        std::string export_magnetic_as_symbol(Magnetic magnetic, std::optional<std::string> filePathOrFile = std::nullopt);
        std::string export_magnetic_as_subcircuit(Magnetic magnetic, double frequency = defaults.measurementFrequency, double temperature = defaults.ambientTemperature, std::optional<std::string> filePathOrFile = std::nullopt, CircuitSimulatorExporterCurveFittingModes mode = CircuitSimulatorExporterCurveFittingModes::LADDER, std::optional<CoreLossReferenceFlux> coreLossReference = std::nullopt) override;

    private:
        std::string encode_init_commands(const std::string& plainText);
        std::string emit_header(const std::string& name);
        std::string emit_footer();
        std::string emit_schematic_header();
        std::string emit_schematic_footer();
        std::string emit_magnetic_interface(const std::string& name, const std::string& turnsVar, int polarity, std::vector<int> position, const std::string& direction, bool flipped);
        std::string emit_p_sat(const std::string& name, const std::string& areaVar, const std::string& lengthVar, const std::string& muRVar, const std::string& bSatVar, std::vector<int> position, const std::string& direction, bool flipped);
        std::string emit_p_air(const std::string& name, const std::string& areaVar, const std::string& lengthVar, std::vector<int> position, const std::string& direction, bool flipped);
        std::string emit_ac_voltage_source(const std::string& name, std::vector<int> position);
        std::string emit_resistor(const std::string& name, const std::string& valueVar, std::vector<int> position);
        std::string emit_scope(const std::string& name, std::vector<int> position);
        std::string emit_probe(const std::string& name, std::vector<int> position, const std::vector<std::pair<std::string, std::string>>& probes);
        std::string emit_connection(const std::string& type, const std::string& srcComponent, int srcTerminal, const std::string& dstComponent, int dstTerminal, std::vector<std::vector<int>> points = {});

        // Shared helpers for subcircuit/symbol export
        void build_physical_init(std::ostringstream& init, Core& core,
                                  const std::vector<Winding>& windings,
                                  const std::vector<ColumnElement>& columns,
                                  double temperature);
        void build_magnetic_schematic(std::ostringstream& init, std::ostringstream& schematic,
                                       Core& core,
                                       const std::vector<Winding>& windings,
                                       const std::vector<ColumnElement>& columns,
                                       bool isMultiColumn, int yBase);
        void build_electrical_schematic(std::ostringstream& schematic,
                                         const std::vector<Winding>& windings,
                                         bool isMultiColumn, int yBase);
        std::string assemble_plecs_file(const std::string& name, const std::string& initStr, const std::string& schematicStr);
};

class CircuitSimulationReader {
  public:
    enum class DataType : int {
        TIME,
        VOLTAGE,
        CURRENT,
        MAGNETIZING_CURRENT,
        UNKNOWN
    };

    // ABT #2374: a cell that is not a number (NaN, an infinity, text, a decimal comma). It is not read:
    // the column's data keeps a quiet NaN in its slot only so that later rows keep their index, and every
    // use of the column checks this list, never the value. A file is not refused for such a cell; an
    // extraction whose period contains it is, with the line and column named here.
    struct UnreadableCell {
        size_t index;               // position in the column's data
        size_t lineNumber;          // line of the file, 1-based
        size_t columnNumber;        // column of the file, 1-based
        std::string token;          // the cell as written
        size_t numericPrefixLength; // length of the leading part that is a number (0 if none)
    };

  private:
    class CircuitSimulationSignal {
        public:
            CircuitSimulationSignal() = default;
            virtual ~CircuitSimulationSignal() = default;
            std::string name;
            std::vector<double> data;
            std::vector<UnreadableCell> unreadableCells;  // in increasing index order
            DataType type;
            size_t windingIndex;
            size_t operatingPointIndex;

        public:

    };


    std::vector<CircuitSimulationSignal> _columns;
    std::vector<Waveform> _waveforms;
    CircuitSimulationSignal _time;

    // One extraction window per time axis, keyed by the time column's name. All
    // signals sharing an axis reuse the window (voltage and current of one
    // winding stay aligned), while signals paired with a different time column
    // (multi-acquisition files) get their own — indexes into one axis are
    // meaningless on another.
    std::map<std::string, std::pair<size_t, size_t>> _periodWindowPerTimeAxis;

    std::vector<std::string> _timeAliases = {"TIME", "Time", "time", "[s]"};
    std::vector<std::string> _magnetizingCurrentAliases = {"Imag", "MAG", "mag", "Im", "magnetizing"};
    std::vector<std::string> _currentAliases = {"Inductor current", "CURRENT", "CURR", "Current", "Curr", "current", "curr", "Ipri", "Isec", "I_", "i_", "I(", "i(", "[A]", "Ip", "Is", "It", "Id"};
    std::vector<std::string> _voltageAliases = {"Inductor voltage", "VOLTAGE", "VOLT", "Voltage", "Volt", "voltage", "volt", "Vpri", "Vsec", "Vout", "V_", "v_", "V(", "v(", "[V]", "Vp", "Vs", "Vt"};
    std::vector<std::string> _currentPrefixes = {"I"};
    std::vector<std::string> _voltagePrefixes = {"V"};

  public:

    CircuitSimulationReader() = default;
    virtual ~CircuitSimulationReader() = default;

    CircuitSimulationReader(std::string filePathOrFile, bool forceFile=false);

    void process_line(std::string line, char separator);
    void process_line_with_context(const std::string& line, char separator, size_t lineNumber);
    bool extract_winding_indexes(size_t numberWindings);
    bool extract_column_types(double frequency);
    OperatingPoint extract_operating_point(size_t numberWindings, double frequency, std::optional<std::vector<std::map<std::string, std::string>>> mapColumnNames = std::nullopt, double ambientTemperature = 25);
    std::vector<std::map<std::string, std::string>> extract_map_column_names(size_t numberWindings, double frequency);
    bool assign_column_names(std::vector<std::map<std::string, std::string>> columnNames);
    std::vector<std::string> extract_column_names();
    const std::vector<CircuitSimulationSignal>& get_columns() const { return _columns; }
    Waveform extract_waveform(CircuitSimulationSignal signal, double frequency, bool sample=true);
    // Pair the signal with an explicit time axis (the time column selected for
    // the signal's winding). The single-argument overload above keeps pairing
    // with the file's first time-like column for auto-detected imports.
    Waveform extract_waveform(CircuitSimulationSignal signal, const CircuitSimulationSignal& timeSignal, double frequency, bool sample=true);
    static CircuitSimulationSignal find_time(std::vector<CircuitSimulationSignal> columns);
    Waveform get_one_period(Waveform waveform, double frequency, bool sample=true, bool alignToZeroCrossing=true, const std::string& timeAxisName="");
    // The separator with the most columns among comma, semicolon, tab and pipe (outside quotes and
    // parentheses); when none of them is present, ' ' for runs of whitespace (ABT #2374).
    static char guess_separator(std::string line);
    // Split a line on `separator`, ignoring any separator that falls inside a
    // double-quoted field OR inside balanced parentheses. The latter keeps
    // SPICE differential probes such as LTspice's V(node_p,node_n) intact when
    // the file is comma-separated. Quotes are preserved in the returned tokens
    // (callers strip surrounding quotes themselves).
    // A separator of ' ' (returned by guess_separator for PSIM / SIMetrix .txt exports, ABT #2374) means
    // runs of spaces and tabs: leading, trailing and repeated whitespace never makes an empty field.
    static std::vector<std::string> split_fields(const std::string& line, char separator);
    // The message naming an unreadable cell: line, column, the column's name and the cell as written.
    static std::string unreadable_cell_message(const UnreadableCell& cell, const std::string& columnName);
    // A column can be a time axis only when every cell of it is a number and it increases.
    static bool is_time_axis(const CircuitSimulationSignal& column);
    static bool can_be_voltage(std::vector<double> data, double limit=0.05);
    static bool can_be_time(std::vector<double> data);
    static bool can_be_current(std::vector<double> data, double limit=0.05);
    std::optional<CircuitSimulationReader::DataType> guess_type_by_name(std::string name);
};

// ABT #120.1: derives from the base so the factory can construct it —
// CircuitSimulatorExporter(NL5) used to throw "Unknown program" despite this
// exporter being fully implemented.
class CircuitSimulatorExporterNl5Model : public CircuitSimulatorExporterModel {
    private:
        int _precision = 10;

    public:
        CircuitSimulatorExporterNl5Model() { programName = "Nl5"; }

        // NL5 has no symbol-file concept comparable to LTspice .asy / Simba
        // symbols; fail loudly rather than emit something fictional.
        std::string export_magnetic_as_symbol(
            [[maybe_unused]] Magnetic magnetic,
            [[maybe_unused]] std::optional<std::string> filePathOrFile = std::nullopt) override {
            throw NotImplementedException("NL5 exporter does not support symbol export");
        }

        std::string export_magnetic_as_subcircuit(
            Magnetic magnetic,
            double frequency,
            double temperature,
            std::optional<std::string> filePathOrFile = std::nullopt,
            CircuitSimulatorExporterCurveFittingModes mode =
                CircuitSimulatorExporterCurveFittingModes::AUTO,
            std::optional<CoreLossReferenceFlux> coreLossReference = std::nullopt) override;
};




} // namespace OpenMagnetics
