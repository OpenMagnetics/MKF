#pragma once
#include "MAS.hpp"
#include "constructive_models/Coil.h"
#include "constructive_models/Magnetic.h"
#include "processors/Inputs.h"
#include "support/Exceptions.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

namespace OpenMagnetics {

// MAS current-sign convention (MAS docs/inputs.md, "Sign convention of the excitations"; MKF since 2026-09-24): the
// current of a primary-side winding is positive INTO its dot, the current of every other winding positive OUT OF its dot;
// as amended by Alf (2026-12-10, ABT #3527), a flyback output's current is positive INTO its dot. MKF's field, its
// parallel-current split and its losses need each winding's ampere-turns on one common sense, c_w (+1 read into the dot,
// -1 read out of it). An operating point read with the wrong c_w gives those steps the load ampere-turns twice instead of
// cancelling them (ABT #3527: 279.7 A-turns instead of 9.8, 29 W instead of 3.35 W).
//
// This class decides c_w from the operating point, with two laws the sign convention cannot change:
//
// 1. Flux continuity (the hand-over). A rectified output that conducts only while the primary side does not (a flyback)
//    takes over the magnetizing ampere-turns the primary side leaves. The flux cannot jump, so N_w i_w has the sense the
//    primary's had: c_w = sign(<P>) sign(<i_w>), P = the primary side's ampere-turns. No voltage and no inductance are
//    needed. Files exist with both signs (positive: the amended MAS and every file before 2026-09-24; negative:
//    Kirchhoff since 2026-09-24, the letter of the docs at that time); each is read as it was written.
//
// 2. Faraday's law, for the other non-primary windings. The primary voltage fixes the magnetizing current:
//    i_F = (1/Lm) * integral(v_ref - <v_ref>) dt, harmonic by harmonic I_F,k = V_k / (j w_k Lm). Ampere's law fixes it
//    from the currents: i_net = sum_w c_w N_w i_w / N_ref. Reading a set S of windings into the dot instead of out of it
//    adds D_S = 2 sum_{w in S} N_w i_w / N_ref to i_net. Every subset S is scored by r_S = rms(i_net,S - i_F) over the AC
//    harmonics (the voltage does not fix the DC); S = {} is the MAS reading, S* the best one.
//    The MAS reading gets the benefit of the doubt: r_{} is only the part of i_net outside the flux's shape (orthogonal
//    to i_F over the harmonics), r_{} = sqrt(||a||^2 - <a, i_F>^2 / ||i_F||^2). The part in the flux's shape is the
//    magnetizing current, which many files leave out, state for another inductance or give to every winding (the
//    triangular currents of ABT #2384 and of the web's default excitations, which carry no power in either reading);
//    it says nothing about which way the load current is written. What remains is the load current, the power the
//    windings exchange. r_{} then needs no inductance; r_S keeps the whole of i_F.
//    The reading S* stands against the MAS one when r_{} / r_{S*} > residualRatioMargin (K = 3). Why this margin: an
//    error E in i_F (the inductance's own error, leakage and resistive drops in v_ref, sampling) moves both residuals by
//    at most E, and r_{} + r_{S*} >= ||D|| (triangle inequality; with r_{}'s reduction, ||D|| outside the
//    flux's shape). A file that follows MAS has r_{} <= E and
//    r_{S*} >= ||D|| - E, so its ratio exceeds K only if E > ||D|| K/(K+1): 3/4 of the sign-dependent ampere-turns. A
//    file that violates MAS is caught while E < ||D||/(K+1), 1/4 of them. In between nothing is judged.
//    A winding of S* is a flyback-type output all the same (an active-clamp flyback, an isolated buck or buck-boost,
//    whose primary keeps conducting) when its energy comes from the field, not from the primary side at that moment:
//    while it conducts, the primary side puts in less than half of the energy the outputs take, -<v_ref P>/<v_ref A> <
//    1/2, A the outputs' ampere-turns. A transformer's primary puts in all of it and the energy the field gains (>= 1);
//    a flyback's none (0); an active clamp's none either, whatever the shape of its resonant current, because the clamp
//    capacitor's charge balances over that interval (0); an isolated buck's D - (1 - D) I_1/I_2' (its output capacitor,
//    I_1 and I_2' the primary's and the reflected secondary's load), below 1/2 for D < 1/2. The current need not be
//    rectified: a synchronous rectifier, or a secondary ringing with its switch's capacitance, reverses for a moment,
//    and the energy that goes back into the field then is in the same integral with its sign; a transformer's secondary
//    also reverses, and its ratio stays >= 1. Its c_w is +1 and nothing is refused. Any other winding of S* breaks the
//    convention: VIOLATES_MAS.
//
// Three guards keep the Faraday verdict off operating points that do not carry its evidence:
//  - AMPERE_TURNS_CANCEL_EXACTLY: an ideal transformer's currents (the DAB of ABT #2384) cancel in one of the readings:
//    the file leaves its magnetizing current out, so E >= ||i_F|| by construction. By the bounds above the verdict is
//    still right while ||i_F|| < ||D||/(K+1); from there on it is not assessed. With cancelling ampere-turns
//    ||D|| = 2 ||P||, so the limit is ||i_F|| >= 2 ||P||/(K+1) = ||P||/2. "Cancel" is a net within
//    Inputs::negligibleCurrentFraction (1 %) of ||P||, at least 50 times less than the i_F it should show there.
//  - SIGN_DEPENDENT_RIPPLE_NEGLIGIBLE: the verdict compares AC parts only. When the AC part of the non-primary
//    ampere-turns is within 1 % of their peak (the web's CMC test: 0.02 %), MKF's conduction classifier reads it as no
//    current. A waveform given to three significant digits has samples wrong by up to 0.05 % of its peak, which the
//    verdict tolerates up to ||D||/(K+1), i.e. an AC part of 0.05 % x (K+1) = 0.2 % of the peak: 1 % keeps five times
//    that. Nothing is lost: a DC current causes no proximity loss, whichever its sign.
//  - AMBIGUOUS_WINDINGS: another set of windings, without one of S* whose sign matters, explains the voltage within K of
//    S* by reading a winding outside S* into the dot instead (two identical secondary currents that the primary does not
//    carry, e.g. placeholders). One of them would
//    have to be named at random.
// The magnetizing inductance is not fitted per reading: letting each reading pick its own Lm (within a factor 1.25,
// 1.5 or 2 of the design's) accepts readings whose net current merely has the flux's shape at the wrong scale, and on
// MKF's fixtures it flagged synthetic operating points whose currents are purely inductive in every winding.
enum class CurrentSignConventionVerdict {
    FOLLOWS_MAS,     // every winding can be read as MAS defines it (flyback outputs either way round)
    VIOLATES_MAS,    // a winding that is no flyback output is clearly given into the dot
    NOT_ASSESSABLE   // the operating point does not carry what the check needs; see the reason
};

enum class CurrentSignConventionUnassessableReason {
    NONE,
    NO_PRIMARY_SIDE_WINDING,         // no reference winding: all directions are the same, signs are only a global sign
    NO_OTHER_SIDE_WINDING,           // every winding is primary-side: the convention flips none of them
    EXCITATION_COUNT_MISMATCH,       // excitations and windings differ in number
    NO_REFERENCE_VOLTAGE_WAVEFORM,   // the reference winding has no voltage waveform: Faraday has nothing to work from
    NO_CURRENT_WAVEFORM,             // a winding has no current waveform
    DIFFERENT_FREQUENCIES,           // the windings' excitations are given at different frequencies
    NO_ALTERNATING_VOLTAGE,          // the reference voltage has no AC harmonics
    NO_SIGN_DEPENDENT_CURRENT,       // the non-primary windings carry no AC ampere-turns, so their sign changes nothing
    NO_MAGNETIZING_INDUCTANCE,       // the magnetizing inductance is not a positive finite number
    NO_TURNS,                        // a winding's number of turns is not a positive finite number
    AMPERE_TURNS_CANCEL_EXACTLY,     // ideal-transformer currents without the magnetizing current the voltage asks for
    SIGN_DEPENDENT_RIPPLE_NEGLIGIBLE, // the non-primary windings' AC ampere-turns are within 1 % of their peak
    AMBIGUOUS_WINDINGS               // different windings read into the dot explain the voltage equally well: none can be named
};

struct CurrentSignConventionAssessment {
    CurrentSignConventionVerdict verdict = CurrentSignConventionVerdict::NOT_ASSESSABLE;
    CurrentSignConventionUnassessableReason reason = CurrentSignConventionUnassessableReason::NONE;
    // c_w per winding: +1 for a current read into the dot, -1 for one read out of it. By isolation side, +1 also for the
    // flyback outputs given into the dot. Empty only with NO_TURNS or EXCITATION_COUNT_MISMATCH.
    std::vector<int8_t> currentDirectionPerWinding;
    // The windings that break the convention; empty unless VIOLATES_MAS.
    std::vector<size_t> windingsReadIntoDot;
    // The non-primary windings recognised as flyback outputs (by the hand-over, or by Faraday and the energy test).
    std::vector<size_t> flybackOutputWindings;
    // r_{} / r_{S*} (> margin means VIOLATES_MAS). 1 when S* is empty.
    double residualRatio = 1;
    // In A referred to the reference winding: the MAS reading's residual (outside the flux's shape), the best reading's, and
    // ||D_{S*}|| (the rms of the ampere-turns the sign of S* changes). NaN when not assessable.
    double residualMasReading = std::numeric_limits<double>::quiet_NaN();
    double residualBestReading = std::numeric_limits<double>::quiet_NaN();
    double signDependentCurrent = std::numeric_limits<double>::quiet_NaN();
    double magnetizingInductance = std::numeric_limits<double>::quiet_NaN();
    // r_{} / min_{S not empty} r_S at the nominal Lm, whatever the verdict: how far the operating point is from the
    // margin (< 1: the MAS reading fits best). NaN when not assessable.
    double residualRatioAgainstBestOtherReading = std::numeric_limits<double>::quiet_NaN();
};

class CurrentSignConvention {
  public:
    static constexpr double residualRatioMargin = 3.0;
    // A flyback output's conduction instants may overlap the primary side's by this fraction of them (the commutation):
    // the conduction classifier's figure for "not always together" (Inputs::windings_alternate, ABT #1467).
    static constexpr double maximumHandOverOverlap = 0.1;
    // Below this share of its energy put in by the primary side while it conducts, an output is fed by the field.
    static constexpr double maximumFlybackPrimaryShare = 0.5;
    // Subsets of up to this many non-primary windings are scored one by one (2^n readings); with more, only the MAS
    // reading and all of them into the dot are compared.
    static constexpr size_t maximumWindingsScoredBySubset = 8;

    // The verdict for one operating point of `coil` with magnetizing inductance `magnetizingInductance` (H, referred to
    // the reference winding). Pure: never throws for a violation.
    static CurrentSignConventionAssessment assess(const OperatingPoint& operatingPoint, const Coil& coil,
                                                  double magnetizingInductance);

    // c_w of every winding of `magnetic` for this operating point, or CurrentSignConventionException on VIOLATES_MAS.
    // Every step that applies the convention to a user's currents takes its directions from here
    // (CoilMesher::calculate_current_direction_per_winding(magnetic, operatingPoint)). The design's magnetizing
    // inductance (MKF's reluctance model, no bias) is computed only when the verdict depends on it.
    // operatingPointIndex goes into the exception when the caller knows it.
    static std::vector<int8_t> resolve_current_directions(const OperatingPoint& operatingPoint, const Magnetic& magnetic,
                                                          std::optional<size_t> operatingPointIndex = std::nullopt);

    // resolve_current_directions for its refusal only.
    static void check(const OperatingPoint& operatingPoint, const Magnetic& magnetic,
                      std::optional<size_t> operatingPointIndex = std::nullopt);

    // Every operating point of an adviser's inputs, before any candidate exists: the windings the adviser will build
    // (`coil`'s turns and sides when given, else the required turns ratios and isolation sides, by index where none are
    // required, as CoreAdviserPipeline assigns them) and the required magnetizing inductance. The candidates' inductance
    // is anywhere in that requirement, so a violation must hold at both its ends (no maximum: an infinite inductance);
    // r_{} does not depend on Lm and r_S^2 is convex in 1/Lm, so it then holds in between. Throws CurrentSignConventionException with the
    // operating point's index. Called next to Inputs::check_adviser_inputs_volt_second_balance: an adviser evaluates
    // candidates inside catch blocks that would cull them one by one instead of stopping.
    static void check_adviser_inputs(const Inputs& inputs, const std::optional<Coil>& coil = std::nullopt);
};

// The exception's typed fields for a binding that answers JSON: {"code", "message", "operatingPointIndex" (null when the
// operating point was handed in alone), "windingIndices"}. The web offers the sign flip from these, never from the text.
json current_sign_convention_error_to_json(const CurrentSignConventionException& exception);

} // namespace OpenMagnetics
