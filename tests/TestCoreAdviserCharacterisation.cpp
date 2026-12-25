// =============================================================================
// TestCoreAdviserCharacterisation.cpp
// =============================================================================
// Characterisation tests for the CoreAdviser end-to-end pipeline.
//
// PURPOSE
//   Lock the CURRENT top-N output of CoreAdviser::get_advised_core across the
//   matrix (mode × application), so that any refactor of the 3 196-line
//   CoreAdviser.cpp (Phase 5 in the audit) preserves the exact ranking and
//   scores to within 1e-6 relative tolerance.
//
// MATRIX
//   AVAILABLE_CORES  × POWER                       (typical inductor query)
//   STANDARD_CORES   × POWER                       (catalogue-only query)
//   AVAILABLE_CORES  × INTERFERENCE_SUPPRESSION    (toroidal CMC-style query)
//
// SHAPE OF EACH SNAPSHOT TEST
//   - Fixed inputs (frequency, voltage, current, inductance, etc.).
//   - Fixed cores fixture (tests/testData/test_cores.ndjson, ~4800 cores after
//     parse-skips) — already used by TestCoreAdviser.cpp.
//   - Strict equality on the ordered top-N core names.
//   - WithinRel(1e-6) on each score.
//
// REGENERATING SNAPSHOTS
//   Flip kRegenerateBaselines = true, run, copy the printed BASELINE lines
//   into the kSnapshots tables below, flip back.
//
// BENCHMARKS  (tag: [!benchmark])
//   Time get_advised_core on the full fixture for the three scenarios above.
//   Baselines recorded at the bottom of the file.
// =============================================================================

#include <numbers>
#include <source_location>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "advisers/CoreAdviser.h"
#include "processors/Inputs.h"
#include "physical_models/Impedance.h"
#include "support/Settings.h"

#include "TestingUtils.h"

using namespace MAS;
using namespace OpenMagnetics;
using Catch::Matchers::WithinRel;

namespace {

constexpr bool kRegenerateBaselines = false;
// 1e-4, NOT 1e-6: clean-rebuild reproducibility of these scores is ~3e-5 relative
// (measured 2026-08-02 at the cbb622a4 re-pin commit itself: identical source,
// clean ninja rebuild, top-5 identities identical, every score off by ~2.7e-5 —
// the 1e-6 pins only ever matched the exact binary that generated them). 1e-4
// sits 3x above that floor and 100x below the ~1e-2 shift a real physics change
// produces, so identity flips and real drift still fail loudly.
constexpr double kRelTol = 1e-4;
// AVAILABLE_CORES x POWER only: 5e-3 (0.5 %) on the SCORE, approved by Alf on 2026-10-12 ("just repin
// it by adding some margin"). Stacked model changes keep moving this score by about 0.1 % with the
// same core (ABT #1766 -0.22 %, ABT #1467 -0.098 %), each one failing the 1e-4 pin without any change
// of ranking. The core NAMES are still compared exactly, so an identity flip fails as before.
constexpr double kRelTolAvailablePower = 5e-3;

// --- Fixture loader ---------------------------------------------------------
std::vector<Core> load_test_cores_fixture() {
    auto path = OpenMagneticsTesting::get_test_data_path(
        std::source_location::current(), "test_cores.ndjson");
    std::ifstream in(path);
    std::string line;
    std::vector<Core> cores;
    while (std::getline(in, line)) {
        try {
            json jf = json::parse(line);
            cores.emplace_back(jf, false, true, false);
        } catch (const CoreShapeNotFoundException&) {
            continue;
        } catch (const std::exception&) {
            continue;
        }
    }
    return cores;
}

// --- Inputs builders --------------------------------------------------------
OpenMagnetics::Inputs make_power_inputs() {
    // Same parameter set as TestCoreAdviser.cpp:Test_CoreAdviserAvailableCores_All_Cores.
    return OpenMagnetics::Inputs::create_quick_operating_point(
        /*frequency*/ 100000,
        /*magnetizingInductance*/ 100e-6,
        /*temperature*/ 25,
        /*label*/ WaveformLabel::SINUSOIDAL,
        /*peakToPeak*/ 600,
        /*dutyCycle*/ 0.5,
        /*dcCurrent*/ 0,
        /*turnsRatios*/ {});
}

OpenMagnetics::Inputs make_interference_suppression_inputs() {
    // Mirrors TestCoreAdviser.cpp:Test_CoreAdviserAvailableCores_Toroidal_Cores_With_Impedance, except for
    // the inductance. ABT #838: the 60 Vpp drive's current is derived from the specified inductance, and
    // 1 uH made it 48 A peak, imposed as magnetising current on toroids whose inductance is thousands of
    // times higher. 1.6 mH is the inductance the 1 kOhm at 100 kHz impedance requirement itself asks
    // for (1000 / (2 pi 100 kHz)); the drive becomes 30 mA peak.
    const double magnetizingInductance = 1000 / (2 * std::numbers::pi * 100000);
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(
        /*frequency*/ 100000,
        /*magnetizingInductance*/ magnetizingInductance,
        /*temperature*/ 25,
        /*label*/ WaveformLabel::SINUSOIDAL,
        /*peakToPeak*/ 60,
        /*dutyCycle*/ 0.5,
        /*dcCurrent*/ 0,
        /*turnsRatios*/ {});
    std::vector<ImpedanceAtFrequency> minimumImpedance;
    ImpedancePoint ip;
    ip.set_magnitude(1000);
    ImpedanceAtFrequency iaf;
    iaf.set_frequency(100000);
    iaf.set_impedance(ip);
    minimumImpedance.push_back(iaf);
    inputs.get_mutable_design_requirements().set_minimum_impedance(minimumImpedance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(magnetizingInductance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);
    return inputs;
}

// --- Snapshot type ----------------------------------------------------------
struct TopEntry {
    std::string name;
    double score;
};

void check_top_n(const std::string& label,
                 const std::vector<std::pair<OpenMagnetics::Mas, double>>& got,
                 const std::vector<TopEntry>& expectedTop,
                 double relTol = kRelTol) {
    // Print baseline lines whenever regenerating OR when no snapshot has
    // been recorded yet (expectedTop empty). Empty-snapshot still enforces
    // the monotonic-ordering structural contract.
    if (kRegenerateBaselines || expectedTop.empty()) {
        UNSCOPED_INFO("BASELINE TOPN " << label << " count=" << got.size());
        for (size_t i = 0; i < got.size(); ++i) {
            auto name = got[i].first.get_magnetic().get_core().get_name().value_or("<unnamed>");
            UNSCOPED_INFO("  [" << i << "] name=\"" << name << "\" score="
                          << std::setprecision(17) << got[i].second);
        }
        std::cerr << "\nBASELINE TOPN " << label << " count=" << got.size() << "\n";
        for (size_t i = 0; i < got.size(); ++i) {
            auto name = got[i].first.get_magnetic().get_core().get_name().value_or("<unnamed>");
            std::cerr << "  [" << i << "] name=\"" << name << "\" score="
                      << std::setprecision(17) << got[i].second << "\n";
        }
        REQUIRE(got.size() >= expectedTop.size());
        for (size_t i = 1; i < got.size(); ++i) {
            REQUIRE(got[i].second <= got[i - 1].second);
        }
        return;
    }
    INFO("scenario=" << label);
    REQUIRE(got.size() >= expectedTop.size());
    // Verify scores are monotonically non-increasing (the contract).
    for (size_t i = 1; i < got.size(); ++i) {
        REQUIRE(got[i].second <= got[i - 1].second);
    }
    // Strict equality on names; WithinRel on scores.
    for (size_t i = 0; i < expectedTop.size(); ++i) {
        auto name = got[i].first.get_magnetic().get_core().get_name().value_or("<unnamed>");
        INFO("top[" << i << "] expected=\"" << expectedTop[i].name << "\" got=\"" << name
                    << "\" score=" << std::setprecision(17) << got[i].second);
        REQUIRE(name == expectedTop[i].name);
        REQUIRE_THAT(got[i].second, WithinRel(expectedTop[i].score, relTol));
    }
}

// ----------------------------------------------------------------------------
// SNAPSHOTS
// Baselines captured 2026-05-19. Top entries are ordering-sensitive; scores
// are within 1e-6 relative tolerance.
// ----------------------------------------------------------------------------
// Refreshed 2026-06-16 (ABT #10) after the proximity-aware re-rank landed
// (5bd45414 "feat(core-adviser): proximity-aware re-rank for single-winding
// inductors"). This POWER query is a single-winding inductor, so the adviser
// now winds+simulates the top-K and re-orders them by proximity-inclusive
// loss. That promotes EP 20 3C91 0.605 mm from slot 2 → slot 1 (its score
// jumps 3.830 → 3.992 once its lower real winding-proximity loss is counted)
// while PQ 20/20 3C97 is essentially unchanged (3.929 → 3.930) and slips to
// slot 2. The Kool Mµ Hƒ 40 toroid also enters the top-5. EP 20 winning by
// ~1.6 % over PQ 20/20 is the more-accurate ranking, not a regression.
// (Previous refresh was the saturation-margin 1.0 → 1.2 flip.)
// Refreshed 2026-06-16 (ABT #13) after the saturation-derating rework: the
// inductor saturation gate/sizing now evaluate at the 100 C hot junction corner
// with RAW B_sat (derating = hot temperature × margin, no 0.7 flux-proportion
// stacked). Raw B_sat at 100 C is ~1.14x looser than the former 0.7·B_sat@25 C
// gate, so the saturation-headroom scoring reshuffles the top-5 toward cores
// with real headroom (EP 20 3C96, EFD 25/13/9, E 25/13/7). All five are valid
// power ferrites; scores nudged < 1.5 %.
// Refreshed 2026-06-17 (ABT #14): the ABT #10 proximity-aware re-rank was
// removed (the post-gap fringing ceiling tightened to 1.3 prunes the
// catastrophic gap-fringing cores up front, making the per-advise re-rank
// winding redundant). Without the re-rank the ordering follows the raw
// cost/loss/dimensions score again: EP 20 3C96 keeps slot 1 (score 4.039 →
// 3.954 once the re-rank's proximity bonus is gone) and the tail fills with
// PQ 20/20 variants instead of EFD/E. All valid small-and-sane power ferrites
// (no tiny winding-killer cores).
// Refreshed 2026-07-07 (ABT #126 investigation): drift root-caused bidirectionally
// to two verified-correct changes — ABT #70 (dummy-coil parallels sized to current
// density, shifting the loss-filter renormalization) and the health-pass
// MagneticEnergy min/max interval fix (energy target at L_max -> 1.5x gap energy).
// Same top core; 3C96/3C94 swap in slots 1-2; scores -1.4%. Regenerated with
// kRegenerateBaselines on main 17e1f850.
// Refreshed 2026-08-02 (ABT #551): root cause = ABT #378 restored in 7f50d4dc
// (clean-build identity bisect over cbb622a4..HEAD). Zhang's fringing 'h' is the
// adjacent core-limb segment per the paper, not max(h, column width); the old
// substitution over-predicted gapped inductance, worst on short-window cores.
// Under the corrected model the EFD 25/13/9 pair overtakes EP 20 (slot 0 -> 2)
// and the PQ 20/20 tail compresses; scores shift ~1-2%. All five remain sane
// small/mid gapped power ferrites for the 100 uH / 100 kHz / 600 Vpp fixture.
// Refreshed 2026-08-20 (ABT #834, user-approved). NOT physics: the #832/#835/#837
// winding-loss fixes were reverted in isolation and every value below is byte-identical
// with and without them (slot-0 score 3.85020807577381152 both ways). Root cause is
// catalogue growth: 135 MAS data/ commits since the 2026-06-16 refresh (DMEGC d44b2e7
// 483 cores, CSC 9c9a18f 630, Sinomag 6a97c76, Nicera 25f7961, plus the ABT #745/#754/
// #756/#764 shape corrections) moved the min-max normalization pool (ABT #398). Same
// slot-0 core; EP 20/PQ 20/20 3C96 climb past the EFD 3C95, and a second EP 20 gap
// variant (0.598 mm) displaces the PQ 20/20 3C94 from the tail. Scores -2.4%.
// Refreshed 2026-10-01 (ABT #1551, user-approved). NOT an MKF change: bisected (first-parent,
// 8f07c293..fd4751f1) to 535103cb, the MAS bump to 2acaf9b, and within it to MAS 2acaf9b
// "Norwe column openings re-read from drawings" (ABT #1244). 535103cb's code with MAS b7cf597
// reproduces the old pin bit-for-bit; with 2acaf9b it gives these values. Every top-5
// candidate keeps its N, gap, quick bobbin and core/winding losses; what moves is
// Bobbin::get_filling_factor (EP 20 0.670 -> 0.613), a spline fitted through the whole bobbin
// catalogue, and with it the pool-relative area-product and loss normalisation. Same slot-0
// core; EP 20 0.598 climbs past PQ 20/20 and EFD 3C95. Scores -3.7%.
// Re-pinned 2026-10-04 (temperature gate, ABT #1412): the core-stage temperature gate
// (130 C) now scores the copper as the coil stage would wind it. At 600 Vpp / 100 kHz on
// 100 uH (3.4 A rms) the former top-5 run hot: EFD 25/13/9 - 3C96 - Gapped 0.43 mm 249.2 C,
// EP 20 - 3C96 - Gapped 0.375 mm 134.9 C, PQ 20/20 - 3C96 - Gapped 0.469 mm 193.1 C,
// EFD 25/13/9 - 3C95 - Gapped 0.44 mm 196.1 C (no EP 20 - 3C96 - Gapped 0.598 mm reaches the gate).
// One core of the fixture catalogue stays under the limit (129.6 C), and it is the only result.
// Re-pinned 2026-10-12 (ABT #1766, user-approved): rectangular-limb cores (E, planar E, U, UI, EI)
// now carry the field-exact right-angle bends in le/Ve (Ae unchanged), i.e. a lower core reluctance.
// Same single core; score 4.7327978556817465 -> 4.7223288293487959 (-0.22 %).
// Re-pinned 2026-10-12 (ABT #1467, approved by Alf): the magnetizing current is Faraday on the winding
// voltage and the sampler closes the period. Same single core; score 4.7223288293487959 ->
// 4.7177218949119135 (-0.098 %). Compared with kRelTolAvailablePower (0.5 %), names exactly.
// Re-pinned 2026-11-01 (ABT #1582, approved by Alf): a core uses its own catalogue former. Top-1 was PQ 20/20 3C97
// (4.7177); now 4 cores, EP 20 3C91 first (4.9435), PQ 20/20 3C97 fourth (3.6317). The 4 cores and the EP 20 3C91 head
// are there without the former rule too (4.7405, PQ 20/20 3C97 second at 4.7358); the rule gives this order and scores.
// Re-pinned 2026-12-24 (ABT #3703, approved by Alf): a core on which the coil adviser winds no coil is dropped (ABT
// #3036). PQ 20/20 3C97 (3.6317) leaves: its wound coils reach 147-148 C against the 130 C limit. The other three stay
// in order; old scores 4.9435, 4.2927, 3.9046.
const std::vector<TopEntry> kTopAvailablePower = {
    {"EP 20 - 3C91 - Gapped 0.605 mm",             4.9662364031908348},
    {"EP 20 - 3C96 - Gapped 0.598 mm",             4.3245090148828922},
    {"EP 20 - 3F3 - Gapped 0.587 mm",              3.9230041413848094},
};

// STANDARD_CORES x POWER: top-5 unique standard-shape ferrite candidates.
// Phase 1 fix landed: coreShapeDatabase had been keyed by canonical-name AND
// each alias, so iterating it for the STANDARD_CORES path yielded the same
// CoreShape (1 + #aliases) times and produced duplicate top-N entries
// (previously slots 0-2 were three identical copies of
// "95 PQ 27/15 gapped 0.36 mm"). See CoreAdviser.cpp get_advised_core
// dispatch path for the canonical-name dedupe.
// Refreshed 2026-06-16 (ABT #10): same proximity-aware re-rank as the
// AVAILABLE_CORES_POWER table above promotes 95 EP 20 (gapped 0.32 mm) to
// slot 1 over 95 PQ 27/15, and the post-rerank gap selection on PQ 27/15
// settles at 0.18 mm. Single-winding-inductor re-rank, intended.
// Refreshed 2026-06-16 (ABT #13): same saturation-derating rework as
// kTopAvailablePower above (RAW B_sat at the 100 C hot corner). The
// saturation-headroom rescoring promotes 95 RM 10/13 to slot 1 and reshuffles
// the standard-shape top-5; all valid, scores nudged < 1.5 %.
// Refreshed 2026-06-17 (ABT #14): re-rank removal + 1.3 fringing ceiling (see
// kTopAvailablePower note). 95 EQ 25/6 and 95 RM 10/13 were tied on score
// (3.8963…); without the re-rank the lexicographic tiebreak now seats EQ 25/6
// at slot 1, and the tail fills with EP 20 / RM 10 variants in place of the
// E 19/E 21 2-stacks. All valid small-and-sane power ferrites.
// Refreshed 2026-07-07 (ABT #126 investigation): same two root causes as
// kTopAvailablePower. The 1.5x gap-energy requirement re-solves every standard
// gap larger (RM 10/ILP 0.24 -> 0.32 mm, exactly 1.5x on the E-stacks), which
// displaces EQ 25/6 and seats RM 10/ILP at slot 1; the paralleled dummy coil
// admits the 3/4-stack E 16/E 19 variants (physically sane for 100 uH /
// 100 kHz / 600 Vpp). Regenerated on main 17e1f850, user-approved.
// Refreshed 2026-08-02 (ABT #551): same root cause as kTopAvailablePower —
// ABT #378 restored in 7f50d4dc. RM 10/ILP keeps slot 0 (score +1.3%); the
// corrected fringing re-solves the stacked-E gaps, promoting the 2-stack
// E 19/8/9 over the 3/4-stack variants and admitting RM 10/13.
// Refreshed 2026-08-20 (ABT #834, user-approved): same root cause and same
// physics-reverted byte-identity check as kTopAvailablePower above. The 2-stack
// E 19/8/9 overtakes RM 10/ILP on a 0.15% margin (3.8288 vs 3.8230 — a near-tie
// reshuffled by the normalization pool, not a re-ranking of substance), RM 10LP
// enters at slot 2 and the 4-stack E 16/7/5 at slot 3, displacing PQ 27/15 and
// the 95-material RM 10/ILP from the five.
// Refreshed 2026-09-27 (ABT #1426, user-approved): the CoreAdviser now picks an
// inductor's (N, gap) by estimated core + copper loss instead of at the saturation
// floor (MagneticFilterInductorTurnsAndGapByLosses), so the candidates here move
// to more turns and a larger gap (0.32 -> 0.80 mm on RM 10/ILP) with estimated
// losses 50-60 % lower (top-0 RM 10/ILP N15 4.13 W est before, PQ 27/15 N22 1.68 W
// est now). PQ 27/15 takes slot 0 and HS 26/16 (3 x 0.40 mm distributed) and
// EQ 25/6 enter the five. The table was already stale on main before this change
// (it returned RM 10/ILP 0.32 mm, 3.8106, at slot 0).
// Re-baselined 2026-09-29 (ABT #1456 with the MAS refits of ABT #1490, Alf: "finish the material part
// without asking"): Fair-Rite 95/97/98 were refitted from Fair-Rite's own curves, and the picks move
// from 98 to 97 on the same shapes (PQ 27/15 and RM 10/ILP keep slots 0-1); scores within 0.7 %.
// Re-pinned 2026-11-04 (Alf approved: "Resolve the 350 C oddity, then re-pin"). Red on main since early
// October, moved by several commits since the 2026-09-29 pin (already failing at c3f2ee6d on 10-06, top-1
// 95 RM 10/ILP 4.7275; 95 EQ 26/19/7 4.6212 on 10-10/11); the values below are main 77730579's.
// Old: 97 PQ 27/15 0.80 mm 3.7333 | 97 RM 10/ILP 0.80 mm 3.7203 | 97 E 19/8.1/4.8 3 stacks 5 x 0.20 mm 3.6996 |
//      97 EQ 25/6 0.90 mm 3.6871 | 97 HS 26/16 3 x 0.40 mm 3.6860.
// New: 95 PQ 27/15 0.80 mm 4.4914 | 97 PQ 27/15 0.80 mm 4.4568 | 95 EQ 26/19/7 1.00 mm 4.2896 |
//      97 EQ 26/19/7 1.00 mm 4.2684 | 95 HS 26/16 3 x 0.40 mm 4.2165.
// The 350 C: MagneticSimulator::simulate run on the top pick as returned (its stand-in coil: 22 turns x 4
// parallels of 0.42 mm round wire, 10 layers) gives 17.4 W of winding loss at 25 C against 0.44 W DC
// (R_ac/R_dc about 40: ten layers at d/delta about 2 at 100 kHz, next to a 0.8 mm gap). That heats the part
// past 95's Curie point (220 C); the loss loop holds the core there as a paramagnetic core (ABT #1855), and
// this single-winding inductor keeps the current it is given (ABT #1814), so B_peak falls to the mu_r = 1
// value, 0.0038 T, and the winding hot spot settles at 350 C. Not a bug: the core stage scores core + DC
// copper only (ABT #1891) and reports 0.93 W core, 0.51 W copper, B_peak 0.16 T, 65 C for this pick; the
// stand-in coil is not a winding design, the coil stage chooses the wire.
// Re-pinned 2026-12-24 (ABT #3703, approved by Alf): a core on which the coil adviser winds no coil is dropped (ABT
// #3036), and every candidate is ranked on one common scale (ABT #3066). The PQ 27/15 leave: their wound coils reach
// 193-199 C (95) and 202 C (97) against the 130 C limit.
// Old: 95 PQ 27/15 0.80 mm 4.4914 | 97 PQ 27/15 0.80 mm 4.4568 | 95 EQ 26/19/7 1.00 mm 4.2896 |
//      97 EQ 26/19/7 1.00 mm 4.2684 | 95 HS 26/16 3 x 0.40 mm 4.2165.
const std::vector<TopEntry> kTopStandardPower = {
    {"95 E 20/10/5 3 stacks gapped 5 x 0.30 mm",   4.3761258344710079},
    {"97 E 20/10/5 3 stacks gapped 5 x 0.30 mm",   4.3189519626460964},
    {"95 HS 26/16 gapped 3 x 0.40 mm",             4.2535833265519232},
    {"95 EQ 26/19/7 gapped 1.00 mm",               4.220443371477872},
    {"95 E 19/8/9 2 stacks gapped 3 x 0.40 mm",    4.2137394632174381},
};

// Refreshed 2026-06-16 (ABT #10) after landing the suppression returns-0 fix
// (3-layer: a905fd2 pipeline pass-through + 957c516 unscorable-material +
// 3be26c6 cross-ref loss-skip, cherry-picked from
// feat/wideband-impedance-resonances). Before the fix this scenario returned
// ZERO candidates on main — the losses filter rejected/threw on every complex-
// permeability suppression ferrite and the adviser produced an empty set. With
// the fix the SAME three cores as the 2026-05-19 baseline flow again (XFlux 26
// toroids, identical identities + order); only the scores nudged < 0.6 % from
// the 2026-06 loss/saturation recompute.
// Score-only refresh 2026-07-14 (ABT #224 / advance MAS to latest main): the new
// Changsung/Ferroxcube/TDK/VAC materials entered the interference-suppression
// normalization pool, nudging slots 1-2 by ~1e-5 (min-max scores are pool-relative).
// Identical cores + order; slot 0 unchanged.
// Re-pin 2026-08-23 (ABT #845/#846/#848): the OneLayer stray-capacitance path the adviser scores
// impedance with was corrected after the 2026-08-20 pin (pi fix, toroid turn length from the
// core cross-section, floating-core network that grows with turn count -- validated on 107 WE
// CMCs), and MnZn/NiZn candidates now carry the core dimensional attenuation from real
// permittivity. Slots 0-1 keep their identities (+0.26 % / +0.11 %); slot 2 is now the thinner
// T 134/77/27 (1.5967) ahead of T 167/87/27 (previously 1.5057): a 27 mm-tall XFlux toroid
// with the same OD wins on the composite once its impedance is scored with the corrected
// capacitance. No measurement arbitrates a third-place swap between two XFlux 26 toroids; the
// pin records the corrected engine, not a new truth.
// Re-pin 2026-08-28 (ABT #927): the coil-geometry work since the 2026-08-23 pin -- spread
// winding on every layer and ring (25069e00), U links reserving nothing in the receiving layer
// (602d2241), a single-turn winding no longer treated as a full circle (0296ad20), and foreign
// copper as a corridor (85c42e65) -- moves the turn positions this scenario's stray capacitance
// is computed from, and the suppression rank is scored through that capacitance. Slots 0-1 keep
// their identities and order (+0.51 % / -0.20 %). Slot 2 stays the same core, T 134/77/27, but
// swaps material from XFlux 26 to Edge 26 -- both Magnetics powders at mu_i = 26, so this is the
// same kind of unarbitrated near-tie as the 2026-08-23 third-place swap: no measurement decides
// between them, and the pin records the engine, not a new truth. Scores are pool-relative
// min-max, so they are not comparable across pins in absolute terms.
// Re-pinned 2026-10-11 (ABT #1467, magnetizing-current inputs commits incl. ee4955b3): same
// three cores in the same order, scores -0.05 % / -0.10 % / -0.34 %. The magnetizing current is
// Faraday on the winding voltage with the DC the currents fix: the zero-DC excitation's spurious
// -0.377 A magnetizing offset is gone (-0.0014 A; peak 48.10 -> 47.73 A), the top core's flux peak
// 0.2919 -> 0.2897 T and its core loss -3 %.
// Re-pinned 2026-10-13 (ABT #838, approved by Alf 2026-10-13) to the three N30 toroids. The
// fixture's drive changed, not the ranking engine: make_interference_suppression_inputs asks for
// the 1.6 mH the 1 kOhm at 100 kHz requirement implies instead of 1 uH, so the 60 Vpp excitation
// drives 30 mA peak instead of 48 A. At 30 mA the T 16/9.6/6.3 in N30 meets the requirement with
// 24 turns (H = 18.8 A/m, |Z| = 1003 Ohm at 100 kHz, B_peak 0.10 T), while the T 134/77/155 in
// XFlux 26 needs 60 turns on a 134 mm powder toroid for the same 1 kOhm, so the small ferrite
// toroids lead on turn count and losses. At 48 A they could not be in the list at all: 48.1 A
// peak on a single turn is H = 1249 A/m on a 38.5 mm path, far into saturation (N30's B_sat is
// 0.23 T at 100 C), the impedance collapses to milliohms and the impedance filter rejects them;
// only the big low-permeability powder toroids survived that drive, which is what the former
// pin recorded.
const std::vector<TopEntry> kTopAvailableInterference = {
    {"T 16/9.6/6.3 - N30 - Ungapped",              1.9957918197708548},
    {"T 14/9/5 - N30 - Ungapped",                  1.7852313889986431},
    {"T 12.5/7.5/5 - N30 - Ungapped",              1.6854890970047767},
};

} // namespace

// =============================================================================
// CHARACTERISATION SNAPSHOTS
// =============================================================================

TEST_CASE("CoreAdviser AVAILABLE_CORES x POWER top-5 snapshot",
          "[adviser][core-adviser][characterisation][heavy][available-cores][power]") {
    clear_databases();
    settings.reset();
    settings.set_use_only_cores_in_stock(false);

    auto inputs = make_power_inputs();
    auto cores = load_test_cores_fixture();

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    CoreAdviser adviser;
    adviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto results = adviser.get_advised_core(inputs, weights, &cores, 5);

    check_top_n("AVAILABLE_CORES_POWER", results, kTopAvailablePower, kRelTolAvailablePower);
}

TEST_CASE("CoreAdviser STANDARD_CORES x POWER top-5 snapshot",
          "[adviser][core-adviser][characterisation][heavy][standard-cores][power]") {
    clear_databases();
    settings.reset();
    settings.set_use_only_cores_in_stock(false);

    auto inputs = make_power_inputs();

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    CoreAdviser adviser;
    adviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    auto results = adviser.get_advised_core(inputs, weights, 5);

    check_top_n("STANDARD_CORES_POWER", results, kTopStandardPower);
}

TEST_CASE("CoreAdviser AVAILABLE_CORES x INTERFERENCE_SUPPRESSION top-3 snapshot",
          "[adviser][core-adviser][characterisation][heavy][available-cores][interference-suppression]" "[smoke-test]") {
    clear_databases();
    settings.reset();
    settings.set_use_concentric_cores(false);
    settings.set_use_toroidal_cores(true);
    settings.set_use_only_cores_in_stock(false);

    auto inputs = make_interference_suppression_inputs();
    auto cores = load_test_cores_fixture();

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0;

    CoreAdviser adviser;
    adviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    adviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    auto results = adviser.get_advised_core(inputs, weights, &cores, 3);

    check_top_n("AVAILABLE_CORES_INTERFERENCE_SUPPRESSION", results, kTopAvailableInterference);
}

// =============================================================================
// BENCHMARKS  (opt-in via [!benchmark])
// =============================================================================
// The CoreAdviser pipeline is large; we benchmark end-to-end get_advised_core
// rather than internal stages — that's what users actually care about.
//
// IMPORTANT: Catch2 defaults to 100 samples per BENCHMARK, which means a
// single full-DB run can take several minutes. Always invoke with a small
// sample count for these, e.g.:
//
//   ./MKF_tests "[benchmark-available-power]" --benchmark-samples 3
//

TEST_CASE("Benchmark CoreAdviser AVAILABLE_CORES x POWER (full DB, top-50)",
          "[!benchmark][benchmark-available-power]") {
    clear_databases();
    settings.reset();
    settings.set_use_only_cores_in_stock(false);

    auto inputs = make_power_inputs();
    auto cores = load_test_cores_fixture();

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    BENCHMARK("get_advised_core AVAILABLE x POWER full DB top-50") {
        CoreAdviser adviser;
        adviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
        return adviser.get_advised_core(inputs, weights, &cores, 50);
    };
}

TEST_CASE("Benchmark CoreAdviser STANDARD_CORES x POWER (top-50)",
          "[!benchmark][benchmark-standard-power]") {
    clear_databases();
    settings.reset();
    settings.set_use_only_cores_in_stock(false);

    auto inputs = make_power_inputs();

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    BENCHMARK("get_advised_core STANDARD x POWER top-50") {
        CoreAdviser adviser;
        adviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
        return adviser.get_advised_core(inputs, weights, 50);
    };
}

TEST_CASE("Benchmark CoreAdviser AVAILABLE_CORES x INTERFERENCE_SUPPRESSION (full DB, top-10)",
          "[!benchmark][benchmark-available-interference]") {
    clear_databases();
    settings.reset();
    settings.set_use_concentric_cores(false);
    settings.set_use_toroidal_cores(true);
    settings.set_use_only_cores_in_stock(false);

    auto inputs = make_interference_suppression_inputs();
    auto cores = load_test_cores_fixture();

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0;

    BENCHMARK("get_advised_core AVAILABLE x IS full DB top-10") {
        CoreAdviser adviser;
        adviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
        adviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
        return adviser.get_advised_core(inputs, weights, &cores, 10);
    };
}

// =============================================================================
// BASELINE BENCHMARKS (record after each refactor)
// =============================================================================
//
// Date       | Scenario                                | mean (1 sample) | notes
// -----------+-----------------------------------------+-----------------+----------
// 2026-05-19 | AVAILABLE_CORES x POWER (full, top-50)  | TBD             | initial
// 2026-05-19 | STANDARD_CORES x POWER (top-50)         | TBD             | initial
// 2026-05-19 | AVAILABLE x INTERFERENCE (full, top-10) | TBD             | initial
//
// Each row is "time per get_advised_core call". The full-DB scenarios are
// known to be expensive (tens of seconds each); when running for the first
// time, use `--benchmark-samples 3 --benchmark-warmup-time 0`.
// =============================================================================
