#pragma once
#include "advisers/MagneticFilter.h"
#include "advisers/WireAdviser.h"
#include "constructive_models/Coil.h"
#include "constructive_models/Mas.h"
#include "support/Utils.h"
#include <MAS.hpp>
#include <functional>
#include <limits>
#include <optional>
#include <unordered_map>

using namespace MAS;

namespace OpenMagnetics {

// Reference prefix that CoilAdviser stamps on a coil design which failed the validity filters and is
// returned only as a last-resort fallback (no valid winding fit that core). Callers use this to demote
// or exclude such designs — an un-windable core must never rank above a windable one.
inline const std::string INVALID_COIL_REFERENCE_PREFIX = "INVALID (failed validity filters): ";

// True if this magnetic carries the INVALID-fallback reference prefix (its coil failed validity filters).
// MUST take OpenMagnetics::Mas (unqualified `Mas`), NOT MAS::Mas: the objects are OpenMagnetics::Mas and
// its get_mutable_magnetic() returns the OpenMagnetics::Magnetic that CoilAdviser actually stamps — binding
// to a MAS::Mas& base reads a DIFFERENT (unstamped) magnetic and never detects the fallback. The prefix
// lands on the magnetic's own reference AND its manufacturerInfo reference; check both. rfind(...,0)==0 is
// the starts-with test (std::string::starts_with matched nothing here under the wasm libc++).
inline bool coil_failed_validity_filters(Mas& mas) {
    auto& magnetic = mas.get_mutable_magnetic();
    if (magnetic.get_reference().rfind(INVALID_COIL_REFERENCE_PREFIX, 0) == 0) return true;
    auto info = magnetic.get_manufacturer_info();
    return info && info->get_reference()
        && info->get_reference()->rfind(INVALID_COIL_REFERENCE_PREFIX, 0) == 0;
}

// ABT #3703: why a wound coil was rejected after it was wound, typed, so callers and tests read the kind and
// not the words. SATURATION_FROM_HEAT: its core saturates only because its B_sat fell with the heat (its B peak is
// within B_sat at ambient), whose remedy is losses or cooling (Alf, 2026-11-01). NO_THERMAL_OPERATING_POINT: its
// losses have no steady temperature (a runaway past its conductor's data, ABT #2433, or a network that does not
// converge). TEMPERATURE_LIMIT: its solved hot spot is above the limit. INSULATION_CLASS: its winding runs above
// every insulation class (ABT #3528).
enum class WoundCoilRejection {
    SATURATION,
    SATURATION_FROM_HEAT,
    TEMPERATURE_LIMIT,
    NO_THERMAL_OPERATING_POINT,
    LOSSES_NOT_EVALUABLE,
    INSULATION_CLASS
};

/**
 * @class CoilAdviser
 * @brief Recommends complete coil configurations including winding patterns, wire selection, and insulation.
 *
 * ## Overview
 * CoilAdviser extends WireAdviser to recommend complete coil designs. It handles:
 * - Winding pattern selection (interleaved vs. non-interleaved)
 * - Wire selection per winding (using WireAdviser)
 * - Section proportion calculation based on power handling
 * - Insulation coordination per safety standards
 *
 * ## Design Process
 * 1. Calculate winding window proportions based on average power per winding
 * 2. Generate candidate patterns (winding order permutations)
 * 3. For each pattern, determine insulation requirements
 * 4. Select optimal wires for each winding using WireAdviser
 * 5. Score complete coil configurations and return ranked results
 *
 * ## Scoring System
 * The default scoring filters (configurable via `load_filter_flow()`):
 * - **EFFECTIVE_RESISTANCE**: AC resistance of windings (lower = better)
 * - **EFFECTIVE_CURRENT_DENSITY**: Current density in conductors (lower = better)
 * - **MAGNETOMOTIVE_FORCE**: MMF distribution quality (lower = better)
 *
 * Each filter uses:
 * - `invert=true`: Lower raw values get higher scores
 * - `log=true`: Logarithmic normalization (compresses large differences)
 * - `weight=1.0`: Equal weight for all criteria
 *
 * ## Winding Patterns
 * For a 2-winding transformer, patterns include:
 * - `{0, 1}`: Primary then Secondary (non-interleaved)
 * - `{1, 0}`: Secondary then Primary
 * - With `repetitions > 1`: Interleaved sections (P-S-P-S, etc.)
 *
 * ## Insulation Coordination
 * Based on IEC 60664-1 and IEC 61558, determines:
 * - Required creepage/clearance distances
 * - Wire insulation grade requirements
 * - Whether margin tape or insulated wire is needed
 *
 * ## Planar vs. Wound Coils
 * - **Wound**: Traditional bobbin-wound coils with round/litz/foil wire
 * - **Planar**: PCB-based windings with copper traces
 *
 * ## Key Configuration
 * - `set_allow_margin_tape(bool)`: Allow/disallow margin tape insulation
 * - `set_allow_insulated_wire(bool)`: Allow/disallow triple-insulated wire
 * - `set_common_wire_standard(WireStandard)`: Restrict to specific wire standards
 * - `set_maximum_effective_current_density(double)`: Max current density
 * - `set_maximum_number_parallels(int)`: Max parallel conductors
 *
 * ## Usage Example
 * ```cpp
 * CoilAdviser coilAdviser;
 * coilAdviser.set_maximum_effective_current_density(5e6);
 * coilAdviser.set_allow_margin_tape(true);
 * auto results = coilAdviser.get_advised_coil(mas, 5);  // Top 5 configurations
 * ```
 *
 * ## References
 * - IEC 60664-1: Insulation coordination for low-voltage equipment
 * - IEC 61558: Safety of transformers
 */
class CoilAdviser : public WireAdviser {
    private:
        bool _allowMarginTape = true;
        bool _allowInsulatedWire = true;
        // ABT #164: optional per-call wire-type constraints. Applied as a LOCAL
        // filter when building the candidate wire list from the shared
        // wireDatabase (mirrors the existing settings-based type filters), so
        // MagneticAdviser no longer has to swap the process-shared wireDatabase
        // to honour a wireType constraint. Empty => no additional pruning.
        AdviserConstraints _wireConstraints;
        std::map<MagneticFilters, std::shared_ptr<MagneticFilter>> _filters;
        std::vector<MagneticFilterOperation> _loadedFilterFlow;
        OpenMagnetics::WireAdviser _wireAdviser;
        // Set only while get_advised_coil retries a core on which no coil fits within the wire
        // limits (defaults.maximumEffectiveCurrentDensity, defaults.maximumNumberParallels): the
        // per-pattern searches then also draw wires at twice the current density and/or twice the
        // parallels (the four configurations every search used to run), and every coil found that
        // way comes back marked INVALID with the limit it breaks, never as a valid design.
        bool _relaxedWireLimits = false;
        // Set only while get_advised_coil retries a design no coil was found for with the most compact wires within the
        // limits (WireAdviser::get_most_compact_wires), every combination of them, instead of those of least losses.
        bool _compactWires = false;
        // Set by can_wind_a_coil: the caller wants to know whether a coil passes, not which is best.
        bool _onlyVerdict = false;
        // ABT #3668 (Alf, 2026-12-15): whether get_advised_coil searches beyond the wire limits itself when no coil fits
        // within them. MagneticAdviser turns it off and asks again, with it on, only once every core has failed to wind
        // validly; _retryBeyondWireLimitsDeferred says the last call skipped it.
        bool _retryBeyondWireLimits = true;
        bool _retryBeyondWireLimitsDeferred = false;
        // ABT #1110: Settings' preferred wire standard wins; with no preference the coil
        // adviser keeps its built-in one (Defaults::commonWireStandard, a preference that
        // falls back to every standard when the catalog has none of it, see get_advised_coil).
        std::optional<WireStandard> _commonWireStandard = Settings::GetInstance().get_preferred_wire_standard().has_value()
            ? Settings::GetInstance().get_preferred_wire_standard()
            : std::optional<WireStandard>(defaults.commonWireStandard);
        std::vector<MagneticFilterOperation> _defaultCustomMagneticFilterFlow{
            MagneticFilterOperation(MagneticFilters::EFFECTIVE_RESISTANCE, true, true, false, 1.0),
            MagneticFilterOperation(MagneticFilters::EFFECTIVE_CURRENT_DENSITY, true, true, true, 1.0),  // Strictly required - designs exceeding current density are invalid
            MagneticFilterOperation(MagneticFilters::MAGNETOMOTIVE_FORCE, true, true, false, 1.0),
        };

        // ABT #415: zero-result diagnosis, accumulated across every pattern/insulation attempt of
        // one get_advised_coil call and composed into _lastNoResultsReason when the call returns an
        // empty vector. Every count is honest bookkeeping of what actually ran — no fabricated
        // results, only the explanation the caller could never reach before (each diagnosis in the
        // ticket needed the winder instrumented by hand).
        size_t _diagnosisWireCandidates = 0;   // wires that survived electrical filtering, all windings
        size_t _diagnosisWindAttempts = 0;     // wire combinations handed to wind()
        size_t _diagnosisGuardSkips = 0;       // combinations rejected by the packability guard pre-wind
        bool _diagnosisNoWiresSurvived = false;
        std::string _diagnosisNoWiresDetail;
        double _diagnosisBestOverfill = std::numeric_limits<double>::max();
        std::string _diagnosisBestFailure;     // failing constraint of the closest losing candidate
        size_t _diagnosisRealWindingRefusals = 0;  // ranked coils the real winder refused (ABT #1699)
        std::string _diagnosisRealWindingRefusal;  // the first such refusal, as the real winder named it
        std::map<WindingRefusalReason, std::string> _lastWindingRefusals;  // refusals by rule, the first text of each (ABT #3536)
        // ABT #3536: the coils one get_advised_coil call refused, by everything their verdict was computed from
        // (Coil::describe_wind_request): the same coil comes back under other names -- the winding orders that only swap the
        // halves of a pair, the insulation combinations that ask for the same wires, the retry beyond the wire limits -- and
        // is answered from here. Cleared when the call starts, since the core and the inputs are its own.
        struct UnrankableCoil { bool saturates; std::string reason; bool saturatesOnlyFromHeat = false; };
        std::unordered_map<std::string, std::string> _refusedPlannedWinds;
        std::unordered_map<std::string, UnrankableCoil> _unrankableCoils;
        // ABT #3668: and the losses of the coils it ranked, by the wound coil (Coil::describe_wound_coil): the walk winds the
        // same coil again under those other names, and each pool it lands in asked the same loss solve again.
        std::unordered_map<std::string, double> _rankedCoilLosses;
        size_t _diagnosisInsulationOutsideWindow = 0;  // wound coils whose insulation escapes the window (ABT #838)
        std::string _diagnosisInsulationOutsideWindowReason;  // the first such escape
        size_t _diagnosisTemperatureRejections = 0;  // wound coils the temperature gate rejected (ABT #1394)
        std::string _diagnosisTemperatureRejection;  // the first such rejection
        size_t _diagnosisSaturationRejections = 0;  // wound coils rejected because their core saturates (ABT #838)
        std::string _diagnosisSaturationRejection;  // the first such rejection
        std::map<WoundCoilRejection, size_t> _woundCoilRejections;  // ABT #3703
        // Every wound coil the temperature gate rejected in the last get_advised_coil call: its reference and the
        // reason (ABT #1394), so a caller (MagneticAdviser) can report each one as a failed candidate.
        std::vector<std::pair<std::string, std::string>> _temperatureRejections;
        // ABT #3528: every wound coil refused in the last get_advised_coil call because its winding runs above every
        // insulation class, with the typed verdict (also listed, as text, in _temperatureRejections). Those the temperature
        // limit refused anyway are included.
        std::vector<std::pair<std::string, WindingAboveInsulationClasses>> _insulationClassRejections;
        std::optional<std::string> _lastNoResultsReason;
        // ABT #3528: logs, records (typed and as text) and counts one coil refused for its winding above every insulation class.
        void record_insulation_class_rejection(const std::string& coilDescription, const std::string& reference,
                                               const WindingAboveInsulationClasses& verdict);

    public:

        // ABT #415: when get_advised_coil returns an EMPTY vector, this explains why — at minimum
        // distinguishing "no wire survived electrical filtering" from "wires survived but none
        // could be wound", with the counts and the failing constraint of the best (closest-to-
        // winding) candidate. std::nullopt whenever the last call returned results. Empty results
        // stay an empty vector (MagneticAdviser iterates cores and legitimately sees empties), but
        // never a silent one: the same text is logged at WARNING level.
        std::optional<std::string> get_last_no_results_reason() const {
            return _lastNoResultsReason;
        }

        // The wound coils the temperature gate rejected in the last get_advised_coil call, as (coil reference,
        // reason) pairs, whether or not the call returned other coils.
        const std::vector<std::pair<std::string, std::string>>& get_last_temperature_rejections() const {
            return _temperatureRejections;
        }
        // ABT #3703: how many wound coils of the last get_advised_coil call were rejected, by kind.
        const std::map<WoundCoilRejection, size_t>& get_last_wound_coil_rejections() const {
            return _woundCoilRejections;
        }
        // ABT #3528: the wound coils refused in the last get_advised_coil call (or reject_coils_above_temperature_limit /
        // reject_coils_above_insulation_classes call) because the loss solve puts their winding above every insulation
        // class, as (coil reference, typed verdict) pairs.
        const std::vector<std::pair<std::string, WindingAboveInsulationClasses>>& get_last_insulation_class_rejections() const {
            return _insulationClassRejections;
        }

        // ABT #3536: the rules by which the winder refused patterns or candidates of the last get_advised_coil call, each with
        // the text of its first refusal, whether or not the call returned other coils. Decide on the key, never on the text.
        const std::map<WindingRefusalReason, std::string>& get_last_winding_refusals() const {
            return _lastWindingRefusals;
        }

        // ABT #1699: the first maximumNumberResults of `rankedMases` (in their order). With real
        // winding geometry on, only those MagneticFilterRealWinding accepts; refusals are counted
        // in the no-results diagnosis. Alf, 2026-11-02: with `finalWind`, each coil walked is first
        // wound again by it with its connection leads planned (the adviser ranked it wound without
        // them); the text it returns is that coil's refusal, counted with the others.
        std::vector<Mas> select_real_windable(std::vector<Mas> rankedMases, size_t maximumNumberResults,
                                              const std::function<std::optional<std::string>(Mas&)>& finalWind = {});

        // ABT #1394: the temperature gate the core and magnetic advisers apply, on the wound coils. Each coil of
        // `scoredMases` is solved by MagneticFilterLosses (losses and hot spot from one loss <-> temperature solve
        // per operating point) and held by MagneticFilterTemperature to resolve_maximum_design_temperature: a coil
        // hotter than the limit, one with no thermal operating point, one whose core saturates, and one whose losses
        // cannot be evaluated at all (e.g. the material's loss fit does not cover the frequency: it has no temperature
        // the limit could accept) are rejected, each logged with its reason and counted in the no-results diagnosis.
        // The order of the kept coils is unchanged. Applied to the valid coils and to the INVALID fallback alike.
        // ABT #3528 (Alf, 2026-12-10: "refuse in the adviser"): a coil within the limit whose winding the solve puts above
        // every insulation class (MagneticFilterTemperature::find_winding_above_insulation_classes) is rejected too; a coil
        // above the limit keeps the hot-spot rejection it always had, and is listed in
        // get_last_insulation_class_rejections as well when its winding is above every class.
        std::vector<std::pair<Mas, double>> reject_coils_above_temperature_limit(std::vector<std::pair<Mas, double>> scoredMases);
        // ABT #3528: with the temperature filter off there is no limit to hold the coils to, but a coil whose winding the
        // loss solve (MagneticFilterLosses, as the gate evaluates it) puts above every insulation class is still no part:
        // it is rejected, logged, recorded in get_last_insulation_class_rejections and get_last_temperature_rejections.
        // Every other coil is kept, in its order, including those whose losses cannot be evaluated.
        std::vector<std::pair<Mas, double>> reject_coils_above_insulation_classes(std::vector<std::pair<Mas, double>> scoredMases);

        /**
         * @brief The wires get_advised_coil(mas) advises from: the catalogue (or the active
         * LibraryContext inventory) narrowed by the wire-type constraint, the include-type settings
         * and the preferred wire standard (insulated wires of any standard kept; every standard
         * accepted when the preferred one leaves nothing).
         */
        std::vector<Wire> get_catalogue_wires();
        /**
         * @brief With margin tape, the coil stage limits each wire to a single-layer coating of
         * grade up to 3 (the tape carries the insulation); this applies that limit.
         */
        static void limit_wire_insulation_requirements_for_margin(std::vector<WireSolidInsulationRequirements>& solidInsulationRequirementsForWires);
        /**
         * @brief The section layout the coil stage winds a core with (ABT #838): toroids CONTIGUOUS
         * sectors SPREAD around the ring (turns CENTERED in filter mode), every other core OVERLAPPING
         * sections from the inner side. Also writes it into the bobbin's winding window, whose stale
         * quick-bobbin orientation would otherwise win in wind_by_sections. The core adviser winds its
         * stand-in coil with the same layout, so it judges a core by the winding the coil stage builds.
         */
        static void apply_coil_stage_winding_layout(Coil& coil, CoreType coreType, bool filterMode);
        std::vector<Mas> get_advised_coil(Mas mas, size_t maximumNumberResults=1);
    // ABT #1176, behind Settings::get_coil_adviser_size_magnetic_shunts().
    void add_magnetic_shunts_for_leakage_target(std::vector<Mas>& candidates);
        std::vector<Mas> get_advised_coil(std::vector<Wire>* wires, Mas mas, size_t maximumNumberResults=1);
        // Whether get_advised_coil would return a coil for this magnetic, without choosing the best: it stops at the first
        // one that passes. The reason for a "no" is in get_last_no_results_reason, as after get_advised_coil.
        bool can_wind_a_coil(std::vector<Wire>* wires, const Mas& mas);
        // withMarginTape=false builds the sections of a combination whose wires carry the
        // insulation themselves (InsulationCoordinator::needs_margin false): no creepage margin
        // is reserved, and the inter-section tape is the no-margin build.
        std::vector<Section> get_advised_sections(Mas mas, std::vector<size_t> pattern, size_t repetitions, bool withMarginTape = true);
        std::vector<Section> get_advised_planar_sections(Mas mas, std::vector<size_t> pattern, size_t repetitions);
        // sectionsForWires: advise against these sections instead of the ones built before any wire is known (ABT #3612).
        std::vector<Mas> get_advised_coil_for_pattern(std::vector<Wire>* wires, Mas mas, std::vector<size_t> pattern, size_t repetitions, std::vector<WireSolidInsulationRequirements> solidInsulationRequirementsForWires, size_t maximumNumberResults, std::string reference,
                                                      std::optional<std::vector<Section>> sectionsForWires = std::nullopt);
        std::vector<Mas> get_advised_planar_coil_for_pattern(std::vector<Wire>* wires, Mas mas, std::vector<size_t> pattern, size_t repetitions, size_t maximumNumberResults, std::string reference);
        std::vector<std::pair<Mas, double>> score_magnetics(std::vector<Mas> masMagnetics, std::vector<MagneticFilterOperation> filterFlow, std::vector<std::pair<Mas, double>>* invalidMagneticsWithScoring = nullptr);
        void load_filter_flow(std::vector<MagneticFilterOperation> flow, std::optional<Inputs> inputs);
        
        void set_allow_margin_tape(bool value) {
            _allowMarginTape = value;
        }
        void set_allow_insulated_wire(bool value) {
            _allowInsulatedWire = value;
        }
        void set_retry_beyond_wire_limits(bool value) {
            _retryBeyondWireLimits = value;
        }
        bool was_retry_beyond_wire_limits_deferred() const {
            return _retryBeyondWireLimitsDeferred;
        }
        void set_wire_constraints(const AdviserConstraints& constraints) {
            _wireConstraints = constraints;
        }
        void set_common_wire_standard(std::optional<WireStandard> commonWireStandard) {
            _commonWireStandard = commonWireStandard;
        }
        std::optional<WireStandard> get_common_wire_standard() {
            return _commonWireStandard;
        }

        void set_maximum_effective_current_density(double maximumEffectiveCurrentDensity) {
            _wireAdviser.set_maximum_effective_current_density(maximumEffectiveCurrentDensity);
        }
        
        double get_maximum_effective_current_density() {
            return _wireAdviser.get_maximum_effective_current_density();
        }

        void set_maximum_number_parallels(int maximumNumberParallels) {
            _wireAdviser.set_maximum_number_parallels(maximumNumberParallels);
        }

        double get_maximum_number_parallels() {
            return _wireAdviser.get_maximum_number_parallels();
        }

};


} // namespace OpenMagnetics