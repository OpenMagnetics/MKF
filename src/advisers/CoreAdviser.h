#pragma once
#include "support/Settings.h"
#include "advisers/MagneticFilter.h"
#include "physical_models/CoreLosses.h"
#include "physical_models/Impedance.h"
#include "physical_models/MagneticEnergy.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingOhmicLosses.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "constructive_models/Coil.h"
#include "processors/MagneticSimulator.h"
#include "processors/Outputs.h"
#include "processors/Inputs.h"
#include <optional>
#include "constructive_models/Core.h"
#include "constructive_models/Mas.h"
#include <cmath>
#include <MAS.hpp>
#include "support/Exceptions.h"
#include "support/LibraryContext.h"

using namespace MAS;

namespace OpenMagnetics {

// The hot-spot limit the advisers' temperature gates hold a design to: the maximum of the design
// requirements' operatingTemperature when the inputs state one, else the configured
// Settings::get_core_adviser_maximum_temperature() (an explicit setting, 130 C unless changed, not
// a hidden default: callers set it to their own limit). One rule for every gate, so the core-only
// gate in CoreAdviser and the assembled-part gate in MagneticAdviser cannot disagree.
double resolve_maximum_design_temperature(Inputs& inputs);

/**
 * @class CoreAdviser
 * @brief Multi-criteria magnetic core recommendation system.
 *
 * ## Overview
 * CoreAdviser selects optimal magnetic cores for power electronics applications based on
 * user-defined priorities. It evaluates cores from a database using multiple criteria and
 * returns ranked recommendations with normalized scores.
 *
 * ## Scoring System
 * The adviser uses three main filter categories, each with configurable weights (0.0-1.0):
 * - **COST**: Estimated manufacturing/purchasing cost (lower is better)
 * - **EFFICIENCY**: Power losses (core + DC winding losses, lower is better)
 * - **DIMENSIONS**: Physical size/volume (smaller is better)
 *
 * ### Score Calculation
 * 1. Each filter computes a raw score for each core candidate
 * 2. Scores are normalized using `normalize_scoring()`:
 *    - `invert=true`: Lower raw values get higher scores (used for cost, losses, size)
 *    - `log=true`: Logarithmic normalization (compresses large differences)
 *    - `log=false`: Linear normalization (preserves proportional differences)
 * 3. Final score = Σ(normalized_score × weight) for all filters
 *
 * ## Filter Pipeline
 *
 * ### Power Application (filter_available_cores_power_application)
 * The filter chain for power inductors/transformers:
 * 1. **filterAreaProduct**: Pre-filter using Area Product (AP = Aw × Ac)
 *    - Fixed weight 1.0 (binary pass/fail, not scored)
 *    - Eliminates cores too small for required energy storage
 * 2. **filterEnergyStored**: Validates energy storage capacity (L×I²/2)
 *    - Fixed weight 1.0 (binary pass/fail, not scored)
 *    - Checks if core can store required energy without saturation
 * 3. **filterCost**: Scores by estimated cost
 *    - Weight: COST user weight
 * 4. **filterDimensions**: Scores by physical volume
 *    - Weight: DIMENSIONS user weight
 *    - Uses linear normalization to preserve size differences
 * 5. **filterLosses**: Scores by total losses (core + winding DC)
 *    - Weight: EFFICIENCY user weight
 *
 * ### Suppression Application (filter_available_cores_suppression_application)
 * The filter chain for EMI/RFI suppression:
 * 1. **filterMinimumImpedance**: Pre-filter by impedance at operating frequency
 * 2. **filterCost**: Scores by estimated cost
 * 3. **filterDimensions**: Scores by physical volume
 * 4. **filterMagneticInductance**: Scores by magnetizing inductance
 * 5. **filterLosses**: Scores by total losses
 *
 * ## Operating Modes
 * - **AVAILABLE_CORES**: Uses manufacturer stock database (cores.ndjson) with existing gapping
 * - **STANDARD_CORES**: Uses standard core shapes with calculated optimal gapping
 * - **CUSTOM_CORES**: Uses user-provided custom core shapes (not yet implemented)
 *
 * ## Toroid Handling
 * Toroidal cores use geometry-based bobbin filling factor calculation:
 *   fillingFactor = 0.55 // F14 NOTE: Optimistic for hand-wound (industry: 0.25-0.45). Consider scaling down. + 0.15 × (innerRadius / outerRadius)
 * This accounts for the reduced winding area in toroid centers (range: 0.55-0.70).
 *
 * ## Usage Example
 * ```cpp
 * std::map<CoreAdviserFilters, double> weights = {
 *     {CoreAdviserFilters::COST, 0.3},
 *     {CoreAdviserFilters::EFFICIENCY, 0.5},
 *     {CoreAdviserFilters::DIMENSIONS, 0.2}
 * };
 * CoreAdviser adviser;
 * auto results = adviser.get_advised_core(inputs, weights, 5);  // Top 5 cores
 * ```
 *
 * ## References
 * - Industry practice: LI² (energy storage), Area Product method
 * - Colonel Wm. T. McLyman, "Transformer and Inductor Design Handbook"
 */
// ABT #2244: what the core adviser already worked out for a candidate, kept on this thread for the
// life of the outermost scope: the turns and gap add_initial_turns_by_inductance seeds it with, and
// the loss filter's verdict (its turn sweep). The same candidates reach those stages several times
// in one advise: the core adviser searches the single cores and then the stacked ones, and the
// magnetic adviser calls the core adviser again with a larger request when too few cores wind. A
// result depends on the candidate (its whole json), the inputs, the stage's construction and the
// settings, and is kept under a key holding all of them. A candidate a stage drops, or whose
// evaluation throws, is kept as such, and the same exception is thrown again.
class CandidateMemoScope {
    public:
        CandidateMemoScope();
        ~CandidateMemoScope();
        CandidateMemoScope(const CandidateMemoScope&) = delete;
        CandidateMemoScope& operator=(const CandidateMemoScope&) = delete;
    private:
        bool _owner = false;
};

class CoreAdviser {
    private:
        // ABT #1652: first member, so no adviser code runs without it: while this adviser exists,
        // material data is never extrapolated (see MaterialDataExtrapolationBarrier in Settings.h).
        MaterialDataExtrapolationBarrier _materialDataExtrapolationBarrier;
    public: 
        enum class CoreAdviserFilters : int {
            COST,
            EFFICIENCY,
            DIMENSIONS,
            TURN_COUNT  // Total turns across all windings — fewer turns preferred (CMC/DMC ranking)
                           // Not user-exposed: injected internally by suppression pipelines
                           // to prevent low-µ cores winning by satisfying inductance with
                           // an absurd turn count.
        };

        enum class CoreAdviserModes : int {
            AVAILABLE_CORES,
            STANDARD_CORES,
            CUSTOM_CORES
        };

        /**
         * @brief Structure to hold gap constraint calculations for STANDARD_CORES mode.
         */
        struct GappingConstraints {
            double minGap;      //!< Gap required for energy storage
            double maxGap;      //!< Maximum gap: min(30% column width, gap for 25% fringing)
            double optimalGap;  //!< Optimal gap between min and max
        };

    protected:
        std::map<std::string, std::string> _models;
        bool _uniqueCoreShapes = false;
        bool _checkRealWinding = true;
        std::optional<size_t> _sufficientNumberResults;
        bool _stoppedAtSufficientNumberResults = false;
        std::map<CoreAdviserFilters, double> _weights;
        MagneticSimulator _magneticSimulator;
        WindingOhmicLosses _windingOhmicLosses;
        MAS::MagneticApplication _application = MAS::MagneticApplication::POWER;
        CoreAdviserModes _mode = CoreAdviserModes::STANDARD_CORES;


    public:

        /**
         * @brief Filter normalization configuration for each scoring category.
         *
         * Each filter category has two configuration options:
         * - **invert**: If true, lower raw values result in higher normalized scores.
         *   Used when "less is better" (cost, losses, size).
         * - **log**: If true, uses logarithmic normalization; if false, linear.
         *   Linear normalization preserves proportional differences between cores.
         *
         * Configuration rationale:
         * - COST: inverted (cheaper=better), logarithmic (diminishing returns on savings)
         * - EFFICIENCY: inverted (lower losses=better), logarithmic (diminishing returns)
         * - DIMENSIONS: inverted (smaller=better), LINEAR (size differences should be
         *   proportionally reflected; a core 2× larger should score proportionally worse)
         */
        std::map<CoreAdviserFilters, std::map<std::string, bool>> _filterConfiguration{
                { CoreAdviserFilters::COST,                  { {"invert", true}, {"log", true} } },
                { CoreAdviserFilters::EFFICIENCY,            { {"invert", true}, {"log", true} } },
                { CoreAdviserFilters::DIMENSIONS,            { {"invert", true}, {"log", false} } },
                { CoreAdviserFilters::TURN_COUNT,         { {"invert", true}, {"log", false} } }
            };
        // Batch-relative trace: per bucket, the last normalised score a filter wrote for a candidate.
        // It is NOT what the adviser ranks on (several filters write the EFFICIENCY bucket and each
        // overwrites the previous one, normalised over a different pool). The ranking and
        // get_scorings() read _filterScorings below.
        std::map<CoreAdviserFilters, std::map<std::string, double>> _scorings;

        // ABT #3066: the pool a filter's scores are normalised over. The standard-cores pipeline
        // ranks its gapped cores and its toroids as two lists (gapped ones first), each searched in
        // batches (the first pass and the walk to larger cores); a filter both lists run (dimensions,
        // inductance, losses, temperature) is normalised over each list on its own. Filters run before
        // the split (area product) belong to ALL_CANDIDATES and count in both.
        enum class RankingGroup : int {
            ALL_CANDIDATES,
            GAPPED_CORES,
            TOROIDAL_CORES
        };
        // ABT #3066: one filter's RAW values over every candidate it scored in one advise, under the
        // filter's own key, with how they become a score (bucket weight, invert, log). A filter
        // normalises over the batch it is handed, so a total built in one batch could not be compared
        // with a total built in another: the first pass gave the coolest of the 4 cores passing the
        // 130 C gate the full temperature credit (U 41/12/12 at 107 C), while E 41/17/13 at 80 C, scored
        // in the batch of larger cores, got less. The returned parts are ranked on these raw values,
        // each filter normalised once over every candidate it scored, so a candidate's score no longer
        // depends on the batch it came in. Over one batch the numbers are the ones the batch gave.
        struct FilterScoring {
            CoreAdviserFilters bucket;
            double weight;
            bool invert;
            bool log;
            // TURN_COUNT gives half its weight when every candidate has the same value; the others the
            // full weight (normalize_scoring).
            bool halfWeightWhenAllEqual;
            std::map<std::string, double> rawValues;
        };
        struct FilterScoringStore {
            RankingGroup group = RankingGroup::ALL_CANDIDATES;
            // In the order the filters first scored, per group: a total is summed in this order, the
            // order the filters added to the candidate's score, so one batch gives the same bits.
            std::map<RankingGroup, std::vector<MagneticFilters>> order;
            std::map<RankingGroup, std::map<MagneticFilters, FilterScoring>> records;
            // How many pools (the first pass, each batch of the walk, a retry) each filter scored, per group.
            std::map<RankingGroup, std::map<MagneticFilters, size_t>> numberPools;

            void record(MagneticFilters filter, CoreAdviserFilters bucket, double weight,
                        std::map<std::string, bool> configuration, bool halfWeightWhenAllEqual,
                        const std::vector<std::string>& references, const std::vector<double>& rawValues);
            // A candidate renamed when it is given a material carries the scores of the one it came from.
            void inherit(const std::string& parentReference, const std::string& childReference);
            // Each filter's weighted, normalised score per candidate, normalised over every candidate
            // that filter scored in its group.
            std::map<RankingGroup, std::map<MagneticFilters, std::map<std::string, double>>> normalised() const;
            // The candidate's total: the ALL_CANDIDATES filters, then its group's, in scoring order.
            // Throws when no filter scored the candidate.
            double total(const std::string& reference,
                         const std::map<RankingGroup, std::map<MagneticFilters, std::map<std::string, double>>>& normalisedScorings) const;
            void clear() { group = RankingGroup::ALL_CANDIDATES; order.clear(); records.clear(); numberPools.clear(); }
        };
        FilterScoringStore _filterScorings;
        // Sets the store's group for a scope (the pipeline's gapped and toroidal branches).
        class RankingGroupScope {
            public:
                RankingGroupScope(FilterScoringStore& store, RankingGroup group) : _store(store), _previous(store.group) { _store.group = group; }
                ~RankingGroupScope() { _store.group = _previous; }
                RankingGroupScope(const RankingGroupScope&) = delete;
                RankingGroupScope& operator=(const RankingGroupScope&) = delete;
            private:
                FilterScoringStore& _store;
                RankingGroup _previous;
        };
        // Each filter's score for every candidate of the last advise, on the common scale the returned
        // parts are ranked on, under the filter's own key (a losses score and a temperature score are
        // two entries). Returned parts are listed under their returned reference too.
        std::map<std::string, std::map<MagneticFilters, double>> get_filter_scorings();
        // How many pools `filter` scored in `group` in the last advise: more than one means the
        // ranking combined batches (the walk to larger cores, a retry, a stacked search).
        size_t get_number_scored_pools(RankingGroup group, MagneticFilters filter) const;
    private:
        // ABT #3066: the reference a returned part was scored under (post_process_core renames it to
        // its core's name), keyed by result_identity: a stock core and its stacked variant both come
        // back named after the core, so the reference alone does not tell them apart.
        struct ScoredResult {
            std::string resultReference;
            std::string scoringReference;
        };
        std::map<std::string, ScoredResult> _scoringReferenceOfResult;
        static std::string result_identity(const Magnetic& magnetic);
        void note_scoring_reference(const Magnetic& result, const std::string& scoringReference);
    public:
        // ABT #3066: replaces the scores of results[begin, end) by their totals on the common scale
        // and sorts that range by them (stable, best first).
        void rank_on_common_scale(std::vector<std::pair<Mas, double>>& results, size_t begin, size_t end);
    private:
        // ABT #1620: _scorings describes ONE advise. The outermost get_advised_core starts it empty;
        // the overloads it calls (the batches of a batched advise, the stacked retry) fill it in.
        // It used to survive across calls, so a second advise reported the first one's cores too.
        size_t _adviseDepth = 0;
        // ABT #2692: the steps that left a search branch of the last advise with nothing, and the pool size the
        // previous step left (note_stage records a step only where the pool goes from some candidates to none).
        std::vector<EmptyAdviceCause> _emptyAdvice;
        // ABT #2893: the type constraints of the running get_advised_core. The coil stage check (ABT #3036) winds its trial
        // coils with the wire types the caller allows: a core is kept or dropped for the coil that will be asked of it, not
        // for whichever wire type the trial happened to pick.
        AdviserConstraints _coilStageConstraints;
        // ABT #3528: the cores this run refused because the loss solve puts their winding above every insulation class.
        std::vector<std::pair<std::string, WindingAboveInsulationClasses>> _insulationClassRejections;
        size_t _stagePool = 0;
        void note_stage(const std::string& stage, size_t count, std::optional<EmptyAdviceCause> cause = std::nullopt);
        void note_pool(size_t count) { _stagePool = count; }
        void note_empty(EmptyAdviceCause cause);
        class AdviseScoringScope {
            public:
                explicit AdviseScoringScope(CoreAdviser& coreAdviser) : _coreAdviser(coreAdviser) {
                    if (_coreAdviser._adviseDepth == 0) {
                        _coreAdviser._scorings.clear();
                        _coreAdviser._filterScorings.clear();
                        _coreAdviser._scoringReferenceOfResult.clear();
                        _coreAdviser._emptyAdvice.clear();
                        _coreAdviser._insulationClassRejections.clear();
                        _coreAdviser._stoppedAtSufficientNumberResults = false;
                        _coreAdviser._stagePool = 0;
                    }
                    ++_coreAdviser._adviseDepth;
                }
                ~AdviseScoringScope() { --_coreAdviser._adviseDepth; }
                AdviseScoringScope(const AdviseScoringScope&) = delete;
                AdviseScoringScope& operator=(const AdviseScoringScope&) = delete;
            private:
                CoreAdviser& _coreAdviser;
        };
    public:
        CoreAdviser(std::map<std::string, std::string> models) {
            auto defaults = OpenMagnetics::Defaults();
            _models = models;
            if (models.find("gapReluctance") == models.end()) {
                _models["gapReluctance"] = to_string(defaults.reluctanceModelDefault);
            }
        }
        CoreAdviser() {
            _models["gapReluctance"] = to_string(defaults.reluctanceModelDefault);
            _models["coreLosses"] = to_string(defaults.coreLossesModelDefault);
            _models["coreTemperature"] = to_string(defaults.coreTemperatureModelDefault);
        }
        /**
         * @brief Get per-core scoring breakdown for debugging/analysis.
         * @param weighted If true, returns weighted scores; otherwise raw normalized scores.
         * @return Map of core names to their per-filter scores.
         */
        std::map<std::string, std::map<CoreAdviserFilters, double>> get_scorings(bool weighted = false);
        /**
         * @brief Why the last advise answered with nothing (ABT #2692): the step that left each search branch empty.
         *        A branch can end empty while another one finds cores, so read it when the answer is empty.
         */
        const std::vector<EmptyAdviceCause>& get_empty_advice() const { return _emptyAdvice; }

        // ABT #3528: the cores the last get_advised_core call refused because the loss solve puts the winding wound on
        // them above every insulation class, as (core name, typed verdict) pairs.
        const std::vector<std::pair<std::string, WindingAboveInsulationClasses>>& get_insulation_class_rejections() const {
            return _insulationClassRejections;
        }

        void set_unique_core_shapes(bool value);
        bool get_unique_core_shapes();
        // ABT #3536: with real winding geometry on, whether a core is returned only once the coil adviser has wound a coil on it
        // with the real geometry (the default). Off, the check stops at the ideal geometry: for a caller that winds the coil
        // itself and drops a core on which none fits.
        void set_check_real_winding(bool value) { _checkRealWinding = value; }
        bool get_check_real_winding() const { return _checkRealWinding; }
        // ABT #4101: for a caller that asks for many cores and usually takes the first few. The search and its ranking stay
        // those of the full request; only the post-processing of the ranked cores (stand-in coil wound and solved, trial coil),
        // most of the time of an advise, stops at this many. It stops only while no core has been dropped and the ranked cores
        // left could complete the request with plenty to spare: otherwise the search may walk to larger cores, which may rank
        // first, so it runs in full. Whether the last advise stopped is read below; the same request without this returns the rest.
        void set_sufficient_number_results(std::optional<size_t> value) { _sufficientNumberResults = value; }
        bool has_stopped_at_sufficient_number_results() const { return _stoppedAtSufficientNumberResults; }
        void set_application(MAS::MagneticApplication value);
        MAS::MagneticApplication get_application();
        void set_mode(CoreAdviserModes value);
        CoreAdviserModes get_mode();
        void set_weights(std::map<CoreAdviserFilters, double> weights);

        /**
         * @brief Main entry point for core recommendation.
         * @param inputs Operating conditions (voltage, current, frequency, etc.)
         * @param maximumNumberResults Maximum number of cores to return.
         * @return Vector of (Mas, score) pairs, sorted by descending score.
         */
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs, size_t maximumNumberResults=1);
        
        /**
         * @brief Core recommendation with custom weights.
         * @param inputs Operating conditions.
         * @param weights Map of filter weights (COST, EFFICIENCY, DIMENSIONS). Values 0.0-1.0.
         * @param maximumNumberResults Maximum number of cores to return.
         * @return Vector of (Mas, score) pairs, sorted by descending score.
         */
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumNumberResults=1);
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs, std::vector<Core>* cores, size_t maximumNumberResults=1);
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs, std::map<CoreAdviserFilters, double> weights, std::vector<Core>* cores, size_t maximumNumberResults=1);
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs, std::vector<Core>* cores, size_t maximumNumberResults, size_t maximumNumberCores);
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs, std::map<CoreAdviserFilters, double> weights, std::vector<Core>* cores, size_t maximumNumberResults, size_t maximumNumberCores);
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs, std::vector<CoreShape>* shapes, size_t maximumNumberResults=1);
        // Variants that take a user library context and/or hard type-constraints
        // (shape family, core material type). ctx=nullptr means use built-in
        // catalogs; an empty AdviserConstraints means no type pre-filtering.
        std::vector<std::pair<Mas, double>> get_advised_core(Inputs inputs,
                                                              std::map<CoreAdviserFilters, double> weights,
                                                              size_t maximumNumberResults,
                                                              const LibraryContext* ctx,
                                                              const AdviserConstraints& constraints);
        std::vector<CoreShape> create_custom_core_shapes(Inputs inputs);

        Mas post_process_core(Magnetic magnetic, Inputs inputs);
        // ABT #2244: with the temperature gate the caller will judge the part on
        // (post_process_and_cut), the operating points are solved in order only until the solved
        // ones fail it (MagneticFilterTemperature::solved_outputs_exceed_limit): the part is then
        // rejected whatever the remaining points give, and the Mas comes back with the outputs of
        // the points solved so far. Without a gate (nullptr) every point is solved.
        Mas post_process_core(Magnetic magnetic, Inputs inputs, const MagneticFilterTemperature* temperatureGate);

        // ABT #126: post-process candidates in score order and keep the first
        // maximumNumberResults that SURVIVE post-processing (backfilling from the
        // scored pool), instead of cutting to top-N first and then dropping
        // unwindable ones — which turned "the top-N are unwindable" into a silent
        // zero-result while windable survivors had already been discarded.
        // Honours unique-core-shapes (a shape is only burned by a SURVIVING
        // candidate). withAlternativeMaterials additionally runs the
        // alternative-materials lookup per kept candidate (STANDARD_CORES path).
        // maximumTemperature (ABT #1802): the temperature gate's limit when that gate ran; a
        // candidate whose published loss-temperature solve is hotter is dropped and backfilled.
        // stacksAreDistinctShapes (ABT #1984): with unique core shapes, whether a stack count of a
        // shape is a shape of its own (the available-cores, stock, search) or not (standard cores).
        std::vector<std::pair<Mas, double>> post_process_and_cut(std::vector<std::pair<Magnetic, double>>& magneticsWithScoring,
                                                                 Inputs& inputs,
                                                                 size_t maximumNumberResults,
                                                                 bool stacksAreDistinctShapes,
                                                                 bool withAlternativeMaterials = false,
                                                                 std::optional<double> maximumTemperature = std::nullopt);
        // The same walk, appending to parts already kept (ABT #1875): it stops when `kept` holds
        // maximumNumberResults, and a shape already in `kept` (with unique core shapes) is
        // skipped. post_process_and_cut(list) is post_process_and_append(list, ..., kept = {}), and
        // appending two lists one after the other keeps what post-processing their concatenation would.
        // The pipeline's temperature walk counts its "enough" on `kept`, the parts these gates pass.
        // Returns whether it stopped at the sufficient number of results (set_sufficient_number_results) instead.
        bool post_process_and_append(std::vector<std::pair<Magnetic, double>>& magneticsWithScoring,
                                     Inputs& inputs,
                                     size_t maximumNumberResults,
                                     bool stacksAreDistinctShapes,
                                     bool withAlternativeMaterials,
                                     std::optional<double> maximumTemperature,
                                     std::vector<std::pair<Mas, double>>& kept);

        /**
         * @brief Calculate gap constraints for STANDARD_CORES mode.
         * @param inputs Operating conditions with design requirements.
         * @param core Core to calculate gaps for.
         * @return GappingConstraints struct with min, max, and optimal gap values.
         */
        GappingConstraints calculate_gapping_constraints(Inputs inputs, Core core);

        /**
         * @brief Calculate the maximum gap for a given fringing factor target.
         * Uses the reluctance model to find the gap length that produces the target fringing factor.
         * @param targetFringingFactor Target fringing factor (e.g., 0.25 for 25%).
         * @param core Core to calculate gap for.
         * @return Maximum allowable gap length.
         */
        double calculate_gap_for_fringing_factor(double targetFringingFactor, Core core);

        /**
         * @brief Optimize gap using golden-section search to minimize core losses.
         * @param minGap Minimum gap constraint (for energy storage).
         * @param maxGap Maximum gap constraint (for fringing/column width).
         * @param inputs Operating conditions.
         * @param core Core to optimize gap for.
         * @return Optimal gap length that minimizes core losses while avoiding saturation.
         */
        double optimize_gap_golden_section(double minGap, double maxGap, Inputs inputs, Core core);

        /**
         * @brief Calculate core losses for a given gap using Steinmetz model.
         * @param gap Gap length to evaluate.
         * @param inputs Operating conditions.
         * @param core Core with material properties.
         * @return Total core losses in Watts.
         */
        double calculate_core_losses_for_gap(double gap, Inputs inputs, Core core);

        /**
         * @brief Get peak current from inputs for saturation calculations.
         * @param inputs Operating conditions.
         * @return Peak current value.
         */
        double get_peak_current(Inputs inputs);

        /**
         * @brief Add optimized gapping to magnetics for STANDARD_CORES mode.
         * Calculates optimal gap based on energy requirements, fringing limits, and loss minimization.
         * @param magneticsWithScoring Vector of magnetics to add gapping to.
         * @param inputs Operating conditions.
         */
        void add_gapping_standard_cores(std::vector<std::pair<Magnetic, double>>* magneticsWithScoring, Inputs inputs);

        /**
         * @brief Reject candidates whose finalized gap exceeds the fringing-factor
         * limit (winding/proximity-loss risk).
         *
         * `add_initial_turns_by_inductance` finalizes the gap AFTER the early
         * fringing pass: for energy-storing designs it can grow the gap (raising N
         * and re-solving for the target L) to clear saturation, producing a huge
         * final gap whose fringing field dominates winding (proximity) losses. This
         * re-applies the fringing filter as a HARD reject on the finalized gap so
         * the adviser never returns a winding-killing core; rejected cores are
         * dropped and selection falls through to larger cores that hit L with a
         * sane gap. Hard (weight-independent) — it is a physical safety constraint,
         * not an efficiency preference.
         * @param magneticsWithScoring Candidates with finalized (N, gap).
         * @param inputs Operating conditions.
         */
        void reject_winding_killing_gaps(std::vector<std::pair<Magnetic, double>>* magneticsWithScoring, Inputs inputs);
        /**
         * ABT #1426: move every gapped inductor candidate from its saturation-floor
         * (N, gap) to the pair with the least estimated core + copper loss at or above
         * that floor (MagneticFilterInductorTurnsAndGapByLosses). A design step, not a
         * gate: no candidate is removed. Run it on a pruned pool, before the loss ranking.
         */
        void select_inductor_turns_and_gap_by_losses(std::vector<std::pair<Magnetic, double>>* magneticsWithScoring, Inputs inputs);
        /**
         * Rejects, with its numbers in the log, every candidate whose winding window cannot
         * hold the copper of all the input's windings at the maximum effective current
         * density (MagneticFilterWindowCopperCapacity). Run once the turns are seeded.
         */
        void filter_by_window_copper_capacity(std::vector<std::pair<Magnetic, double>>* magneticsWithScoring,
                                              const Inputs& inputs, const std::string& stage);




        /**
         * @brief Filter pipeline for power inductor/transformer applications.
         *
         * Applies filters in order: AreaProduct → EnergyStored → Cost → Dimensions → Losses.
         * - AreaProduct and EnergyStored use fixed weight 1.0 (pre-filtering, not scoring)
         * - Cost, Dimensions, Losses use user-provided weights for scoring
         *
         * @param magnetics Input list of candidate magnetics with initial scores.
         * @param inputs Operating conditions.
         * @param weights User-defined weights for COST, EFFICIENCY, DIMENSIONS.
         * @param maximumMagneticsAfterFiltering Max candidates to keep after filtering.
         * @param maximumNumberResults Max results to return.
         * @return Filtered and scored list of (Mas, score) pairs.
         */
        std::vector<std::pair<Mas, double>> filter_available_cores_power_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults);
        
        /**
         * @brief Filter pipeline for EMI/RFI suppression applications.
         *
         * Applies filters: MinimumImpedance → Cost → Dimensions → MagneticInductance → Losses.
         *
         * @param magnetics Input list of candidate magnetics with initial scores.
         * @param inputs Operating conditions (includes required impedance at frequency).
         * @param weights User-defined weights for COST, EFFICIENCY, DIMENSIONS.
         * @param maximumMagneticsAfterFiltering Max candidates to keep after filtering.
         * @param maximumNumberResults Max results to return.
         * @return Filtered and scored list of (Mas, score) pairs.
         */
        std::vector<std::pair<Mas, double>> filter_available_cores_suppression_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults);
        
        /**
         * @brief Filter pipeline for standard core shapes (with material selection).
         *
         * Similar to filter_available_cores_power_application but works with
         * parametric core shapes rather than specific stock cores.
         */
        std::vector<std::pair<Mas, double>> filter_standard_cores_power_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults);
        
        /**
         * @brief Filter pipeline for standard core shapes in suppression applications.
         */
        std::vector<std::pair<Mas, double>> filter_standard_cores_interference_suppression_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults);
        std::vector<std::pair<Magnetic, double>> create_magnetic_dataset(Inputs inputs, std::vector<Core>* cores, bool includeStacks);
        std::vector<std::pair<Magnetic, double>> create_magnetic_dataset(Inputs inputs, std::vector<CoreShape>* shapes, bool includeStacks);
        void expand_magnetic_dataset_with_stacks(Inputs inputs, std::vector<Core>* cores, std::vector<std::pair<Magnetic, double>>* magnetics);
        std::vector<std::pair<Magnetic, double>> add_powder_materials(std::vector<std::pair<Magnetic, double>> *magneticsWithScoring, Inputs inputs);
        std::vector<std::pair<Magnetic, double>> add_ferrite_materials_by_losses(std::vector<std::pair<Magnetic, double>> *magneticsWithScoring, Inputs inputs);
        std::vector<std::pair<Magnetic, double>> add_ferrite_materials_by_impedance(std::vector<std::pair<Magnetic, double>> *magneticsWithScoring, Inputs inputs);
        // Phase 3 (F4): helpers shared by add_ferrite_materials_by_losses /
        // add_ferrite_materials_by_impedance to remove duplicated gathering +
        // fan-out blocks.
        std::vector<CoreMaterial> gather_ferrite_materials_for_application() const;
        std::vector<std::pair<Magnetic, double>> fan_out_dummy_into_top_materials(
            std::vector<std::pair<Magnetic, double>> *magneticsWithScoring,
            const std::vector<std::pair<CoreMaterial, double>>& sortedMaterialEvaluations,
            size_t numberCoreMaterialsTouse);
        bool should_include_powder(Inputs inputs);
    
    class MagneticCoreFilter {
        public:
            std::map<CoreAdviserFilters, std::map<std::string, double>>* _scorings;
            std::map<CoreAdviserFilters, std::map<std::string, bool>>* _filterConfiguration;
            bool _useCache = true;

            void add_scoring(std::string name, CoreAdviser::CoreAdviserFilters filter, double scoring) {
                // ABT #1620: a candidate's score under a filter is its value, written, not summed: a
                // core scored by both the first search and the stacked retry of one advise used to
                // report twice its value.
                if (scoring != -1) {
                    (*_scorings)[filter][name] = scoring;
                }
            }
            void set_scorings(std::map<CoreAdviserFilters, std::map<std::string, double>>* scorings) {
                _scorings = scorings;
            }
            // ABT #3066: where this filter keeps its raw values (CoreAdviser::_filterScorings), under
            // its own key. Without a store (a caller using a filter on its own), nothing is kept.
            FilterScoringStore* _filterScoringStore = nullptr;
            void set_filter_scoring_store(FilterScoringStore* store) {
                _filterScoringStore = store;
            }
            void record_raw_scoring(MagneticFilters filter, CoreAdviser::CoreAdviserFilters bucket, double weight,
                                    const std::vector<std::string>& references, const std::vector<double>& rawValues,
                                    bool halfWeightWhenAllEqual = false) {
                if (_filterScoringStore != nullptr) {
                    _filterScoringStore->record(filter, bucket, weight, (*_filterConfiguration)[bucket], halfWeightWhenAllEqual,
                                                references, rawValues);
                }
            }
            void set_filter_configuration(std::map<CoreAdviserFilters, std::map<std::string, bool>>* filterConfiguration) {
                _filterConfiguration = filterConfiguration;
            }
            void set_cache_usage(bool status) {
                _useCache = status;
            }
            MagneticCoreFilter(){
            }
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<Magnetic> unfilteredMagnetics, Inputs inputs, double weight=1);

            // Shared min-max normalized scoring for the given bucket, then sort (abt #103:
            // extracted from the 11 copy-pasted filter_magnetics tails).
            // ABT #3066: `filter` is the key the raw values are kept under (its own, not the bucket's).
            void apply_normalized_scoring(std::vector<std::pair<Magnetic, double>>* filteredMagneticsWithScoring,
                                          std::vector<double>& newScoring, double weight,
                                          CoreAdviser::CoreAdviserFilters bucket, MagneticFilters filter);
    };
    
    class MagneticCoreFilterAreaProduct : public MagneticCoreFilter {
        private:
            MagneticFilterAreaProduct _filter;

        public:
            MagneticCoreFilterAreaProduct(Inputs inputs);
            // Every filter_magnetics CONSUMES the pool it is given (ABT #1785): callers replace the
            // pool with the result, and the survivors are handed back without a second copy.
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
            // The same filter over a pool that must survive it (the adviser's whole dataset, which
            // the retries and the stacked second search start from again): only the survivors are
            // copied, instead of copying the whole dataset first and filtering the copy. With
            // keepBest only the best keepBest of them are copied: the same result as filtering
            // everything and then resize(keepBest), without holding the rest.
            std::vector<std::pair<Magnetic, double>> filter_magnetics_from(const std::vector<std::pair<Magnetic, double>>& source, Inputs inputs, double weight=1, std::optional<size_t> keepBest=std::nullopt);
    };
    
    class MagneticCoreFilterEnergyStored : public MagneticCoreFilter {
        private:
            MagneticFilterEnergyStored _filter;

        public:
            MagneticCoreFilterEnergyStored(Inputs inputs, std::map<std::string, std::string> models);
            void set_pass_voltage_driven(bool value) { _filter.set_pass_voltage_driven(value); }
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };
    
    class MagneticCoreFilterFringingFactor : public MagneticCoreFilter {
        private:
            MagneticFilterFringingFactor _filter;

        public:
            MagneticCoreFilterFringingFactor(Inputs inputs, std::map<std::string, std::string> models);
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };
    
    class MagneticCoreFilterCost : public MagneticCoreFilter {
        private:
            MagneticFilterEstimatedCost _filter;

        public:
            MagneticCoreFilterCost(Inputs inputs);
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };
    
    class MagneticCoreFilterLosses : public MagneticCoreFilter {
        private:
            MagneticFilterCoreDcAndSkinLosses _filter; // F23 FIX: use DC+skin losses instead of DC-only
            // What _filter was built from (inputs, models, application, settings): part of the
            // CandidateMemoScope key.
            std::string _memoConstruction;

        public:
            MagneticCoreFilterLosses(Inputs inputs, std::map<std::string, std::string> models, MAS::MagneticApplication application);
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };
    
    class MagneticCoreFilterDimensions : public MagneticCoreFilter {
        private:
            MagneticFilterDimensions _filter;
        public:
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };

    class MagneticCoreFilterTurnCount : public MagneticCoreFilter {
        private:
            MagneticFilterTurnCount _filter;
        public:
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };
    
    class MagneticCoreFilterMinimumImpedance : public MagneticCoreFilter {
        private:
            MagneticFilterCoreMinimumImpedance _filter;
        public:
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };
    
    class MagneticCoreFilterMagneticInductance : public MagneticCoreFilter {
        private:
            MagneticFilterMagnetizingInductance _filter;
        public:
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };

    class MagneticCoreFilterSaturation : public MagneticCoreFilter {
        private:
            MagneticFilterSaturation _filter;
        public:
            std::vector<std::pair<Magnetic, double>> filter_magnetics(std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics, Inputs inputs, double weight=1, bool firstFilter=false);
    };

    class MagneticCoreFilterTemperature : public MagneticCoreFilter {
        MagneticFilterTemperature _filter;
    public:
        MagneticCoreFilterTemperature(Inputs inputs, std::map<std::string, std::string> models,
                                      double maximumTemperature, MAS::MagneticApplication application);
        std::vector<std::pair<Magnetic, double>> filter_magnetics(
            std::vector<std::pair<Magnetic, double>>* unfilteredMagnetics,
            Inputs inputs, double weight = 1, bool firstFilter = false);
    };


    /**
     * @brief O9 FIX: EMI geometry score for core shape.
     * Closed magnetic path cores have lower stray flux → better EMI.
     */
    static double get_emi_geometry_score(const std::string& shapeName) {
        // F15 FIX: Improved EMI geometry scoring with correct shape matching
        // Closed magnetic path cores (lowest stray flux → best EMI)
        if (shapeName.rfind("RM", 0) == 0 || shapeName.rfind("PQ", 0) == 0 ||
            shapeName.rfind("EFD", 0) == 0 || shapeName.rfind("EP", 0) == 0 ||
            shapeName.rfind("PM", 0) == 0 || shapeName.rfind("ER", 0) == 0 ||
            shapeName.rfind("ETD", 0) == 0 || shapeName.rfind("EC", 0) == 0 ||
            shapeName.rfind("T ", 0) == 0 || shapeName.rfind("T-", 0) == 0 ||
            shapeName.rfind("R ", 0) == 0 || shapeName.rfind("R-", 0) == 0 ||
            shapeName == "T" || shapeName == "R") {
            return 1.0; // F15 FIX: Added toroidal (T, R) and ETD/EC as closed-path
        }
        // Open magnetic path cores (highest stray flux → worst EMI)
        if (shapeName.rfind("UI", 0) == 0 ||
            shapeName.rfind("C", 0) == 0 || // F15 FIX: match "C" prefix (was "C " with space)
            shapeName.rfind("U ", 0) == 0 || shapeName.rfind("U-", 0) == 0) {
            return 0.0;
        }
        return 0.5; // O9 FIX: default for standard E-type cores
    }

};

void from_json(const json & j, CoreAdviser::CoreAdviserModes & x);
void to_json(json & j, const CoreAdviser::CoreAdviserModes & x);

inline void from_json(const json & j, CoreAdviser::CoreAdviserModes & x) {
    if (j == "available cores") x = CoreAdviser::CoreAdviserModes::AVAILABLE_CORES;
    else if (j == "standard cores") x = CoreAdviser::CoreAdviserModes::STANDARD_CORES;
    else if (j == "custom cores") x = CoreAdviser::CoreAdviserModes::CUSTOM_CORES;
    else { throw std::runtime_error("Input JSON does not conform to schema! [CoreAdviser.h:502 CoreAdviserModes from_json]"); }
}

inline void to_json(json & j, const CoreAdviser::CoreAdviserModes & x) {
    switch (x) {
        case CoreAdviser::CoreAdviserModes::AVAILABLE_CORES: j = "available cores"; break;
        case CoreAdviser::CoreAdviserModes::STANDARD_CORES: j = "standard cores"; break;
        case CoreAdviser::CoreAdviserModes::CUSTOM_CORES: j = "custom cores"; break;
        default: 
            throw std::runtime_error("Unexpected value in enumeration \"CoreAdviser::CoreAdviserModes\": " + std::to_string(static_cast<int>(x)));
    }
}

void from_json(const json & j, CoreAdviser::CoreAdviserFilters & x);
void to_json(json & j, const CoreAdviser::CoreAdviserFilters & x);

inline void from_json(const json & j, CoreAdviser::CoreAdviserFilters & x) {
    if (j == "Cost" || j == "cost" || j == "COST") x = CoreAdviser::CoreAdviserFilters::COST;
    else if (j == "Efficiency" || j == "efficiency" || j == "EFFICIENCY") x = CoreAdviser::CoreAdviserFilters::EFFICIENCY;
    else if (j == "Dimensions" || j == "dimensions" || j == "DIMENSIONS") x = CoreAdviser::CoreAdviserFilters::DIMENSIONS;
    else if (j == "TurnCount" || j == "turnCount" || j == "TURN_COUNT") x = CoreAdviser::CoreAdviserFilters::TURN_COUNT;
    else { throw std::runtime_error("Input JSON does not conform to schema! [CoreAdviser.h:522 CoreAdviserFilters from_json]"); }
}

inline void to_json(json & j, const CoreAdviser::CoreAdviserFilters & x) {
    switch (x) {
        case CoreAdviser::CoreAdviserFilters::COST: j = "Cost"; break;
        case CoreAdviser::CoreAdviserFilters::EFFICIENCY: j = "Efficiency"; break;
        case CoreAdviser::CoreAdviserFilters::DIMENSIONS: j = "Dimensions"; break;
        case CoreAdviser::CoreAdviserFilters::TURN_COUNT: j = "TurnCount"; break;
        default: throw std::runtime_error("Unexpected value in enumeration \"CoreAdviser::CoreAdviserFilters\": " + std::to_string(static_cast<int>(x)));
    }
}

// Free helper functions used by CoreAdviser and MagneticAdviser fast path
void add_initial_turns_by_inductance(std::vector<std::pair<Magnetic, double>> *magneticsWithScoring, const Inputs& inputs);
Inputs pre_process_inputs(Inputs inputs);

} // namespace OpenMagnetics