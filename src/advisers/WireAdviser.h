#pragma once
#include "constructive_models/Coil.h"
#include "constructive_models/Wire.h"
#include "support/Utils.h"
#include "support/LibraryContext.h"
#include "support/Settings.h"
#include <MAS.hpp>

using namespace MAS;

namespace OpenMagnetics {

void from_json(const json & j, WireSolidInsulationRequirements & x);
void to_json(json & j, const WireSolidInsulationRequirements & x);

inline void from_json(const json & j, WireSolidInsulationRequirements& x) {
    x.set_minimum_number_layers(get_stack_optional<int64_t>(j, "minimumNumberLayers"));
    x.set_minimum_grade(get_stack_optional<int64_t>(j, "minimumGrade"));
    x.set_maximum_number_layers(get_stack_optional<int64_t>(j, "maximumNumberLayers"));
    x.set_maximum_grade(get_stack_optional<int64_t>(j, "maximumGrade"));
    x.set_minimum_breakdown_voltage(j.at("minimumBreakdownVoltage").get<double>());
}

inline void to_json(json & j, const WireSolidInsulationRequirements & x) {
    j = json::object();
    j["minimumNumberLayers"] = x.get_minimum_number_layers();
    j["minimumGrade"] = x.get_minimum_grade();
    j["maximumNumberLayers"] = x.get_maximum_number_layers();
    j["maximumGrade"] = x.get_maximum_grade();
    j["minimumBreakdownVoltage"] = x.get_minimum_breakdown_voltage();
}

// ABT #3036: within one adviser run the wire adviser is asked the same question again and again: the same winding,
// section, current and limits over the same catalogue, for every pattern and insulation combination of a core and for
// every core of the same shape (95 and 97 of one shape share every section). While a WireAdviceMemoScope is alive on
// a thread, WireAdviser::get_advised_wire keeps each answer under its exact inputs -- the catalogue's wires (serialized),
// the serialized winding, section and current, the temperature, the number of sections, the number of results, every
// limit and option the adviser holds, the litz it would synthesize, and every Settings value -- and answers an exact
// repeat with the stored answer and the same side effects (the maximum outer area proportion, the real-winding packing
// refusals). Nothing is matched approximately; a call that throws is not stored. The memo answers only for the
// catalogue a scope registered (the wires vector the coil adviser walks), which must not change while it is
// registered; any other wires vector is advised as before. Scopes nest: an inner scope uses the outer scope's memo,
// which is freed when the outermost scope ends. The material databases (wire, insulation) are read, not keyed: they
// must not change while a scope is alive, as for LossSolveMemoScope.
class WireAdviceMemoScope {
    public:
        // Keeps the memo alive (opens it if none is), registering no catalogue.
        WireAdviceMemoScope();
        // Registers `wires` as the catalogue the memo answers for, until this scope ends, if a memo is alive and
        // `wires` is not already the registered catalogue; otherwise does nothing.
        explicit WireAdviceMemoScope(const std::vector<Wire>* wires);
        ~WireAdviceMemoScope();
        WireAdviceMemoScope(const WireAdviceMemoScope&) = delete;
        WireAdviceMemoScope& operator=(const WireAdviceMemoScope&) = delete;
    private:
        bool _owner = false;
        bool _registers = false;
        const std::vector<Wire>* _previousWires = nullptr;
        size_t _previousCatalogue = 0;
};

// ABT #3668: the real winder's verdicts on whether a wire packs a section alone (MagneticFilterAreaWithParallels' probe
// coil), by every input the probe is wound from, kept by the open WireAdviceMemoScope; nullptr when none is open. The
// same probe comes back for every winding order, insulation combination and the retry beyond the wire limits.
std::unordered_map<std::string, std::pair<bool, std::string>>* real_winding_packing_verdicts();

/**
 * @class WireAdviser
 * @brief Recommends optimal wire types and configurations for magnetic windings.
 *
 * ## Overview
 * WireAdviser selects the best wire (round, litz, foil, rectangular, planar) and
 * parallel configuration for a given winding based on electrical requirements,
 * geometric constraints, and AC loss considerations.
 *
 * ## Scoring System
 * Each filter contributes a normalized score (0-1) that is summed to produce
 * a final ranking. Lower raw values (resistance, losses) result in higher scores.
 *
 * ## Filter Pipeline
 *
 * ### Standard Wires (round, litz, foil, rectangular)
 * Applied in order via `get_advised_wire()`:
 * 1. **filter_by_area_no_parallels**: Pre-filter eliminating wires too large for section
 * 2. **filter_by_solid_insulation_requirements**: Validates insulation grade/layers (if specified)
 * 3. **filter_by_area_with_parallels**: Validates wire fits with parallel configuration
 * 4. **filter_by_section_losses**: Scores by the estimated loss in the section (ohmic, skin and proximity)
 *
 * In a toroid's polar sections step 4 is, instead:
 * 4. **filter_by_effective_resistance**: Scores by AC resistance (skin effect included)
 * 5. **filter_by_skin_losses_density**: Scores by skin effect power density
 * 6. **filter_by_proximity_factor**: Scores by proximity effect susceptibility
 *
 * ### Planar Wires
 * Applied in order via `get_advised_planar_wire()`:
 * 1. **filter_by_effective_resistance**: Scores by AC resistance
 * 2. **filter_by_skin_losses_density**: Scores by skin effect losses
 * 3. **filter_by_proximity_factor**: Scores by proximity effect
 *
 * ## Key Parameters
 * - **maximumEffectiveCurrentDensity**: Maximum allowed J (A/m²) in conductor
 * - **maximumNumberParallels**: Maximum parallel strands/wires allowed
 * - **wireSolidInsulationRequirements**: Insulation grade/layer requirements for safety
 *
 * ## Wire Type Selection
 * The adviser respects global settings to include/exclude wire types:
 * - `settings.set_wire_adviser_include_round(bool)`
 * - `settings.set_wire_adviser_include_litz(bool)`
 * - `settings.set_wire_adviser_include_foil(bool)`
 * - `settings.set_wire_adviser_include_rectangular(bool)`
 * - `settings.set_wire_adviser_include_planar(bool)`
 *
 * ## Usage Example
 * ```cpp
 * WireAdviser wireAdviser;
 * wireAdviser.set_maximum_effective_current_density(5e6);  // 5 A/mm²
 * wireAdviser.set_maximum_number_parallels(4);
 * auto results = wireAdviser.get_advised_wire(winding, section, current, temp, numSections, 5);
 * ```
 *
 * ## Industry Background
 * - Skin depth: δ = √(ρ/(π·f·μ)) determines AC current distribution
 * - Proximity effect: Increases with layer count and conductor diameter
 * - Litz wire: Reduces skin/proximity losses via transposed fine strands
 * - Foil: Low DC resistance but requires careful interleaving for AC
 */
class WireAdviser {
    private:
        // ABT #1652: first member, so no adviser code runs without it: while this adviser exists,
        // material data is never extrapolated (see MaterialDataExtrapolationBarrier in Settings.h).
        MaterialDataExtrapolationBarrier _materialDataExtrapolationBarrier;
    protected:
        double _maximumEffectiveCurrentDensity;
        std::optional<WireSolidInsulationRequirements> _wireSolidInsulationRequirements;
        std::optional<WireStandard> _commonWireStandard;
        int _maximumNumberParallels;
        // Initialized and reset per advise call: it is read through std::max while
        // filtering, and exposed via get_maximum_area_proportion(); without the
        // initializer the first read is of an indeterminate value.
        double _maximumOuterAreaProportion = 0;
        double _wireToWireDistance = defaults.minimumWireToWireDistance;
        double _borderToWireDistance = defaults.minimumBorderToWireDistance;
        // ABT #5: synthesize fine-strand litz candidates for HF AC designs. Gated
        // by the caller to single-winding inductors — fitting synthesized (bulkier)
        // litz across a tight multi-winding window can overrun the window, and the
        // multi-winding litz-fit problem is out of ABT #5's scope.
        bool _synthesizeLitz = false;
        std::string _log;
        // ABT #1699: wires the strict packing pass refused because the real winder (real winding
        // geometry on) cannot close their section against its crossing stations and own leads.
        // Accumulated until reset_real_winding_packing_diagnosis().
        size_t _realWindingPackingRefusals = 0;
        std::string _firstRealWindingPackingRefusal;
    public:
        void reset_real_winding_packing_diagnosis() {
            _realWindingPackingRefusals = 0;
            _firstRealWindingPackingRefusal.clear();
        }
        size_t get_real_winding_packing_refusals() const { return _realWindingPackingRefusals; }
        const std::string& get_first_real_winding_packing_refusal() const { return _firstRealWindingPackingRefusal; }

        WireAdviser(double maximumEffectiveCurrentDensity, int maximumNumberParallels) {
            _maximumEffectiveCurrentDensity = maximumEffectiveCurrentDensity;
            _maximumNumberParallels = maximumNumberParallels;
        }
        WireAdviser() {
            auto defaults = Defaults();
            _maximumEffectiveCurrentDensity = defaults.maximumEffectiveCurrentDensity;
            _maximumNumberParallels = defaults.maximumNumberParallels;
            // ABT #1110: the preferred standard from Settings; empty keeps every standard.
            _commonWireStandard = Settings::GetInstance().get_preferred_wire_standard();
        }
        virtual ~WireAdviser() = default;

        void set_wire_to_wire_distance(double wireToWireDistance) {
            _wireToWireDistance = wireToWireDistance;
        }
        double get_wire_to_wire_distance() {
            return _wireToWireDistance;
        }

        void set_border_to_wire_distance(double borderToWireDistance) {
            _borderToWireDistance = borderToWireDistance;
        }
        double get_border_to_wire_distance() {
            return _borderToWireDistance;
        }

        void set_synthesize_litz(bool value) {
            _synthesizeLitz = value;
        }
        bool get_synthesize_litz() {
            return _synthesizeLitz;
        }

        void set_maximum_effective_current_density(double maximumEffectiveCurrentDensity) {
            _maximumEffectiveCurrentDensity = maximumEffectiveCurrentDensity;
        }
        double get_maximum_effective_current_density() {
            return _maximumEffectiveCurrentDensity;
        }
        void set_wire_solid_insulation_requirements(WireSolidInsulationRequirements wireSolidInsulationRequirements) {
            _wireSolidInsulationRequirements = wireSolidInsulationRequirements;
        }
        void set_maximum_number_parallels(int maximumNumberParallels) {
            _maximumNumberParallels = maximumNumberParallels;
        }
        double get_maximum_number_parallels() {
            return _maximumNumberParallels;
        }
        double get_maximum_area_proportion() {
            return _maximumOuterAreaProportion;
        }
        void set_common_wire_standard(std::optional<WireStandard> commonWireStandard) {
            _commonWireStandard = commonWireStandard;
        }
        std::optional<WireStandard> get_common_wire_standard() {
            return _commonWireStandard;
        }
        std::vector<std::pair<Winding, double>> get_advised_wire(Winding winding,
                                                                                   Section section,
                                                                                   SignalDescriptor current,
                                                                                   double temperature,
                                                                                   uint8_t numberSections,
                                                                                   size_t maximumNumberResults=1);
        std::vector<std::pair<Winding, double>> get_advised_wire(std::vector<Wire>* wires,
                                                                                   Winding winding,
                                                                                   Section section,
                                                                                   SignalDescriptor current,
                                                                                   double temperature,
                                                                                   uint8_t numberSections,
                                                                                   size_t maximumNumberResults=1);
        // What get_advised_wire computes, without the memo (WireAdviceMemoScope).
        std::vector<std::pair<Winding, double>> compute_advised_wire(std::vector<Wire>* wires,
                                                                     Winding winding,
                                                                     Section section,
                                                                     SignalDescriptor current,
                                                                     double temperature,
                                                                     uint8_t numberSections,
                                                                     size_t maximumNumberResults);
        // The most compact wire of each type, number of insulation layers and parallels within the current density limits, whatever the
        // section's room and the losses: the least room the winding can be wound in, for a coil adviser that found no coil
        // among the wires of least losses. Each of them is its own way to pack: more parallels are thinner, but each one
        // takes its own crossing in every layer and its own leads; insulation layers on the wire spare tape between windings. Most compact first, scored by minus the area
        // its turns take.
        std::vector<std::pair<Winding, double>> get_most_compact_wires(std::vector<Wire>* wires,
                                                                       Winding winding,
                                                                       Section section,
                                                                       SignalDescriptor current,
                                                                       double temperature);
        // ctx-aware variant: applies a per-call library override and the
        // wireType constraint before delegating to the standard pipeline.
        std::vector<std::pair<Winding, double>> get_advised_wire(Winding winding,
                                                                  Section section,
                                                                  SignalDescriptor current,
                                                                  double temperature,
                                                                  uint8_t numberSections,
                                                                  size_t maximumNumberResults,
                                                                  const LibraryContext* ctx,
                                                                  const AdviserConstraints& constraints);

        static std::vector<std::pair<Winding, double>> first_of_each_track_width(std::vector<std::pair<Winding, double>> candidates, size_t* numberTrackWidths = nullptr);
        std::vector<std::pair<Winding, double>> get_advised_planar_wire(Winding winding,
                                                                                          Section section,
                                                                                          SignalDescriptor current,
                                                                                          double temperature,
                                                                                          uint8_t numberLayers,  // the layers the winding's turns spread over
                                                                                          size_t maximumNumberResults);

        std::vector<std::pair<Winding, double>> filter_by_area_no_parallels(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                              Section section);

        std::vector<std::pair<Winding, double>> filter_by_area_with_parallels(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                Section section,
                                                                                                double numberSections,
                                                                                                bool allowNotFit);

        std::vector<std::pair<Winding, double>> filter_by_effective_resistance(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                 SignalDescriptor current,
                                                                                                 double temperature);

        std::vector<std::pair<Winding, double>> filter_by_skin_losses_density(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                SignalDescriptor current,
                                                                                                double temperature);

        std::vector<std::pair<Winding, double>> filter_by_proximity_factor(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                 SignalDescriptor current,
                                                                                                 double temperature);

        /**
         * @brief ABT #3612: scores by the estimated loss in the section (MagneticFilterSectionLosses), at the weight of the
         * three scores it stands for. Wires within wireAdviserLossTolerance of the lowest loss count as equals, and among
         * equals the fewest strands goes first. Cartesian sections; polar ones keep the three scores.
         */
        std::vector<std::pair<Winding, double>> filter_by_section_losses(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                 Section section,
                                                                                                 uint8_t numberSections,
                                                                                                 SignalDescriptor current,
                                                                                                 double temperature);

        /**
         * @brief ABT #1177 (WP8, DFM rule R1): penalise candidates landing on an odd layer count.
         *
         * Only applied when Settings::get_wire_adviser_penalize_odd_layer_count() is true
         * (default off), so the adviser ranking is unchanged unless the caller opts in.
         */
        std::vector<std::pair<Winding, double>> filter_by_layer_parity(std::vector<std::pair<Winding, double>>* unfilteredCoils, Section section);

        std::vector<std::pair<Winding, double>> filter_by_solid_insulation_requirements(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                 WireSolidInsulationRequirements wireSolidInsulationRequirements);

        std::vector<std::pair<Winding, double>> create_dataset(Winding winding,
                                                                                 std::vector<Wire>* wires,
                                                                                 Section section,
                                                                                 SignalDescriptor current,
                                                                                 double temperature);
        std::vector<std::pair<Winding, double>> create_planar_dataset(Winding winding,
                                                                                          Section section,
                                                                                          SignalDescriptor current,
                                                                                          double temperature,
                                                                                          uint8_t numberLayers);
        void expand_wires_dataset_with_parallels(std::vector<Winding>* windings);
        // ABT #1496: gives `to` the lead conductors (and exits) of `from`'s ends, for windings that
        // take another winding's wire (wound-together groups, CMC phases).
        static void copy_lead_conductors(const Winding& from, Winding& to);
        void set_maximum_area_proportion(std::vector<std::pair<Winding, double>>* unfilteredCoils, Section section, uint8_t numberSections);
    
};


} // namespace OpenMagnetics
