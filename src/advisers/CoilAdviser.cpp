#include "processors/CurrentSignConvention.h"
#include "physical_models/MagneticShunt.h"
#include "support/StableSortByIndex.h"
#include "processors/Inputs.h"
#include "advisers/CoilAdviser.h"
#include "advisers/CoreAdviser.h"
#include "advisers/MagneticFilter.h"
#include "processors/ResultsAnalyzer.h"
#include "support/LibraryContext.h"
#include "Models.h"
#include "constructive_models/Insulation.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "physical_models/WindingLossesModelSets.h"
#include <algorithm>
#include <set>
#include <limits> // B18 FIX: for numeric_limits
#include "support/Exceptions.h"
#include "support/Utils.h"
#include "support/RideOverCoreRefusal.h"
#include "support/NumberFormat.h"
#include "support/Logger.h"


namespace {
// Concatenates the per-configuration candidate lists in configuration order (each list is capped
// and ranked by its own WireAdviser call; their scores are never re-sorted together).
std::vector<std::pair<OpenMagnetics::Winding, double>> concatenate_wire_candidates(
        std::vector<std::vector<std::pair<OpenMagnetics::Winding, double>>>& candidatesPerConfiguration) {
    std::vector<std::pair<OpenMagnetics::Winding, double>> concatenated;
    for (auto& configurationCandidates : candidatesPerConfiguration) {
        std::move(configurationCandidates.begin(), configurationCandidates.end(), std::back_inserter(concatenated));
    }
    return concatenated;
}

std::vector<std::map<std::string, double>> wire_configurations(double maximumEffectiveCurrentDensity, double maximumNumberParallels, bool relaxedWireLimits) {
    if (relaxedWireLimits) {
        // The normal search ran for every core: the limits themselves first, then beyond them.
        return {
            {{"maximumEffectiveCurrentDensity", maximumEffectiveCurrentDensity}, {"maximumNumberParallels", maximumNumberParallels}},
            {{"maximumEffectiveCurrentDensity", maximumEffectiveCurrentDensity}, {"maximumNumberParallels", maximumNumberParallels * 2}},
            {{"maximumEffectiveCurrentDensity", maximumEffectiveCurrentDensity * 2}, {"maximumNumberParallels", maximumNumberParallels}},
            {{"maximumEffectiveCurrentDensity", maximumEffectiveCurrentDensity * 2}, {"maximumNumberParallels", maximumNumberParallels * 2}}
        };
    }
    // The normal search asks the wire adviser at the limits only. Asking it again at lower
    // current densities (8, 6 and 4 A/mm2) added no acceptable design on the 36-case Henry corpus
    // when their fitting candidates were appended after these (91 acceptable designs either way),
    // and lost designs when interleaved with these (80 against 87), see the commit message.
    return {
        {{"maximumEffectiveCurrentDensity", maximumEffectiveCurrentDensity}, {"maximumNumberParallels", maximumNumberParallels}}
    };
}

// How many wound coils one pattern collects before keeping the maximumNumberResults with the
// lowest losses (core + ohmic, skin and proximity winding losses). Two: on the 36-case Henry corpus
// it gave 91 acceptable designs against 87 with a pool of one (the first coils that fit).
const size_t kWoundCoilPoolMultiplier = 2;

// The switching frequency of every operating point (first winding), for log lines that must name
// the frequency a loss evaluation failed at.
std::string describe_operating_frequencies(const OpenMagnetics::Inputs& inputs) {
    std::string description = "frequency";
    for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex) {
        const auto& operatingPoint = inputs.get_operating_points()[operatingPointIndex];
        if (operatingPoint.get_excitations_per_winding().empty()) {
            throw OpenMagnetics::InvalidInputException(OpenMagnetics::ErrorCode::MISSING_DATA,
                "The " + OpenMagnetics::describe_operating_point_for_people(operatingPoint, operatingPointIndex) +
                " has no excitations: give each winding a voltage or a current");
        }
        description += (operatingPointIndex == 0 ? " " : ", ") +
                       OpenMagnetics::format_quantity(operatingPoint.get_excitations_per_winding()[0].get_frequency(), "Hz");
    }
    return description;
}

// What MKF's MagneticFilterLosses says of one wound coil, from ONE loss <-> temperature solve per operating point:
// - EVALUATED: its losses (the ranking key) and, in `outputs`, each point's solved losses and hot spot.
// - SATURATES: its core saturates at the temperature its losses heat it to, or one of its points lies past the end
//   of the material's magnetisation curve and above B_sat (ABT #838, #1740, #2052): a verdict on the coil.
// - NO_THERMAL_OPERATING_POINT: a point has no thermal operating point (ABT #1876, #1942): its losses cannot be
//   ranked, and it has no temperature a temperature limit could accept.
// - NOT_EVALUABLE: its losses cannot be evaluated at all (the material's loss fit does not cover the frequency, an
//   invalid result, windings that do not match the excitations). Nothing is invented for it.
// `reason` says why for every kind but EVALUATED. Any other error propagates.
struct WoundCoilLosses {
    enum class Kind { EVALUATED, SATURATES, NO_THERMAL_OPERATING_POINT, NOT_EVALUABLE };
    Kind kind;
    double losses = 0;
    std::string reason;
    bool saturatesOnlyFromHeat = false;  // SATURATES only: its B peak is within B_sat at ambient (Alf, 2026-11-01)
};


namespace {
    // ABT #3668: the winds of one get_advised_coil call, kept by the wind request they answered. The walk asks the same
    // wind of the same coil again and again (the LLC core adviser: 29,169 of 37,777 walk winds repeat a request of the
    // same call). describe_wind_request holds everything a wind reads of the coil and of the Settings, with the core and
    // the inputs held fixed by the call, so two requests with one key wind alike: the coil the first wind left, its
    // verdict and its refusal are handed back. A wind that throws anything but the real winder's refusal is not kept.
    struct KeptWind {
        OpenMagnetics::Coil coil;
        bool fits = false;
        std::optional<std::string> refusal;          // what windCandidate wrote to realWinderRefusal, when it wrote it
        std::optional<OpenMagnetics::WindingRefusalReason> reason;  // the refusal reason it recorded in _lastWindingRefusals, if any
    };
    struct KeptWinds {
        std::map<std::string, KeptWind> byRequest;
        std::vector<std::string> insertionOrder;
    };
    // Past this many requests the oldest is dropped (a coil copy each; the walk revisits its recent requests).
    constexpr size_t keptWindsCapacity = 256;
    thread_local KeptWinds* activeKeptWinds = nullptr;

    // Opens this call's own layer: a nested call keeps its winds apart (its core or inputs may differ).
    class KeptWindsScope {
        public:
            KeptWindsScope() : _previous(activeKeptWinds) { activeKeptWinds = &_winds; }
            ~KeptWindsScope() { activeKeptWinds = _previous; }
            KeptWindsScope(const KeptWindsScope&) = delete;
            KeptWindsScope& operator=(const KeptWindsScope&) = delete;
        private:
            KeptWinds _winds;
            KeptWinds* _previous;
    };
}

// ABT #3691: whether a wound coil's pool rank is screened with NEUTRAL_WINDOW_WANG before its full evaluation. Only where
// the losses would book flat turns in width cells (MARTINEZ on the neutral window), the model whose first evaluation of a
// flat-turn coil costs seconds, and only where NEUTRAL_WINDOW_WANG applies to the core (one rectangular window). Wang books
// the same field without width cells: cheap enough to order the pool, never the number a coil is returned with.
bool screens_pool_with_neutral_window_wang(OpenMagnetics::Magnetic magnetic) {
    using namespace OpenMagnetics;
    auto& settings = Settings::GetInstance();
    const auto setId = resolve_winding_losses_model_set_from_settings(magnetic, settings.get_magnetic_field_include_fringing());
    if (setId != WindingLossesModelSets::MARTINEZ) {
        return false;
    }
    const auto& set = get_winding_losses_model_set(setId);
    const auto fieldModel = resolve_winding_losses_field_model(set, magnetic);
    const auto cellWindings = resolve_flat_cell_windings(magnetic, fieldModel, set.fringingModel, &set, std::nullopt);
    if (!cellWindings || std::none_of(cellWindings->begin(), cellWindings->end(), [](bool cells) { return cells; })) {
        return false;
    }
    const auto scopes = get_applicable_winding_losses_model_sets(magnetic);
    return std::find(scopes.begin(), scopes.end(), WindingLossesModelSets::NEUTRAL_WINDOW_WANG) != scopes.end();
}

WoundCoilLosses evaluate_wound_coil_losses(OpenMagnetics::MagneticFilterLosses& lossesFilter, OpenMagnetics::Mas& woundMas,
                                           std::vector<OpenMagnetics::Outputs>& outputs) {
    using Kind = WoundCoilLosses::Kind;
    try {
        auto [valid, losses] = lossesFilter.evaluate_magnetic(&woundMas.get_mutable_magnetic(), &woundMas.get_mutable_inputs(), &outputs);
        if (valid) {
            return {Kind::EVALUATED, losses, ""};
        }
        if (lossesFilter.get_last_saturation_rejection()) {
            // ABT #3703: the filter's own verdict first. It judges the core where its losses heat it (or on the iterate
            // before a hold, or at ambient), and says when it saturates only from the heat, whose remedy is losses or
            // cooling (Alf, 2026-11-01); the analyzer's finding on the outputs would tell that core to add turns.
            return {Kind::SATURATES, 0, "its core saturates " + lossesFilter.get_last_saturation_rejection().value(),
                    lossesFilter.get_last_saturation_only_from_heat()};
        }
        std::vector<OpenMagnetics::ResultFinding> saturationFindings;
        const auto& operatingPoints = woundMas.get_inputs().get_operating_points();
        for (size_t operatingPointIndex = 0; operatingPointIndex < outputs.size() && operatingPointIndex < operatingPoints.size(); ++operatingPointIndex) {
            if (!outputs[operatingPointIndex].get_core_losses()) {
                continue;
            }
            for (auto& finding : OpenMagnetics::ResultsAnalyzer::analyze_saturation(woundMas.get_magnetic(), operatingPoints[operatingPointIndex],
                                                                                     outputs[operatingPointIndex], operatingPointIndex,
                                                                                     woundMas.get_inputs().get_design_requirements().get_topology())) {
                saturationFindings.push_back(finding);
            }
        }
        if (!saturationFindings.empty()) {
            return {Kind::SATURATES, 0, "its core saturates at the temperature its losses heat it to: " + saturationFindings.front().message};
        }
        return {Kind::NOT_EVALUABLE, 0, "MagneticFilterLosses refused the coil (its windings do not match the operating point's excitations)"};
    }
    catch (const OpenMagnetics::MaterialFrequencyOutOfSpanException& exception) {
        return {Kind::NOT_EVALUABLE, 0, exception.what()};
    }
    catch (const OpenMagnetics::NoThermalOperatingPointException& exception) {
        // Whatever its code (a network that does not converge, a winding that runs away, a curve that cannot carry
        // the flux at the temperature its losses reach), this coil's losses cannot be ranked; the other coils still can.
        return {Kind::NO_THERMAL_OPERATING_POINT, 0, exception.what()};
    }
    catch (const OpenMagnetics::CalculationException& exception) {
        if (exception.code() == OpenMagnetics::ErrorCode::CALCULATION_CORE_SATURATES) {
            // ABT #2052: the flux density of one of its points lies past the end of the material's magnetisation
            // curve and above B_sat (a SaturationException from the magnetizing model, e.g. more volt-seconds than
            // the core carries): a verdict on this coil, which is rejected, not on the advise.
            return {Kind::SATURATES, 0, std::string("its core saturates: ") + exception.what()};
        }
        if (exception.code() != OpenMagnetics::ErrorCode::CALCULATION_INVALID_RESULT &&
            exception.code() != OpenMagnetics::ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN) {
            throw;
        }
        return {Kind::NOT_EVALUABLE, 0, exception.what()};
    }
}

// Alf, 2026-11-04 (ABT #2226): losses decide the order of the coils the adviser returns. The coils are put in the
// order of their losses as MKF's MagneticFilterLosses evaluates them on the wound coil (evaluate_wound_coil_losses,
// the evaluation the per-pattern loss ranking and the temperature gate make; inside the adviser's loss-solve memo a
// coil already ranked on its planned wind is answered from it). The cross-pattern score (effective resistance,
// current density, MMF) only breaks a tie in losses. Coils whose losses cannot be evaluated (NOT_EVALUABLE,
// NO_THERMAL_OPERATING_POINT, SATURATES) follow the ranked ones, in score order, and the log says why. Before this
// the score alone ordered them, and ranked a 2.66 W coil (133 C hot spot) above a 1.60 W one (75 C).
void order_coils_by_losses(std::vector<std::pair<OpenMagnetics::Mas, double>>& scoredMases) {
    OpenMagnetics::MagneticFilterLosses lossesFilter;
    std::vector<WoundCoilLosses> lossesPerCoil;
    lossesPerCoil.reserve(scoredMases.size());
    for (auto& [scoredMas, scoring] : scoredMases) {
        // Evaluated on a copy: the coil returned is the coil as it was wound and scored.
        auto evaluatedMas = scoredMas;
        std::vector<OpenMagnetics::Outputs> lossesOutputs;
        auto evaluation = evaluate_wound_coil_losses(lossesFilter, evaluatedMas, lossesOutputs);
        if (evaluation.kind != WoundCoilLosses::Kind::EVALUATED) {
            OpenMagnetics::logEntry("Wound coil '" + scoredMas.get_mutable_magnetic().get_reference() +
                                    "' is placed after the coils ranked by losses: its losses could not be evaluated: " +
                                    evaluation.reason, "CoilAdviser", 2);
        }
        lossesPerCoil.push_back(evaluation);
    }
    std::vector<size_t> order(scoredMases.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::stable_sort(order.begin(), order.end(), [&](size_t left, size_t right) {
        const bool leftRanked = lossesPerCoil[left].kind == WoundCoilLosses::Kind::EVALUATED;
        const bool rightRanked = lossesPerCoil[right].kind == WoundCoilLosses::Kind::EVALUATED;
        if (leftRanked != rightRanked) {
            return leftRanked;
        }
        if (leftRanked && lossesPerCoil[left].losses != lossesPerCoil[right].losses) {
            return lossesPerCoil[left].losses < lossesPerCoil[right].losses;
        }
        return scoredMases[left].second > scoredMases[right].second;
    });
    std::vector<std::pair<OpenMagnetics::Mas, double>> ordered;
    ordered.reserve(scoredMases.size());
    for (auto index : order) {
        ordered.push_back(std::move(scoredMases[index]));
    }
    scoredMases = std::move(ordered);
}
}  // namespace

namespace OpenMagnetics {

    /**
     * @brief Calculate winding window proportion for each winding.
     *
     * Uses equal proportions for all windings. This is robust for all transformer
     * topologies (Flyback, Forward, Push-Pull, etc.) where V*I relationships are
     * complex and don't map directly to window allocation.
     * 
     * Equal proportions let the winding algorithm handle fitting with parallels/layers,
     * and the scoring system will rank designs by actual performance metrics.
     *
     * Future enhancement: Could weight by I_rms × N_turns for copper area optimization,
     * but this requires careful handling of edge cases and may not improve results
     * given the downstream scoring filters.
     */
    /**
     * @brief Calculate winding window proportion for each winding.
     *
     * For transformers, power flows through all windings (P = V × I ≈ constant).
     * Since turns ratio N ∝ V and current I ∝ 1/V, the copper volume 
     * (I × N × cross_section) is approximately equal for all windings.
     *
     * Therefore, equal proportions is the correct approach for most transformer
     * topologies. The winding algorithm handles the actual fitting with different
     * wire gauges and parallel counts.
     *
     * Note: For inductors (single winding), returns {1.0}.
     */
    std::vector<double> calculate_winding_window_proportion_per_winding(Inputs& inputs) {
        size_t numWindings = inputs.get_operating_points()[0].get_excitations_per_winding().size();
        
        // Equal proportions - correct for transformers where P_in ≈ P_out
        // and copper volume I×N is similar for all windings
        return std::vector<double>(numWindings, 1.0 / numWindings);
    }

    // Wound-together aware variant: members of the same wound_with group share
    // a single section's slice instead of each consuming a full slice. Without
    // this, e.g. an AHB center-tapped secondary (3 windings, group {sec_a,
    // sec_b}) makes the primary share 33% and secondary share 66% post-
    // virtualization, so the primary can't fit. With grouping the primary
    // gets 50% and the secondary group gets 50% (split 25/25 between halves
    // pre-virtualization, summed to 50% post-virtualization).
    std::vector<double> calculate_winding_window_proportion_per_winding(Inputs& inputs, const Coil& coil) {
        const auto& windings = coil.get_functional_description();
        size_t numWindings = windings.size();
        if (numWindings == 0) {
            return calculate_winding_window_proportion_per_winding(inputs);
        }

        // Build group-representative map: each winding maps to the lowest-
        // index winding in its wound_with group (or itself if ungrouped).
        std::vector<size_t> groupRep(numWindings);
        for (size_t i = 0; i < numWindings; ++i) groupRep[i] = i;
        for (size_t i = 0; i < numWindings; ++i) {
            const auto& wwOpt = windings[i].get_wound_with();
            if (!wwOpt || wwOpt->empty()) continue;
            size_t minIdx = i;
            for (const auto& partnerName : wwOpt.value()) {
                for (size_t j = 0; j < numWindings; ++j) {
                    if (windings[j].get_name() == partnerName && j < minIdx) {
                        minIdx = j;
                    }
                }
            }
            groupRep[i] = minIdx;
        }

        std::set<size_t> uniqueGroups(groupRep.begin(), groupRep.end());
        size_t numGroups = uniqueGroups.size();
        if (numGroups == 0) numGroups = numWindings;
        double perGroupShare = 1.0 / static_cast<double>(numGroups);

        std::map<size_t, size_t> membersPerGroup;
        for (size_t i = 0; i < numWindings; ++i) membersPerGroup[groupRep[i]]++;

        std::vector<double> proportions(numWindings);
        for (size_t i = 0; i < numWindings; ++i) {
            proportions[i] = perGroupShare / static_cast<double>(membersPerGroup[groupRep[i]]);
        }
        return proportions;
    }

    // ABT #415: the proportions above are fixed shares of the window, decided before any wire is
    // known. But sections partition a FIXED window, so their widths are COUPLED: whatever width one
    // winding's section takes, the others cannot have. The adviser then picks wires per winding and
    // walks combinations one winding at a time, so a section sized for the share rather than for
    // the wire can receive a wire it cannot pack — measured on the Random_7 fixture, winding 2's
    // section came out 1.903 wire-diameters wide (one turn per layer, 47% of every row wasted)
    // where the successful attempts had it at 2.05 (two turns per layer, by construction). Every
    // layer then over-subscribes, are_sections_and_layers_fitting rejects the design, and the
    // adviser reports nothing but "Managed to wind 0 coils".
    //
    // So give each section the share its own wire actually needs — PLUS the connection-lead room
    // its winding will demand. Exact-fit shares alone were measured (ticket attempt 2) to push
    // exactly-full layers to fill 1.206 the moment the real-winding machinery charged the leads,
    // so the share reserves for them up front, from the same route model the coil implements
    // (ABT #492): a terminal lead takes one edge-row slot per parallel per end, a U-ordered
    // winding's inter-section continuations take one more row each, and Z inter-section returns
    // ride the core's front/back (YZ) face as FRONT_YZ dragbacks — no in-window cost. Modeled as
    // extra wire footprints on top of the turns. Falls back to the equal-share proportions
    // whenever wire geometry is unavailable.
    static std::vector<double> calculate_winding_window_proportion_per_wire_combination(
            std::vector<Winding> windings, const std::vector<double>& equalShareProportions,
            OpenMagnetics::Coil& coil, const std::vector<size_t>& pattern, size_t repetitions) {
        size_t numberWindings = windings.size();
        if (numberWindings == 0 || equalShareProportions.size() != numberWindings) {
            return equalShareProportions;
        }
        // Multi-window designs (e.g. the lateral-placement pass, where the secondary is wound on
        // its own lateral-leg window) do NOT partition one window between the windings, so
        // window-share proportioning is meaningless there — keep the given shares.
        for (size_t i = 0; i < numberWindings; ++i) {
            if (windings[i].get_winding_window() && windings[i].get_winding_window().value() != 0) {
                return equalShareProportions;
            }
        }

        // Pre-wind there are no sections yet, so the winding order comes straight from the bobbin's
        // winding window (the same fallback chain Coil::get_winding_order applies), defaulting Z.
        WindingOrder windingOrder = WindingOrder::Z;
        {
            auto bobbin = coil.resolve_bobbin();
            if (bobbin.get_processed_description()) {
                auto windingWindows = bobbin.get_processed_description()->get_winding_windows();
                if (!windingWindows.empty() && windingWindows[0].get_winding_order()) {
                    windingOrder = windingWindows[0].get_winding_order().value();
                }
            }
        }

        // Same wound_with grouping as the equal-share version: members of a group share one
        // section's slice rather than each consuming a full one.
        std::vector<size_t> groupRepresentative(numberWindings);
        for (size_t i = 0; i < numberWindings; ++i) groupRepresentative[i] = i;
        for (size_t i = 0; i < numberWindings; ++i) {
            const auto& woundWith = windings[i].get_wound_with();
            if (!woundWith || woundWith->empty()) continue;
            size_t lowestIndex = i;
            for (const auto& partnerName : woundWith.value()) {
                for (size_t j = 0; j < numberWindings; ++j) {
                    if (windings[j].get_name() == partnerName && j < lowestIndex) {
                        lowestIndex = j;
                    }
                }
            }
            groupRepresentative[i] = lowestIndex;
        }
        std::map<size_t, size_t> membersPerGroup;
        for (size_t i = 0; i < numberWindings; ++i) membersPerGroup[groupRepresentative[i]]++;

        std::map<size_t, double> areaNeededPerGroup;
        double totalAreaNeeded = 0;
        for (size_t i = 0; i < numberWindings; ++i) {
            auto wire = windings[i].resolve_wire();
            double wireWidth = wire.get_maximum_outer_width();
            double wireHeight = wire.get_maximum_outer_height();
            if (!(wireWidth > 0) || !(wireHeight > 0)) {
                return equalShareProportions;  // no geometry to proportion by
            }
            double numberParallels = double(windings[i].get_number_parallels());
            // Sections this winding gets under the pattern: its occurrences x repetitions.
            double sectionsOfWinding = 0;
            for (size_t patternIndex : pattern) {
                if (patternIndex == i) {
                    sectionsOfWinding += 1;
                }
            }
            sectionsOfWinding *= double(repetitions);
            // Connection-lead reservation (see the function comment): entrance + exit edge rows per
            // parallel, plus one row per U inter-section continuation per parallel. Z returns are
            // FRONT_YZ dragbacks and cost nothing in-window. GATED on the real-winding setting:
            // with it OFF the winder charges no lead room at all (apply_connection_reserved_space
            // only runs under the setting), so reserving for it would only skew the shares — on a
            // 226-parallel single-turn winding the 2-rows-per-parallel reservation tripled that
            // winding's share and regressed a previously-passing design (Random_14).
            double leadSlots = 0;
            if (Settings::GetInstance().get_coil_use_real_winding_geometry()) {
                leadSlots = numberParallels * 2.0;
                if (windingOrder == WindingOrder::U && sectionsOfWinding > 1) {
                    leadSlots += numberParallels * (sectionsOfWinding - 1);
                }
            }
            double areaNeeded = (double(windings[i].get_number_turns()) * numberParallels + leadSlots)
                                * wireWidth * wireHeight;
            areaNeededPerGroup[groupRepresentative[i]] += areaNeeded;
            totalAreaNeeded += areaNeeded;
        }
        if (!(totalAreaNeeded > 0)) {
            return equalShareProportions;
        }

        std::vector<double> proportions(numberWindings);
        for (size_t i = 0; i < numberWindings; ++i) {
            double groupShare = areaNeededPerGroup[groupRepresentative[i]] / totalAreaNeeded;
            proportions[i] = groupShare / double(membersPerGroup[groupRepresentative[i]]);
        }
        return proportions;
    }

    // ABT #415, whole-turn quantisation guard: a necessary (not sufficient) packability check on
    // the proportioned sections, run BEFORE the wind so certifiably-impossible wire combinations do
    // not burn a full wind() attempt. It deliberately over-estimates the room (gross window shares,
    // no insulation, no margins), so a rejection here guarantees the winder would have rejected the
    // combination too — floor(width / wire) whole turns per layer, whole layers into the section,
    // exactly the arithmetic wind_by_layers applies (Coil.cpp, layer sizing) including the axis
    // swap between OVERLAPPING and CONTIGUOUS layers.
    static bool combination_is_packable(const std::vector<Winding>& windings,
                                        const std::vector<double>& proportions,
                                        OpenMagnetics::Coil& coil,
                                        const std::vector<size_t>& pattern, size_t repetitions) {
        // Multi-window designs: this check models ONE window partitioned by the proportions, which
        // is not how e.g. the lateral-placement pass lays windings out — let the winder decide.
        for (const auto& winding : windings) {
            if (winding.get_winding_window() && winding.get_winding_window().value() != 0) {
                return true;
            }
        }
        auto bobbin = coil.resolve_bobbin();
        if (!bobbin.get_processed_description()) {
            return true;  // no window geometry to check against; let the winder decide
        }
        auto windingWindows = bobbin.get_processed_description()->get_winding_windows();
        if (windingWindows.empty() || !windingWindows[0].get_width() || !windingWindows[0].get_height()) {
            return true;  // toroidal / unprocessed windows: the winder is the judge
        }
        double windowWidth = windingWindows[0].get_width().value();
        double windowHeight = windingWindows[0].get_height().value();
        bool sectionsStackAlongWidth = (coil.get_winding_orientation() == WindingOrientation::OVERLAPPING);
        bool layersStackAlongWidth = (coil.get_layers_orientation() == WindingOrientation::OVERLAPPING);
        for (size_t i = 0; i < windings.size(); ++i) {
            auto wire = const_cast<Winding&>(windings[i]).resolve_wire();
            double wireWidth = wire.get_maximum_outer_width();
            double wireHeight = wire.get_maximum_outer_height();
            if (!(wireWidth > 0) || !(wireHeight > 0)) {
                continue;
            }
            double sectionsOfWinding = 0;
            for (size_t patternIndex : pattern) {
                if (patternIndex == i) {
                    sectionsOfWinding += 1;
                }
            }
            sectionsOfWinding *= double(repetitions);
            if (sectionsOfWinding < 1) {
                continue;
            }
            // Gross section box: the winding's proportion of the sections axis, full window on the
            // other axis, split across its sections.
            double sectionWidth = sectionsStackAlongWidth ? windowWidth * proportions[i] / sectionsOfWinding : windowWidth;
            double sectionHeight = sectionsStackAlongWidth ? windowHeight : windowHeight * proportions[i] / sectionsOfWinding;
            double turnAxisExtent = layersStackAlongWidth ? sectionHeight : sectionWidth;
            double layerAxisExtent = layersStackAlongWidth ? sectionWidth : sectionHeight;
            double wireTurnPitch = layersStackAlongWidth ? wireHeight : wireWidth;
            double wireLayerPitch = layersStackAlongWidth ? wireWidth : wireHeight;
            double physicalTurnsPerSection = std::ceil(double(windings[i].get_number_turns())
                                                       * double(windings[i].get_number_parallels())
                                                       / sectionsOfWinding);
            double turnsPerLayer = std::floor(turnAxisExtent / wireTurnPitch + 1e-9);
            if (turnsPerLayer < 1) {
                return false;  // the section cannot hold even one turn per layer
            }
            double layersNeeded = std::ceil(physicalTurnsPerSection / turnsPerLayer - 1e-9);
            if (layersNeeded * wireLayerPitch > layerAxisExtent + 1e-9) {
                return false;  // whole layers do not stack into the section
            }
        }
        return true;
    }

    void CoilAdviser::load_filter_flow(std::vector<MagneticFilterOperation> flow, std::optional<Inputs> inputs) {
        _filters.clear();
        _loadedFilterFlow = flow;
        for (const auto& filterConfiguration : flow) {
            MagneticFilters filterEnum = filterConfiguration.get_filter();
            _filters[filterEnum] = MagneticFilter::factory(filterEnum, inputs);
        }
    }

    std::vector<std::pair<Mas, double>> CoilAdviser::score_magnetics(std::vector<Mas> masMagnetics, std::vector<MagneticFilterOperation> filterFlow, std::vector<std::pair<Mas, double>>* invalidMagneticsWithScoring) {
        // ABT #1619: every filter is evaluated first, and only then normalised, separately over the
        // valid and the rejected designs. Normalising one list holding both let a rejected design's
        // score (an unpriced design's COST of 0, say) set the scale every valid design was ranked on.
        std::vector<bool> masValidFlags(masMagnetics.size(), true);
        std::vector<std::vector<double>> scoringsPerFilter;
        for (const auto& filterConfiguration : filterFlow) {
            MagneticFilters filterEnum = filterConfiguration.get_filter();
            std::vector<double> scorings;
            for (size_t masIndex = 0; masIndex < masMagnetics.size(); ++masIndex) {
                auto [valid, scoring] = _filters[filterEnum]->evaluate_magnetic(&masMagnetics[masIndex].get_mutable_magnetic(), &masMagnetics[masIndex].get_mutable_inputs());
                if (!valid) {
                    masValidFlags[masIndex] = false;
                }
                scorings.push_back(scoring);
                add_scoring(masMagnetics[masIndex].get_mutable_magnetic().get_reference(), filterEnum, scoring);
            }
            scoringsPerFilter.push_back(scorings);
        }

        auto scoreGroup = [&](bool validGroup) {
            std::vector<std::pair<Mas, double>> group;
            std::vector<size_t> indexes;
            for (size_t masIndex = 0; masIndex < masMagnetics.size(); ++masIndex) {
                if (masValidFlags[masIndex] == validGroup) {
                    group.push_back({masMagnetics[masIndex], 0.0});
                    indexes.push_back(masIndex);
                }
            }
            if (group.empty()) {
                return group;
            }
            for (size_t filterIndex = 0; filterIndex < filterFlow.size(); ++filterIndex) {
                std::vector<double> scorings;
                for (auto masIndex : indexes) {
                    scorings.push_back(scoringsPerFilter[filterIndex][masIndex]);
                }
                normalize_scoring(&group, scorings, filterFlow[filterIndex]);
            }
            return group;
        };

        auto validMasMagneticsWithScoring = scoreGroup(true);
        size_t invalidCount = masMagnetics.size() - validMasMagneticsWithScoring.size();
        if (invalidCount > 0 && invalidMagneticsWithScoring != nullptr) {
            auto invalidGroup = scoreGroup(false);
            invalidMagneticsWithScoring->insert(invalidMagneticsWithScoring->end(), invalidGroup.begin(), invalidGroup.end());
        }
        if (invalidCount > 0) {
            logEntry("Filtered out " + std::to_string(invalidCount) + " invalid designs out of " + std::to_string(masMagnetics.size()), "CoilAdviser", 2);
        }
        return validMasMagneticsWithScoring;
    }

    void CoilAdviser::add_magnetic_shunts_for_leakage_target(std::vector<Mas>& candidates) {
        auto materialName = settings.get_coil_adviser_magnetic_shunt_material();
        auto innerGap = settings.get_coil_adviser_magnetic_shunt_gap_to_inner_column();
        auto outerGap = settings.get_coil_adviser_magnetic_shunt_gap_to_outer_column();
        if (materialName.empty() || !innerGap || !outerGap) {
            throw InvalidInputException("CoilAdviser shunt sizing is on but the shunt material or its gaps to the columns are not set");
        }
        auto material = find_core_material_by_name(materialName);
        for (auto& candidate : candidates) {
            auto requirements = candidate.get_inputs().get_design_requirements().get_leakage_inductance();
            if (!requirements || requirements->empty()) {
                continue;
            }
            if (candidate.get_inputs().get_operating_points().empty()) {
                throw InvalidInputException("CoilAdviser shunt sizing needs an operating point");
            }
            auto excitation = candidate.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0];
            if (!excitation.get_current() || !excitation.get_current()->get_processed() || !excitation.get_current()->get_processed()->get_peak()) {
                throw InvalidInputException("CoilAdviser shunt sizing needs the processed primary current peak");
            }
            double currentPeak = excitation.get_current()->get_processed()->get_peak().value();
            double target = resolve_dimensional_values(requirements.value()[0]);
            try {
                auto sheets = MagneticShuntModel::size_shunt_for_leakage(candidate.get_magnetic(), target, material, innerGap.value(), outerGap.value(),
                                                                         currentPeak, excitation.get_frequency(), 0, 1);
                candidate.get_mutable_magnetic().set_shunts(sheets);
            }
            catch (const InvalidInputException& e) {
                // This candidate cannot hold a sheet that meets the target (no axial interface, target
                // out of reach, or saturation). It stays unshunted and is judged as it is.
                logEntry(std::string("Shunt sizing skipped for a candidate: ") + e.what(), "CoilAdviser", 2);
            }
        }
    }

    void CoilAdviser::limit_wire_insulation_requirements_for_margin(std::vector<WireSolidInsulationRequirements>& solidInsulationRequirementsForWires) {
        for (auto& requirements : solidInsulationRequirementsForWires) {
            requirements.set_maximum_number_layers(1);
            requirements.set_maximum_grade(3);
        }
    }

    std::vector<Wire> CoilAdviser::get_catalogue_wires(){
        // Inside a LibraryContext scope the (possibly empty) wireDatabase IS
        // the inventory — lazily reloading the full public catalog here would
        // silently un-restrict 'only my inventory' wire advising (same defect
        // class as the gated load_cores() in CoreAdviser).
        if (wireDatabase.empty() && !LibraryContext::Scope::anyActive()) {
            load_wires();
        }
        std::vector<Wire> wires;
        // The common-wire-standard default (NEMA MW 1000 C) is a PREFERENCE:
        // against a small catalog (e.g. a LibraryContext inventory of IEC
        // 60317 wires) it must not empty the pool. Try the preferred standard
        // first; if nothing survives, retry accepting every standard, loudly.
        for (int standardPass = 0; standardPass < 2 && wires.empty(); ++standardPass) {
            bool enforceStandard = (standardPass == 0);
            if (!enforceStandard && _commonWireStandard) {
                logEntry("No wires matching the preferred wire standard in the current catalog; "
                         "accepting every standard instead.", "CoilAdviser", 1);
            }
            for (const auto& [key, wire] : wireDatabase) {
                // ABT #164: honour a per-call wireType constraint locally instead of
                // MagneticAdviser swapping the shared wireDatabase. Empty
                // _wireConstraints.wireType => accepts every type.
                if (!acceptsWireType(_wireConstraints.wireType, wire.get_type())) {
                    continue;
                }
                if ((settings.get_wire_adviser_include_planar() || wire.get_type() != WireType::PLANAR) &&
                    (settings.get_wire_adviser_include_foil() || wire.get_type() != WireType::FOIL) &&
                    (settings.get_wire_adviser_include_rectangular() || wire.get_type() != WireType::RECTANGULAR) &&
                    (settings.get_wire_adviser_include_litz() || wire.get_type() != WireType::LITZ) &&
                    (settings.get_wire_adviser_include_round() || wire.get_type() != WireType::ROUND)) {

                    // An INSULATED wire (triple / fully insulated) is not an alternative to an enamelled
                    // magnet wire of another standard: it is how a winding carries its own insulation, and
                    // the catalogue's are all NEMA MW 1000 C. Filtering them by the preferred standard
                    // (IEC 60317 for every metric user) removed that option entirely: every design that
                    // needs insulated wire fell back to margin tape, a small bobbin could not take it, and
                    // the Magnetic Adviser searched for minutes to return only INVALID designs.
                    Wire candidate = wire;
                    const auto coating = candidate.resolve_coating();
                    const bool insulated = coating && coating->get_type() &&
                                           coating->get_type().value() == InsulationWireCoatingType::INSULATED;
                    if (!enforceStandard || !_commonWireStandard || !wire.get_standard() || insulated) {
                        wires.push_back(wire);
                    }
                    else if (wire.get_standard().value() == _commonWireStandard){
                        wires.push_back(wire);
                    }
                }
            }
        }
        return wires;
    }

    std::vector<Mas> CoilAdviser::get_advised_coil(Mas mas, size_t maximumNumberResults){
        logEntry("Starting Coil Adviser without wires", "CoilAdviser", 3);
        auto wires = get_catalogue_wires();
        return get_advised_coil(&wires, mas, maximumNumberResults);
    }

    bool CoilAdviser::can_wind_a_coil(std::vector<Wire>* wires, const Mas& mas) {
        struct OnlyVerdictGuard {
            bool& flag;
            explicit OnlyVerdictGuard(bool& f) : flag(f) { flag = true; }
            ~OnlyVerdictGuard() { flag = false; }
        } onlyVerdictGuard(_onlyVerdict);
        return !get_advised_coil(wires, mas, 1).empty();
    }

    std::vector<Mas> CoilAdviser::get_advised_coil(std::vector<Wire>* wires, Mas mas, size_t maximumNumberResults){
        logEntry("Starting Coil Adviser", "CoilAdviser", 3);
        // Exact repeats of a loss solve (the per-pattern loss ranking, then the temperature gate, ABT #1394, on the
        // same wound coil) are answered from this call's memo. ABT #3536: it is this call's own layer even under a
        // caller's scope, so the solves of the candidates it does not return are freed when it returns; the core
        // adviser's coil stage check calls it on every core it keeps, and the run kept every wound candidate's solve.
        LossSolveMemoScope lossSolveMemoScope(LossSolveMemoScope::Layer{});
        // ABT #3668: this call's winds, kept by their request (KeptWinds).
        KeptWindsScope keptWindsScope;
        // ABT #3036: under a caller's WireAdviceMemoScope (the core adviser's coil stage check), the wire adviser's
        // answers on this catalogue are kept for the next cores. ABT #3536: alone they are kept for this call, whose
        // patterns, insulation combinations and retry ask the same of the same sections again and again.
        WireAdviceMemoScope wireAdviceMemo;
        WireAdviceMemoScope wireAdviceMemoScope(wires);
        // ABT #415: fresh diagnosis per call; composed into _lastNoResultsReason on an empty return.
        _lastWindingRefusals.clear();
        _refusedPlannedWinds.clear();
        _unrankableCoils.clear();
        _rankedCoilLosses.clear();
        _retryBeyondWireLimitsDeferred = false;
        auto reset_diagnosis = [&]() {
            _diagnosisWireCandidates = 0;
            _diagnosisWindAttempts = 0;
            _diagnosisGuardSkips = 0;
            _diagnosisNoWiresSurvived = false;
            _diagnosisNoWiresDetail.clear();
            _diagnosisBestOverfill = std::numeric_limits<double>::max();
            _diagnosisBestFailure.clear();
            _diagnosisRealWindingRefusals = 0;
            _diagnosisRealWindingRefusal.clear();
            _diagnosisInsulationOutsideWindow = 0;
            _diagnosisInsulationOutsideWindowReason.clear();
            _diagnosisTemperatureRejections = 0;
            _diagnosisTemperatureRejection.clear();
            _diagnosisSaturationRejections = 0;
            _diagnosisSaturationRejection.clear();
            _temperatureRejections.clear();
            _woundCoilRejections.clear();
            _insulationClassRejections.clear();
        };
        reset_diagnosis();
        _wireAdviser.reset_real_winding_packing_diagnosis();
        _lastNoResultsReason = std::nullopt;
        auto core = mas.get_magnetic().get_core();
        auto coreType = core.get_functional_description().get_type();

        auto inputs = mas.get_mutable_inputs();
        // ABT #1718: the loss ranking integrates the primary voltage of every wound candidate;
        // an unbalanced voltage is rejected once, here, before anything is wound.
        {
            const auto& coil = mas.get_magnetic().get_coil();
            std::optional<std::string> primaryWindingName = std::nullopt;
            if (!coil.get_functional_description().empty()) {
                primaryWindingName = coil.get_functional_description()[0].get_name();
            }
            Inputs::check_adviser_inputs_volt_second_balance(inputs, coil.get_isolation_sides(), primaryWindingName,
                                                             core.get_shape_family(), coreType);
            CurrentSignConvention::check_adviser_inputs(inputs, coil);  // ABT #3527
        }
        load_filter_flow(_defaultCustomMagneticFilterFlow, inputs);
        auto patterns = Coil::get_patterns(inputs, coreType);
        auto repetitions = Coil::get_repetitions(inputs, coreType);
        mas.set_inputs(inputs);

        // ── CMC winding policy ──────────────────────────────────────────
        // Common-mode chokes (sub_application == COMMON_MODE_NOISE_FILTERING)
        // follow a different topology from generic coupled inductors:
        //   · one contiguous section per winding (each phase lives on its
        //     own angular sector of the toroid), NOT interleaved / bifilar;
        //   · sections spread across the toroid arc for equal proportions;
        //   · turns centered within each section (compact bundle mid-sector);
        //   · matching wire and parallels across every winding.
        // The existing Coil::get_repetitions returns {2, 1} for CMCs today
        // for legacy balun-style designs; override here so the EMI-filter
        // layout wins. The wire + parallel mirror happens per-combination
        // inside the winding loop below — see "CMC: mirror winding[0]" note.
        //
        // TODO: creepage-driven inter-section margin — needs either a public
        // Coil::set_section_margins setter or a CMC-aware branch in
        // InsulationCoordinator; deferred to avoid modifying Coil.cpp here.
        // The declared role: the topology or the subApplication.
        const auto declaredRole = declared_magnetic_role(inputs);
        const bool isCmc = declaredRole && declaredRole->role == MagneticRole::COMMON_MODE_CHOKE;
        // Multi-winding DMCs are detected by topology=DIFFERENTIAL_MODE_CHOKE
        // plus an operating point with ≥2 windings (configuration is implied
        // by winding count: 2 = SINGLE_PHASE_BALANCED, 3 = THREE_PHASE,
        // 4 = THREE_PHASE_WITH_NEUTRAL). Single-winding DMC takes the regular
        // inductor path. DMC has no toroidal-only constraint — applies on any
        // core type.
        size_t numWindingsForDmcCheck = 0;
        if (!inputs.get_operating_points().empty()) {
            numWindingsForDmcCheck = inputs.get_operating_points()[0].get_excitations_per_winding().size();
        }
        const bool isDmcMultiWinding =
            declaredRole && declaredRole->role == MagneticRole::DIFFERENTIAL_MODE_CHOKE
            && numWindingsForDmcCheck >= 2;
        if (isCmc && coreType == CoreType::TOROIDAL) {
            repetitions = {1};
            mas.get_mutable_magnetic().get_mutable_coil()
                .set_winding_orientation(WindingOrientation::CONTIGUOUS);
            mas.get_mutable_magnetic().get_mutable_coil()
                .set_section_alignment(CoilAlignment::SPREAD);
            mas.get_mutable_magnetic().get_mutable_coil()
                .set_turns_alignment(CoilAlignment::CENTERED);
            logEntry("CMC detected: forcing {1} repetitions, sections CONTIGUOUS + SPREAD, turns CENTERED", "CoilAdviser", 3);
        }
        if (isDmcMultiWinding) {
            // Same EMI-filter winding policy as CMC: one section per phase,
            // no bifilar interleave. Orientation depends on core type:
            //   · TOROIDAL: CONTIGUOUS sectors around the arc, SPREAD.
            //   · concentric (E/PQ etc.): OVERLAPPING is the natural layout.
            // We keep the orientation choice to the existing per-core-type
            // logic in get_advised_coil_for_pattern; here we only force
            // the {1} repetition (no bifilar) since multi-winding DMC
            // sections must stay separate per phase.
            repetitions = {1};
            if (coreType == CoreType::TOROIDAL) {
                mas.get_mutable_magnetic().get_mutable_coil()
                    .set_winding_orientation(WindingOrientation::CONTIGUOUS);
                mas.get_mutable_magnetic().get_mutable_coil()
                    .set_section_alignment(CoilAlignment::SPREAD);
                mas.get_mutable_magnetic().get_mutable_coil()
                    .set_turns_alignment(CoilAlignment::CENTERED);
            }
            logEntry("Multi-winding DMC detected: forcing {1} repetitions (no bifilar)", "CoilAdviser", 3);
        }

        
        size_t maximumNumberResultsPerPattern = std::max(2.0, ceil(static_cast<double>(maximumNumberResults) / (patterns.size() * repetitions.size())));
        logEntry("Trying " + std::to_string(repetitions.size()) + " repetitions and " + std::to_string(patterns.size()) + " patterns", "CoilAdviser", 3);

        // Size of the pool the coils returned are chosen from: 3x the caller's request, so the ranking has some headroom.
        const size_t coilPoolSize = std::max<size_t>(maximumNumberResults * 3, 3);

        std::vector<Mas> masesWithCoil;
        // ABT #3703 (Alf, 2026-12-22): every combination of repetition, pattern and insulation is wound before the pool is
        // ranked. The walk used to stop once the pool was full, which for few coils asked for was after the first
        // combinations, so the coil returned depended on the number asked for. The pool is shared among the combinations
        // instead: each gives resultsPerCombination coils.
        size_t numberCombinations = 0;
        for (auto repetition : repetitions) {
            for (auto pattern : patterns) {
                std::tie(pattern, repetition) = mas.get_mutable_magnetic().get_mutable_coil().check_pattern_and_repetitions_integrity(pattern, repetition);
                numberCombinations += mas.get_mutable_inputs().get_wiring_technology() == WiringTechnology::WOUND
                    ? InsulationCoordinator::get_solid_insulation_requirements_for_wires(mas.get_mutable_inputs(), pattern, repetition).size()
                    : 1;
            }
        }
        size_t resultsPerCombination = maximumNumberResultsPerPattern;
        bool combinationFilled = false;  // some combination gave all it was asked for, so it can hold more
        if (numberCombinations > 0) {
            resultsPerCombination = std::min(maximumNumberResultsPerPattern, (coilPoolSize + numberCombinations - 1) / numberCombinations);
        }
        // The next combination to wind. Coils to return come from all of them; for a verdict (can_wind_a_coil) the walk stops
        // at each combination that gives coils, and goes on from there only when none of them passes.
        size_t nextCombination = 0;
        auto advise_all_patterns = [&]() {
        if (nextCombination == 0) {
            combinationFilled = false;
        }
        size_t combination = 0;
        auto stop_at_coils = [&]() {
            if (!_onlyVerdict || masesWithCoil.empty()) {
                return false;
            }
            nextCombination = combination;
            return true;
        };
        for (auto repetition : repetitions) {
            // A pattern's integrity check can change the repetition, and that change carries to the next patterns.
            for (size_t patternIndex = 0; patternIndex < patterns.size(); ++patternIndex) {
                auto pattern = patterns[patternIndex];
                auto aux = mas.get_mutable_magnetic().get_mutable_coil().check_pattern_and_repetitions_integrity(pattern, repetition);
                pattern = aux.first;
                repetition = aux.second;
                if (mas.get_mutable_inputs().get_wiring_technology() == WiringTechnology::WOUND) {
                    auto combinationsSolidInsulationRequirementsForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(mas.get_mutable_inputs(), pattern, repetition);
                    for(size_t insulationIndex = 0; insulationIndex < combinationsSolidInsulationRequirementsForWires.size(); ++insulationIndex) {
                        if (combination++ < nextCombination) {
                            continue;
                        }
                        auto solidInsulationRequirementsForWires = combinationsSolidInsulationRequirementsForWires[insulationIndex];
                        std::string reference = "Custom";
                        if (mas.get_magnetic().get_manufacturer_info() && mas.get_magnetic().get_manufacturer_info()->get_reference()) {
                            reference = mas.get_magnetic().get_manufacturer_info().value().get_reference().value();
                        }

                        reference += ", Turns: ";
                        reference += std::to_string(mas.get_magnetic().get_coil().get_functional_description()[0].get_number_turns());

                        reference += ", Order: ";
                        for (auto pat : pattern) {
                            reference += std::to_string(pat);
                        }
                        if (repetition > 1) {
                            reference += ", Interleaved";
                        }
                        else {
                            reference += ", Non-Interleaved";
                        }
                        if (InsulationCoordinator::needs_margin(solidInsulationRequirementsForWires, pattern, repetition, InsulationCoordinator::insulation_class_for_margin(mas.get_mutable_inputs()))) {
                            reference += ", Margin Taped";
                        }
                        else {
                            reference += ", Wire Insulated";
                        }
                        reference += " " + std::to_string(insulationIndex);


                        auto resultsPerPattern = get_advised_coil_for_pattern(wires, mas, pattern, repetition, solidInsulationRequirementsForWires, resultsPerCombination, reference);

                        combinationFilled = combinationFilled || resultsPerPattern.size() >= resultsPerCombination;
                        std::move(resultsPerPattern.begin(), resultsPerPattern.end(), std::back_inserter(masesWithCoil));
                        if (stop_at_coils()) {
                            return;
                        }
                    }

                }
                else if (combination++ >= nextCombination) {
                    std::string reference = "Custom";
                    if (mas.get_magnetic().get_manufacturer_info() && mas.get_magnetic().get_manufacturer_info()->get_reference()) {
                        reference = mas.get_magnetic().get_manufacturer_info().value().get_reference().value();
                    }

                    reference += ", Turns: ";
                    reference += std::to_string(mas.get_magnetic().get_coil().get_functional_description()[0].get_number_turns());
                    auto resultsPerPattern = get_advised_planar_coil_for_pattern(wires, mas, pattern, repetition, resultsPerCombination, reference);
                    combinationFilled = combinationFilled || resultsPerPattern.size() >= resultsPerCombination;
                    std::move(resultsPerPattern.begin(), resultsPerPattern.end(), std::back_inserter(masesWithCoil));
                    if (stop_at_coils()) {
                        return;
                    }
                }
            }
        }
        nextCombination = numberCombinations;
        };

        // Names the limits a coil breaks: the validity filters it fails (with the current density
        // limit spelled out) and any winding with more parallels than the configured maximum.
        auto violated_limits = [&](Mas& candidate) {
            std::string violated;
            auto append = [&](const std::string& reason) { violated += (violated.empty() ? "" : ", ") + reason; };
            for (const auto& filterConfiguration : _loadedFilterFlow) {
                auto filterEnum = filterConfiguration.get_filter();
                if (!_filters[filterEnum]->evaluate_magnetic(&candidate.get_mutable_magnetic(), &candidate.get_mutable_inputs()).first) {
                    std::string reason(magic_enum::enum_name(filterEnum));
                    if (filterEnum == MagneticFilters::EFFECTIVE_CURRENT_DENSITY) {
                        reason += " above " + std::to_string(defaults.maximumEffectiveCurrentDensity / 1e6) + " A/mm2";
                    }
                    append(reason);
                }
            }
            for (const auto& winding : candidate.get_magnetic().get_coil().get_functional_description()) {
                if (winding.get_number_parallels() > defaults.maximumNumberParallels) {
                    append("winding '" + winding.get_name() + "' has " + std::to_string(winding.get_number_parallels()) +
                           " parallels, above the " + std::to_string(defaults.maximumNumberParallels) + " maximum");
                }
            }
            return violated;
        };
        auto stamp_invalid = [&](Mas& candidate) {
            if (coil_failed_validity_filters(candidate)) {
                return;
            }
            auto violated = violated_limits(candidate);
            if (violated.empty()) {
                // Found by the wider search but within every limit: a valid design.
                return;
            }
            if (!candidate.get_magnetic().get_manufacturer_info()) {
                candidate.get_mutable_magnetic().set_manufacturer_info(MagneticManufacturerInfo());
            }
            auto info = candidate.get_magnetic().get_manufacturer_info().value();
            info.set_reference(INVALID_COIL_REFERENCE_PREFIX + info.get_reference().value_or("") + " [violates: " + violated + "]");
            candidate.get_mutable_magnetic().set_manufacturer_info(info);
        };

        // The search mutates `mas` (pattern integrity checks on its coil); the retry starts from
        // the same state the first search did.
        const Mas masBeforeSearch = mas;
        // How the wires and the winding order of a search are chosen. The first search takes the wires of least losses within
        // the limits, wound in the order the design states (Z when it states none).
        struct Search {
            bool compactWires = false;
            bool beyondWireLimits = false;
            bool backAndForth = false;  // wound U, on a design that states no order
        };
        struct FlagGuard {
            bool& flag;
            FlagGuard(bool& f, bool value) : flag(f) { flag = value; }
            ~FlagGuard() { flag = false; }
        };
        Search search;
        auto run_search = [&]() {
            FlagGuard compactWiresGuard(_compactWires, search.compactWires);
            FlagGuard relaxedWireLimitsGuard(_relaxedWireLimits, search.beyondWireLimits);
            advise_all_patterns();
            if (search.beyondWireLimits) {
                for (auto& candidate : masesWithCoil) {
                    stamp_invalid(candidate);
                }
            }
        };
        run_search();
        // The bobbin the design is wound U on, when it can be: only the real winding tells U from Z, a ring is wound round its
        // bore, and an order the design states is kept (Alf, 2026-12-24: back and forth if Z is refused).
        auto bobbin_wound_back_and_forth = [&]() -> std::optional<Bobbin> {
            if (!settings.get_coil_use_real_winding_geometry() || coreType == CoreType::TOROIDAL ||
                mas.get_mutable_inputs().get_wiring_technology() != WiringTechnology::WOUND) {
                return std::nullopt;
            }
            auto coilBeforeSearch = masBeforeSearch.get_magnetic().get_coil();
            auto bobbin = coilBeforeSearch.resolve_bobbin();
            if (!bobbin.get_processed_description()) {
                return std::nullopt;
            }
            auto processedDescription = bobbin.get_processed_description().value();
            auto windingWindows = processedDescription.get_winding_windows();
            for (auto& windingWindow : windingWindows) {
                if (windingWindow.get_winding_order()) {
                    return std::nullopt;
                }
                windingWindow.set_winding_order(WindingOrder::U);
            }
            processedDescription.set_winding_windows(windingWindows);
            bobbin.set_processed_description(processedDescription);
            return bobbin;
        };
        if (masesWithCoil.empty() && !_retryBeyondWireLimits) {
            logEntry("No coil fits within the wire limits; the search beyond them waits until no core winds validly", "CoilAdviser", 2);
            _retryBeyondWireLimitsDeferred = true;
        }
        else if (masesWithCoil.empty()) {
            // No coil fits this core within the wire limits. Search again beyond them, so the caller
            // still learns what the core would need, and mark every such coil INVALID with the limit
            // it breaks: they rank below any valid design and MagneticAdviser only falls back to
            // them when no core winds validly.
            // Before that (Alf, 2026-12-27), the ways to wind it within the limits that the first search does not try: back and
            // forth, then the most compact wires. A verdict (can_wind_a_coil) runs them too: it is that of the whole search.
            const auto backAndForthBobbin = bobbin_wound_back_and_forth();
            std::vector<Search> searches;
            if (mas.get_mutable_inputs().get_wiring_technology() == WiringTechnology::WOUND) {
                searches = {{false, false, true}, {true, false, false}, {true, false, true}};
            }
            searches.push_back({false, true, false});
            for (const auto& nextSearch : searches) {
                if (nextSearch.backAndForth && !backAndForthBobbin) {
                    continue;
                }
                search = nextSearch;
                logEntry(std::string("No coil fits; searching again with ") +
                         (search.beyondWireLimits ? "wires beyond the limits, results marked INVALID"
                          : search.compactWires   ? "the most compact wires within the limits"
                                                  : "the same wires") +
                         (search.backAndForth ? ", wound back and forth" : ""), "CoilAdviser", 2);
                mas = masBeforeSearch;
                if (search.backAndForth) {
                    mas.get_mutable_magnetic().get_mutable_coil().set_bobbin(backAndForthBobbin.value());
                }
                nextCombination = 0;
                run_search();
                if (!masesWithCoil.empty()) {
                    break;
                }
            }
        }

        // Multi-column winding placement (opt-in): for two-winding transformers on
        // multi-leg two-piece cores, additionally propose the secondary wound on a
        // lateral leg — the structural solution when a LARGE leakage inductance is
        // wanted (integrated-leakage designs). Fully gated behind the setting; the
        // candidates run through the same wire/insulation/winding/scoring flow, and
        // their leakage/coupling comes from the per-column reluctance network.
        if (settings.get_coil_adviser_allow_lateral_placement() && !isCmc && !isDmcMultiWinding &&
            coreType == CoreType::TWO_PIECE_SET &&
            mas.get_magnetic().get_coil().get_functional_description().size() == 2 &&
            mas.get_mutable_inputs().get_wiring_technology() == WiringTechnology::WOUND) {
            SettingsGuard<bool> perColumnWindowsGuard(settings, &Settings::get_core_per_column_winding_windows,
                                                      &Settings::set_core_per_column_winding_windows, true);
            Mas lateralMas = mas;
            auto& lateralCore = lateralMas.get_mutable_magnetic().get_mutable_core();
            lateralCore.set_processed_description(std::nullopt);
            lateralCore.process_data();
            lateralCore.process_gap_or_throw();
            auto lateralWindingWindows = lateralCore.get_winding_windows();
            std::optional<size_t> lateralWindowIndex;
            for (size_t windowIndex = 1; windowIndex < lateralWindingWindows.size(); ++windowIndex) {
                if (lateralCore.get_winding_window_column_index(windowIndex) != lateralCore.get_main_column_index()) {
                    lateralWindowIndex = windowIndex;
                    // Prefer the mirrored (left) window: it does not share its region
                    // with the primary, so both windings keep full window halves.
                    if (lateralWindingWindows[windowIndex].get_coordinates() &&
                        lateralWindingWindows[windowIndex].get_coordinates().value()[0] < 0) {
                        break;
                    }
                }
            }
            if (lateralWindowIndex) {
                auto lateralBobbin = Bobbin::create_quick_bobbin(lateralCore, false);
                auto& lateralCoil = lateralMas.get_mutable_magnetic().get_mutable_coil();
                lateralCoil.set_bobbin(lateralBobbin);
                lateralCoil.get_mutable_functional_description()[1].set_winding_window(static_cast<int64_t>(lateralWindowIndex.value()));
                lateralCoil.set_core_columns(lateralCore.get_columns());
                // ABT #1533: the core was re-processed in place (get_mutable_core), which the coil
                // does not see; give it the re-processed core as well as its columns.
                lateralCoil.set_core_geometry(lateralCore);
                lateralCoil.unwind();

                std::vector<size_t> lateralPattern = {0, 1};
                size_t lateralRepetition = 1;
                auto aux = lateralCoil.check_pattern_and_repetitions_integrity(lateralPattern, lateralRepetition);
                lateralPattern = aux.first;
                lateralRepetition = aux.second;
                auto lateralInsulationCombinations = InsulationCoordinator::get_solid_insulation_requirements_for_wires(
                    lateralMas.get_mutable_inputs(), lateralPattern, lateralRepetition);
                for (size_t insulationIndex = 0; insulationIndex < lateralInsulationCombinations.size(); ++insulationIndex) {
                    std::string reference = "Custom";
                    if (lateralMas.get_magnetic().get_manufacturer_info() && lateralMas.get_magnetic().get_manufacturer_info()->get_reference()) {
                        reference = lateralMas.get_magnetic().get_manufacturer_info().value().get_reference().value();
                    }
                    reference += ", Turns: " + std::to_string(lateralMas.get_magnetic().get_coil().get_functional_description()[0].get_number_turns());
                    reference += ", Lateral Secondary " + std::to_string(insulationIndex);
                    auto lateralResults = get_advised_coil_for_pattern(wires, lateralMas, lateralPattern, lateralRepetition,
                                                                       lateralInsulationCombinations[insulationIndex],
                                                                       maximumNumberResultsPerPattern, reference);
                    std::move(lateralResults.begin(), lateralResults.end(), std::back_inserter(masesWithCoil));
                }
                logEntry("Lateral-placement pass produced " + std::to_string(masesWithCoil.size()) + " total candidates", "CoilAdviser", 3);
            }
        }

        // Alf, 2026-11-02: "no coil" means that none exists. The temperature gate can refuse the few coils each combination
        // gave while the combination holds others that pass, so when none is left the combinations are walked once more,
        // each giving its whole maximumNumberResultsPerPattern.
        std::vector<std::pair<Mas, double>> invalidMagneticsWithScoring;
        std::vector<std::pair<Mas, double>> masMagneticsWithScoring;
        std::vector<Mas> masesWithoutScoring;
        while (true) {
        logEntry("Found " + std::to_string(masesWithCoil.size()) + " magnetics", "CoilAdviser", 3);

        // ABT #1176: opt-in shunt sizing, so a leakage-target filter sees the shunted candidate.
        if (settings.get_coil_adviser_size_magnetic_shunts()) {
            add_magnetic_shunts_for_leakage_target(masesWithCoil);
        }

        invalidMagneticsWithScoring.clear();
        masMagneticsWithScoring = score_magnetics(masesWithCoil, _loadedFilterFlow, &invalidMagneticsWithScoring);

        // ABT #2226: losses decide the order, the score breaks ties (order_coils_by_losses).
        order_coils_by_losses(masMagneticsWithScoring);

        // ABT #1394: a valid coil is one that also stays under the temperature limit, as in the core and magnetic
        // advisers. Without this gate a coil running at 640 C (437 W in its litz primary) was a top pick.
        if (settings.get_core_adviser_enable_temperature_filter()) {
            masMagneticsWithScoring = reject_coils_above_temperature_limit(std::move(masMagneticsWithScoring));
        }
        else {
            // ABT #3528: no limit, but no coil whose winding runs above every insulation class either.
            masMagneticsWithScoring = reject_coils_above_insulation_classes(std::move(masMagneticsWithScoring));
        }

        masesWithoutScoring.clear();
        for (auto [mas, scoring] : masMagneticsWithScoring) {
            masesWithoutScoring.push_back(mas);
        }

        // Fallback: If all designs were filtered out but we had valid windings,
        // return the lowest-loss of the FAILED designs, clearly marked as such.
        if (masesWithoutScoring.empty() && !invalidMagneticsWithScoring.empty()) {
            logEntry("WARNING: All " + std::to_string(masesWithCoil.size()) + " designs were filtered out by criteria. " +
                     "Returning the lowest-loss designs marked INVALID as fallback.", "CoilAdviser", 1);

            order_coils_by_losses(invalidMagneticsWithScoring);
            // ABT #1394: a design marked INVALID still has to stay under the temperature limit to be returned; one
            // hotter than it is not a design to fall back to.
            if (settings.get_core_adviser_enable_temperature_filter()) {
                invalidMagneticsWithScoring = reject_coils_above_temperature_limit(std::move(invalidMagneticsWithScoring));
            }
            else {
                invalidMagneticsWithScoring = reject_coils_above_insulation_classes(std::move(invalidMagneticsWithScoring));
            }
            size_t numToReturn = std::min(invalidMagneticsWithScoring.size(), maximumNumberResults);
            for (size_t i = 0; i < numToReturn; ++i) {
                auto mas = invalidMagneticsWithScoring[i].first;
                stamp_invalid(mas);
                masesWithoutScoring.push_back(mas);
            }
        }

        if (!masesWithoutScoring.empty()) {
            break;
        }
        if (nextCombination >= numberCombinations) {
            if (resultsPerCombination >= maximumNumberResultsPerPattern || !combinationFilled) {
                break;
            }
            logEntry("None of the " + std::to_string(masesWithCoil.size()) +
                     " coils is left; walking the combinations again with more coils of each", "CoilAdviser", 3);
            resultsPerCombination = maximumNumberResultsPerPattern;
            reset_diagnosis();  // the second walk meets the same wires and coils again
            nextCombination = 0;
        }
        masesWithCoil.clear();
        run_search();
        }

        if (masesWithoutScoring.size() > maximumNumberResults) {
            // ABT #415: the lateral-placement pass exists to PROPOSE the structural-leakage
            // alternative (secondary on a lateral leg); main-window candidates score higher on the
            // default criteria, so once the main pass produces >= maximumNumberResults wound
            // candidates — which the per-combination proportioning made much more likely — the
            // score cut would silently remove every lateral proposal and the opt-in feature would
            // never be visible. Keep the cut in loss order, but when lateral candidates exist and
            // none survives it, give the BEST lateral one the last slot. Nothing is fabricated:
            // the candidate is fully wound and scored, only its representation is guaranteed.
            auto isLateral = [](Mas& candidate) {
                for (auto& winding : candidate.get_mutable_magnetic().get_mutable_coil().get_functional_description()) {
                    if (winding.get_winding_window() && winding.get_winding_window().value() != 0) {
                        return true;
                    }
                }
                return false;
            };
            std::optional<size_t> bestLateralIndex;
            for (size_t index = 0; index < masesWithoutScoring.size(); ++index) {
                if (isLateral(masesWithoutScoring[index])) {
                    bestLateralIndex = index;  // list is in loss order: first lateral = best lateral
                    break;
                }
            }
            masesWithoutScoring = std::vector<Mas>(masesWithoutScoring.begin(), masesWithoutScoring.end() - (masesWithoutScoring.size() - maximumNumberResults));
            if (bestLateralIndex && bestLateralIndex.value() >= maximumNumberResults) {
                masesWithoutScoring.back() = masMagneticsWithScoring[bestLateralIndex.value()].first;
            }
        }

        // ABT #415: an empty result must tell the caller WHY. Compose the diagnosis accumulated
        // across every pattern/insulation attempt — distinguishing "no wire survived electrical
        // filtering" from "wires survived but none could be wound" — with the counts and the
        // failing constraint of the closest losing candidate. The vector stays empty (callers such
        // as MagneticAdviser iterate cores and legitimately see empties), but never silently:
        // the reason is reachable via get_last_no_results_reason() and logged at WARNING.
        if (masesWithoutScoring.empty()) {
            std::string reason;
            if (_diagnosisWindAttempts == 0 && _diagnosisGuardSkips == 0 &&
                (_diagnosisTemperatureRejections > 0 || _diagnosisSaturationRejections > 0)) {
                // Coils were wound (by a path that does not count wind attempts, e.g. a planar winding) and the
                // temperature gate or the saturation verdict rejected every one: wires did survive, so the reason
                // is theirs.
                reason = "CoilAdviser found no candidates: ";
                if (_diagnosisTemperatureRejections > 0) {
                    reason += std::to_string(_diagnosisTemperatureRejections)
                        + " wound candidates were rejected by the temperature limit, e.g. " + _diagnosisTemperatureRejection;
                }
                if (_diagnosisSaturationRejections > 0) {
                    reason += std::string(_diagnosisTemperatureRejections > 0 ? "; " : "") + std::to_string(_diagnosisSaturationRejections)
                        + " wound candidates were rejected because their core saturates, e.g. " + _diagnosisSaturationRejection;
                }
            }
            else if (_diagnosisWindAttempts == 0 && _diagnosisGuardSkips == 0) {
                reason = "CoilAdviser found no candidates: no wire survived electrical filtering";
                if (_diagnosisNoWiresSurvived && !_diagnosisNoWiresDetail.empty()) {
                    reason += " — " + _diagnosisNoWiresDetail;
                }
                else if (_diagnosisWireCandidates > 0) {
                    // Wires existed but the combination walk never started (e.g. every combination
                    // was certifiably unpackable before the first wind).
                    reason = "CoilAdviser found no candidates: " + std::to_string(_diagnosisWireCandidates)
                        + " wires survived electrical filtering but no combination was attempted";
                }
            }
            else {
                reason = "CoilAdviser found no candidates: wires survived electrical filtering ("
                    + std::to_string(_diagnosisWireCandidates) + " across the windings) but none could be wound — "
                    + std::to_string(_diagnosisWindAttempts) + " wire combinations attempted and rejected ("
                    + std::to_string(_diagnosisGuardSkips)
                    + " of their re-proportioned recovery layouts were certifiably unpackable and skipped)";
                if (!_diagnosisBestFailure.empty()) {
                    reason += "; best candidate failed on: " + _diagnosisBestFailure;
                }
                if (_diagnosisRealWindingRefusals > 0) {
                    reason += "; " + std::to_string(_diagnosisRealWindingRefusals)
                        + " candidates were refused by the real winder, e.g. "
                        + _diagnosisRealWindingRefusal;
                }
                if (_diagnosisTemperatureRejections > 0) {
                    reason += "; " + std::to_string(_diagnosisTemperatureRejections)
                        + " wound candidates were rejected by the temperature limit, e.g. " + _diagnosisTemperatureRejection;
                }
                // ABT #838: a wound coil whose core saturates is rejected by the loss ranking; when that is what
                // emptied the result, the reason must say so rather than read as "nothing could be wound".
                if (_diagnosisSaturationRejections > 0) {
                    reason += "; " + std::to_string(_diagnosisSaturationRejections)
                        + " wound candidates were rejected because their core saturates, e.g. " + _diagnosisSaturationRejection;
                }
                if (_diagnosisInsulationOutsideWindow > 0) {
                    reason += "; " + std::to_string(_diagnosisInsulationOutsideWindow)
                        + " wound candidates were refused because their insulation does not fit the window, e.g. "
                        + _diagnosisInsulationOutsideWindowReason;
                }
            }
            // ABT #1699: with real winding geometry on, say how many wires the strict packing
            // pass refused because the real winder could not close their section once its
            // crossing stations are reserved (the probe plans no connection lead, see
            // real_winder_packs_section_alone).
            if (_wireAdviser.get_real_winding_packing_refusals() > 0) {
                reason += "; not real-windable in this window: " + std::to_string(_wireAdviser.get_real_winding_packing_refusals())
                    + " wires do not pack once the real winder's crossing stations are reserved, e.g. "
                    + _wireAdviser.get_first_real_winding_packing_refusal();
            }
            _lastNoResultsReason = reason;
            logEntry("WARNING: " + reason, "CoilAdviser", 1);
        }

        // The caller evaluates the returned coils again (the magnetic adviser's scoring): their solves stay in its memo.
        std::vector<std::string> returnedReferences;
        for (auto& returned : masesWithoutScoring) {
            returnedReferences.push_back(returned.get_mutable_magnetic().get_reference());
        }
        lossSolveMemoScope.keep_references(returnedReferences);

        return masesWithoutScoring;
    }

    std::vector<Section> CoilAdviser::get_advised_sections(Mas mas, std::vector<size_t> pattern, size_t repetitions, bool withMarginTape){
        auto sectionProportions = calculate_winding_window_proportion_per_winding(mas.get_mutable_inputs(), mas.get_magnetic().get_coil());
        auto core = mas.get_magnetic().get_core();
        auto coil = mas.get_magnetic().get_coil();

        coil.set_strict(false);
        coil.set_inputs(mas.get_inputs());

        // The simple insulation build knows no wires (they are still Dummy here), so with margin
        // tape allowed it reserves the full creepage margin between every pair of windings. For a
        // combination whose wires insulate, that margin is not there, and reserving it anyway left
        // a small bobbin no section height at all (see InsulationCoordinator::needs_margin).
        std::optional<SettingsGuard<bool>> noMarginGuard;
        if (!withMarginTape) {
            noMarginGuard.emplace(settings, &Settings::get_coil_allow_margin_tape, &Settings::set_coil_allow_margin_tape, false);
        }
        coil.calculate_insulation(true);
        auto result = coil.wind_by_sections(sectionProportions, pattern, repetitions);
        if (result) {
            coil.delimit_and_compact();
            coil.set_strict(true);
        }

        if (coil.get_sections_description()) {
            return coil.get_sections_description().value();
        }
        else {
            return {};
        }
    }

    std::vector<Section> CoilAdviser::get_advised_planar_sections(Mas mas, std::vector<size_t> pattern, size_t repetitions){
        auto sectionProportions = calculate_winding_window_proportion_per_winding(mas.get_mutable_inputs(), mas.get_magnetic().get_coil());
        auto core = mas.get_magnetic().get_core();
        auto coil = mas.get_magnetic().get_coil();

        coil.set_strict(false);
        coil.set_inputs(mas.get_inputs());
        coil.calculate_insulation(true);
        coil.set_groups_description(std::nullopt);
        std::vector<size_t> stackUp;

        auto numberTurnsPerWinding = mas.get_mutable_magnetic().get_mutable_coil().get_number_turns();

        size_t totalNumberLayers = settings.get_coil_maximum_layers_planar();
        for (size_t repetitionIndex = 0; repetitionIndex < repetitions; ++repetitionIndex) {
            for (auto windingIndex : pattern) {
                if (windingIndex >= numberTurnsPerWinding.size()) continue;
                for (size_t layerIndex = 0; layerIndex < floor(totalNumberLayers / repetitions / pattern.size()); ++layerIndex) {
                    if (numberTurnsPerWinding[windingIndex] > 0) {
                        stackUp.push_back(windingIndex);
                        numberTurnsPerWinding[windingIndex]--;
                    }
                }
            }
        }

        auto result = coil.wind_by_planar_sections(stackUp, {}, defaults.coreToLayerDistance);
        if (result) {
            coil.set_strict(true);
        }

        if (coil.get_sections_description()) {
            auto sections = coil.get_sections_description().value();
            return sections;
        }
        else {
            return {};
        }
    }

    /**
     * @brief Calculate optimal planar stackup considering skin depth for AC losses.
     *
     * For high-frequency operation, copper utilization is limited by skin depth.
     * When wire thickness >> 2×skin_depth, current only flows near the surfaces,
     * making thick copper inefficient. This function considers:
     * 
     * 1. Minimum layers needed to fit turns geometrically
     * 2. Optimal layers based on skin depth (more thinner layers may be better)
     * 3. Constraints from parallel configurations
     * 
     * The skin depth consideration helps avoid over-thick copper that wastes
     * material without reducing AC resistance.
     */
    std::vector<size_t> get_planar_stackup(Coil coil, std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions, std::optional<double> effectiveFrequency = std::nullopt, double temperature = 25.0) {
        size_t totalNumberLayers = settings.get_coil_maximum_layers_planar();
        size_t totalAssignedLayers = 0;
        std::vector<size_t> layersPerWinding;
        std::vector<size_t> stackUp;
        
        // Initial allocation based on proportions
        for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
            auto layersThisWinding = floor(totalNumberLayers * proportionPerWinding[windingIndex]);
            totalAssignedLayers += layersThisWinding;
            layersPerWinding.push_back(layersThisWinding);
        }

        // Distribute remaining layers round-robin
        for (size_t windingIndex = 0; windingIndex < (totalNumberLayers - totalAssignedLayers); ++windingIndex) {
            layersPerWinding[windingIndex % coil.get_functional_description().size()]++;
        }

        auto bobbin = coil.resolve_bobbin();
        auto bobbinWidth = bobbin.get_winding_window_dimensions()[0];
        auto bobbinHeight = bobbin.get_winding_window_dimensions()[1];
        
        // Calculate skin depth if frequency is provided
        double skinDepth = 0;
        if (effectiveFrequency && effectiveFrequency.value() > 0) {
            skinDepth = WindingSkinEffectLosses::calculate_skin_depth("copper", effectiveFrequency.value(), temperature);
        }
        
        for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
            auto numberParallels = coil.get_functional_description()[windingIndex].get_number_parallels();
            auto numberTurns = coil.get_functional_description()[windingIndex].get_number_turns();
            auto wire = coil.resolve_wire(windingIndex);
            auto wireWidth = wire.get_maximum_outer_width();
            
            // Minimum layers based on geometric fit. Tracks are whole: a layer holds floor(width / track) of them and
            // each parallel takes layers of its own, as the wire adviser sized them (the copper-width ratio gave 16
            // layers for 17 full-width tracks, one per layer, so the winding never fit).
            auto tracksPerLayer = static_cast<size_t>(floor((bobbinWidth - 2 * defaults.minimumBorderToWireDistance + defaults.minimumWireToWireDistance) /
                                                            (wireWidth + defaults.minimumWireToWireDistance)));
            if (tracksPerLayer == 0) {
                throw CoilNotProcessedException("Planar stack-up: a " + std::to_string(wireWidth * 1e3) + " mm track does not fit the " + std::to_string(bobbinWidth * 1e3) + " mm winding window");
            }
            auto minimumNumberLayersNeeded = static_cast<size_t>(numberParallels) * static_cast<size_t>(ceil(double(numberTurns) / double(tracksPerLayer)));
            
            // Cap layers to minimum needed (don't over-allocate)
            layersPerWinding[windingIndex] = std::min(layersPerWinding[windingIndex], minimumNumberLayersNeeded);
            
            // Skin depth optimization for planar:
            // If wire height > 2×skinDepth, current only uses surface layers effectively.
            // Consider recommending more layers with thinner copper.
            // However, for the stackup, we work with existing wire dimensions.
            // This optimization suggests using MORE layers when beneficial for AC.
            if (skinDepth > 0 && wire.get_conducting_height()) {
                double wireHeight = resolve_dimensional_values(wire.get_conducting_height().value());
                double optimalCopperThickness = 2.0 * skinDepth;  // Current penetrates ~2×skinDepth total
                
                // If wire is much thicker than optimal, we could benefit from more layers
                // Each layer adds surface area for current flow
                if (wireHeight > 2.0 * optimalCopperThickness) {
                    // Calculate how many layers we could use if we had thinner copper
                    // This is informational - actual wire thickness is fixed
                    // But we ensure we use at least enough layers to spread the turns
                    double layerThicknessWithInsulation = wireHeight + defaults.pcbInsulationThickness;
                    size_t maxLayersByHeight = static_cast<size_t>(floor(bobbinHeight / layerThicknessWithInsulation));
                    
                    // Don't exceed physical constraints
                    layersPerWinding[windingIndex] = std::min(layersPerWinding[windingIndex], maxLayersByHeight);
                    
                    // Log suggestion for thick copper at high frequency
                    if (wireHeight > 4.0 * optimalCopperThickness) {
                        logEntry("Skin depth optimization: Winding " + std::to_string(windingIndex) + 
                                 " copper (" + std::to_string(wireHeight * 1e6) + " µm) is " +
                                 std::to_string(wireHeight / optimalCopperThickness) + "× optimal thickness (" +
                                 std::to_string(optimalCopperThickness * 1e6) + " µm). Consider thinner copper.",
                                 "CoilAdviser", 2);
                    }
                }
            }
        }

        // Ensure minimum layers for parallel configurations
        for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
            if (coil.get_functional_description()[windingIndex].get_number_parallels() > 1) {
                layersPerWinding[windingIndex] = std::max(layersPerWinding[windingIndex], 
                    static_cast<size_t>(coil.get_functional_description()[windingIndex].get_number_parallels()));
            }
        }

        // Build stackup with interleaving
        for (size_t repetitionIndex = 0; repetitionIndex < repetitions; ++repetitionIndex) {
            for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
                size_t numberLayerThisSection = static_cast<size_t>(ceil(
                    static_cast<double>(layersPerWinding[windingIndex]) / (repetitions - repetitionIndex)));
                layersPerWinding[windingIndex] -= numberLayerThisSection;
                for (size_t layerIndex = 0; layerIndex < numberLayerThisSection; ++layerIndex) {
                    stackUp.push_back(windingIndex);
                }
            }
        }

        return stackUp;
    }

    void CoilAdviser::apply_coil_stage_winding_layout(Coil& coil, CoreType coreType, bool filterMode) {
        if (coreType != CoreType::TOROIDAL) {
            coil.set_winding_orientation(WindingOrientation::OVERLAPPING);
            coil.set_section_alignment(CoilAlignment::INNER_OR_TOP);
        }
        else {
            coil.set_winding_orientation(WindingOrientation::CONTIGUOUS);
            coil.set_section_alignment(CoilAlignment::SPREAD);
            if (filterMode) {
                coil.set_turns_alignment(CoilAlignment::CENTERED);
            }
        }
        // Bug H: `coil.set_winding_orientation()` only updates the bobbin's
        // winding-window sections_orientation if the bobbin is processed at
        // the time of the call. For CMC toroidal coils the bobbin arrives
        // from `create_quick_bobbin` with a stale OVERLAPPING orientation
        // that would otherwise win in Coil::wind_by_sections' "keep the
        // already-set value" guard, stacking both windings at the same
        // angular center (180°) on different radii instead of splitting
        // them at 90° and 270°. Force the bobbin's winding-window values
        // to match the coil-level intent.
        {
            auto bobbin = coil.resolve_bobbin();
            if (bobbin.get_processed_description()) {
                auto processed = bobbin.get_processed_description().value();
                auto windingWindows = processed.get_winding_windows();
                if (!windingWindows.empty()) {
                    windingWindows[0].set_sections_orientation(coil.get_winding_orientation());
                    windingWindows[0].set_sections_alignment(coil.get_section_alignment());
                    processed.set_winding_windows(windingWindows);
                    bobbin.set_processed_description(processed);
                    coil.set_bobbin(bobbin);
                }
            }
        }
    }

    std::vector<Mas> CoilAdviser::get_advised_coil_for_pattern(std::vector<Wire>* wires, Mas mas, std::vector<size_t> pattern, size_t repetitions, std::vector<WireSolidInsulationRequirements> solidInsulationRequirementsForWires, size_t maximumNumberResults, std::string reference,
                                                               std::optional<std::vector<Section>> sectionsForWires){
        const Mas masAsGiven = mas;
        bool filterMode = bool(mas.get_mutable_inputs().get_design_requirements().get_minimum_impedance());
        // The declared role: the topology or the subApplication.
        const auto declaredRole = declared_magnetic_role(mas.get_inputs());
        const bool isCmc = declaredRole && declaredRole->role == MagneticRole::COMMON_MODE_CHOKE;
        size_t dmcWindingCount = 0;
        if (!mas.get_inputs().get_operating_points().empty()) {
            dmcWindingCount = mas.get_inputs().get_operating_points()[0].get_excitations_per_winding().size();
        }
        const bool isDmcMultiWinding =
            declaredRole && declaredRole->role == MagneticRole::DIFFERENTIAL_MODE_CHOKE
            && dmcWindingCount >= 2;
        size_t maximumNumberWires = settings.get_coil_adviser_maximum_number_wires();
        auto sectionProportions = calculate_winding_window_proportion_per_winding(mas.get_mutable_inputs(), mas.get_magnetic().get_coil());
        auto core = mas.get_magnetic().get_core();
        auto coil = mas.get_magnetic().get_coil();
        apply_coil_stage_winding_layout(coil, core.get_functional_description().get_type(), filterMode);
        mas.get_mutable_magnetic().set_coil(coil);

        size_t numberWindings = coil.get_functional_description().size();

        auto needsMargin = InsulationCoordinator::needs_margin(solidInsulationRequirementsForWires, pattern, repetitions, InsulationCoordinator::insulation_class_for_margin(mas.get_mutable_inputs()));
        coil.set_inputs(mas.get_inputs());
        coil.clear();
        coil.set_groups_description(std::nullopt);
        // ABT #3536: a pattern the winder refuses by rule at its sections (windings wound together with fewer pairs of wires
        // than sections) is this pattern's verdict, as one whose section would hold no turn is (ABT #2908); the others go on.
        coil.wind_by_sections(sectionProportions, pattern, repetitions);
        if (const auto refusalReason = coil.get_winding_refusal_reason()) {
            const std::string sectionsRefusal = coil.get_last_fit_failure();
            _lastWindingRefusals.emplace(refusalReason.value(), sectionsRefusal);
            if (_diagnosisRealWindingRefusals++ == 0) {
                _diagnosisRealWindingRefusal = sectionsRefusal;
            }
            logEntry("Pattern refused by the winder: " + sectionsRefusal, "CoilAdviser", 2);
            return {};
        }

        auto sections = sectionsForWires ? sectionsForWires.value() : get_advised_sections(mas, pattern, repetitions, needsMargin);
        if (sections.size() == 0) {
            return {};
        }
        // ABT #3612: the sections above are built before any wire is known, with the simplest insulation between them.
        // The wind lays the insulation its wires need, which can be more (four tapes where one was assumed, between a
        // bare litz and an enamelled wire), and wires that fill the assumed sections then do not fit. At the first
        // wire combination that does not fit, the sections that combination's own insulation leaves are built; when
        // they are narrower, the walk is run again on them (once) if it returns fewer coils than asked.
        std::optional<std::vector<Section>> narrowedSections;
        // A few misfitting combinations whose sections can be laid are measured, the first walked (the best scored); none in
        // the second pass.
        // The most compact wires are the same whatever the sections.
        const size_t kNarrowedSectionsTries = sectionsForWires || _compactWires ? 0 : 3;
        size_t narrowedSectionsTries = 0;
        // The room the sections leave the copper: insulation and margin both take from it.
        auto conduction_area_of = [](const std::vector<Section>& sectionsToMeasure) {
            double area = 0;
            for (const auto& section : sectionsToMeasure) {
                if (section.get_type() == ElectricalType::CONDUCTION) {
                    area += section.get_dimensions()[0] * section.get_dimensions()[1];
                }
            }
            return area;
        };
        coil.set_sections_description(sections);

        for (auto section : sections) {
            if (section.get_dimensions()[0] < 0) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "section.get_dimensions()[0] cannot be negative");
            }
            if (section.get_dimensions()[1] < 0) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "section.get_dimensions()[1] cannot be negative: " + std::to_string(section.get_dimensions()[1]));
            }
        }

        _wireAdviser.set_common_wire_standard(_commonWireStandard);  // TODO, rethink this

        // ABT #5/#8: synthesize fine-strand litz for HF AC windings, where they
        // collapse the winding proximity loss (solid round ~15W -> litz ~1W).
        // Previously gated to single-winding inductors because lifting it tripped a
        // spurious turn collision in tight multi-winding windows (Random_3). That
        // turned out to be a sub-nanometre floating-point artifact: tightly wound
        // turns sit exactly tangent (pitch == wire diameter) and the rectangular
        // check_collisions path flagged them on ~1e-9 m rounding noise, unlike the
        // round-window path which already tolerates it. With that reconciled (see
        // check_collisions in Utils.cpp) the gate is no longer needed.
        // Synthesized litz joins the pool only where catalogue litz could: a wire-type allowlist without
        // LITZ, or the settings leaving litz out, kept the catalogue's litz out and let the synthesized
        // ones in, so a FOIL or ROUND request came back litz (ABT #2690).
        _wireAdviser.set_synthesize_litz(acceptsWireType(_wireConstraints.wireType, WireType::LITZ) &&
                                         settings.get_wire_adviser_include_litz());

        if (needsMargin) {
            // If we want to use margin, we set the maximum so the wires chosen will need margin (and be faster)
            limit_wire_insulation_requirements_for_margin(solidInsulationRequirementsForWires);
        }

        std::vector<std::vector<std::pair<OpenMagnetics::Winding, double>>> wireCoilPerWinding;


        if (!mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing current in excitaton");
        }

        if (!mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current().value().get_harmonics() &&
            !mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current().value().get_processed() &&
            !mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current().value().get_waveform()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing current harmonics, waveform and processed in excitaton");
        }


        int timeout = 1 - numberWindings;
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            _wireAdviser.set_wire_solid_insulation_requirements(solidInsulationRequirementsForWires[windingIndex]);
            wireCoilPerWinding.push_back(std::vector<std::pair<Winding, double>>{});

            // OPT: skip wireAdv for wound_with children. Their wire and
            // numberParallels are mirrored from the lower-index group
            // representative inside the wind loop (lines 720-746), so any
            // candidates we'd compute here are immediately overwritten.
            // Cloning the partner's candidate list keeps the loop's index
            // bookkeeping consistent without doing redundant search work.
            {
                const auto& wwOpt = coil.get_functional_description()[windingIndex].get_wound_with();
                if (wwOpt && !wwOpt->empty()) {
                    size_t partnerIdx = numberWindings;
                    for (const auto& partnerName : wwOpt.value()) {
                        for (size_t pIdx = 0; pIdx < windingIndex; ++pIdx) {
                            if (coil.get_functional_description()[pIdx].get_name() == partnerName) {
                                partnerIdx = pIdx;
                                break;
                            }
                        }
                        if (partnerIdx < numberWindings) break;
                    }
                    if (partnerIdx < windingIndex && partnerIdx < wireCoilPerWinding.size()) {
                        // Clone partner's wire candidates but overlay this
                        // winding's identity (name, numTurns, isolation_side,
                        // wound_with). Only the wire spec + numberParallels are
                        // inherited; everything else must reflect THIS winding.
                        const auto& selfWinding = coil.get_functional_description()[windingIndex];
                        for (const auto& partnerCandidate : wireCoilPerWinding[partnerIdx]) {
                            Winding cloned = selfWinding;
                            cloned.set_wire(partnerCandidate.first.get_wire());
                            cloned.set_number_parallels(partnerCandidate.first.get_number_parallels());
                            wireCoilPerWinding.back().emplace_back(cloned, partnerCandidate.second);
                        }
                        timeout += static_cast<int>(wireCoilPerWinding.back().size());
                        continue;
                    }
                }
            }

            SignalDescriptor maximumCurrent;
            double maximumCurrentRmsTimesRootSquaredEffectiveFrequency = 0;
            for (size_t operatingPointIndex = 0; operatingPointIndex < mas.get_inputs().get_operating_points().size(); ++operatingPointIndex) {
                if (!mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()) {
                    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is missing");
                }
                if (!mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()) {
                    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is not processed");
                }
                if (!mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()->get_effective_frequency()) {
                    auto current = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current().value();
                    if (current.get_waveform()) {
                        auto processed = Inputs::calculate_processed_data(current.get_waveform().value(), mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_frequency());
                        current.set_processed(processed);
                        mas.get_mutable_inputs().get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].set_current(current);
                    }
                    else {
                        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is not processed");
                    }
                }
                auto effectiveFreqOpt = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()->get_effective_frequency();
                auto rmsOpt = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()->get_rms();
                if (!effectiveFreqOpt || !rmsOpt) {
                    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is missing effective frequency or RMS data");
                }
                double effectiveFrequency = effectiveFreqOpt.value();
                double rms = rmsOpt.value();

                auto currentRmsTimesRootSquaredEffectiveFrequency = rms * sqrt(effectiveFrequency);
                if (currentRmsTimesRootSquaredEffectiveFrequency > maximumCurrentRmsTimesRootSquaredEffectiveFrequency) {
                    maximumCurrentRmsTimesRootSquaredEffectiveFrequency = currentRmsTimesRootSquaredEffectiveFrequency;
                    maximumCurrent = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current().value();
                }

            }

            double maximumTemperature = (*std::max_element(mas.get_inputs().get_operating_points().begin(), mas.get_inputs().get_operating_points().end(),
                                     [](const OperatingPoint &p1,
                                        const OperatingPoint &p2)
                                     {
                                         return p1.get_conditions().get_ambient_temperature() < p2.get_conditions().get_ambient_temperature();
                                     })).get_conditions().get_ambient_temperature();

            auto wireConfigurations = wire_configurations(defaults.maximumEffectiveCurrentDensity, defaults.maximumNumberParallels, _relaxedWireLimits);
            std::vector<std::vector<std::pair<Winding, double>>> candidatesPerConfiguration;
            logEntry("Trying " + std::to_string(wireConfigurations.size()) + " wire configurations", "CoilAdviser", 2);

            // wound_with windings (e.g. center-tapped LLC half-secondaries)
            // are virtualized into the same section as their partner, so the
            // section count is smaller than the winding count. Compute the
            // 0-based virtual-group index for this winding by counting how
            // many distinct groups (windings that are NOT wound_with a lower-
            // index partner) appear up to and including this winding.
            auto group_representative = [&](size_t idx) -> size_t {
                const auto& ww = coil.get_functional_description()[idx].get_wound_with();
                if (!ww || ww->empty()) return idx;
                const std::string& partnerName = ww.value().front();
                for (size_t pIdx = 0; pIdx < numberWindings; ++pIdx) {
                    if (coil.get_functional_description()[pIdx].get_name() == partnerName) {
                        return std::min(pIdx, idx);
                    }
                }
                return idx;
            };
            size_t conductionSectionIndex = 0;
            {
                std::set<size_t> seenReps;
                size_t myRep = group_representative(windingIndex);
                for (size_t k = 0; k <= windingIndex; ++k) {
                    size_t rep = group_representative(k);
                    if (rep == myRep && k != windingIndex) {
                        // We are a non-representative member of an already-seen
                        // group; reuse that group's section index.
                        break;
                    }
                    if (seenReps.insert(rep).second) {
                        if (rep == myRep) break;
                        conductionSectionIndex++;
                    }
                }
            }

            for (auto& wireConfiguration : wireConfigurations) {
                _wireAdviser.set_maximum_effective_current_density(wireConfiguration["maximumEffectiveCurrentDensity"]);
                _wireAdviser.set_maximum_number_parallels(wireConfiguration["maximumNumberParallels"]);
                if (_compactWires) {
                    candidatesPerConfiguration.push_back(_wireAdviser.get_most_compact_wires(
                        wires, coil.get_functional_description()[windingIndex],
                        sections[coil.convert_conduction_section_index_to_global(conductionSectionIndex)], maximumCurrent, maximumTemperature));
                    continue;
                }
                logEntry("Trying wires with a current density of " + std::to_string(wireConfiguration["maximumEffectiveCurrentDensity"]) + " and " + std::to_string(wireConfiguration["maximumNumberParallels"]) + " maximum parallels", "CoilAdviser", 3);

                auto sectionIndex = coil.convert_conduction_section_index_to_global(conductionSectionIndex);

                auto wiresWithScoring = _wireAdviser.get_advised_wire(wires,
                                                                     coil.get_functional_description()[windingIndex],
                                                                     sections[sectionIndex],
                                                                     maximumCurrent,
                                                                     maximumTemperature,
                                                                     coil.get_current_repetitions(),
                                                                     maximumNumberWires);

                if (wiresWithScoring.size() != 0) {
                    // COA-GAP2: cap top-K per wireConfiguration BEFORE concatenating.
                    // wiresWithScoring is already sorted desc by score within this
                    // config; truncating preserves per-config locality (unlike a
                    // global sort across the merged list, which mixes wires from
                    // configs with different current-density/parallels limits and
                    // breaks the greedy walk downstream — see HANDOFF session 5).
                    const size_t kMaxWiresPerConfig = 10;
                    if (wiresWithScoring.size() > kMaxWiresPerConfig) {
                        wiresWithScoring.resize(kMaxWiresPerConfig);
                    }
                    candidatesPerConfiguration.push_back(std::move(wiresWithScoring));
                    // Do NOT early-break here: every wireConfiguration contributes candidates.
                    // The configurations at twice the current density and/or twice the parallels
                    // run only in the INVALID retry (_relaxedWireLimits): in the normal search
                    // the strict EFFECTIVE_CURRENT_DENSITY filter rejected every design wound at
                    // the doubled density, and the doubled parallels broke the very maximum this
                    // adviser is configured with, so they only cost wind() calls. The wind() loop
                    // downstream is bounded by kMaxConsecutiveFailuresWithNoSuccess and the timeout.
                }
            }
            auto mergedCandidates = concatenate_wire_candidates(candidatesPerConfiguration);
            timeout += mergedCandidates.size();
            std::move(mergedCandidates.begin(), mergedCandidates.end(), std::back_inserter(wireCoilPerWinding.back()));
        }

        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            if (windingIndex >= wireCoilPerWinding.size() || wireCoilPerWinding[windingIndex].size() == 0) {
                // ABT #415: record WHY this pattern produced nothing — no wire survived the
                // electrical filtering for this winding, so no combination was ever attempted.
                _diagnosisNoWiresSurvived = true;
                _diagnosisNoWiresDetail = "no wire survived electrical filtering for winding '"
                    + coil.get_functional_description()[windingIndex].get_name() + "' (winding "
                    + std::to_string(windingIndex + 1) + " of " + std::to_string(numberWindings) + ")";
                return {};
            }
            _diagnosisWireCandidates += wireCoilPerWinding[windingIndex].size();
        }

        logEntry("Trying to wind " + std::to_string(wireCoilPerWinding[0].size()) + " coil possibilities", "CoilAdviser", 3);
                    mas.get_mutable_magnetic().set_coil(coil);

        auto currentWireIndexPerWinding = std::vector<size_t>(numberWindings, 0);
        std::vector<Mas> masesWithCoil;

        size_t wiresIndex = 0;
        // OPT early-exit: if we've tried this many wind() calls and not a
        // single one has succeeded, the remaining wire combinations are
        // very unlikely to fit either (wires are roughly score-ordered).
        // Bail out to keep CoilAdviser bounded for tight cores instead of
        // burning the full timeout on hopeless candidates.
        // COA-FIX-INSULATION-MARGIN: scale the bound with the candidate
        // count. Since we now accumulate wires across all wireConfigurations
        // (~100 per winding), the original fixed 25 was reached long before
        // both windings advanced into their thinner-wire regions
        // simultaneously. Allow more attempts when there are more candidates.
        size_t totalCandidates = 0;
        for (const auto& wpw : wireCoilPerWinding) totalCandidates += wpw.size();
        // The most compact wires are few, one per type, insulation layers and parallels, and none is known to fit better with
        // those of the other windings: every combination is tried, the one that takes the least room first.
        std::vector<std::vector<size_t>> compactCombinations;
        size_t compactCombination = 0;
        if (_compactWires) {
            // A winding whose wire is copied from another one (see the walk) follows that one's index.
            std::vector<size_t> followed(numberWindings);
            for (size_t w = 0; w < numberWindings; ++w) {
                followed[w] = (isCmc || isDmcMultiWinding) ? 0 : w;
                const auto& woundWith = coil.get_functional_description()[w].get_wound_with();
                for (size_t other = 0; other < w && woundWith && !woundWith->empty(); ++other) {
                    if (coil.get_functional_description()[other].get_name() == woundWith->front()) {
                        followed[w] = followed[other];
                    }
                }
            }
            compactCombinations.push_back(std::vector<size_t>(numberWindings, 0));
            for (size_t w = 0; w < numberWindings; ++w) {
                std::vector<std::vector<size_t>> extended;
                for (const auto& combination : compactCombinations) {
                    for (size_t index = 0; index < (followed[w] == w ? wireCoilPerWinding[w].size() : 1); ++index) {
                        extended.push_back(combination);
                        extended.back()[w] = followed[w] == w ? index : std::min(combination[followed[w]], wireCoilPerWinding[w].size() - 1);
                    }
                }
                compactCombinations = std::move(extended);
            }
            auto room_of = [&](const std::vector<size_t>& combination) {
                double room = 0;
                for (size_t w = 0; w < numberWindings; ++w) {
                    room -= wireCoilPerWinding[w][combination[w]].second;
                }
                return room;
            };
            std::stable_sort(compactCombinations.begin(), compactCombinations.end(),
                             [&](const auto& left, const auto& right) { return room_of(left) < room_of(right); });
            const size_t kMaximumCompactCombinations = 300;
            if (compactCombinations.size() > kMaximumCompactCombinations) {
                logEntry("Trying the " + std::to_string(kMaximumCompactCombinations) + " most compact of " +
                         std::to_string(compactCombinations.size()) + " wire combinations", "CoilAdviser", 2);
                compactCombinations.resize(kMaximumCompactCombinations);
            }
            currentWireIndexPerWinding = compactCombinations.front();
            timeout = static_cast<int>(compactCombinations.size());
        }
        const size_t kMaxConsecutiveFailuresWithNoSuccess = std::max<size_t>({25, totalCandidates, compactCombinations.size()});
        size_t consecutiveFailures = 0;
        const size_t windPoolSize = maximumNumberResults * kWoundCoilPoolMultiplier;

        // Alf, 2026-11-02: "lead planning should only be for the final survivor candidates, the ones
        // that are accepted and will be returned to the user". With real winding geometry on, the
        // candidates are wound and ranked with the real geometry's crossing stations but without
        // connection lead planning (Coil::set_connection_lead_planning); the coils about to be
        // returned are wound again with their leads planned (select_real_windable, windWithPlannedLeads
        // below), and a coil whose planned wind fails is refused with its reason.
        const bool planLeadsOnlyForReturnedCoils = settings.get_coil_use_real_winding_geometry();
        mas.get_mutable_magnetic().get_mutable_coil().set_connection_lead_planning(!planLeadsOnlyForReturnedCoils);
        // How each pooled coil was wound (its section proportions), keyed by its reference, so that a
        // returned coil is wound again exactly as it was ranked, now with its leads planned.
        std::map<std::string, std::vector<double>> woundProportionsByReference;

        // ABT #1699: with real winding geometry on, the real winder refuses a layout it cannot close
        // layer by layer by throwing COIL_WINDING_ERROR (the crossing stations, or the connection-lead
        // blocking when the leads are planned, do not converge). That is the candidate's verdict, the
        // same one real_winding_refusal returns for it, not the adviser's: it comes back in
        // `realWinderRefusal` and the walk goes on. Any other exception, and this one with the
        // setting off, propagates. ABT #3536: a layout the winder refuses by rule does not fit
        // (Coil::get_winding_refusal_reason), and its reason comes back the same way, in both modes.
        auto windCandidate = [&](Coil& candidateCoil, const std::vector<double>& proportions, std::string* realWinderRefusal) -> bool {
            // The setting is read before the try: in the WASM build (-fwasm-exceptions) a handler that reads
            // the thread_local Settings compiled to '__cxa_begin_catch; unreachable', so every real-winder
            // refusal trapped the web's core and magnetic advisers (same pattern as ABT #2542).
            const bool realWindingGeometry = settings.get_coil_use_real_winding_geometry();
            // ABT #3668: a request this call already wound is answered as it was (KeptWinds).
            std::string request;
            if (activeKeptWinds != nullptr) {
                request = candidateCoil.describe_wind_request(proportions, pattern, repetitions);
                if (const auto kept = activeKeptWinds->byRequest.find(request); kept != activeKeptWinds->byRequest.end()) {
                    candidateCoil = kept->second.coil;
                    if (kept->second.refusal) {
                        *realWinderRefusal = kept->second.refusal.value();
                    }
                    if (kept->second.reason) {
                        _lastWindingRefusals.emplace(kept->second.reason.value(), *realWinderRefusal);
                    }
                    return kept->second.fits;
                }
            }
            auto keep = [&](bool fits, std::optional<WindingRefusalReason> reason, bool wroteRefusal) {
                if (activeKeptWinds == nullptr) {
                    return;
                }
                auto& winds = *activeKeptWinds;
                if (winds.insertionOrder.size() == keptWindsCapacity) {
                    winds.byRequest.erase(winds.insertionOrder.front());
                    winds.insertionOrder.erase(winds.insertionOrder.begin());
                }
                KeptWind kept{candidateCoil, fits, std::nullopt, reason};
                if (wroteRefusal) {
                    kept.refusal = *realWinderRefusal;
                }
                winds.insertionOrder.push_back(request);
                winds.byRequest.emplace(std::move(request), std::move(kept));
            };
            try {
                const bool fits = candidateCoil.wind(proportions, pattern, repetitions);
                std::optional<WindingRefusalReason> recordedReason;
                if (const auto refusalReason = candidateCoil.get_winding_refusal_reason()) {
                    *realWinderRefusal = candidateCoil.get_last_fit_failure();
                    _lastWindingRefusals.emplace(refusalReason.value(), *realWinderRefusal);
                    recordedReason = refusalReason;
                }
                keep(fits, recordedReason, bool(recordedReason));
                return fits;
            }
            catch (const CoilException& e) {
                if (e.code() != ErrorCode::COIL_WINDING_ERROR || !realWindingGeometry) {
                    throw;
                }
                *realWinderRefusal = e.what();
                keep(false, std::nullopt, true);
                return false;
            }
        };
        // The checks a wound coil passes before it is pooled, and again when it is wound with its
        // leads planned. Returns why the coil is refused, or nothing.
        auto woundCoilRefusal = [&](Mas& woundMas) -> std::optional<std::string> {
            woundMas.get_mutable_magnetic().get_mutable_coil().delimit_and_compact();
            woundMas.get_mutable_magnetic().set_coil(woundMas.get_mutable_magnetic().get_mutable_coil());
            // For toroids the angular fill is the binding constraint: all section
            // angular extents (dimensions[1], in degrees) must sum to ≤ 360°.
            if (core.get_functional_description().get_type() == CoreType::TOROIDAL) {
                double totalAngle = 0.0;
                auto sectionsDesc = woundMas.get_magnetic().get_coil().get_sections_description();
                if (sectionsDesc) {
                    for (const auto& sec : sectionsDesc.value()) {
                        totalAngle += sec.get_dimensions()[1];
                    }
                }
                if (totalAngle > 360.0) {
                    return "its sections span " + std::to_string(totalAngle) + " degrees of the toroid's 360";
                }
            }
            // ABT #838: the copper fitting is not the whole coil -- the insulation sections and
            // layers the description carries must fit the window too (the wind's own verdict
            // tests turns only). A coil whose outer insulation wrap ends past the window edge
            // is not buildable and is not returned; the walk goes on to the next combination.
            else if (!woundMas.get_mutable_magnetic().get_mutable_coil().are_insulation_layers_inside_winding_window()) {
                const auto& insulationEscape = woundMas.get_mutable_magnetic().get_mutable_coil().get_last_fit_failure();
                if (_diagnosisInsulationOutsideWindow++ == 0) {
                    _diagnosisInsulationOutsideWindowReason = insulationEscape;
                }
                logEntry("Wound candidate refused: " + insulationEscape, "CoilAdviser", 2);
                return insulationEscape;
            }
            return std::nullopt;
        };

        // Keep the coils with the lowest losses (core + ohmic, skin and proximity winding
        // losses), as MKF's MagneticFilterLosses computes them on the wound coil: the wire
        // ranking before winding cannot see the proximity field of the real layer stack.
        // A coil whose losses MKF cannot evaluate (the material's loss fit does not cover the
        // frequency, the thermal network does not converge, the filter refuses the coil) has
        // no loss to rank by: it is dropped from the ranking with its reason logged, and no
        // loss is invented for it.
        // A coil whose core saturates at the temperature its own losses heat it to is a
        // different case: that is a verdict on the design, as in the saturation filter (ABT
        // #1740), so the coil is REJECTED, here and in the unranked return below (ABT #838, Alf
        // 2026-10-12). The loss filter refuses it with the saturating operating point's solved
        // losses in its outputs, and the verdict is the saturation check analyze_results makes
        // on them (ABT #1855: the loss solve no longer throws for a saturated core).
        MagneticFilterLosses lossesFilter;
        struct RankingLosses {
            enum class Kind { RANKED, UNRANKED, REJECTED } kind;
            double losses = 0;
            std::string reason;
            bool saturatesOnlyFromHeat = false;  // REJECTED only
        };
        auto evaluate_ranking_losses = [&](Mas& woundMas) -> RankingLosses {
            // A solve that ended without losses to rank by says the same of the same coil (_unrankableCoils).
            const std::string solveKey = woundMas.get_magnetic().get_coil().describe_wound_coil(sectionProportions, pattern, repetitions);
            if (const auto unrankable = _unrankableCoils.find(solveKey); unrankable != _unrankableCoils.end()) {
                return {unrankable->second.saturates ? RankingLosses::Kind::REJECTED : RankingLosses::Kind::UNRANKED, 0, unrankable->second.reason,
                        unrankable->second.saturatesOnlyFromHeat};
            }
            if (const auto ranked = _rankedCoilLosses.find(solveKey); ranked != _rankedCoilLosses.end()) {
                return {RankingLosses::Kind::RANKED, ranked->second, ""};
            }
            // The same evaluation the temperature gate (ABT #1394) makes, from one shared helper.
            std::vector<Outputs> lossesOutputs;
            auto evaluation = evaluate_wound_coil_losses(lossesFilter, woundMas, lossesOutputs);
            // A reason that names the coil is its own.
            if (evaluation.kind != WoundCoilLosses::Kind::EVALUATED &&
                evaluation.reason.find(woundMas.get_mutable_magnetic().get_reference()) == std::string::npos) {
                _unrankableCoils.emplace(solveKey, UnrankableCoil{evaluation.kind == WoundCoilLosses::Kind::SATURATES, evaluation.reason,
                                                                       evaluation.saturatesOnlyFromHeat});
            }
            if (evaluation.kind == WoundCoilLosses::Kind::EVALUATED) {
                _rankedCoilLosses.emplace(solveKey, evaluation.losses);
                return {RankingLosses::Kind::RANKED, evaluation.losses, ""};
            }
            if (evaluation.kind == WoundCoilLosses::Kind::SATURATES) {
                return {RankingLosses::Kind::REJECTED, 0, evaluation.reason, evaluation.saturatesOnlyFromHeat};
            }
            return {RankingLosses::Kind::UNRANKED, 0, evaluation.reason};
        };
        auto describe_wound_coil = [](Mas& woundMas) {
            return "Wound coil '" + woundMas.get_mutable_magnetic().get_reference() + "' (material " +
                   woundMas.get_mutable_magnetic().get_mutable_core().resolve_material().get_name() + ", " +
                   describe_operating_frequencies(woundMas.get_inputs()) + ")";
        };
        // ABT #3691: a coil's losses with NEUTRAL_WINDOW_WANG, to order the pool (see screens_pool_with_neutral_window_wang).
        // A screen's verdict (refused, saturating) is never the coil's: such a coil goes after the screened ones and its full
        // evaluation judges it.
        std::map<std::string, std::optional<double>> screenedLossesByCoil;
        auto screening_losses = [&](Mas& woundMas) -> std::optional<double> {
            const std::string solveKey = woundMas.get_magnetic().get_coil().describe_wound_coil(sectionProportions, pattern, repetitions);
            if (const auto screened = screenedLossesByCoil.find(solveKey); screened != screenedLossesByCoil.end()) {
                return screened->second;
            }
            SettingsGuard<WindingLossesModelSets> wang(settings, &Settings::get_winding_losses_model_set, &Settings::set_winding_losses_model_set,
                                                       WindingLossesModelSets::NEUTRAL_WINDOW_WANG);
            std::vector<Outputs> lossesOutputs;
            auto evaluation = evaluate_wound_coil_losses(lossesFilter, woundMas, lossesOutputs);
            const auto losses = evaluation.kind == WoundCoilLosses::Kind::EVALUATED ? std::optional<double>(evaluation.losses) : std::nullopt;
            screenedLossesByCoil.emplace(solveKey, losses);
            return losses;
        };
        // Puts `pool` in ranking order, by losses when it holds more coils than are returned (or in
        // winding order when nothing could be ranked); returns whether it was ranked by losses.
        // ABT #3691: the pool is ordered by the screen first, and evaluated in full in that order only until
        // maximumNumberResults coils rank; those are ordered by their full losses, and the coils the walk did not need
        // follow in the screen's order. Every coil that is returned ranked carries its full losses: the screen only spares
        // the full evaluation of coils it places behind them (Boost IEC 319 s -> 174 s; top coil unchanged on 15 of 15
        // adviser inputs, the sixth of six different on 3).
        auto rank_pool = [&](std::vector<Mas>& pool) -> bool {
            const bool rankedByLosses = pool.size() > maximumNumberResults;
            if (rankedByLosses) {
                std::vector<std::pair<size_t, double>> screened;
                std::vector<size_t> unscreened;
                // A coil without the screen is ordered by its full evaluation, made once here.
                std::vector<std::optional<RankingLosses>> fullPerIndex(pool.size());
                for (size_t index = 0; index < pool.size(); ++index) {
                    if (!screens_pool_with_neutral_window_wang(pool[index].get_magnetic())) {
                        fullPerIndex[index] = evaluate_ranking_losses(pool[index]);
                        if (fullPerIndex[index]->kind == RankingLosses::Kind::RANKED) {
                            screened.push_back({index, fullPerIndex[index]->losses});
                        }
                        else {
                            unscreened.push_back(index);
                        }
                    }
                    else if (const auto losses = screening_losses(pool[index])) {
                        screened.push_back({index, losses.value()});
                    }
                    else {
                        unscreened.push_back(index);
                    }
                }
                stable_sort_by_index(screened, [](const std::pair<size_t, double>& left, const std::pair<size_t, double>& right) {
                    return left.second < right.second;
                });
                std::vector<size_t> screenOrder;
                for (const auto& [index, losses] : screened) {
                    screenOrder.push_back(index);
                }
                screenOrder.insert(screenOrder.end(), unscreened.begin(), unscreened.end());

                std::vector<std::pair<Mas, double>> masesWithLosses;
                std::vector<Mas> masesUnranked;
                std::vector<Mas> masesNotEvaluated;
                for (size_t index : screenOrder) {
                    auto& woundMas = pool[index];
                    if (masesWithLosses.size() >= maximumNumberResults) {
                        masesNotEvaluated.push_back(woundMas);
                        continue;
                    }
                    auto evaluated = fullPerIndex[index] ? fullPerIndex[index].value() : evaluate_ranking_losses(woundMas);
                    if (evaluated.kind == RankingLosses::Kind::RANKED) {
                        masesWithLosses.push_back({woundMas, evaluated.losses});
                        continue;
                    }
                    if (evaluated.kind == RankingLosses::Kind::REJECTED) {
                        ++_woundCoilRejections[evaluated.saturatesOnlyFromHeat ? WoundCoilRejection::SATURATION_FROM_HEAT
                                                                                : WoundCoilRejection::SATURATION];
                        logEntry(describe_wound_coil(woundMas) + " rejected: " + evaluated.reason, "CoilAdviser", 3);
                        if (_diagnosisSaturationRejections++ == 0) {
                            _diagnosisSaturationRejection = describe_wound_coil(woundMas) + ": " + evaluated.reason;
                        }
                        continue;
                    }
                    masesUnranked.push_back(woundMas);
                    logEntry(describe_wound_coil(woundMas) + " dropped from the loss ranking: its losses could not be evaluated: " +
                             evaluated.reason, "CoilAdviser", 1);
                }
                if (masesWithLosses.empty()) {
                    // Nothing to rank by: the core keeps its coils in the order they were wound
                    // (the order before the loss ranking existed), and the log says why.
                    logEntry("None of the " + std::to_string(pool.size()) + " wound coils on core '" +
                             mas.get_mutable_magnetic().get_mutable_core().get_shape_name() +
                             "' could be ranked by losses; returning them in winding order, unranked" +
                             (masesUnranked.size() < pool.size()
                                  ? ", without the " + std::to_string(pool.size() - masesUnranked.size()) +
                                        " whose core saturates"
                                  : std::string()),
                             "CoilAdviser", 1);
                    pool = std::move(masesUnranked);
                }
                else {
                    stable_sort_by_index(masesWithLosses, [](const std::pair<Mas, double>& left, const std::pair<Mas, double>& right) {
                        return left.second < right.second;
                    });
                    pool.clear();
                    for (auto& [rankedMas, losses] : masesWithLosses) {
                        pool.push_back(std::move(rankedMas));
                    }
                    for (auto& notEvaluated : masesNotEvaluated) {
                        pool.push_back(std::move(notEvaluated));
                    }
                }
            }
            return rankedByLosses;
        };

        // Alf, 2026-11-02: the coils about to be returned are wound again, exactly as they were ranked
        // (same wires, section proportions, pattern and repetitions) but now with their connection
        // leads planned, and pass the same checks as when they were pooled. When a pool was ranked
        // by losses, the losses are evaluated again on the planned wind: a coil whose core then
        // saturates is refused, and the returned coils are ordered by their planned losses, so no
        // number from the unplanned wind reaches the caller.
        // A full pool is ranked and walked at once (accept_pool), and the wire walk resumes past it
        // while fewer than maximumNumberResults coils are accepted: a pool whose coils all fail once
        // their leads are planned does not end the search.
        std::map<std::string, RankingLosses> plannedLossesByReference;
        bool lossesRankAcceptedCoils = false;
        auto windWithPlannedLeads = [&](Mas& candidate) -> std::optional<std::string> {
            auto& candidateCoil = candidate.get_mutable_magnetic().get_mutable_coil();
            candidateCoil.set_connection_lead_planning(true);
            const auto reference = candidate.get_mutable_magnetic().get_reference();
            auto woundProportions = woundProportionsByReference.find(reference);
            if (woundProportions == woundProportionsByReference.end()) {
                throw std::logic_error("CoilAdviser: pooled coil '" + reference + "' has no record of the proportions it was wound with");
            }
            candidateCoil.reset_insulation();
            const std::string windKey = candidateCoil.describe_wind_request(woundProportions->second, pattern, repetitions);
            if (const auto refused = _refusedPlannedWinds.find(windKey); refused != _refusedPlannedWinds.end()) {
                return refused->second;   // its typed reason, if it had one, is in _lastWindingRefusals since the first time
            }
            std::string realWinderRefusal;
            if (!windCandidate(candidateCoil, woundProportions->second, &realWinderRefusal)) {
                const std::string refusal = !realWinderRefusal.empty() ? realWinderRefusal
                    : "with its connection leads planned it does not fit: " +
                      (candidateCoil.get_last_fit_failure().empty() ? std::string("the winder returned no fitting layout")
                                                                   : candidateCoil.get_last_fit_failure());
                _refusedPlannedWinds.emplace(windKey, refusal);
                return refusal;
            }
            if (auto refusal = woundCoilRefusal(candidate)) {
                return "with its connection leads planned, " + refusal.value();
            }
            // ABT #2274 (Alf, 2026-11-05: "move it there"): the turns lifted over the Z returns are judged
            // against the core here, on the wind that planned the leads, before its losses are evaluated:
            // the same judgement real_winding_refusal makes on the stored form, refused as a planned wind.
            if (auto refusal = ride_over_core_refusal(candidate.get_mutable_magnetic().get_mutable_coil())) {
                return "with its connection leads planned, " + refusal.value();
            }
            if (lossesRankAcceptedCoils) {
                auto evaluated = evaluate_ranking_losses(candidate);
                if (evaluated.kind == RankingLosses::Kind::REJECTED) {
                    return "with its connection leads planned, " + evaluated.reason;
                }
                if (evaluated.kind == RankingLosses::Kind::UNRANKED) {
                    logEntry(describe_wound_coil(candidate) + " with its connection leads planned: its losses could not be evaluated: " +
                             evaluated.reason, "CoilAdviser", 1);
                }
                plannedLossesByReference[reference] = evaluated;
            }
            return std::nullopt;
        };
        std::vector<Mas> acceptedCoils;
        auto accept_pool = [&]() {
            if (rank_pool(masesWithCoil)) {
                lossesRankAcceptedCoils = true;
            }
            auto accepted = select_real_windable(std::move(masesWithCoil), maximumNumberResults - acceptedCoils.size(), windWithPlannedLeads);
            masesWithCoil.clear();
            std::move(accepted.begin(), accepted.end(), std::back_inserter(acceptedCoils));
        };

        size_t pooledCoils = 0;
        while (true) {

            std::vector<Winding> windings;

            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                windings.push_back(wireCoilPerWinding[windingIndex][currentWireIndexPerWinding[windingIndex]].first);
            }

            // Wound-together windings (e.g. center-tapped LLC secondary halves)
            // share a single section and must have matching wire + parallels
            // for the Coil virtualization step to merge them. The wire adviser
            // runs per-winding and may pick different wires, so copy the wire
            // and numberParallels from the first member of each wound_with
            // group to every other member.
            for (size_t wIdx = 0; wIdx < windings.size(); ++wIdx) {
                const auto& wwOpt = windings[wIdx].get_wound_with();
                if (!wwOpt || wwOpt->empty()) continue;
                const std::string& partnerName = wwOpt.value().front();
                for (size_t pIdx = 0; pIdx < windings.size(); ++pIdx) {
                    if (windings[pIdx].get_name() == partnerName) {
                        windings[wIdx].set_wire(windings[pIdx].get_wire());
                        windings[wIdx].set_number_parallels(windings[pIdx].get_number_parallels());
                        WireAdviser::copy_lead_conductors(windings[pIdx], windings[wIdx]);  // ABT #1496: and its lead
                        break;
                    }
                }
            }

            // CMC / multi-winding DMC: mirror winding[0] wire + parallels to
            // every other winding. Both topologies are coupled inductors where
            // every phase carries identical line current, so the wire spec must
            // match across windings. The wire adviser runs per-winding, and
            // with identical operating points usually converges on the same
            // pick anyway — but nothing in the WireAdviser enforces this, so
            // pin it here.
            if ((isCmc || isDmcMultiWinding) && !windings.empty()) {
                const auto& w0 = windings[0];
                for (size_t wIdx = 1; wIdx < windings.size(); ++wIdx) {
                    windings[wIdx].set_wire(w0.get_wire());
                    windings[wIdx].set_number_parallels(w0.get_number_parallels());
                    WireAdviser::copy_lead_conductors(w0, windings[wIdx]);  // ABT #1496: and its lead
                }
            }

            mas.get_mutable_magnetic().get_mutable_coil().set_functional_description(windings);

            // We have new wires combination, we need to restart insulation each time and let it compute it again
            mas.get_mutable_magnetic().get_mutable_coil().reset_insulation();
            _diagnosisWindAttempts++;
            // The real winder's refusal is counted and logged; the walk goes on (see windCandidate).
            auto windPoolCandidate = [&](const std::vector<double>& proportions) -> bool {
                std::string realWinderRefusal;
                const bool woundNow = windCandidate(mas.get_mutable_magnetic().get_mutable_coil(), proportions, &realWinderRefusal);
                if (!realWinderRefusal.empty()) {
                    if (_diagnosisRealWindingRefusals++ == 0) {
                        _diagnosisRealWindingRefusal = realWinderRefusal;
                    }
                    logEntry("Candidate refused by the real winder: " + realWinderRefusal, "CoilAdviser", 2);
                }
                return woundNow;
            };
            std::vector<double> woundProportions = sectionProportions;
            bool wound = windPoolCandidate(sectionProportions);
            bool packable = true;
            if (!wound) {
                // ABT #415 RECOVERY: the fixed equal shares above are decided before any wire is
                // known, so a section can receive a wire it cannot pack (sections partition a fixed
                // window and adapt to each other's widths). When that layout fails, re-proportion
                // the sections for THIS wire combination — each winding's share sized for its own
                // wire (plus its connection-lead reservation when real winding geometry is on) —
                // and wind again, unless the whole-turn quantisation guard certifies the
                // re-proportioned layout as unpackable too. Equal shares stay the FIRST attempt so
                // every previously-working design keeps its exact historical layout; the recovery
                // only runs where the old path produced nothing.
                auto combinationProportions = calculate_winding_window_proportion_per_wire_combination(
                    windings, sectionProportions, mas.get_mutable_magnetic().get_mutable_coil(), pattern, repetitions);
                packable = combination_is_packable(windings, combinationProportions,
                                                   mas.get_mutable_magnetic().get_mutable_coil(), pattern, repetitions);
                if (packable && combinationProportions != sectionProportions) {
                    mas.get_mutable_magnetic().get_mutable_coil().reset_insulation();
                    woundProportions = combinationProportions;
                    wound = windPoolCandidate(combinationProportions);
                }
                else if (!packable) {
                    _diagnosisGuardSkips++;
                }
            }
            if (wound) {
                consecutiveFailures = 0;
            }
            else {
                consecutiveFailures++;
                if (packable && !narrowedSections && narrowedSectionsTries < kNarrowedSectionsTries) {
                    // The sections this combination's own insulation leaves: built as the wind builds them for these
                    // wires, on the shares the sections were advised with. A combination whose insulation leaves no
                    // section at all (its margin fills the window) is not counted.
                    auto coilOfTheseWires = mas.get_magnetic().get_coil();
                    coilOfTheseWires.set_turns_description(std::nullopt);
                    coilOfTheseWires.set_layers_description(std::nullopt);
                    coilOfTheseWires.set_sections_description(std::nullopt);
                    coilOfTheseWires.set_groups_description(std::nullopt);
                    coilOfTheseWires.reset_insulation();
                    coilOfTheseWires.set_strict(false);
                    coilOfTheseWires.calculate_insulation();
                    const bool laidSections = coilOfTheseWires.wind_by_sections(sectionProportions, pattern, repetitions);
                    if (laidSections && coilOfTheseWires.get_sections_description()) {
                        narrowedSectionsTries++;
                        coilOfTheseWires.delimit_and_compact();
                        auto sectionsOfTheseWires = coilOfTheseWires.get_sections_description().value();
                        if (sectionsOfTheseWires.size() == sections.size() &&
                            conduction_area_of(sectionsOfTheseWires) < conduction_area_of(sections) * (1 - 1e-9)) {
                            narrowedSections = sectionsOfTheseWires;
                        }
                    }
                }
                // ABT #415: keep the failing constraint of the CLOSEST losing candidate — the one
                // whose worst over-subscription is smallest — so an empty result can name what
                // defeated the best attempt instead of "Managed to wind 0 coils".
                if (packable) {
                    auto& failedCoil = mas.get_mutable_magnetic().get_mutable_coil();
                    double worstOverfill = std::numeric_limits<double>::max();
                    std::string failure = "no sections could be built";
                    if (failedCoil.get_sections_description()) {
                        if (!failedCoil.get_layers_description()) {
                            failure = "sections built but no layers fit";
                        }
                        else {
                            // Mirror are_sections_and_layers_fitting's three gates so the diagnosis
                            // names the ACTUAL rejecting quantity: per-section fill, the layers'
                            // stacked extent along each of the section's two axes, and per-layer
                            // fill. MAS getters return by value: bind before iterating.
                            worstOverfill = 0;
                            failure = "wound, but a fitting check rejected it";
                            auto failedSections = failedCoil.get_sections_description().value();
                            for (const auto& section : failedSections) {
                                if (section.get_type() != ElectricalType::CONDUCTION || !section.get_filling_factor()) {
                                    continue;
                                }
                                double sectionFill = section.get_filling_factor().value();
                                if (sectionFill > worstOverfill) {
                                    worstOverfill = sectionFill;
                                    failure = "section '" + section.get_name() + "' over-subscribed (fill "
                                        + std::to_string(sectionFill) + ")";
                                }
                                double overlappingStack = failedCoil.overlapping_filling_factor(section);
                                if (overlappingStack > worstOverfill) {
                                    worstOverfill = overlappingStack;
                                    failure = "section '" + section.get_name() + "': stacked layers exceed its width (factor "
                                        + std::to_string(overlappingStack) + ")";
                                }
                                double contiguousStack = failedCoil.contiguous_filling_factor(section);
                                if (contiguousStack > worstOverfill) {
                                    worstOverfill = contiguousStack;
                                    failure = "section '" + section.get_name() + "': stacked layers exceed its height (factor "
                                        + std::to_string(contiguousStack) + ")";
                                }
                            }
                            auto failedLayers = failedCoil.get_layers_description().value();
                            for (const auto& layer : failedLayers) {
                                if (layer.get_type() == ElectricalType::CONDUCTION && layer.get_filling_factor()
                                    && layer.get_filling_factor().value() > worstOverfill) {
                                    worstOverfill = layer.get_filling_factor().value();
                                    failure = "layer '" + layer.get_name() + "' over-subscribed (fill "
                                        + std::to_string(worstOverfill) + ")";
                                }
                            }
                            // All factors within bounds means the fitting gates PASSED — the wind
                            // failed later, at the turns stage. Say so instead of naming a factor
                            // that did not reject anything.
                            if (worstOverfill <= 1.0000005 && !failedCoil.get_turns_description()) {
                                failure = "sections and layers fit (worst factor "
                                    + std::to_string(worstOverfill) + ") but no turns were built";
                            }
                        }
                    }
                    if (worstOverfill < _diagnosisBestOverfill) {
                        _diagnosisBestOverfill = worstOverfill;
                        _diagnosisBestFailure = failure;
                    }
                    else if (_diagnosisBestFailure.empty()) {
                        _diagnosisBestFailure = failure;
                    }
                }
            }

            if (wound) {
                wound = !woundCoilRefusal(mas);

                if (wound) {
                    if (!mas.get_mutable_magnetic().get_manufacturer_info()) {
                        MagneticManufacturerInfo manufacturerInfo;
                        mas.get_mutable_magnetic().set_manufacturer_info(manufacturerInfo);
                    }
                    auto info = mas.get_mutable_magnetic().get_manufacturer_info().value();
                    auto auxReference = reference;
                    auxReference += std::to_string(wiresIndex);
                    info.set_reference(auxReference);
                    mas.get_mutable_magnetic().set_manufacturer_info(info);

                    woundProportionsByReference[auxReference] = woundProportions;
                    masesWithCoil.push_back(mas);
                    pooledCoils++;
                    wiresIndex++;
                    if (masesWithCoil.size() == windPoolSize) {
                        if (!planLeadsOnlyForReturnedCoils) {
                            break;
                        }
                        accept_pool();
                        if (acceptedCoils.size() == maximumNumberResults) {
                            break;
                        }
                        logEntry("Resuming the wire walk: " + std::to_string(acceptedCoils.size()) + " of " +
                                 std::to_string(maximumNumberResults) + " coils accepted with their connection leads planned",
                                 "CoilAdviser", 2);
                    }
                }
            }
            // OPT early-exit: bail out if many consecutive failures with no
            // success so far. Score-ordered wire candidates mean if the
            // top-N can't fit, the rest almost certainly can't either.
            if (pooledCoils == 0 && consecutiveFailures >= kMaxConsecutiveFailuresWithNoSuccess) {
                break;
            }
            timeout--;
            if (timeout == 0) {
                break;
            }
            if (_compactWires) {
                if (++compactCombination == compactCombinations.size()) {
                    break;
                }
                currentWireIndexPerWinding = compactCombinations[compactCombination];
                continue;
            }
            // B18 FIX: score-guided wire advancement (advance winding with worst wire score)
            size_t lowestIndex = 0;
            double worstScore = std::numeric_limits<double>::max();
            for (size_t w = 0; w < numberWindings; ++w) {
                if (currentWireIndexPerWinding[w] + 1 < wireCoilPerWinding[w].size()) {
                    double score = wireCoilPerWinding[w][currentWireIndexPerWinding[w]].second;
                    if (score < worstScore) {
                        worstScore = score;
                        lowestIndex = w;
                    }
                }
            }

            bool anyAdvanceable = false; // COA-BUG-1 FIX
            for (size_t auxWindingIndex = 0; auxWindingIndex < numberWindings; ++auxWindingIndex) {
                if (currentWireIndexPerWinding[lowestIndex] < wireCoilPerWinding[lowestIndex].size() - 1) {
                    anyAdvanceable = true; // COA-BUG-1 FIX
                    break;
                }
                lowestIndex = (lowestIndex + 1) % currentWireIndexPerWinding.size();
            }

            if (!anyAdvanceable) break; // COA-BUG-1 FIX: all windings exhausted
            currentWireIndexPerWinding[lowestIndex]++;
        }
        // rank_pool puts masesWithCoil in ranking order (or winding order when nothing could be
        // ranked). The first maximumNumberResults are returned. ABT #1699: with real winding geometry on,
        // only coils the real winder builds from their stored form (MagneticFilterRealWinding) are
        // returned, walking the ranking until enough pass, so each candidate costs one real wind
        // only when it would otherwise be returned. With the setting off the returned coils are the
        // first maximumNumberResults, as before.
        auto with_narrowed_sections = [&](std::vector<Mas> found) {
            if (!narrowedSections || found.size() >= maximumNumberResults) {
                return found;
            }
            logEntry("Advising the wires again on the sections the first misfitting wires' insulation leaves", "CoilAdviser", 2);
            auto more = get_advised_coil_for_pattern(wires, masAsGiven, pattern, repetitions, solidInsulationRequirementsForWires,
                                                     maximumNumberResults - found.size(), reference, narrowedSections);
            // Numbered on from this walk's own coils, so no two coils of the pattern share a reference.
            size_t nextIndex = wiresIndex;
            for (auto& coil : more) {
                auto info = coil.get_mutable_magnetic().get_manufacturer_info().value();
                info.set_reference(reference + std::to_string(nextIndex++));
                coil.get_mutable_magnetic().set_manufacturer_info(info);
                found.push_back(std::move(coil));
            }
            return found;
        };
        if (!planLeadsOnlyForReturnedCoils) {
            rank_pool(masesWithCoil);
            masesWithCoil = select_real_windable(std::move(masesWithCoil), maximumNumberResults);
            logEntry("Managed to wind " + std::to_string(masesWithCoil.size()) + " coils", "CoilAdviser", 3);
            return with_narrowed_sections(std::move(masesWithCoil));
        }
        // The last pool, not full when the wire walk ended.
        if (!masesWithCoil.empty()) {
            accept_pool();
        }
        if (lossesRankAcceptedCoils) {
            // Ranked coils first, by their planned losses; those whose planned losses could not be
            // evaluated after them, in the order they were walked.
            stable_sort_by_index(acceptedCoils, [&](Mas& left, Mas& right) {
                const auto& leftLosses = plannedLossesByReference.at(left.get_mutable_magnetic().get_reference());
                const auto& rightLosses = plannedLossesByReference.at(right.get_mutable_magnetic().get_reference());
                const bool leftRanked = leftLosses.kind == RankingLosses::Kind::RANKED;
                const bool rightRanked = rightLosses.kind == RankingLosses::Kind::RANKED;
                if (leftRanked != rightRanked) {
                    return leftRanked;
                }
                return leftRanked && leftLosses.losses < rightLosses.losses;
            });
        }
        logEntry("Managed to wind " + std::to_string(acceptedCoils.size()) + " coils", "CoilAdviser", 3);

        return with_narrowed_sections(std::move(acceptedCoils));
    }

    std::vector<std::pair<Mas, double>> CoilAdviser::reject_coils_above_temperature_limit(std::vector<std::pair<Mas, double>> scoredMases) {
        MagneticFilterLosses lossesFilter;
        std::vector<std::pair<Mas, double>> kept;
        for (auto& [scoredMas, scoring] : scoredMases) {
            const std::string coilDescription = "Wound coil '" + scoredMas.get_mutable_magnetic().get_reference() + "' (material " +
                scoredMas.get_mutable_magnetic().get_mutable_core().resolve_material().get_name() + ", " +
                describe_operating_frequencies(scoredMas.get_inputs()) + ")";
            std::vector<Outputs> lossesOutputs;
            auto evaluation = evaluate_wound_coil_losses(lossesFilter, scoredMas, lossesOutputs);
            std::string rejection;
            if (evaluation.kind == WoundCoilLosses::Kind::EVALUATED) {
                const double maximumTemperature = resolve_maximum_design_temperature(scoredMas.get_mutable_inputs());
                MagneticFilterTemperature temperatureFilter(scoredMas.get_inputs(), maximumTemperature);
                auto [withinLimit, hotSpot] = temperatureFilter.evaluate_solved_outputs(lossesOutputs);
                const auto aboveInsulation = MagneticFilterTemperature::find_winding_above_insulation_classes(lossesOutputs);
                if (withinLimit) {
                    // ABT #3528: within the limit, but not if its winding runs above every insulation class.
                    if (!aboveInsulation) {
                        kept.push_back({std::move(scoredMas), scoring});
                        continue;
                    }
                    record_insulation_class_rejection(coilDescription, scoredMas.get_mutable_magnetic().get_reference(), aboveInsulation.value());
                    continue;
                }
                // Refused by the limit below; that its winding is also above every insulation class is recorded, typed.
                if (aboveInsulation) {
                    _insulationClassRejections.push_back({scoredMas.get_mutable_magnetic().get_reference(), aboveInsulation.value()});
                }
                // Alf, 2026-11-01: a core held at its material's data limit is reported as held, with the losses that
                // drove it there (the iterate before the hold), not those of the held state (at its Curie point,
                // paramagnetic, it loses almost nothing).
                std::string heldDescription;
                const auto& lossesBeforeHold = lossesFilter.get_last_losses_before_hold();
                for (size_t operatingPointIndex = 0; operatingPointIndex < lossesBeforeHold.size(); ++operatingPointIndex) {
                    if (!lossesBeforeHold[operatingPointIndex]) {
                        continue;
                    }
                    const auto& beforeHold = lossesBeforeHold[operatingPointIndex].value();
                    std::string limit;
                    switch (beforeHold.heldAt.source) {
                        case CoreDataCeilingSource::CURIE_TEMPERATURE: limit = "its Curie point"; break;
                        case CoreDataCeilingSource::PERMEABILITY_TABLE_END: limit = "the end of its permeability data"; break;
                        case CoreDataCeilingSource::STEINMETZ_TEMPERATURE_FACTOR_END: limit = "the end of its loss data"; break;
                    }
                    if (!beforeHold.windingLosses) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                            "Temperature gate: the iterate before the core was held at its data limit has no winding losses");
                    }
                    const double coreLossesBeforeHold = beforeHold.coreLosses.get_core_losses();
                    const double windingLossesBeforeHold = beforeHold.windingLosses->get_winding_losses();
                    heldDescription += std::string(heldDescription.empty() ? "" : "; ") + "in the " +
                        describe_operating_point_for_people(scoredMas.get_inputs().get_operating_points()[operatingPointIndex], operatingPointIndex) +
                        " its core is held at its material's data limit, " + limit + " (" +
                        format_significant(beforeHold.heldAt.temperature) + " C); before the hold, with the core at " +
                        format_significant(beforeHold.coreLosses.get_temperature()) + " C, its losses were " +
                        format_quantity(coreLossesBeforeHold + windingLossesBeforeHold, "W") + " (core " +
                        format_quantity(coreLossesBeforeHold, "W") + ", winding " + format_quantity(windingLossesBeforeHold, "W") + ")";
                }
                if (heldDescription.empty()) {
                    rejection = "its hot spot reaches " + format_significant(hotSpot) + " C" + " with " +
                                format_quantity(evaluation.losses, "W") + " of losses, above the " +
                                format_significant(maximumTemperature) + " C limit";
                }
                else {
                    rejection = "its hot spot reaches at least " + format_significant(hotSpot) + " C, above the " +
                                format_significant(maximumTemperature) + " C limit: " + heldDescription;
                }
            }
            else if (evaluation.kind == WoundCoilLosses::Kind::NOT_EVALUABLE) {
                // Alf, 2026-10-31: a coil whose losses cannot be evaluated has no temperature the limit could accept,
                // so the gate rejects it, with the reason, rather than passing it unjudged.
                rejection = "its losses cannot be evaluated, so its temperature cannot be held to the limit: " + evaluation.reason;
            }
            else if (evaluation.kind == WoundCoilLosses::Kind::NO_THERMAL_OPERATING_POINT) {
                rejection = "it has no thermal operating point under the temperature limit: " + evaluation.reason;
            }
            else {
                rejection = evaluation.reason;
            }
            switch (evaluation.kind) {
                case WoundCoilLosses::Kind::EVALUATED: ++_woundCoilRejections[WoundCoilRejection::TEMPERATURE_LIMIT]; break;
                case WoundCoilLosses::Kind::NOT_EVALUABLE: ++_woundCoilRejections[WoundCoilRejection::LOSSES_NOT_EVALUABLE]; break;
                case WoundCoilLosses::Kind::NO_THERMAL_OPERATING_POINT: ++_woundCoilRejections[WoundCoilRejection::NO_THERMAL_OPERATING_POINT]; break;
                case WoundCoilLosses::Kind::SATURATES:
                    ++_woundCoilRejections[evaluation.saturatesOnlyFromHeat ? WoundCoilRejection::SATURATION_FROM_HEAT : WoundCoilRejection::SATURATION];
                    break;
            }
            logEntry(coilDescription + " rejected: " + rejection, "CoilAdviser", 2);
            _temperatureRejections.push_back({scoredMas.get_mutable_magnetic().get_reference(), "rejected by the temperature limit: " + rejection});
            if (_diagnosisTemperatureRejections++ == 0) {
                _diagnosisTemperatureRejection = coilDescription + ": " + rejection;
            }
        }
        return kept;
    }

    void CoilAdviser::record_insulation_class_rejection(const std::string& coilDescription, const std::string& reference,
                                                        const WindingAboveInsulationClasses& verdict) {
        const std::string rejection = "its winding runs above every insulation class: " + verdict.describe();
        ++_woundCoilRejections[WoundCoilRejection::INSULATION_CLASS];
        logEntry(coilDescription + " rejected: " + rejection, "CoilAdviser", 2);
        _insulationClassRejections.push_back({reference, verdict});
        _temperatureRejections.push_back({reference, "rejected: " + rejection});
        if (_diagnosisTemperatureRejections++ == 0) {
            _diagnosisTemperatureRejection = coilDescription + ": " + rejection;
        }
    }

    std::vector<std::pair<Mas, double>> CoilAdviser::reject_coils_above_insulation_classes(std::vector<std::pair<Mas, double>> scoredMases) {
        MagneticFilterLosses lossesFilter;
        std::vector<std::pair<Mas, double>> kept;
        for (auto& [scoredMas, scoring] : scoredMases) {
            std::vector<Outputs> lossesOutputs;
            // Evaluated on a copy, as order_coils_by_losses does: the coil kept is the coil as it was wound and scored.
            auto evaluatedMas = scoredMas;
            auto evaluation = evaluate_wound_coil_losses(lossesFilter, evaluatedMas, lossesOutputs);
            if (evaluation.kind == WoundCoilLosses::Kind::EVALUATED) {
                if (auto aboveInsulation = MagneticFilterTemperature::find_winding_above_insulation_classes(lossesOutputs)) {
                    const std::string coilDescription = "Wound coil '" + scoredMas.get_mutable_magnetic().get_reference() + "' (material " +
                        scoredMas.get_mutable_magnetic().get_mutable_core().resolve_material().get_name() + ", " +
                        describe_operating_frequencies(scoredMas.get_inputs()) + ")";
                    record_insulation_class_rejection(coilDescription, scoredMas.get_mutable_magnetic().get_reference(), aboveInsulation.value());
                    continue;
                }
            }
            kept.push_back({std::move(scoredMas), scoring});
        }
        return kept;
    }

    std::vector<Mas> CoilAdviser::select_real_windable(std::vector<Mas> rankedMases, size_t maximumNumberResults,
                                                       const std::function<std::optional<std::string>(Mas&)>& finalWind) {
        if (!settings.get_coil_use_real_winding_geometry()) {
            if (rankedMases.size() > maximumNumberResults) {
                rankedMases.erase(rankedMases.begin() + maximumNumberResults, rankedMases.end());
            }
            return rankedMases;
        }
        MagneticFilterRealWinding realWindingFilter;
        std::vector<Mas> selected;
        for (auto& rankedMas : rankedMases) {
            if (selected.size() == maximumNumberResults) {
                break;
            }
            if (finalWind) {
                if (auto refusal = finalWind(rankedMas)) {
                    if (_diagnosisRealWindingRefusals++ == 0) {
                        _diagnosisRealWindingRefusal = refusal.value();
                    }
                    logEntry("Wound coil '" + rankedMas.get_mutable_magnetic().get_reference() +
                             "' refused when wound with its connection leads planned: " + refusal.value(), "CoilAdviser", 2);
                    continue;
                }
            }
            if (realWindingFilter.evaluate_magnetic(&rankedMas.get_mutable_magnetic(), &rankedMas.get_mutable_inputs()).first) {
                selected.push_back(std::move(rankedMas));
                continue;
            }
            if (_diagnosisRealWindingRefusals++ == 0) {
                _diagnosisRealWindingRefusal = realWindingFilter.get_last_reason();
            }
            logEntry("Wound coil '" + rankedMas.get_mutable_magnetic().get_reference() +
                     "' refused by the real winder: " + realWindingFilter.get_last_reason(), "CoilAdviser", 2);
        }
        return selected;
    }

    std::vector<Mas> CoilAdviser::get_advised_planar_coil_for_pattern(std::vector<Wire>* wires, Mas mas, std::vector<size_t> pattern, size_t repetitions, size_t maximumNumberResults, std::string reference){
        // bool filterMode = bool(mas.get_mutable_inputs().get_design_requirements().get_minimum_impedance());
        size_t maximumNumberWires = settings.get_coil_adviser_maximum_number_wires();
        auto sectionProportions = calculate_winding_window_proportion_per_winding(mas.get_mutable_inputs(), mas.get_magnetic().get_coil());
        auto core = mas.get_magnetic().get_core();
        auto coil = mas.get_magnetic().get_coil();

        coil.set_winding_orientation(WindingOrientation::CONTIGUOUS);
        coil.set_section_alignment(CoilAlignment::CENTERED);
        coil.set_layers_orientation(WindingOrientation::CONTIGUOUS);
        coil.set_turns_alignment(CoilAlignment::SPREAD);

        mas.get_mutable_magnetic().set_coil(coil);

        size_t numberWindings = coil.get_functional_description().size();

        coil.set_inputs(mas.get_inputs());
        coil.clear();

        std::vector<std::vector<std::pair<OpenMagnetics::Winding, double>>> wireCoilPerWinding;

        auto sections = get_advised_planar_sections(mas, pattern, repetitions);
        if (sections.size() == 0) {
            return {};
        }

        coil.set_sections_description(sections);

        if (!mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing current in excitaton");
        }

        if (!mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current().value().get_harmonics() &&
            !mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current().value().get_processed() &&
            !mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current().value().get_waveform()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing current harmonics, waveform and processed in excitaton");
        }


        int timeout = 1 - numberWindings;
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {

            SignalDescriptor maximumCurrent;
            double maximumCurrentRmsTimesRootSquaredEffectiveFrequency = 0;
            for (size_t operatingPointIndex = 0; operatingPointIndex < mas.get_inputs().get_operating_points().size(); ++operatingPointIndex) {
                if (!mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()) {
                    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is missing");
                }
                if (!mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()) {
                    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is not processed");
                }
                if (!mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()->get_effective_frequency()) {
                    auto current = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current().value();
                    if (current.get_waveform()) {
                        auto processed = Inputs::calculate_processed_data(current.get_waveform().value(), mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_frequency());
                        current.set_processed(processed);
                        mas.get_mutable_inputs().get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].set_current(current);
                    }
                    else {
                        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is not processed");
                    }
                }
                auto effectiveFreqOpt = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()->get_effective_frequency();
                auto rmsOpt = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current()->get_processed()->get_rms();
                if (!effectiveFreqOpt || !rmsOpt) {
                    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is missing effective frequency or RMS data");
                }
                double effectiveFrequency = effectiveFreqOpt.value();
                double rms = rmsOpt.value();

                auto currentRmsTimesRootSquaredEffectiveFrequency = rms * sqrt(effectiveFrequency);
                if (currentRmsTimesRootSquaredEffectiveFrequency > maximumCurrentRmsTimesRootSquaredEffectiveFrequency) {
                    maximumCurrentRmsTimesRootSquaredEffectiveFrequency = currentRmsTimesRootSquaredEffectiveFrequency;
                    maximumCurrent = mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_current().value();
                }

            }

            double maximumTemperature = mas.get_mutable_inputs().get_maximum_temperature();
            bool found = false;
            auto sectionIndex = coil.convert_conduction_section_index_to_global(windingIndex);

            // The layers this winding's turns spread over, counted as get_advised_planar_sections lays them out: per
            // repetition and per place in the pattern, floor(maximum layers / repetitions / pattern size), never more
            // layers than the winding has turns.
            size_t numberLayersThisWinding = 0;
            {
                const size_t layersPerSection = static_cast<size_t>(floor(settings.get_coil_maximum_layers_planar() / repetitions / pattern.size()));
                auto turnsLeft = coil.get_functional_description()[windingIndex].get_number_turns();
                for (size_t repetitionIndex = 0; repetitionIndex < repetitions; ++repetitionIndex) {
                    for (auto auxWindingIndex : pattern) {
                        if (auxWindingIndex != windingIndex) {
                            continue;
                        }
                        for (size_t layerIndex = 0; layerIndex < layersPerSection && turnsLeft > 0; ++layerIndex) {
                            ++numberLayersThisWinding;
                            --turnsLeft;
                        }
                    }
                }
            }

            // Try multiple wire configurations to find optimal designs
            auto wireConfigurations = wire_configurations(defaults.maximumEffectiveCurrentDensity, defaults.maximumNumberParallels, _relaxedWireLimits);
            std::vector<std::vector<std::pair<Winding, double>>> candidatesPerConfiguration;
            logEntry("Trying " + std::to_string(wireConfigurations.size()) + " wire configurations", "CoilAdviser", 2);

            wireCoilPerWinding.push_back(std::vector<std::pair<Winding, double>>{});

            for (auto& wireConfiguration : wireConfigurations) {
                _wireAdviser.set_maximum_effective_current_density(wireConfiguration["maximumEffectiveCurrentDensity"]);
                _wireAdviser.set_maximum_number_parallels(wireConfiguration["maximumNumberParallels"]);
                logEntry("Trying planar wires with a current density of " + std::to_string(wireConfiguration["maximumEffectiveCurrentDensity"]) + " and " + std::to_string(wireConfiguration["maximumNumberParallels"]) + " maximum parallels", "CoilAdviser", 3);

                auto wiresWithScoring = _wireAdviser.get_advised_planar_wire(coil.get_functional_description()[windingIndex],
                                                                             sections[sectionIndex],
                                                                             maximumCurrent,
                                                                             maximumTemperature,
                                                                             numberLayersThisWinding,
                                                                             maximumNumberWires);

                if (wiresWithScoring.size() != 0) {
                    size_t numberTrackWidths = 0;
                    wiresWithScoring = WireAdviser::first_of_each_track_width(std::move(wiresWithScoring), &numberTrackWidths);
                    // COA-GAP2: cap top-K per wireConfiguration BEFORE concatenating.
                    // See identical comment in the wound path above (~line 780). Every track width stays.
                    const size_t maximumWiresPerConfiguration = std::max<size_t>(10, numberTrackWidths);
                    if (wiresWithScoring.size() > maximumWiresPerConfiguration) {
                        wiresWithScoring.resize(maximumWiresPerConfiguration);
                    }
                    candidatesPerConfiguration.push_back(std::move(wiresWithScoring));
                    found = true;
                }
            }
            {
                // Merge the configurations, then keep up to four candidates per requested result, and at least
                // one of each track width.
                auto mergedCandidates = concatenate_wire_candidates(candidatesPerConfiguration);
                size_t numberTrackWidths = 0;
                mergedCandidates = WireAdviser::first_of_each_track_width(std::move(mergedCandidates), &numberTrackWidths);
                const size_t maximumCandidates = std::max(maximumNumberResults * 4, numberTrackWidths);
                if (mergedCandidates.size() > maximumCandidates) {
                    mergedCandidates.resize(maximumCandidates);
                }
                timeout += mergedCandidates.size();
                std::move(mergedCandidates.begin(), mergedCandidates.end(), std::back_inserter(wireCoilPerWinding.back()));
            }
            if (!found) {
                logEntry("No planar wires found for winding " + std::to_string(windingIndex), "CoilAdviser", 2);
            }
            else {
                logEntry("Found " + std::to_string(wireCoilPerWinding.back().size()) + " planar wire options for winding " + std::to_string(windingIndex), "CoilAdviser", 2);
            }

        }

        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            if (windingIndex >= wireCoilPerWinding.size()) {
                return {};
            }
            if (wireCoilPerWinding[windingIndex].size() == 0) {
                return {};
            }
        }

        logEntry("Trying to wind " + std::to_string(wireCoilPerWinding[0].size()) + " coil possibilities", "CoilAdviser", 3);
        mas.get_mutable_magnetic().set_coil(coil);

        auto currentWireIndexPerWinding = std::vector<size_t>(numberWindings, 0);
        std::vector<Mas> masesWithCoil;

        // The board is laid out with the clearance the insulation coordination asks between layers of windings on
        // different isolation sides, or the board's own insulation where that is thicker (ABT #3766). The sections
        // `mas` carries here are the ones the wires were sized from, not the board's, so they cannot be judged.
        std::map<std::pair<size_t, size_t>, double> planarInsulationThickness;
        if (mas.get_mutable_inputs().has_insulation_coordination_requirements() &&
            mas.get_mutable_inputs().get_wiring_technology() == WiringTechnology::PRINTED) {
            InsulationCoordinator insulationCoordinator;
            const double requiredClearance = insulationCoordinator.calculate_insulation_coordination(mas.get_mutable_inputs()).get_clearance();
            const auto isolationSides = mas.get_mutable_magnetic().get_mutable_coil().get_isolation_sides();
            for (size_t first = 0; first < isolationSides.size(); ++first) {
                for (size_t second = 0; second < isolationSides.size(); ++second) {
                    if (isolationSides[first] != isolationSides[second]) {
                        planarInsulationThickness[{first, second}] = std::max(defaults.pcbInsulationThickness, requiredClearance);
                    }
                }
            }
        }

        size_t wiresIndex = 0;
        // Every kept candidate is wound (one per track width, and up to four per requested result), and the wound coils are ranked by their
        // losses below, so the track width is chosen by losses rather than by the wire adviser's score.
        size_t planarPoolSize = maximumNumberResults * 4;
        for (auto& candidatesThisWinding : wireCoilPerWinding) {
            planarPoolSize = std::max(planarPoolSize, candidatesThisWinding.size());
        }

        while (true) {

            std::vector<Winding> windings;

            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                windings.push_back(wireCoilPerWinding[windingIndex][currentWireIndexPerWinding[windingIndex]].first);
            }

            // Wound-together windings (e.g. center-tapped LLC secondary halves)
            // share a single section and must have matching wire + parallels
            // for the Coil virtualization step to merge them. The wire adviser
            // runs per-winding and may pick different wires, so copy the wire
            // and numberParallels from the first member of each wound_with
            // group to every other member.
            for (size_t wIdx = 0; wIdx < windings.size(); ++wIdx) {
                const auto& wwOpt = windings[wIdx].get_wound_with();
                if (!wwOpt || wwOpt->empty()) continue;
                const std::string& partnerName = wwOpt.value().front();
                for (size_t pIdx = 0; pIdx < windings.size(); ++pIdx) {
                    if (windings[pIdx].get_name() == partnerName) {
                        windings[wIdx].set_wire(windings[pIdx].get_wire());
                        windings[wIdx].set_number_parallels(windings[pIdx].get_number_parallels());
                        WireAdviser::copy_lead_conductors(windings[pIdx], windings[wIdx]);  // ABT #1496: and its lead
                        break;
                    }
                }
            }

            mas.get_mutable_magnetic().get_mutable_coil().set_functional_description(windings);

            mas.get_mutable_magnetic().get_mutable_coil().reset_margins_per_section();
            bool wound = false;

            // Get effective frequency for skin depth calculation
            std::optional<double> effectiveFrequency = std::nullopt;
            double temperature = mas.get_mutable_inputs().get_maximum_temperature();
            if (mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current() &&
                mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed() &&
                mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed()->get_effective_frequency()) {
                effectiveFrequency = mas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed()->get_effective_frequency().value();
            }
            auto stackUp = get_planar_stackup(mas.get_mutable_magnetic().get_mutable_coil(), sectionProportions, pattern, repetitions, effectiveFrequency, temperature);
            std::string stackUpString = "";

            for (auto windingIndex : stackUp) {
                stackUpString += std::to_string(windingIndex) + "-";
            }
            stackUpString.pop_back();

            ++_diagnosisWindAttempts;
            wound = mas.get_mutable_magnetic().get_mutable_coil().wind_planar(stackUp, std::nullopt, {}, planarInsulationThickness, defaults.coreToLayerDistance);
            if (!wound && _diagnosisBestFailure.empty()) {
                _diagnosisBestFailure = "the printed layers do not fit the window with stack-up " + stackUpString;
            }

            if (wound) {
                mas.get_mutable_magnetic().get_mutable_coil().delimit_and_compact();
                mas.get_mutable_magnetic().set_coil(mas.get_mutable_magnetic().get_mutable_coil());
                if (!mas.get_mutable_magnetic().get_manufacturer_info()) {
                    MagneticManufacturerInfo manufacturerInfo;
                    mas.get_mutable_magnetic().set_manufacturer_info(manufacturerInfo);
                }
                auto info = mas.get_mutable_magnetic().get_manufacturer_info().value();
                auto auxReference = reference;
                auxReference += ", Parallels: ";
                auxReference += std::to_string(mas.get_magnetic().get_coil().get_functional_description()[0].get_number_parallels());
                auxReference += ", Stack-up: " + stackUpString;
                auxReference += " " + std::to_string(wiresIndex);
                info.set_reference(auxReference);
                mas.get_mutable_magnetic().set_manufacturer_info(info);

                masesWithCoil.push_back(mas);
                wiresIndex++;
                if (masesWithCoil.size() == planarPoolSize) {
                    break;
                }
            }
            timeout--;
            if (timeout == 0) {
                break;
            }
            // B18 FIX: score-guided wire advancement (advance winding with worst wire score)
            size_t lowestIndex = 0;
            double worstScore = std::numeric_limits<double>::max();
            for (size_t w = 0; w < numberWindings; ++w) {
                if (currentWireIndexPerWinding[w] + 1 < wireCoilPerWinding[w].size()) {
                    double score = wireCoilPerWinding[w][currentWireIndexPerWinding[w]].second;
                    if (score < worstScore) {
                        worstScore = score;
                        lowestIndex = w;
                    }
                }
            }

            bool anyAdvanceable = false; // COA-BUG-1 FIX
            for (size_t auxWindingIndex = 0; auxWindingIndex < numberWindings; ++auxWindingIndex) {
                if (currentWireIndexPerWinding[lowestIndex] < wireCoilPerWinding[lowestIndex].size() - 1) {
                    anyAdvanceable = true; // COA-BUG-1 FIX
                    break;
                }
                lowestIndex = (lowestIndex + 1) % currentWireIndexPerWinding.size();
            }

            if (!anyAdvanceable) break; // COA-BUG-1 FIX: all windings exhausted
            currentWireIndexPerWinding[lowestIndex]++;
        }
        logEntry("Managed to wind " + std::to_string(masesWithCoil.size()) + " coils", "CoilAdviser", 3);

        if (masesWithCoil.size() > maximumNumberResults) {
            // Rank the pool by the same loss evaluation the temperature gate makes. A coil whose losses cannot be
            // ranked (its core saturates, or they cannot be evaluated) goes after the ranked ones, and the temperature
            // gate gives its verdict as before.
            MagneticFilterLosses lossesFilter;
            std::vector<std::pair<Mas, double>> masesWithLosses;
            std::vector<Mas> masesUnranked;
            for (auto& woundMas : masesWithCoil) {
                std::vector<Outputs> lossesOutputs;
                auto evaluation = evaluate_wound_coil_losses(lossesFilter, woundMas, lossesOutputs);
                if (evaluation.kind == WoundCoilLosses::Kind::EVALUATED) {
                    masesWithLosses.push_back({woundMas, evaluation.losses});
                }
                else {
                    logEntry("Wound coil '" + woundMas.get_mutable_magnetic().get_reference() +
                             "' is not ranked by losses: " + evaluation.reason, "CoilAdviser", 3);
                    masesUnranked.push_back(woundMas);
                }
            }
            stable_sort_by_index(masesWithLosses, [](const std::pair<Mas, double>& left, const std::pair<Mas, double>& right) {
                return left.second < right.second;
            });
            masesWithCoil.clear();
            for (auto& [rankedMas, losses] : masesWithLosses) {
                masesWithCoil.push_back(std::move(rankedMas));
            }
            std::move(masesUnranked.begin(), masesUnranked.end(), std::back_inserter(masesWithCoil));
            if (masesWithCoil.size() > maximumNumberResults) {
                masesWithCoil.resize(maximumNumberResults);
            }
        }

        return masesWithCoil;

    }
} // namespace OpenMagnetics
