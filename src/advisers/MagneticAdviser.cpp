#include "processors/CurrentSignConvention.h"
#include "support/LogOnceScope.h"
#include "processors/Inputs.h"
#include <algorithm>
#include <source_location>
#include <cfloat>
#include <cmath>
#include <limits>
#include "advisers/MagneticAdviser.h"
#include "advisers/CoreAdviser.h"
#include "advisers/MagneticFilterInternal.h"  // magnetizing-current helpers, is_tagged_common_mode_choke()
#include "physical_models/Impedance.h"
#include "processors/MagneticSimulator.h"
#include "processors/ResultsAnalyzer.h"
#include "support/Painter.h"
#include <magic_enum_utility.hpp>
#include "support/Logger.h"


namespace OpenMagnetics {


namespace {
// Drop coil-invalid fallback designs (CoilAdviser stamps INVALID_COIL_REFERENCE_PREFIX on the best
// design for a core it could not host a valid winding on) whenever ANY valid design exists — an
// un-windable core must never outrank a windable one. Only when EVERY candidate is invalid do we keep
// them (true last resort, so the caller still sees something rather than nothing). This mirrors the fast
// path, which already skips un-wound candidates (ABT #42).
void drop_invalid_when_valid_exists(std::vector<std::pair<Mas, double>>& scored) {
    bool anyValid = false;
    for (auto& entry : scored) {
        if (!coil_failed_validity_filters(entry.first)) { anyValid = true; break; }
    }
    if (!anyValid) return;  // nothing valid anywhere → keep the invalid fallbacks (last resort)
    std::erase_if(scored, [](std::pair<Mas, double>& entry) { return coil_failed_validity_filters(entry.first); });
}

// ABT #164: RAII scope that installs the per-call type constraints on the
// adviser instance for the duration of a ctx-aware overload, restoring the
// previous value on exit (also on exception). Unlike the old
// DatabaseFilterScope this NEVER touches the process-shared
// coreDatabase/wireDatabase: the base flow reads `_constraints` and threads it
// to the nested CoreAdviser/CoilAdviser as LOCAL filtered views, so concurrent
// MagneticAdviser calls no longer see each other's filtered catalogs and the
// frozen-database contract is respected (no shared mutation inside a parallel
// region).
struct ConstraintsScope {
    AdviserConstraints& slot;
    AdviserConstraints previous;
    ConstraintsScope(AdviserConstraints& s, const AdviserConstraints& next)
        : slot(s), previous(s) { slot = next; }
    ~ConstraintsScope() { slot = previous; }
    ConstraintsScope(const ConstraintsScope&) = delete;
    ConstraintsScope& operator=(const ConstraintsScope&) = delete;
};

// ABT #2052: why a simulated candidate is rejected because simulate left an operating point without core losses: at
// its ambient temperature that point's flux density lies past the end of the material's magnetisation curve
// (ResultsAnalyzer's CORE_SATURATES finding, which throws when the missing core losses are not that case). None when
// every point has its core losses.
std::optional<std::string> reason_core_saturates_past_magnetisation_curve(const Mas& mas) {
    const auto& outputs = mas.get_outputs();
    const auto& operatingPoints = mas.get_inputs().get_operating_points();
    for (size_t operatingPointIndex = 0; operatingPointIndex < outputs.size(); ++operatingPointIndex) {
        if (outputs[operatingPointIndex].get_core_losses()) {
            continue;
        }
        if (operatingPointIndex >= operatingPoints.size()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "MagneticAdviser: simulate() returned output " + std::to_string(operatingPointIndex) + " for '" +
                mas.get_magnetic().get_reference() + "', which has only " + std::to_string(operatingPoints.size()) + " operating points");
        }
        std::string reason = "core saturates";
        for (const auto& finding : ResultsAnalyzer::analyze_flux_density_past_magnetisation_curve(
                 mas.get_magnetic(), operatingPoints[operatingPointIndex], operatingPointIndex,
                 mas.get_inputs().get_design_requirements().get_topology())) {
            reason += ": " + finding.message;
        }
        return reason;
    }
    return std::nullopt;
}

// The temperature gate on a wound candidate whose losses were solved at the temperature they heat it to: whether an
// operating point's hottest point is above the design's limit, or has no thermal operating point. Used by the full search
// after simulate() and by the fast search after post_process_core() (ABT #4239: the fast search had no such gate and ranked
// first the cores held at their Curie temperature, whose losses are almost nothing).
bool refuse_above_maximum_design_temperature(Mas& mas, std::vector<std::pair<std::string, std::string>>& failedCandidates) {
    const auto& settings = Settings::GetInstance();
    if (settings.get_core_adviser_enable_temperature_filter()) {
        const double maximumTemperature = resolve_maximum_design_temperature(mas.get_mutable_inputs());
        const auto& outputs = mas.get_outputs();
        for (size_t operatingPointIndex = 0; operatingPointIndex < outputs.size(); ++operatingPointIndex) {
            const auto& output = outputs[operatingPointIndex];
            if (!output.get_temperature()) {
                // ABT #1942 / #1876: simulate gives no temperature to an operating point with no thermal operating
                // point (e.g. a core heated past its Curie point that cannot carry the voltage's flux). Such a
                // candidate cannot pass the temperature filter: it is rejected and recorded, the search goes on.
                // analyze_missing_temperature reads the reason simulate recorded (ABT #2075) and THROWS when the
                // missing temperature is not that case, so any other cause still fails loudly.
                const auto& operatingPoints = mas.get_inputs().get_operating_points();
                if (operatingPointIndex >= operatingPoints.size()) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA,
                        "MagneticAdviser: simulate() returned output " + std::to_string(operatingPointIndex) + " for '"
                        + mas.get_mutable_magnetic().get_reference() + "', which has only " + std::to_string(operatingPoints.size())
                        + " operating points");
                }
                auto findings = ResultsAnalyzer::analyze_missing_temperature(operatingPoints[operatingPointIndex], output,
                                                                             operatingPointIndex);
                std::string reason = "temperature filter: no thermal operating point";
                for (const auto& finding : findings) {
                    reason += ": " + finding.message;
                }
                logEntry("MagneticAdviser: dropping '" + mas.get_mutable_magnetic().get_reference() + "' - " + reason,
                         "MagneticAdviser", 2);
                failedCandidates.push_back({mas.get_mutable_magnetic().get_reference(), reason});
                return true;
            }
            if (output.get_temperature()->get_maximum_temperature() > maximumTemperature) {
                logEntry("MagneticAdviser: dropping '" + mas.get_mutable_magnetic().get_reference()
                         + "' — simulated hot-spot " + std::to_string(output.get_temperature()->get_maximum_temperature())
                         + " C above the " + std::to_string(maximumTemperature) + " C limit", "MagneticAdviser", 2);
                return true;
            }
        }
    }
    return false;
}

// ABT #3528 (Alf, 2026-12-10: "refuse in the adviser"): whether this simulated candidate is refused because the loss
// solve put its winding above every insulation class (MagneticFilterTemperature::find_winding_above_insulation_classes):
// it is then logged and recorded, typed and as text. simulate keeps such a result for a design the user gives; an
// adviser does not return it. `stage` names the step in the text ("" or "final simulation: ").
bool refuse_winding_above_insulation_classes(const Mas& mas, const std::string& stage,
                                             std::vector<std::pair<std::string, std::string>>& failedCandidates,
                                             std::vector<std::pair<std::string, WindingAboveInsulationClasses>>& insulationClassRejections) {
    auto verdict = MagneticFilterTemperature::find_winding_above_insulation_classes(mas.get_outputs());
    if (!verdict) {
        return false;
    }
    const std::string reference = mas.get_magnetic().get_reference();
    const std::string reason = stage + "its winding runs above every insulation class: " + verdict->describe();
    logEntry("MagneticAdviser: dropping '" + reference + "' - " + reason, "MagneticAdviser", 2);
    failedCandidates.push_back({reference, reason});
    insulationClassRejections.push_back({reference, verdict.value()});
    return true;
}

// Outcome of processing one wound candidate through the full validation path.
enum class WoundCandidateOutcome {
    Skipped,       // failed a guard/dedup/simulate/saturation check — drop, keep going
    Added,         // accepted into masData — keep going
    PerCoreCapHit, // accepted, but this core's per-core coil cap is now reached — stop this core
    GlobalCapHit   // accepted, but the global candidate cap is now reached — stop everything
};

// The full per-candidate body shared by the main core loop and the
// retry-without-toroids loop (ABT #105). Before this existed the retry loop
// pushed raw wound candidates with neither simulate() nor the final saturation
// gate, so retry results came back unsimulated and never saturation-checked.
// Extracting the body guarantees both passes apply the identical
// guards → sections/margin dedup → delimit_and_compact → simulate → final isat
// gate before a candidate enters the pool.
WoundCandidateOutcome process_wound_candidate(
    Mas mas,
    MagneticSimulator& magneticSimulator,
    Settings& settings,
    bool previousCoilIncludeAdditionalCoordinates,
    size_t perCoreCoilCap,
    size_t globalCandidateCap,
    std::vector<std::pair<size_t, double>>& usedNumberSectionsAndMargin,
    std::vector<Mas>& masData,
    size_t& processedCoils,
    std::vector<std::pair<std::string, std::string>>& failedCandidates,
    std::vector<std::pair<std::string, WindingAboveInsulationClasses>>& insulationClassRejections) {

    auto sectionsOpt = mas.get_magnetic().get_coil().get_sections_description();
    if (!sectionsOpt || sectionsOpt->empty()) {
        return WoundCandidateOutcome::Skipped;
    }
    // A candidate whose turns never wound (sections laid out but turn placement
    // bailed — e.g. a toroid whose turns can't physically fit) must not enter
    // the result pool: downstream simulate()/painter throw COIL_NOT_PROCESSED
    // on the missing turns.
    if (!mas.get_magnetic().get_coil().get_turns_description()) {
        return WoundCandidateOutcome::Skipped;
    }
    size_t numberSections = sectionsOpt->size();

    double margin = 0;
    if ((*sectionsOpt)[0].get_margin()) {
        margin = Coil::resolve_margin((*sectionsOpt)[0])[0];
    }
    std::pair<size_t, double> numberSectionsAndMarginCombination = {numberSections, margin};
    if (std::find(usedNumberSectionsAndMargin.begin(), usedNumberSectionsAndMargin.end(), numberSectionsAndMarginCombination) != usedNumberSectionsAndMargin.end()) {
        return WoundCandidateOutcome::Skipped;
    }

    // The wound magnetic against the full envelope (ABT #1410). The CoreAdviser only checked
    // the bare core; the coil can make the assembly larger, notably around a toroid.
    {
        auto magnetic = mas.get_magnetic();
        if (!MagneticFilterMaximumDimensions::magnetic_fits(magnetic, mas.get_inputs())) {
            logEntry("MagneticAdviser: dropping '" + magnetic.get_reference()
                     + "' — wound magnetic exceeds the maximum dimensions", "MagneticAdviser", 2);
            return WoundCandidateOutcome::Skipped;
        }
    }

    if (previousCoilIncludeAdditionalCoordinates) {
        // RAII (ABT #113 sweep): delimit_and_compact can throw; the manual
        // set-back-to-false would then be skipped.
        SettingsGuard<bool> includeAdditionalCoordinatesGuard(settings, &Settings::get_coil_include_additional_coordinates, &Settings::set_coil_include_additional_coordinates, previousCoilIncludeAdditionalCoordinates);
        mas.get_mutable_magnetic().get_mutable_coil().delimit_and_compact();
    }
    try {
        mas = magneticSimulator.simulate(mas);
    } catch (const std::exception& e) {
        logEntry(std::string("MagneticAdviser: skipping candidate, simulate failed: ") + e.what(), "MagneticAdviser", 2);
        return WoundCandidateOutcome::Skipped;
    }
    // ABT #2052: simulate gives a point past the end of the magnetisation curve at ambient no core losses or
    // temperature (until then it threw here, which skipped the candidate). Such a candidate is rejected and recorded.
    if (auto saturates = reason_core_saturates_past_magnetisation_curve(mas)) {
        logEntry("MagneticAdviser: dropping '" + mas.get_mutable_magnetic().get_reference() + "' - " + saturates.value(),
                 "MagneticAdviser", 2);
        failedCandidates.push_back({mas.get_mutable_magnetic().get_reference(), saturates.value()});
        return WoundCandidateOutcome::Skipped;
    }

    processedCoils++;

    // Final saturation gate on the ASSEMBLED magnetic. score_magnetics only
    // scores (it discards the validity flag), and the CoreAdviser saturation
    // gate ran on the SEED turns — but the coil adviser / loss optimisation can
    // finalise a higher turn count, lowering the gap-aware saturation current
    // below the margin. Drop designs whose FINAL isat no longer clears
    // margin * the peak magnetizing current (the same identity the saturation
    // filter uses): on a single winding its own current, with several windings
    // the magnetizing current the model stamps for the assembled magnetic (a
    // transformer's volt-seconds current, never its load current).
    {
        auto& gateInputs = mas.get_mutable_inputs();
        const bool singleWinding = is_single_winding_design(gateInputs);
        double saturationMargin = settings.get_core_adviser_saturation_margin();
        bool saturates = false;
        for (auto& op : gateInputs.get_operating_points()) {
            // A tagged common-mode choke is exempt here exactly as it is in
            // MagneticFilterSaturation: its line current cancels in the core
            // and MAS has no CM-noise-current requirement, so I_sat against
            // the line (or ripple) current is not a saturation criterion —
            // the impedance filter is its gate. Without this the gate dropped
            // every wound CMC the CoreAdviser had let through (ABT #1369).
            if (is_tagged_common_mode_choke(gateInputs, op)) {
                continue;
            }
            double currentPeak;
            if (singleWinding) {
                auto excitation = op.get_excitations_per_winding()[0];
                if (!excitation.get_current() || !excitation.get_current()->get_processed()
                    || !excitation.get_current()->get_processed()->get_peak()) {
                    continue;
                }
                currentPeak = excitation.get_current()->get_processed()->get_peak().value();
            }
            else {
                currentPeak = model_magnetizing_current_peak(mas.get_magnetic().get_core(), mas.get_magnetic().get_coil(), gateInputs, op);
            }
            // Derating (ABT #13): hot junction corner + RAW B_sat, matching
            // the saturation filter's gate.
            double temperature = saturation_derating_temperature(op.get_conditions().get_ambient_temperature());
            double saturationCurrent = mas.get_mutable_magnetic().calculate_saturation_current(temperature, /*proportion=*/false);
            if (saturationCurrent < saturationMargin * currentPeak) {
                saturates = true;
                break;
            }
        }
        if (saturates) {
            logEntry("MagneticAdviser: dropping '" + mas.get_mutable_magnetic().get_reference()
                     + "' — final saturation current below margin", "MagneticAdviser", 2);
            return WoundCandidateOutcome::Skipped;
        }
    }

    // Final temperature gate on the ASSEMBLED magnetic (ABT #1412). The CoreAdviser's
    // temperature gate judges the core with core losses only, before any winding exists;
    // the simulate() above reports the hot-spot of the whole part (core + winding) on every
    // operating point, which is the temperature the user is shown. A design the core gate
    // let through can still exceed the limit once its winding losses are in.
    if (refuse_above_maximum_design_temperature(mas, failedCandidates)) {
        return WoundCandidateOutcome::Skipped;
    }

    // ABT #3528: within the temperature limit (or with none), but no part if its winding runs above every insulation class.
    if (refuse_winding_above_insulation_classes(mas, "", failedCandidates, insulationClassRejections)) {
        return WoundCandidateOutcome::Skipped;
    }

    masData.push_back(mas);
    if (masData.size() >= globalCandidateCap) {
        return WoundCandidateOutcome::GlobalCapHit;
    }
    if (processedCoils >= perCoreCoilCap) {
        usedNumberSectionsAndMargin.push_back(numberSectionsAndMarginCombination);
        return WoundCandidateOutcome::PerCoreCapHit;
    }
    return WoundCandidateOutcome::Added;
}
} // namespace

void MagneticAdviser::set_unique_core_shapes(bool value) {
    _uniqueCoreShapes = value;
}

bool MagneticAdviser::get_unique_core_shapes() {
    return _uniqueCoreShapes;
}

void MagneticAdviser::set_application(MAS::MagneticApplication value) {
    _application = value;
}

MAS::MagneticApplication MagneticAdviser::get_application() {
    return _application;
}

void MagneticAdviser::set_core_mode(CoreAdviser::CoreAdviserModes value) {
    _coreAdviserMode = value;
}

CoreAdviser::CoreAdviserModes MagneticAdviser::get_core_mode() {
    return _coreAdviserMode;
}

void MagneticAdviser::load_filter_flow(std::vector<MagneticFilterOperation> flow, std::optional<Inputs> inputs) {
    _filters.clear();
    _loadedFilterFlow = flow;
    for (auto filterConfiguration : flow) {
        MagneticFilters filterEnum = filterConfiguration.get_filter();
        _filters[filterEnum] = MagneticFilter::factory(filterEnum, inputs);
    }
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic_fast(Inputs inputs, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    return get_advised_magnetic_fast(inputs, {}, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic_fast(Inputs inputs, std::vector<MagneticFilterOperation> filterFlow, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    // ABT #1718: the loss ranking integrates the primary voltage of every wound candidate; an
    // unbalanced voltage is rejected once, here, before any core is searched or coil wound.
    Inputs::check_adviser_inputs_volt_second_balance(inputs);
    CurrentSignConvention::check_adviser_inputs(inputs);  // ABT #3527
    _failedCandidates.clear();
    _insulationClassRejections.clear();
    _emptyAdvice.clear();  // the fast path states no reason for an empty answer (ABT #2692); none is left from a previous run
    inputs = pre_process_inputs(inputs);

    // Caller-supplied filters (e.g. DC/EFFECTIVE_CURRENT_DENSITY) are evaluated
    // per WOUND candidate in Step 5: a strictlyRequired filter that fails DROPS
    // the candidate, so the fast path returns only designs meeting the
    // constraint while keeping its loss ranking + area-product core search (so
    // the behaviour the frequency sweep is tuned around is unchanged). The
    // default flow is empty → identical to the original fast path.
    if (!filterFlow.empty()) {
        load_filter_flow(filterFlow, inputs);
    }

    if (coreDatabase.empty() && !LibraryContext::Scope::anyActive()) {
        load_cores();
    }

    CoreAdviser coreAdviser;
    coreAdviser.set_application(get_application());
    coreAdviser.set_mode(get_core_mode());

    // Step 1: Create Magnetic objects from all cores in the database.
    // ABT #164: when type constraints are active, build the dataset from a
    // LOCAL constraint-filtered copy instead of the process-shared coreDatabase
    // (never mutate the shared catalog — fan-out-safe). Empty _constraints =>
    // point straight at coreDatabase, no copy.
    std::vector<Core> filteredCores;
    std::vector<Core>* coresForDataset = &coreDatabase;
    if (!_constraints.shapeFamily.empty() || !_constraints.coreMaterialType.empty()) {
        filteredCores = filterCoresByConstraints(coreDatabase, _constraints);
        coresForDataset = &filteredCores;
    }
    auto magneticsWithScoring = coreAdviser.create_magnetic_dataset(inputs, coresForDataset, false);

    // Step 2: Area product filter — sorted by AP score, fast binary filter
    CoreAdviser::MagneticCoreFilterAreaProduct filterAreaProduct(inputs);
    filterAreaProduct.set_scorings(&coreAdviser._scorings);
    filterAreaProduct.set_filter_configuration(&coreAdviser._filterConfiguration);
    magneticsWithScoring = filterAreaProduct.filter_magnetics(&magneticsWithScoring, inputs, 1.0, true);

    if (magneticsWithScoring.empty()) {
        return {};
    }

    // Step 2b: Energy stored filter — reject cores that cannot store the required energy.
    // Without this, tiny cores pass the AP check but produce absurd losses for
    // energy-storing topologies (e.g. flyback) because they need impossibly large gaps.
    std::map<std::string, std::string> defaultModels{
        {"gapReluctance", to_string(defaults.reluctanceModelDefault)},
        {"coreLosses", to_string(defaults.coreLossesModelDefault)},
        {"coreTemperature", to_string(defaults.coreTemperatureModelDefault)}
    };
    CoreAdviser::MagneticCoreFilterEnergyStored filterEnergyStored(inputs, defaultModels);
    filterEnergyStored.set_scorings(&coreAdviser._scorings);
    filterEnergyStored.set_filter_configuration(&coreAdviser._filterConfiguration);
    magneticsWithScoring = filterEnergyStored.filter_magnetics(&magneticsWithScoring, inputs, 1.0, true);

    if (magneticsWithScoring.empty()) {
        return {};
    }

    // Cap candidates: AP filter sorts by score, keep the best ones.
    // post_process_core takes ~2-3ms each; 200 candidates ≈ 500ms.
    //
    // The floor must NOT starve feasibility. The candidates are sorted by area-product
    // fit (tightest first), but the tightest cores routinely FAIL to wind (window too
    // small for the inductance-driven turns) and are dropped in Step 5. For a demanding
    // seed (e.g. a SEPIC/Cuk secondary inductor) the first ~50 AP-best cores can all fail
    // winding, and the only windable core sits past rank 50 — so a pool tied to a small
    // maximumNumberResults returned ZERO while a larger request returned one (the pool, not
    // feasibility, decided the result). Decouple the two: evaluate a generous FIXED-floor
    // pool so max_results=1 sees the same candidates as max_results=10, then truncate the
    // RESULT to maximumNumberResults at Step 7. Floor 200 (≈4x the observed starvation point).
    const size_t maxCandidates = std::max(maximumNumberResults * 20, size_t(200));
    if (magneticsWithScoring.size() > maxCandidates) {
        magneticsWithScoring.resize(maxCandidates);
    }

    // Step 2c: For energy-storing topologies (flyback, buck, boost,
    // SEPIC, Cuk, Zeta, isolated-buck, PFC, CMC/DMC, isolated buck-
    // boost), toroidal ferrite cores are physically incompatible
    // with the core's job: ferrite has no distributed gap (unlike
    // powder), and a toroid has no parting plane for a discrete air
    // gap. Result: ungapped high-µ ferrite saturates at a fraction
    // of an ampere — useless for flyback-class energy storage.
    //
    // Without this filter, the fast path served ferrite toroids for
    // flyback designs (Heaviside corpus: T 38.1/19.05/12.7 with N30,
    // isat=1.2 A vs ipeak=1.8 A — see docs/MKF-HANDOFF.md). The
    // slow-path CoreAdviserPipeline already splits toroidal->powder
    // and non-toroidal->ferrite paths so this combination never
    // arises; the fast path needed the same guard.
    //
    // We do NOT call add_gapping_standard_cores here (the slow path
    // does). Non-toroidal ferrite cores are left ungapped at this
    // stage; add_initial_turns_by_inductance computes turns against
    // whatever gap the core has, and filterSaturation rejects any
    // candidate whose B_peak exceeds B_sat. That's the existing
    // fast-path contract — this step only narrows it physically.
    {
        // The role decides (magnetic_role): an energy-storing magnetic or a choke (common- or
        // differential-mode, whether the topology or only the subApplication tags it). A single-winding
        // design keeps the behaviour it had when this drop read the topology alone (a storing or choke
        // topology).
        bool dropFerriteToroids;
        if (is_single_winding_design(inputs)) {
            auto topology = inputs.get_design_requirements().get_topology();
            std::optional<MagneticRole> topologyRole = topology ? topology_magnetic_role(topology.value()) : std::nullopt;
            dropFerriteToroids = topologyRole && topologyRole.value() != MagneticRole::TRANSFORMER;
        }
        else {
            dropFerriteToroids = magnetic_role(inputs).role != MagneticRole::TRANSFORMER;
        }
        if (dropFerriteToroids) {
            std::vector<std::pair<Magnetic, double>> filtered;
            filtered.reserve(magneticsWithScoring.size());
            for (auto& entry : magneticsWithScoring) {
                const auto& core = entry.first.get_core();
                bool isToroidal = core.get_functional_description().get_type()
                                  == CoreType::TOROIDAL;
                if (isToroidal) {
                    auto material = core.resolve_material();
                    if (material.get_material() == MaterialType::FERRITE) {
                        // Drop — ungappable ferrite toroid for energy-storing app.
                        continue;
                    }
                }
                filtered.push_back(std::move(entry));
            }
            magneticsWithScoring = std::move(filtered);

            if (magneticsWithScoring.empty()) {
                return {};
            }
        }
    }

    // Step 2d: Gap non-toroidal ferrite cores. Without a gap, high-µ
    // ferrite achieves the target L with very few turns and B_peak
    // immediately saturates the core — useless for any application
    // that stores meaningful flux. Matches the slow path
    // (CoreAdviserPipeline::add_gapping_standard_cores call at
    // CoreAdviserPipeline.cpp:578, before add_initial_turns_by_inductance).
    // Toroidal cores (powder) are skipped: their distributed gap is
    // already baked into μ_eff.
    {
        std::vector<std::pair<Magnetic, double>> nonToroidal;
        std::vector<std::pair<Magnetic, double>> toroidal;
        nonToroidal.reserve(magneticsWithScoring.size());
        for (auto& entry : magneticsWithScoring) {
            if (entry.first.get_core().get_functional_description().get_type()
                == CoreType::TOROIDAL) {
                toroidal.push_back(std::move(entry));
            } else {
                nonToroidal.push_back(std::move(entry));
            }
        }
        if (!nonToroidal.empty()) {
            coreAdviser.add_gapping_standard_cores(&nonToroidal, inputs);
        }
        magneticsWithScoring = std::move(nonToroidal);
        for (auto& entry : toroidal) {
            magneticsWithScoring.push_back(std::move(entry));
        }
    }

    // Step 3: Set turns and gap analytically (single pass, no iteration)
    add_initial_turns_by_inductance(&magneticsWithScoring, inputs);
    coreAdviser.filter_by_window_copper_capacity(&magneticsWithScoring, inputs, " (fast path)");

    // Step 3a: Inductance-validity filter — reject cores whose ACHIEVED
    // inductance is outside the required tolerance band. This is the slow
    // path's MagneticCoreFilterMagneticInductance, which the fast path was
    // missing. Without it, integer-turns rounding on small high-frequency
    // inductors can overshoot the target L several-fold (e.g. 2.4µH target
    // → 14µH actual); the over-inductance core then PASSES the saturation
    // filter precisely because its (wrong) high L gives low ripple and low
    // peak current. Saturation cannot catch wrong-inductance — only this
    // filter can. Must run after turns are set, before saturation.
    CoreAdviser::MagneticCoreFilterMagneticInductance filterMagneticInductance;
    filterMagneticInductance.set_scorings(&coreAdviser._scorings);
    filterMagneticInductance.set_filter_configuration(&coreAdviser._filterConfiguration);
    magneticsWithScoring = filterMagneticInductance.filter_magnetics(&magneticsWithScoring, inputs, 1, true);

    // Step 3b: Saturation filter — reject cores that exceed flux density saturation
    // after turns have been set. Must come after add_initial_turns_by_inductance.
    CoreAdviser::MagneticCoreFilterSaturation filterSaturation;
    filterSaturation.set_scorings(&coreAdviser._scorings);
    filterSaturation.set_filter_configuration(&coreAdviser._filterConfiguration);
    magneticsWithScoring = filterSaturation.filter_magnetics(&magneticsWithScoring, inputs, 1, true);

    // Step 3c (ABT #1426): the (N, gap) set above is the saturation floor; move each
    // gapped inductor to its loss-optimal pair, as the standard-cores path does before
    // its loss ranking.
    coreAdviser.select_inductor_turns_and_gap_by_losses(&magneticsWithScoring, inputs);

    // Step 4: Add secondary windings from turns ratios
    correct_windings(&magneticsWithScoring, inputs, get_application() != MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);

    // Multi-winding transformers: prefer an INTERLEAVED winding (primary and
    // secondary split into alternating sections) over the default single
    // section-per-winding layout. A non-interleaved concentric transformer has
    // all the primary flux on the inside and all the secondary on the outside,
    // leaving a large leakage inductance — the exported coupling coefficient
    // drops well below unity and an isolated converter can't regulate
    // (ABT #43: K≈0.47 → caps far below target). Interleaving roughly halves the
    // leakage per extra split, lifting K toward the ≳0.99 a real transformer has.
    // Inductors (single winding) gain nothing from interleaving, so leave them
    // at level 1. The level-1 fallback in Step 5 covers the rare core where the
    // interleaved layout doesn't fit.
    const size_t numberWindingsFast = inputs.get_design_requirements().get_turns_ratios().size() + 1;
    const uint8_t transformerInterleavingLevel = 2;
    if (numberWindingsFast > 1) {
        for (auto& [magnetic, scoring] : magneticsWithScoring) {
            magnetic.get_mutable_coil().set_interleaving_level(transformerInterleavingLevel);
        }
    }

    // Step 5: Evaluate each core with fast_wind + ohmic losses + core losses
    std::vector<std::pair<Mas, double>> results;
    for (auto& [magnetic, scoring] : magneticsWithScoring) {
        Mas mas;
        try {
            // If the interleaved layout did not fit this core's window, retry the
            // non-interleaved (level-1) layout before giving up — a tighter core
            // may only host the windings as one section each. This preserves the
            // candidate (a valid, if more loosely coupled, design) instead of
            // dropping it. post_process_core refuses a stand-in it cannot wind with
            // COIL_WINDING_ERROR (ABT #838); any other error is not a layout verdict.
            try {
                mas = coreAdviser.post_process_core(magnetic, inputs);
            }
            catch (const CoilException& e) {
                if (e.code() != ErrorCode::COIL_WINDING_ERROR || numberWindingsFast <= 1
                    || magnetic.get_coil().get_current_repetitions() == 1) {
                    throw;
                }
                logEntry(std::string("MagneticAdviser::get_advised_magnetic_fast: the interleaved layout does not fit, retrying one section per winding: ") + e.what(), "MagneticAdviser", 2);
                magnetic.get_mutable_coil().set_interleaving_level(1);
                mas = coreAdviser.post_process_core(magnetic, inputs);
            }
            bool wound = mas.get_magnetic().get_coil().get_turns_description()
                         && !mas.get_magnetic().get_coil().get_turns_description()->empty();

            // Never surface an un-wound magnetic: if fast_wind could not lay out
            // the turns (window too small for the inductance-driven turn count),
            // the coil has no turnsDescription and export_magnetic_as_subcircuit
            // would later throw COIL_NOT_PROCESSED. Skip it here so only fully
            // wound candidates enter the result pool (ABT #42).
            if (!wound) {
                logEntry("MagneticAdviser::get_advised_magnetic_fast: skipping candidate '"
                         + mas.get_mutable_magnetic().get_core().get_name().value_or("?")
                         + "' — fast_wind produced no turns (window too small for the turns)",
                         "MagneticAdviser", 2);
                continue;
            }

        }
        catch (const std::exception& e) {
            logEntry(std::string("MagneticAdviser::get_advised_magnetic_fast: skipping candidate, winding it failed: ") + e.what(), "MagneticAdviser", 2);
            continue;
        }

        // ABT #4239: the design's temperature limit, as the full search holds its candidates to it.
        if (refuse_above_maximum_design_temperature(mas, _failedCandidates)) {
            continue;
        }

        // ABT #3528: post_process_core solved the losses at the temperature they heat the part to.
        if (refuse_winding_above_insulation_classes(mas, "", _failedCandidates, _insulationClassRejections)) {
            continue;
        }

        // Apply caller-supplied strictlyRequired filters (e.g. current
        // density) to the wound candidate. A filter that rejects DROPS the
        // candidate, with the filter named in the log -- so e.g. a winding above
        // maximumEffectiveCurrentDensity is skipped and a lower-density
        // (larger-copper) core is returned instead. Non-strict filters do not
        // gate here (the fast path ranks by loss). A filter that THROWS is not a
        // verdict: the exception propagates (ABT #1456; this used to be a silent
        // catch that kept the candidate as if it had passed).
        {
            bool rejected = false;
            auto magneticForFilter = mas.get_magnetic();
            auto inputsForFilter = mas.get_inputs();
            auto outputsForFilter = mas.get_outputs();
            for (const auto& filterOp : filterFlow) {
                if (!filterOp.get_strictly_required()) {
                    continue;
                }
                auto filterIt = _filters.find(filterOp.get_filter());
                if (filterIt == _filters.end()) {
                    continue;
                }
                auto [valid, filterScore] = filterIt->second->evaluate_magnetic(
                    &magneticForFilter, &inputsForFilter, &outputsForFilter);
                (void)filterScore;
                if (!valid) {
                    logEntry("MagneticAdviser::get_advised_magnetic_fast: dropping candidate '"
                             + magneticForFilter.get_core().get_name().value_or("?") + "': strict filter "
                             + std::string(magic_enum::enum_name(filterOp.get_filter())) + " rejected it",
                             "MagneticAdviser", 2);
                    rejected = true;
                    break;
                }
            }
            if (rejected) {
                continue;
            }
        }

        // Score by total losses (lower is better)
        double totalLosses = 0;
        for (auto& output : mas.get_outputs()) {
            if (output.get_core_losses()) {
                totalLosses += output.get_core_losses()->get_core_losses();
            }
            if (output.get_winding_losses()) {
                totalLosses += output.get_winding_losses()->get_winding_losses();
            }
        }

        if (totalLosses > 0 && std::isfinite(totalLosses)) {
            results.push_back({mas, totalLosses});
        }
    }

    // Step 6: Sort by total losses (ascending — lower losses = better)
    std::stable_sort(results.begin(), results.end(),
        [](const auto& a, const auto& b) { return a.second < b.second; });

    // Step 7: Truncate to requested number
    if (results.size() > maximumNumberResults) {
        results.resize(maximumNumberResults);
    }

    return results;
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(Inputs inputs, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    return get_advised_magnetic(inputs, _defaultCustomMagneticFilterFlow, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(
        Inputs inputs,
        size_t maximumNumberResults,
        const LibraryContext* ctx,
        const AdviserConstraints& constraints) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    auto scope = ctx ? ctx->applyScoped() : LibraryContext::Scope{};
    ConstraintsScope constraintsScope(_constraints, constraints);
    return get_advised_magnetic(inputs, _defaultCustomMagneticFilterFlow, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(
        Inputs inputs,
        std::map<MagneticFilters, double> weights,
        size_t maximumNumberResults,
        const LibraryContext* ctx,
        const AdviserConstraints& constraints) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    auto scope = ctx ? ctx->applyScoped() : LibraryContext::Scope{};
    ConstraintsScope constraintsScope(_constraints, constraints);
    return get_advised_magnetic(inputs, weights, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(
        Inputs inputs,
        std::vector<MagneticFilterOperation> filterFlow,
        size_t maximumNumberResults,
        const LibraryContext* ctx,
        const AdviserConstraints& constraints) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    auto scope = ctx ? ctx->applyScoped() : LibraryContext::Scope{};
    ConstraintsScope constraintsScope(_constraints, constraints);
    return get_advised_magnetic(inputs, filterFlow, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic_fast(
        Inputs inputs,
        size_t maximumNumberResults,
        const LibraryContext* ctx,
        const AdviserConstraints& constraints) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    auto scope = ctx ? ctx->applyScoped() : LibraryContext::Scope{};
    ConstraintsScope constraintsScope(_constraints, constraints);
    return get_advised_magnetic_fast(inputs, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(Inputs inputs, std::map<MagneticFilters, double> weights, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    std::vector<MagneticFilterOperation> customMagneticFilterFlow{
        MagneticFilterOperation(MagneticFilters::COST, true, true, false, weights[MagneticFilters::COST]),
        MagneticFilterOperation(MagneticFilters::LOSSES, true, true, false, weights[MagneticFilters::LOSSES]),
        MagneticFilterOperation(MagneticFilters::DIMENSIONS, true, true, false, weights[MagneticFilters::DIMENSIONS]),
    };
    return get_advised_magnetic(inputs, customMagneticFilterFlow, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(Inputs inputs, std::vector<MagneticFilterOperation> filterFlow, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    // ABT #1718: see get_advised_magnetic_fast.
    Inputs::check_adviser_inputs_volt_second_balance(inputs);
    CurrentSignConvention::check_adviser_inputs(inputs);  // ABT #3527
    clear_scoring();
    _failedScorings.clear();  // stale rejections would mis-rank the next run (ABT #801)
    _failedCandidates.clear();  // this run's wound candidates the final gates reject (ABT #1942)
    _insulationClassRejections.clear();
    _windingRefusals.clear();  // this run's cores dropped on a winding refusal (ABT #3536)
    _emptyAdvice.clear();  // why this run is empty, if it is (ABT #2692)
    load_filter_flow(filterFlow, inputs);
    std::vector<Mas> masData;

    // Adopt the application tag from the inputs when the caller didn't set one
    // explicitly. CMC / DMC wizards tag their DesignRequirements with
    // INTERFERENCE_SUPPRESSION so the downstream filters (toroidal-only,
    // CM-appropriate ferrites, bifilar winding) can kick in — without this
    // auto-adoption the adviser defaults to POWER and treats the CMC like a
    // generic transformer. INTERFERENCE_SUPPRESSION also implies
    // AVAILABLE_CORES mode: toroidal EMI cores are catalog parts you pick off
    // the shelf, not blanks you grind a gap into.
    {
        auto reqAppOpt = inputs.get_design_requirements().get_application();
        // DesignRequirements.application is now a plain string (PEAS-sourced schema).
        if (reqAppOpt.has_value() && _application == MAS::MagneticApplication::POWER) {
            set_application(magnetic_application_from_string(reqAppOpt.value()));
            if (reqAppOpt.value() == "interferenceSuppression" &&
                _coreAdviserMode == CoreAdviser::CoreAdviserModes::STANDARD_CORES) {
                set_core_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
            }
        }
    }

    // Store original toroid setting for potential retry
    bool toroidsOriginallyEnabled = settings.get_use_toroidal_cores();

    // Snapshot all three core-filter settings so we can restore them on exit.
    // Without this, INTERFERENCE_SUPPRESSION (CMC/DMC) calls leak their
    // toroidal-only / concentric-disabled / cores-in-stock overrides into the
    // process-wide `settings` singleton AND into the cached global
    // `coreDatabase` (which is filtered at load time and only re-loaded when
    // empty). A subsequent caller — e.g. a DAB or LLC adviser test — then
    // sees an already-populated DB containing only toroids, prunes all
    // ferrite shapes away, and returns zero magnetics. See test pollution
    // bug: TestTopologyDabAdviser / TestTopologyLlc REQUIRE(results>=1) fails
    // when run after TestTopologyCmc.
    bool savedUseToroidalCores = settings.get_use_toroidal_cores();
    bool savedUseConcentricCores = settings.get_use_concentric_cores();
    bool savedUseOnlyCoresInStock = settings.get_use_only_cores_in_stock();

    // RAII restore of the three core-filter settings + the cached core DB. The
    // body below mutates these globals (high-voltage / interference-suppression
    // paths) and runs many throwing operations (get_advised_core, coil adviser,
    // simulate, score_magnetics); a manual restore at the end leaks the mutated
    // flags into every later call if any of them throws. The destructor restores
    // the snapshot on every exit path and drops the cached DB if a filter
    // actually changed, so the next consumer rebuilds it from the restored set.
    struct CoreFilterSettingsRestorer {
        Settings& settings;
        bool toroidal, concentric, onlyInStock;
        ~CoreFilterSettingsRestorer() {
            bool changed = settings.get_use_toroidal_cores() != toroidal ||
                           settings.get_use_concentric_cores() != concentric ||
                           settings.get_use_only_cores_in_stock() != onlyInStock;
            settings.set_use_toroidal_cores(toroidal);
            settings.set_use_concentric_cores(concentric);
            settings.set_use_only_cores_in_stock(onlyInStock);
            if (changed) {
                clear_loaded_cores();
                // The core-SHAPE catalog is filtered by the toroidal/concentric flags
                // too, so it must be dropped alongside the cores — otherwise a run
                // that narrowed to one family (e.g. an Interference-Suppression query
                // forcing toroidal-only) leaves a stale, partial shape catalog behind
                // for the next, differently-filtered consumer.
                clear_loaded_core_shapes();
            }
        }
    } coreFilterSettingsRestorer{settings, savedUseToroidalCores, savedUseConcentricCores, savedUseOnlyCoresInStock};

    // Check if high voltage requirements make toroids impractical
    // High voltage (>600V) with strict insulation requirements rarely works with toroids
    double maxVoltage = 0;
    auto insulationOpt = inputs.get_design_requirements().get_insulation();
    if (insulationOpt) {
        auto mainSupplyVoltageOpt = insulationOpt.value().get_main_supply_voltage();
        if (mainSupplyVoltageOpt) {
            auto voltages = mainSupplyVoltageOpt.value();
            maxVoltage = std::max({voltages.get_nominal().value_or(0), 
                                   voltages.get_minimum().value_or(0), 
                                   voltages.get_maximum().value_or(0)});
        }
    }
    
    if (toroidsOriginallyEnabled && maxVoltage > 600) {
        logEntry("High voltage requirements (" + std::to_string(int(maxVoltage)) + "V) detected. Disabling toroidal cores for better results.", "MagneticAdviser", 0);
        settings.set_use_toroidal_cores(false);
        toroidsOriginallyEnabled = false; // Don't retry since we proactively disabled
        clear_loaded_cores();
        clear_loaded_core_shapes();
    }

    if (get_application() == MAS::MagneticApplication::INTERFERENCE_SUPPRESSION) {
        settings.set_use_toroidal_cores(true);
        settings.set_use_only_cores_in_stock(false);
        settings.set_use_concentric_cores(false);
        // Force the global core + shape DBs to be rebuilt with the new filter
        // settings (both are filtered at load time and otherwise only reloaded
        // when empty).
        clear_loaded_cores();
        clear_loaded_core_shapes();
    }

    if (coreDatabase.empty() && !LibraryContext::Scope::anyActive()) {
        load_cores();
    }
    // Same rule as load_cores() above: inside a LibraryContext scope the
    // (possibly empty) wireDatabase IS the inventory — never refill it from
    // the public catalog (ABT #232).
    if (wireDatabase.empty() && !LibraryContext::Scope::anyActive()) {
        load_wires();
    }

    bool previousCoilIncludeAdditionalCoordinates = settings.get_coil_include_additional_coordinates();
    // RAII: keep the bool for the in-loop flag check below, but restore the
    // setting on every exit path (the body has throwing call paths).
    SettingsGuard<bool> coilIncludeCoordinatesGuard(settings,
        &Settings::get_coil_include_additional_coordinates,
        &Settings::set_coil_include_additional_coordinates, false);

    std::map<CoreAdviser::CoreAdviserFilters, double> coreWeights;
    for (auto flowStep : filterFlow) {
        if (flowStep.get_filter() == MagneticFilters::COST) {
            coreWeights[CoreAdviser::CoreAdviserFilters::COST] = flowStep.get_weight();
        }
        if (flowStep.get_filter() == MagneticFilters::DIMENSIONS) {
            coreWeights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = flowStep.get_weight();
        }
        if (flowStep.get_filter() == MagneticFilters::LOSSES) {
            coreWeights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = flowStep.get_weight();
        }
    }

    CoreAdviser coreAdviser;

    coreAdviser.set_unique_core_shapes(true);
    coreAdviser.set_application(get_application());
    coreAdviser.set_mode(get_core_mode());
    // ABT #3536: this search winds every core it takes with the real geometry and drops one on which no coil fits, so the
    // core adviser does not wind it first for the same verdict: on Alf's design it wound 22 cores to the end, minutes each
    // for one that cannot be wound, before this search had wound one.
    coreAdviser.set_check_real_winding(false);
    CoilAdviser coilAdviser;
    // ABT #164: thread the per-call wire-type constraints into the CoilAdviser
    // as a LOCAL filter (it prunes its own wire list) instead of swapping the
    // process-shared wireDatabase. Empty constraints => no wire pruning.
    coilAdviser.set_wire_constraints(_constraints);
    MagneticSimulator magneticSimulator;
    size_t numberWindings = inputs.get_design_requirements().get_turns_ratios().size() + 1;
    size_t coresWound = 0;
    // ABT #3536 (Alf, 2026-12-11): a core whose coils the winder refuses with a typed winding refusal (CoilException,
    // COIL_WINDING_ERROR: the real winder cannot lay this design out) is dropped, recorded with the refusal's code, and
    // the search goes on with the next core, as the core adviser's post-processing drops a core that cannot host its
    // winding. Every other throw (a logic_error, CALCULATION_INVALID_INPUT, ...) is a bug and still aborts the run.
    auto advise_coils_or_refuse = [&](Mas& masWithCore, const std::string& coreName, double numberCoils) -> std::optional<std::vector<Mas>> {
        try {
            auto advisedCoils = coilAdviser.get_advised_coil(masWithCore, numberCoils);
            if (advisedCoils.empty()) {
                // No coil, and the winder refused candidates by rule: why this core has none.
                for (const auto& [reason, message] : coilAdviser.get_last_winding_refusals()) {
                    _windingRefusals.push_back(WindingRefusal{coreName, ErrorCode::COIL_WINDING_ERROR, reason, message});
                }
            }
            return advisedCoils;
        }
        catch (const CoilException& e) {
            if (e.code() != ErrorCode::COIL_WINDING_ERROR) {
                throw;
            }
            _windingRefusals.push_back(WindingRefusal{coreName, e.code(), std::nullopt, e.what()});
            logEntry("Dropping core whose coils the winder refuses: " + coreName + ": " + e.what(), "MagneticAdviser", 2);
            return std::nullopt;
        }
    };

    logEntry("Getting core", "MagneticAdviser", 2);
    size_t expectedWoundCores = std::min(maximumNumberResults, std::max(size_t(2), size_t(floor(double(maximumNumberResults) / numberWindings))));
    size_t requestedCores = expectedWoundCores;
    std::vector<std::string> evaluatedCores;
    // Toroids among the evaluated cores: the retry without toroids only has something new to
    // try when some of the evaluated slots went to toroids.
    size_t numberEvaluatedToroidalCores = 0;
    size_t previouslyObtainedCores = SIZE_MAX;
    const size_t mostRequestedCores = expectedWoundCores + 40;  // two requests of 20 more cores each
    // ABT #4101: the first request lets the core adviser stop at the cores this search needs and two spare ones; when they do not
    // give enough wound cores, the same request is made again in full.
    const size_t sufficientCores = expectedWoundCores + 2;
    bool coreRequestCutShort = false;
    const size_t maxEvaluatedCores = 40;  // OPTIMIZATION: Balanced - 40 cores to capture variety including medium-sized
    // ABT #3536: the cores on which no coil could be wound with the real geometry. The core adviser used to leave them out of
    // the list it returns, so they count neither for the cores asked of it nor for the cores evaluated.
    size_t coresWithoutCoil = 0;
    // Memory bounds for the candidate pool. Each Mas in `masData` carries a
    // full ngspice-simulated operating point (per-turn time-series waveforms),
    // which can run to MBs per candidate. Without these caps, with
    // maximumNumberResults=100 we used to retain up to 40 cores * 50 coils
    // per core = 2000 fully-simulated mas, exhausting the WASM heap
    // (std::bad_alloc). See MKF_ISSUES.md M3.
    //   - Per-core cap: at most 5 coils per core, while still respecting very
    //     small request sizes (min with the original 0.5*N expression).
    //   - Global cap: never grow the pool past maximumNumberResults*4 — final
    //     scoring only keeps the top maximumNumberResults anyway, so 4x gives
    //     ample variety for the scoring/sort step without unbounded growth.
    const size_t perCoreCoilCap = std::min(size_t(5), size_t(ceil(maximumNumberResults * 0.5)));
    const size_t globalCandidateCap = std::max(size_t(1), maximumNumberResults) * 4;
    bool globalCapReached = false;
    // The coil adviser's INVALID-marked fallbacks, per core, NOT simulated as they arrive: they
    // are only ever returned when no core winds validly (drop_invalid_when_valid_exists), so
    // simulating each one on the way (and letting it fill the per-core and global candidate
    // caps) spent most of a search that went on to find valid designs. They are processed at
    // the end, and only if nothing valid was found.
    std::vector<std::vector<Mas>> deferredInvalidCoilsPerCore;
    auto defer_invalid_coils = [&](std::vector<Mas>& masesWithCoil) {
        std::vector<Mas> invalid;
        for (auto& masWithCoil : masesWithCoil) {
            if (coil_failed_validity_filters(masWithCoil)) {
                invalid.push_back(masWithCoil);
            }
        }
        if (!invalid.empty()) {
            deferredInvalidCoilsPerCore.push_back(std::move(invalid));
        }
    };
    auto add_deferred_invalid_coils = [&]() {
        if (deferredInvalidCoilsPerCore.empty()) {
            return;
        }
        logEntry("No core wound validly; returning the best designs that failed the validity filters, marked INVALID", "MagneticAdviser", 1);
        for (auto& invalidCoilsOfOneCore : deferredInvalidCoilsPerCore) {
            std::vector<std::pair<size_t, double>> usedNumberSectionsAndMargin;
            size_t processedCoils = 0;
            for (auto& masWithCoil : invalidCoilsOfOneCore) {
                auto outcome = process_wound_candidate(
                    masWithCoil, magneticSimulator, settings, previousCoilIncludeAdditionalCoordinates,
                    perCoreCoilCap, globalCandidateCap, usedNumberSectionsAndMargin, masData, processedCoils, _failedCandidates, _insulationClassRejections);
                if (outcome == WoundCandidateOutcome::GlobalCapHit) {
                    return;
                }
                if (outcome == WoundCandidateOutcome::PerCoreCapHit) {
                    break;
                }
            }
        }
        deferredInvalidCoilsPerCore.clear();
    };
    // ABT #3668 (Alf, 2026-12-15): the coil adviser's search beyond the wire limits (its INVALID retry) runs only once
    // every core has failed to wind validly. The cores on which no coil fit within the limits are kept, in the order
    // they were evaluated, and asked again with the retry on where the INVALID fallbacks are taken.
    coilAdviser.set_retry_beyond_wire_limits(false);
    struct CoreDeferredBeyondWireLimits {
        Mas mas;
        std::string coreName;
        double numberCoils;
    };
    std::vector<CoreDeferredBeyondWireLimits> coresDeferredBeyondWireLimits;
    auto defer_core_beyond_wire_limits = [&](const Mas& masWithCore, const std::string& coreName, double numberCoils,
                                             const std::optional<std::vector<Mas>>& advisedCoils) {
        if (advisedCoils && advisedCoils->empty() && coilAdviser.was_retry_beyond_wire_limits_deferred()) {
            coresDeferredBeyondWireLimits.push_back({masWithCore, coreName, numberCoils});
        }
    };
    auto search_deferred_cores_beyond_wire_limits = [&]() {
        if (coresDeferredBeyondWireLimits.empty()) {
            return;
        }
        auto deferredCores = std::move(coresDeferredBeyondWireLimits);
        coresDeferredBeyondWireLimits.clear();
        coilAdviser.set_retry_beyond_wire_limits(true);
        for (auto& deferred : deferredCores) {
            if (globalCapReached) {
                break;
            }
            logEntry("core: " + deferred.coreName + " (beyond the wire limits: no core wound validly)", "MagneticAdviser", 2);
            // This core's winding refusals were recorded when it was first asked.
            const size_t refusalsBefore = _windingRefusals.size();
            auto advisedCoils = advise_coils_or_refuse(deferred.mas, deferred.coreName, deferred.numberCoils);
            if (advisedCoils && advisedCoils->empty()) {
                _windingRefusals.resize(refusalsBefore);
            }
            if (!advisedCoils) {
                continue;
            }
            for (const auto& rejection : coilAdviser.get_last_temperature_rejections()) {
                _failedCandidates.push_back(rejection);
            }
            for (const auto& rejection : coilAdviser.get_last_insulation_class_rejections()) {
                _insulationClassRejections.push_back(rejection);
            }
            std::vector<std::pair<size_t, double>> usedNumberSectionsAndMargin;
            bool coreAccepted = false;
            size_t processedCoils = 0;
            defer_invalid_coils(advisedCoils.value());
            for (auto& masWithCoil : advisedCoils.value()) {
                if (coil_failed_validity_filters(masWithCoil)) {
                    continue;
                }
                auto outcome = process_wound_candidate(
                    masWithCoil, magneticSimulator, settings, previousCoilIncludeAdditionalCoordinates,
                    perCoreCoilCap, globalCandidateCap, usedNumberSectionsAndMargin, masData, processedCoils, _failedCandidates, _insulationClassRejections);
                if (outcome != WoundCandidateOutcome::Skipped) {
                    coreAccepted = true;
                }
                if (outcome == WoundCandidateOutcome::GlobalCapHit) {
                    logEntry("Reached globalCandidateCap (" + std::to_string(globalCandidateCap) + ")", "MagneticAdviser", 2);
                    globalCapReached = true;
                    break;
                }
                if (outcome == WoundCandidateOutcome::PerCoreCapHit) {
                    break;
                }
            }
            if (coreAccepted) {
                logEntry("Core wound!", "MagneticAdviser", 2);
                coresWound++;
            }
        }
        coilAdviser.set_retry_beyond_wire_limits(false);
    };
    while (coresWound < expectedWoundCores && requestedCores - coresWithoutCoil < mostRequestedCores &&
           evaluatedCores.size() - coresWithoutCoil < maxEvaluatedCores && !globalCapReached) {
        const bool repeatInFull = coreRequestCutShort;
        if (!repeatInFull) {
            requestedCores += 20;  // Linear growth instead of exponential
        }
        if (!repeatInFull && previouslyObtainedCores == SIZE_MAX) {
            coreAdviser.set_sufficient_number_results(sufficientCores);
        }
        // ABT #164: constraint-aware overload filters a LOCAL core/shape view
        // (ctx=nullptr; any ctx catalog override was already applied by the
        // outer LibraryContext::Scope). Empty _constraints => identical to the
        // plain get_advised_core(inputs, weights, requestedCores) path.
        auto masMagneticsWithCore = coreAdviser.get_advised_core(inputs, coreWeights, requestedCores, nullptr, _constraints);
        coreAdviser.set_sufficient_number_results(std::nullopt);
        coreRequestCutShort = coreAdviser.has_stopped_at_sufficient_number_results();

        if (!coreRequestCutShort) {
            if (previouslyObtainedCores == masMagneticsWithCore.size()) {
                break;
            }
            previouslyObtainedCores = masMagneticsWithCore.size();
        }
        // Coils asked per core: shared out over the cores of the full request, also when it was cut short.
        const size_t numberCoresOffered = coreRequestCutShort ? requestedCores : masMagneticsWithCore.size();
        const double coilsPerCore = std::max(2.0, ceil(double(maximumNumberResults) / numberCoresOffered));

        for (auto& [mas, coreScoring] : masMagneticsWithCore) {
            auto coreNameOpt = mas.get_magnetic().get_core().get_name();
            if (!coreNameOpt) {
                continue;
            }
            std::string coreName = coreNameOpt.value();
            
            if (std::find(evaluatedCores.begin(), evaluatedCores.end(), coreName) != evaluatedCores.end()) {
                continue;
            }
            else {
                evaluatedCores.push_back(coreName);
                if (mas.get_magnetic().get_core().get_functional_description().get_type() == CoreType::TOROIDAL) {
                    numberEvaluatedToroidalCores++;
                }
            }

            // Check performance limit
            if (evaluatedCores.size() - coresWithoutCoil >= maxEvaluatedCores) {
                logEntry("Reached maxEvaluatedCores limit (" + std::to_string(maxEvaluatedCores) + ")", "MagneticAdviser", 2);
                break;
            }

            logEntry("core: " + coreName, "MagneticAdviser", 2);
            logEntry("Getting coil", "MagneticAdviser", 2);
            std::vector<std::pair<size_t, double>> usedNumberSectionsAndMargin;
            auto advisedCoils = advise_coils_or_refuse(mas, coreName, coilsPerCore);
            defer_core_beyond_wire_limits(mas, coreName, coilsPerCore, advisedCoils);
            if (settings.get_coil_use_real_winding_geometry() && (!advisedCoils || advisedCoils->empty())) {
                coresWithoutCoil++;
            }
            if (!advisedCoils) {
                continue;
            }
            auto& masMagneticsWithCoreAndCoil = advisedCoils.value();
            // The coil adviser's temperature gate judges every wound coil before returning it (ABT #1394), so the
            // coils it rejects never reach process_wound_candidate: each is recorded here with its reason.
            for (const auto& rejection : coilAdviser.get_last_temperature_rejections()) {
                _failedCandidates.push_back(rejection);
            }
            for (const auto& rejection : coilAdviser.get_last_insulation_class_rejections()) {
                _insulationClassRejections.push_back(rejection);
            }

            // A core counts as wound only once one of its valid coils survives
            // process_wound_candidate's gates (saturation, temperature). Neither the coil
            // adviser's INVALID-marked fallbacks nor coils the gates drop count: a search that
            // counted them stopped after expectedWoundCores cores whose every coil was invalid
            // (the simulated PSFB: three undersized ferrites over the current density limit) or
            // too hot, before reaching a core large enough to wind cool.
            bool coreAccepted = false;
            size_t processedCoils = 0;
            defer_invalid_coils(masMagneticsWithCoreAndCoil);
            for (auto mas : masMagneticsWithCoreAndCoil) {
                if (coil_failed_validity_filters(mas)) {
                    continue;
                }
                auto outcome = process_wound_candidate(
                    mas, magneticSimulator, settings, previousCoilIncludeAdditionalCoordinates,
                    perCoreCoilCap, globalCandidateCap, usedNumberSectionsAndMargin, masData, processedCoils, _failedCandidates, _insulationClassRejections);
                if (outcome != WoundCandidateOutcome::Skipped) {
                    coreAccepted = true;
                }
                if (outcome == WoundCandidateOutcome::GlobalCapHit) {
                    logEntry("Reached globalCandidateCap (" + std::to_string(globalCandidateCap) + ")", "MagneticAdviser", 2);
                    globalCapReached = true;
                    break;
                }
                if (outcome == WoundCandidateOutcome::PerCoreCapHit) {
                    break;
                }
            }
            if (coreAccepted) {
                logEntry("Core wound!", "MagneticAdviser", 2);
                coresWound++;
            }
            if (globalCapReached) {
                break;
            }
            if (coresWound >= expectedWoundCores) {
                break;
            }
        }
    }

    // The retry without toroids evaluates the core list again with the toroids taken out. When no
    // evaluated core was a toroid it would wind the same cores with the same coil adviser and
    // fail the same way (psfb-10kw: 40 non-toroidal cores, all INVALID, wound twice), so it
    // only runs when toroids took some of the evaluated slots.
    const bool retryWithoutToroids = toroidsOriginallyEnabled && numberEvaluatedToroidalCores > 0;
    if (toroidsOriginallyEnabled && !retryWithoutToroids && masData.empty()) {
        logEntry("No magnetics found; none of the " + std::to_string(evaluatedCores.size()) +
                 " evaluated cores was a toroid, so a retry without toroids would wind the same cores again: not retrying",
                 "MagneticAdviser", 2);
    }
    // With toroids to drop, the retry below gets its chance before settling for INVALID designs.
    if (masData.empty() && !retryWithoutToroids) {
        search_deferred_cores_beyond_wire_limits();
    }
    if (masData.empty() && !retryWithoutToroids) {
        add_deferred_invalid_coils();
    }
    logEntry("Found " + std::to_string(masData.size()) + " magnetics", "MagneticAdviser", 2);
    
    auto masMagneticsWithScoring = score_magnetics(masData, filterFlow);
    drop_invalid_when_valid_exists(masMagneticsWithScoring);

        sort(masMagneticsWithScoring.begin(), masMagneticsWithScoring.end(), [](std::pair<Mas, double>& b1, std::pair<Mas, double>& b2) {
            if (b1.second != b2.second) {
                return b1.second > b2.second;
            }
            // Deterministic tiebreaker: lexicographic reference. Without this,
            // parts with equal totalScoring (common when one filter dominates
            // and other filter contributions saturate) get reordered between
            // runs by std::sort's unstable behaviour, breaking ranking
            // determinism in the UI and tests.
            return b1.first.get_mutable_magnetic().get_reference() < b2.first.get_mutable_magnetic().get_reference();
        });

    if (masMagneticsWithScoring.size() > maximumNumberResults) {
        masMagneticsWithScoring = std::vector<std::pair<Mas, double>>(masMagneticsWithScoring.begin(), masMagneticsWithScoring.end() - (masMagneticsWithScoring.size() - maximumNumberResults));
    }

    // Retry without toroids if toroids were enabled but no results found
    if (masMagneticsWithScoring.empty() && retryWithoutToroids) {
        logEntry("No magnetics found with toroids enabled. Retrying without toroids...", "MagneticAdviser", 0);
        settings.set_use_toroidal_cores(false);
        clear_loaded_cores();
        // Reset evaluated cores to allow re-evaluation
        evaluatedCores.clear();
        coresWound = 0;
        masData.clear();
        
        // Retry the core search
        coresWithoutCoil = 0;
        requestedCores = expectedWoundCores;
        previouslyObtainedCores = SIZE_MAX;
        globalCapReached = false;
        while (coresWound < expectedWoundCores && requestedCores - coresWithoutCoil < mostRequestedCores &&
           evaluatedCores.size() - coresWithoutCoil < maxEvaluatedCores && !globalCapReached) {
            requestedCores += 20;
            auto masMagneticsWithCore = coreAdviser.get_advised_core(inputs, coreWeights, requestedCores, nullptr, _constraints);

            if (previouslyObtainedCores == masMagneticsWithCore.size()) {
                break;
            }
            previouslyObtainedCores = masMagneticsWithCore.size();

            for (auto& [mas, coreScoring] : masMagneticsWithCore) {
                auto coreNameOpt = mas.get_magnetic().get_core().get_name();
                if (!coreNameOpt) {
                    continue;
                }
                std::string coreName = coreNameOpt.value();
                
                if (std::find(evaluatedCores.begin(), evaluatedCores.end(), coreName) != evaluatedCores.end()) {
                    continue;
                }
                else {
                    evaluatedCores.push_back(coreName);
                }

                if (evaluatedCores.size() - coresWithoutCoil >= maxEvaluatedCores) {
                    logEntry("Reached maxEvaluatedCores limit (" + std::to_string(maxEvaluatedCores) + ")", "MagneticAdviser", 2);
                    break;
                }

                logEntry("core: " + coreName, "MagneticAdviser", 2);
                logEntry("Getting coil", "MagneticAdviser", 2);
                std::vector<std::pair<size_t, double>> usedNumberSectionsAndMargin;
                auto advisedCoils = advise_coils_or_refuse(mas, coreName, std::max(2.0, ceil(double(maximumNumberResults) / masMagneticsWithCore.size())));
                defer_core_beyond_wire_limits(mas, coreName, std::max(2.0, ceil(double(maximumNumberResults) / masMagneticsWithCore.size())), advisedCoils);
                if (settings.get_coil_use_real_winding_geometry() && (!advisedCoils || advisedCoils->empty())) {
                    coresWithoutCoil++;
                }
                if (!advisedCoils) {
                    continue;
                }
                auto& masMagneticsWithCoreAndCoil = advisedCoils.value();
                // The coil adviser's temperature gate judges every wound coil before returning it (ABT #1394), so the
                // coils it rejects never reach process_wound_candidate: each is recorded here with its reason.
                for (const auto& rejection : coilAdviser.get_last_temperature_rejections()) {
                    _failedCandidates.push_back(rejection);
                }
                for (const auto& rejection : coilAdviser.get_last_insulation_class_rejections()) {
                    _insulationClassRejections.push_back(rejection);
                }
                bool coreAccepted = false;  // see the main loop: counted once a coil survives the gates
                size_t processedCoils = 0;

                // ABT #105: run retry candidates through the SAME validation path
                // as the main loop (guards → dedup → delimit → simulate → final
                // isat gate) instead of pushing raw, unsimulated, un-saturation-
                // checked magnetics.
                defer_invalid_coils(masMagneticsWithCoreAndCoil);
                for (auto& masWithCoil : masMagneticsWithCoreAndCoil) {
                    if (coil_failed_validity_filters(masWithCoil)) {
                        continue;
                    }
                    auto outcome = process_wound_candidate(
                        masWithCoil, magneticSimulator, settings, previousCoilIncludeAdditionalCoordinates,
                        perCoreCoilCap, globalCandidateCap, usedNumberSectionsAndMargin, masData, processedCoils, _failedCandidates, _insulationClassRejections);
                    if (outcome != WoundCandidateOutcome::Skipped) {
                        coreAccepted = true;
                    }
                    if (outcome == WoundCandidateOutcome::GlobalCapHit) {
                        logEntry("Reached globalCandidateCap (" + std::to_string(globalCandidateCap) + ") in retry", "MagneticAdviser", 2);
                        globalCapReached = true;
                        break;
                    }
                    if (outcome == WoundCandidateOutcome::PerCoreCapHit) {
                        break;
                    }
                }
                if (coreAccepted) {
                    logEntry("Core wound!", "MagneticAdviser", 2);
                    coresWound++;
                }
            }
            if (globalCapReached) {
                break;
            }
            if (coresWound >= expectedWoundCores) {
                break;
            }
        }
        
        if (masData.empty()) {
            search_deferred_cores_beyond_wire_limits();
        }
        if (masData.empty()) {
            add_deferred_invalid_coils();
        }
        logEntry("Found " + std::to_string(masData.size()) + " magnetics without toroids", "MagneticAdviser", 2);
        masMagneticsWithScoring = score_magnetics(masData, filterFlow);
        drop_invalid_when_valid_exists(masMagneticsWithScoring);

        sort(masMagneticsWithScoring.begin(), masMagneticsWithScoring.end(), [](std::pair<Mas, double>& b1, std::pair<Mas, double>& b2) {
            return b1.second > b2.second;
        });

        if (masMagneticsWithScoring.size() > maximumNumberResults) {
            masMagneticsWithScoring = std::vector<std::pair<Mas, double>>(masMagneticsWithScoring.begin(), masMagneticsWithScoring.end() - (masMagneticsWithScoring.size() - maximumNumberResults));
        }
    }

    // ABT #2692: an empty answer says why. Wound candidates that all failed the final checks (their reasons are in
    // _failedCandidates), cores on which no coil wound, or else the steps that left the core search empty.
    if (masMagneticsWithScoring.empty()) {
        if (!_failedCandidates.empty()) {
            _emptyAdvice.push_back(EmptyAdviceCause{EmptyAdviceReason::NO_CANDIDATE_PASSED_FINAL_CHECKS, std::nullopt});
        }
        else if (!evaluatedCores.empty()) {
            _emptyAdvice.push_back(EmptyAdviceCause{EmptyAdviceReason::NO_COIL_WOUND, std::nullopt});
        }
        else {
            _emptyAdvice = coreAdviser.get_empty_advice();
        }
    }

    // coil_include_additional_coordinates and the three core-filter settings
    // (plus the cached core DB) are restored on scope exit by
    // coilIncludeCoordinatesGuard and coreFilterSettingsRestorer (declared
    // above), so they survive exceptions thrown anywhere in the body.
    return masMagneticsWithScoring;
}

namespace {

// How many windings a catalogue part has: its coil's, or for a datasheet-only part (no
// construction, see Magnetic.h) what its datasheet states. A single-winding datasheet subtype is
// one winding; any other must state numberOfWindings, or the part cannot be matched to the
// operating point's excitations and is refused loudly rather than guessed.
size_t catalogue_number_windings(const Magnetic& magnetic) {
    if (magnetic.has_coil()) {
        return magnetic.get_coil().get_functional_description().size();
    }
    const auto& manufacturerInfo = magnetic.get_manufacturer_info();
    if (manufacturerInfo && manufacturerInfo->get_datasheet_info()) {
        const auto datasheetInfo = manufacturerInfo->get_datasheet_info().value();  // by-value getter: copy
        if (datasheetInfo.get_part() && datasheetInfo.get_part()->get_number_of_windings()) {
            return static_cast<size_t>(datasheetInfo.get_part()->get_number_of_windings().value());
        }
        if (datasheetInfo.get_electrical() && !datasheetInfo.get_electrical()->empty()) {
            auto subtype = datasheetInfo.get_electrical()->front().get_subtype();
            if (subtype == ElectricalSubtype::INDUCTOR || subtype == ElectricalSubtype::CHIP_BEAD || subtype == ElectricalSubtype::CABLE_CORE) {
                return 1;
            }
        }
    }
    throw InvalidInputException(ErrorCode::MISSING_DATA, "catalogue magnetic '" + magnetic.get_reference() + "' has no coil, and its datasheet states neither its number of windings nor a single-winding subtype");
}

}  // namespace

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(Inputs inputs, std::vector<Magnetic> catalogueMagnetics, size_t maximumNumberResults, bool strict) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    return get_advised_magnetic(inputs, catalogueMagnetics, _defaultCatalogueMagneticFilterFlow, maximumNumberResults, strict);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(Inputs inputs, std::vector<Magnetic> catalogueMagnetics, std::vector<MagneticFilterOperation> filterFlow, size_t maximumNumberResults, bool strict) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    std::vector<Mas> catalogueMagneticsWithInputs;
    for (auto magnetic : catalogueMagnetics) {
        if (inputs.get_operating_points().size() > 0 && catalogue_number_windings(magnetic) != inputs.get_operating_points()[0].get_excitations_per_winding().size()) {
            continue;
        }
        Mas mas;
        mas.set_inputs(inputs);
        mas.set_magnetic(magnetic);
        catalogueMagneticsWithInputs.push_back(mas);
    }

    return get_advised_magnetic(catalogueMagneticsWithInputs, filterFlow, maximumNumberResults, strict);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(Inputs inputs, const std::map<std::string, Magnetic>& catalogueMagnetics, std::vector<MagneticFilterOperation> filterFlow, size_t maximumNumberResults, bool strict) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    std::vector<Mas> catalogueMagneticsWithInputs;
    catalogueMagneticsWithInputs.reserve(catalogueMagnetics.size());
    for (const auto& [reference, magnetic] : catalogueMagnetics) {
        if (inputs.get_operating_points().size() > 0 && catalogue_number_windings(magnetic) != inputs.get_operating_points()[0].get_excitations_per_winding().size()) {
            continue;
        }
        Mas mas;
        mas.set_inputs(inputs);
        mas.set_magnetic(magnetic);
        catalogueMagneticsWithInputs.push_back(mas);
    }

    return get_advised_magnetic(catalogueMagneticsWithInputs, filterFlow, maximumNumberResults, strict);
}

std::vector<std::pair<Mas, double>> MagneticAdviser::get_advised_magnetic(std::vector<Mas> catalogueMagneticsWithInputs, std::vector<MagneticFilterOperation> filterFlow, size_t maximumNumberResults, bool strict) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)

    // No candidate magnetics survived upstream filtering — e.g. the requested
    // winding count has no matching parts in the catalogue (the callers above
    // skip any magnetic whose functionalDescription size differs from the
    // operating point's excitations-per-winding count). With an empty vector the
    // `catalogueMagneticsWithInputs[0]` access below reads past the end and
    // segfaults in the Inputs copy constructor. "No matching candidate" is a
    // legitimate outcome, so return an empty result set instead of crashing.
    if (catalogueMagneticsWithInputs.empty()) {
        return {};
    }

    // Clear the process-global _scorings map so stale entries from previous adviser
    // calls (same process, same catalog) do not pollute this run's min/max
    // normalization. Without this, top scores never reach 1.0 and identical inputs
    // can produce different rankings between runs.
    clear_scoring();
    _failedScorings.clear();  // stale rejections would mis-rank the next run (ABT #801)
    _lossesNotEvaluable.clear();
    _failedCandidates.clear();
    _insulationClassRejections.clear();
    _judgedFrequencies.clear();
    _measuredFrequencies.clear();

    load_filter_flow(filterFlow, catalogueMagneticsWithInputs[0].get_inputs());
    // ABT #1679: the loss-model frequency-span gate below exists for the computations that need
    // core losses at the operating frequencies -- a loss-based filter of the flow, or the final
    // simulation (MagneticSimulator::simulate computes the core losses at every operating point).
    // A flow that computes none (e.g. a common-mode choke search on impedance and size, whose 50 Hz
    // mains point lies below many ferrites' loss fits) has no reason to exclude a part for its fit.
    bool coreLossesComputed = _simulateResults;
    for (const auto& filterConfiguration : filterFlow) {
        coreLossesComputed |= _filters[filterConfiguration.get_filter()]->computes_core_losses();
    }
    // Records the requirement frequencies a filter judged this candidate on (filters that skip
    // points their data cannot evaluate, see MagneticFilter::get_judged_frequencies).
    auto recordJudgedFrequencies = [this](MagneticFilters filterEnum, Magnetic& magnetic, Inputs& inputs) {
        if (auto judgedFrequencies = _filters[filterEnum]->get_judged_frequencies(&magnetic, &inputs)) {
            _judgedFrequencies[magnetic.get_reference()][filterEnum] = judgedFrequencies.value();
        }
        if (auto measuredFrequencies = _filters[filterEnum]->get_measured_frequencies(&magnetic, &inputs)) {
            _measuredFrequencies[magnetic.get_reference()][filterEnum] = measuredFrequencies.value();
        }
    };
    // A filter that failed a part on a stated verdict (e.g. MAGNETIZING_INDUCTANCE on saturation, ABT #2124) says why,
    // and the part is listed in get_failed_candidates() with it.
    auto recordRejectionReason = [this](MagneticFilters filterEnum, Magnetic& magnetic, bool valid) {
        if (valid) {
            return;
        }
        if (auto reason = _filters[filterEnum]->get_last_rejection_reason()) {
            _failedCandidates.push_back({magnetic.get_reference(), std::string(magic_enum::enum_name(filterEnum)) + ": " + reason.value()});
        }
    };
    std::vector<MagneticFilterOperation> strictlyRequiredFilterFlow;
    std::vector<MagneticFilterOperation> nonStrictlyRequiredFilterFlow;
    std::vector<Mas> validMas;
    MagneticSimulator magneticSimulator;

    std::map<std::string, double> scoringPerReference;
    std::vector<Mas> catalogueMasWithStriclyRequirementsPassed;
    for (auto filterConfiguration : filterFlow) {
        if (filterConfiguration.get_strictly_required()) {
            strictlyRequiredFilterFlow.push_back(filterConfiguration);
            // break;
        }
        else {
            nonStrictlyRequiredFilterFlow.push_back(filterConfiguration);
        }
    }
    // Detect data-corruption-class failures vs per-core failures.
    // A throw is "per-core" when it depends on the specific core
    // (geometry mismatch, bobbin lookup miss, etc.) — different
    // candidates raise different exceptions. A throw is
    // "data-class" when every candidate hits the SAME message
    // (typically an operating-point malformation: zero harmonics,
    // missing excitation, etc.); retrying every candidate is
    // useless and just burns wall-clock to no end. Bail out after
    // a small streak of identical messages so callers see a
    // diagnosable error instead of timing out.
    static constexpr size_t kIdenticalThrowBailThreshold = 8;
    std::string previousThrowMessage;
    size_t identicalThrowStreak = 0;
    // ABT #2124 (Alf, 2026-10-28): the catalogue search's filters evaluate their losses in one pass (losses at the
    // operating point's ambient temperature, the hottest point estimated once; see CatalogueSearchOnePassScope in
    // Settings.h). The scope ends before the final simulation of the hits returned below.
    std::optional<CatalogueSearchOnePassScope> catalogueSearchOnePass;
    catalogueSearchOnePass.emplace();
    for (size_t index = 0; index < catalogueMagneticsWithInputs.size(); ++index) {
        auto mas = catalogueMagneticsWithInputs[index];
        std::vector<Outputs> outputs;
        auto inputs = mas.get_inputs();
        auto magnetic = mas.get_magnetic();
        bool validMagnetic = true;
        // ABT #1456: a part whose core material has no loss coefficients at an operating frequency (outside
        // its fitted Steinmetz span) is excluded here, before any filter computes losses. The loss filters
        // would throw on it, and 8 identical throws in a row -- a catalogue carries many parts of one
        // material -- abort the whole run. This gate is hard, whatever `strict` says, and scores
        // nothing. It applies only when the flow or the final simulation computes core losses (ABT
        // #1679), and an excluded part is reported in get_failed_candidates() with the reason.
        // A part whose core material has no core-loss model at all is neither dropped nor allowed to
        // abort the run: every loss-based filter is not applicable to it (MagneticFilterCoreLossesBased),
        // it is ranked on the others, and it is flagged with the reason for the caller to show.
        if (auto reason = MagneticFilter::core_losses_not_evaluable_reason(&magnetic)) {
            _lossesNotEvaluable[magnetic.get_reference()] = reason.value();
            logEntry("MagneticAdviser: " + magnetic.get_reference() + ": losses not evaluable: " + reason.value(), "MagneticAdviser", 2);
        }
        if (coreLossesComputed && _lossModelFrequencySpanFilter.applies_to(&magnetic)) {
            if (auto reason = MagneticFilterLossModelFrequencySpan::material_not_evaluable_reason(magnetic.get_core().resolve_material(), inputs)) {
                std::string computedBy = _simulateResults ? "the final simulation computes core losses at every operating point"
                                                          : "a filter of the flow computes core losses";
                logEntry("MagneticAdviser: excluding " + magnetic.get_reference() + ": " + reason.value(), "MagneticAdviser", 2);
                _failedCandidates.push_back({magnetic.get_reference(),
                                             std::string(magic_enum::enum_name(MagneticFilters::LOSS_MODEL_FREQUENCY_SPAN)) + ": " +
                                             reason.value() + " (" + computedBy + ")"});
                continue;
            }
        }
        for (auto filterConfiguration : strictlyRequiredFilterFlow) {
            MagneticFilters filterEnum = filterConfiguration.get_filter();
            // A filter that cannot judge this part (e.g. a core-loss filter on a datasheet-only
            // part) neither passes nor fails it and records no score: the part is ranked on the
            // filters that do apply to it.
            if (!_filters[filterEnum]->applies_to(&magnetic)) {
                continue;
            }

            try {
                auto [valid, scoring] = _filters[filterEnum]->evaluate_magnetic(&magnetic, &inputs, &outputs);
                add_scoring(magnetic.get_reference(), filterEnum, scoring);
                recordJudgedFrequencies(filterEnum, magnetic, inputs);
                recordRejectionReason(filterEnum, magnetic, valid);
                if (strict) {
                    validMagnetic &= valid;
                    if (!valid) {
                        break;
                    }
                }
                // Successful evaluation resets the streak.
                identicalThrowStreak = 0;
                previousThrowMessage.clear();
            }
            catch (const RequirementOutsideMaterialDataException& e) {
                // Not a malformed input: the part's material has no data where the requirement
                // lies, and every part of that material says the same. It does not count toward
                // the identical-throw abort below, which would otherwise end the search after 8
                // parts of one material in a row.
                logEntry(std::string("MagneticAdviser: strict filter ") + std::string(magic_enum::enum_name(filterEnum)) + " cannot judge magnetic: " + e.what(), "MagneticAdviser", 2);
                _failedCandidates.push_back({magnetic.get_reference(), std::string(magic_enum::enum_name(filterEnum)) + ": " + e.what()});
                validMagnetic = false;
                break;
            }
            catch (const std::exception& e) {
                logEntry(std::string("MagneticAdviser: strict filter ") + std::string(magic_enum::enum_name(filterEnum)) + " threw, rejecting magnetic: " + e.what(), "MagneticAdviser", 2);
                _failedCandidates.push_back({magnetic.get_reference(), std::string(magic_enum::enum_name(filterEnum)) + ": " + e.what()});
                std::string thisMsg = e.what();
                if (thisMsg == previousThrowMessage) {
                    ++identicalThrowStreak;
                } else {
                    previousThrowMessage = thisMsg;
                    identicalThrowStreak = 1;
                }
                validMagnetic = false;
                break;
            }
        }
        if (identicalThrowStreak >= kIdenticalThrowBailThreshold) {
            throw InvalidInputException(
                ErrorCode::INVALID_INPUT,
                std::string("MagneticAdviser: aborted after ") +
                std::to_string(identicalThrowStreak) +
                " consecutive candidates failed with identical error '" +
                previousThrowMessage +
                "'. The failure is not core-specific — the operating point or " +
                "inputs are malformed (e.g. zero-harmonic excitation). Fix " +
                "process_design_requirements / process_operating_points for " +
                "this topology rather than continuing the candidate search."
            );
        }

        if (validMagnetic) {
            Mas resultMas;
            resultMas.set_magnetic(magnetic);
            resultMas.set_inputs(inputs);
            resultMas.set_outputs(outputs);
            catalogueMasWithStriclyRequirementsPassed.push_back(resultMas);
        }
    }

    for (size_t index = 0; index < catalogueMasWithStriclyRequirementsPassed.size(); ++index) {
        auto mas = catalogueMasWithStriclyRequirementsPassed[index];
        // Seed `outputs` from the strict-loop's accumulated outputs so the
        // final resultMas carries them. Previously this re-initialised to an
        // empty vector and the strict-loop outputs (e.g. core/winding losses
        // from LOSSES_NO_PROXIMITY) were discarded.
        auto outputs = mas.get_outputs();
        auto inputs = mas.get_inputs();
        auto magnetic = mas.get_magnetic();
        bool valid = true;
        // Iterate only the non-strict filters here. The strict ones were already
        // evaluated and scored in the previous loop; re-running them is wasted work
        // (and ~2x slowdown for filter flows dominated by strict filters such as CMC).
        // Re-running is otherwise harmless because add_scoring overwrites by key.
        for (auto filterConfiguration : nonStrictlyRequiredFilterFlow) {
            MagneticFilters filterEnum = filterConfiguration.get_filter();
            if (!_filters[filterEnum]->applies_to(&magnetic)) {
                continue;  // not applicable: no score, see the strict loop
            }

            try {
                // Loop B is intentionally score-only: the per-filter `valid` flag is
                // discarded for non-strict filters. We rely on the outer `valid`
                // staying true so this magnetic survives into `validMas`.
                //
                // Do NOT change this to `valid &= filterValid` without also handling
                // the case where every part is rejected: the empty-validMas branch
                // below recurses with `strict=false`, and a non-strict filter that
                // still rejects everything would recurse forever and stack-overflow.
                auto [filterValid, scoring] = _filters[filterEnum]->evaluate_magnetic(&magnetic, &inputs, &outputs);
                add_scoring(magnetic.get_reference(), filterEnum, scoring);
                recordJudgedFrequencies(filterEnum, magnetic, inputs);
                recordRejectionReason(filterEnum, magnetic, filterValid);
                // A candidate this filter rejected must rank WORST for it, never
                // best. evaluate_magnetic returns 0.0 on rejection (a sentinel, not
                // a distance), and with invert=true 0.0 is the top score — so
                // without this, parts that fail the requirement outrank the parts
                // that meet it. get_scorings() turns this into the worst normalized
                // value for the filter (ABT #801).
                if (!filterValid) {
                    _failedScorings[filterEnum].insert(magnetic.get_reference());
                }
            }
            catch (const std::exception& e) {
                logEntry(std::string("MagneticAdviser: non-strict filter ") + std::string(magic_enum::enum_name(filterEnum)) + " threw, rejecting magnetic: " + e.what(), "MagneticAdviser", 2);
                _failedCandidates.push_back({magnetic.get_reference(), std::string(magic_enum::enum_name(filterEnum)) + ": " + e.what()});
                valid = false;
                break;
            }
        }

        if (valid) {
            Mas resultMas;
            resultMas.set_magnetic(magnetic);
            resultMas.set_inputs(inputs);
            resultMas.set_outputs(outputs);
            validMas.push_back(resultMas);
        }
    }

    auto scoringsPerReferencePerFilter = get_scorings();

    // Build weight lookup from filter flow for weighted scoring
    std::map<MagneticFilters, double> filterWeights;
    double totalWeight = 0;
    for (auto& filterConfiguration : filterFlow) {
        filterWeights[filterConfiguration.get_filter()] = filterConfiguration.get_weight();
        totalWeight += filterConfiguration.get_weight();
    }

    std::vector<std::pair<Mas, double>> masMagneticsWithScoring;

    if (validMas.size() > 0) {

        for (auto mas : validMas) {
            auto reference = mas.get_mutable_magnetic().get_reference();
            double totalScoring = 0;
            double usedWeight = 0;
            for (auto [filter, scoring] : scoringsPerReferencePerFilter[reference]) {
                double weight = filterWeights.count(filter) ? filterWeights[filter] : 1.0;
                // get_scorings() has ALREADY scaled each filter's score into [0, weight]
                // (normalize_scoring multiplies by the operation's weight). Multiplying by the
                // weight again here applied it twice -- an effective weight of w^2, and totals
                // above 1 (a part best on a weight-2 filter scored (2*2)/3). Summing the weighted
                // scores and dividing by the weights used is the weighted mean, in [0, 1].
                totalScoring += scoring;
                usedWeight += weight;
            }
            // Normalize by total weight used (weighted average)
            if (usedWeight > 0) {
                totalScoring /= usedWeight;
            }
            masMagneticsWithScoring.push_back({mas, totalScoring});
        }

        sort(masMagneticsWithScoring.begin(), masMagneticsWithScoring.end(), [](std::pair<Mas, double>& b1, std::pair<Mas, double>& b2) {
            return b1.second > b2.second;
        });

        if (_simulateResults) {
            // ABT #3528 (Alf, 2026-12-13): the hits are simulated with the loss <-> temperature loop, so the losses
            // returned are those of the part at its own temperature and a winding too hot for any insulation class is
            // refused. One pass at ambient returned a 286 C, 30.6 W toroid as 15.0 W.
            catalogueSearchOnePass.reset();
            // ABT #2124 (Alf, 2026-10-28): the hits are taken in ranking order until there are
            // maximumNumberResults of them. A candidate that fails its final simulation is reported in
            // get_failed_candidates() with the reason, and the next-ranked candidate takes its place, so a
            // failure no longer shortens the list while ranked candidates remain.
            std::vector<std::pair<Mas, double>> masMagneticsWithScoringSimulated;
            for (auto [mas, scoring] : masMagneticsWithScoring) {
                if (masMagneticsWithScoringSimulated.size() >= maximumNumberResults) {
                    break;
                }
                // A datasheet-only part has no construction to simulate. It is returned as
                // ranked, without simulated outputs -- dropping it here would silently remove
                // a part every filter just accepted.
                if (!(mas.get_magnetic().has_core() && mas.get_magnetic().has_coil())) {
                    masMagneticsWithScoringSimulated.push_back({mas, scoring});
                    continue;
                }
                // Nor can a part whose core losses are not evaluable be simulated (the simulation
                // computes them): it is returned as ranked, and get_losses_not_evaluable() says why.
                if (_lossesNotEvaluable.contains(mas.get_magnetic().get_reference())) {
                    masMagneticsWithScoringSimulated.push_back({mas, scoring});
                    continue;
                }
                try {
                    mas = magneticSimulator.simulate(mas, true);
                } catch (const std::exception& e) {
                    logEntry(std::string("MagneticAdviser: skipping final-simulate candidate: ") + e.what(), "MagneticAdviser", 2);
                    _failedCandidates.push_back({mas.get_magnetic().get_reference(), std::string("final simulation: ") + e.what()});
                    continue;
                }
                // ABT #2052: a point past the end of the magnetisation curve no longer throws out of simulate.
                if (auto saturates = reason_core_saturates_past_magnetisation_curve(mas)) {
                    logEntry("MagneticAdviser: skipping final-simulate candidate: " + saturates.value(), "MagneticAdviser", 2);
                    _failedCandidates.push_back({mas.get_magnetic().get_reference(), "final simulation: " + saturates.value()});
                    continue;
                }
                // ABT #3528: nor a part that finds no steady temperature at this operating point (its winding runs away).
                // simulate keeps it for a design the user gives, with its losses at ambient and no temperature
                // (NoThermalOperatingPointPolicy); returned here it read as a part at ambient: 1.3 kW of copper loss at 25 C.
                std::optional<std::string> noThermalOperatingPoint;
                for (const auto& output : mas.get_outputs()) {
                    if (!noThermalOperatingPoint && output.get_core_losses()) {
                        noThermalOperatingPoint = MagneticSimulator::get_no_thermal_operating_point_reason(output.get_core_losses().value());
                    }
                }
                if (noThermalOperatingPoint) {
                    const std::string reason = "final simulation: no thermal operating point: " + noThermalOperatingPoint.value();
                    logEntry("MagneticAdviser: skipping final-simulate candidate: " + reason, "MagneticAdviser", 2);
                    _failedCandidates.push_back({mas.get_magnetic().get_reference(), reason});
                    continue;
                }
                if (refuse_winding_above_insulation_classes(mas, "final simulation: ", _failedCandidates, _insulationClassRejections)) {
                    continue;
                }
                masMagneticsWithScoringSimulated.push_back({mas, scoring});
            }

            return masMagneticsWithScoringSimulated;
        }
        else {
            if (masMagneticsWithScoring.size() > maximumNumberResults) {
                masMagneticsWithScoring = std::vector<std::pair<Mas, double>>(masMagneticsWithScoring.begin(), masMagneticsWithScoring.end() - (masMagneticsWithScoring.size() - maximumNumberResults));
            }
            return masMagneticsWithScoring;
        }

    }
    else {
        // Nothing satisfied every requirement: retry once with the strict gates relaxed, so the
        // caller gets the closest parts instead of an empty list.
        //
        // The `strict` guard is what makes that a RETRY and not an infinite loop: in a
        // strict=false pass the strict-filter loop stops rejecting (it only ANDs `valid` when
        // strict), so catalogueMasWithStriclyRequirementsPassed comes back just as non-empty as
        // before, and recursing again would re-run the identical evaluation forever. That
        // recursion was unbounded — every caller passing strict=false whose candidates all fail
        // the non-strict stage (e.g. a small-part catalogue that cannot meet the requested
        // inductance) blew the stack instead of returning empty. Found with a shielded-drum
        // catalogue (ABT #366/#370): SIGSEGV ~20 frames deep in the saturation filter, which was
        // merely where the exhausted stack happened to land.
        if (strict && catalogueMasWithStriclyRequirementsPassed.size() > 0) {
            // The retry starts by clearing the failure report; the candidates that already failed
            // in this pass are not in the retry's pool, so carry them over.
            auto failedBeforeRetry = _failedCandidates;
            auto insulationClassRejectionsBeforeRetry = _insulationClassRejections;
            auto relaxedResults = get_advised_magnetic(catalogueMasWithStriclyRequirementsPassed, filterFlow, maximumNumberResults, false);
            for (const auto& failedCandidate : failedBeforeRetry) {
                if (std::find(_failedCandidates.begin(), _failedCandidates.end(), failedCandidate) == _failedCandidates.end()) {
                    _failedCandidates.push_back(failedCandidate);
                }
            }
            for (const auto& rejection : insulationClassRejectionsBeforeRetry) {
                if (std::find(_insulationClassRejections.begin(), _insulationClassRejections.end(), rejection) == _insulationClassRejections.end()) {
                    _insulationClassRejections.push_back(rejection);
                }
            }
            return relaxedResults;
        }
        return {};
    }
}

std::vector<std::pair<Mas, double>> MagneticAdviser::score_magnetics(std::vector<Mas> masMagnetics, std::vector<MagneticFilterOperation> filterFlow) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    std::vector<std::pair<Mas, double>> masMagneticsWithScoring;

    // Return early if no magnetics to score
    if (masMagnetics.empty()) {
        return masMagneticsWithScoring;
    }

    // ABT #1619: a design a scoring filter rejects (e.g. COST on an unpriced design, reported as
    // {false, 0}) is dropped, and the remaining scores are normalised over the kept designs only.
    // The valid flag used to be ignored, so a rejected design was ranked, and its 0 set the scale.
    std::vector<bool> masValidFlags(masMagnetics.size(), true);
    std::vector<std::pair<MagneticFilterOperation, std::vector<double>>> scoringsPerFilter;
    for (auto filterConfiguration : filterFlow) {
        MagneticFilters filterEnum = filterConfiguration.get_filter();

        // Check if filter exists in the map before accessing
        auto filterIt = _filters.find(filterEnum);
        if (filterIt == _filters.end() || !filterIt->second) {
            continue;  // Skip filters that aren't loaded
        }

        std::vector<double> scorings;
        for (size_t masIndex = 0; masIndex < masMagnetics.size(); ++masIndex) {
            // ABT #1699: each filter scores its own COPY of the design. Some filters are design
            // filters that rework the magnetic they are handed -- CORE_MINIMUM_IMPEDANCE (the core
            // adviser's turn search for suppression chokes) swaps in an unwound coil with its own
            // turn count -- and scoring must not change what is being scored: through a reference
            // the next filter (COST) met that unwound coil and threw COIL_NOT_PROCESSED, and the
            // design returned to the caller would have been the filter's rework, not the advised one.
            auto mas = masMagnetics[masIndex];
            auto [valid, scoring] = filterIt->second->evaluate_magnetic(&mas.get_mutable_magnetic(), &mas.get_mutable_inputs());
            if (!valid) {
                masValidFlags[masIndex] = false;
            }
            scorings.push_back(scoring);
            add_scoring(mas.get_mutable_magnetic().get_reference(), filterEnum, scoring);
        }
        scoringsPerFilter.push_back({filterConfiguration, scorings});
    }

    // When every design is rejected, they are ranked among themselves, as CoilAdviser ranks its
    // rejected coils: the same last resort drop_invalid_when_valid_exists keeps for designs whose
    // coil failed (they reach the caller marked, never mixed with valid ones).
    bool anyValid = std::find(masValidFlags.begin(), masValidFlags.end(), true) != masValidFlags.end();
    std::vector<size_t> keptIndexes;
    for (size_t masIndex = 0; masIndex < masMagnetics.size(); ++masIndex) {
        if (masValidFlags[masIndex] || !anyValid) {
            masMagneticsWithScoring.push_back({masMagnetics[masIndex], 0.0});
            keptIndexes.push_back(masIndex);
        }
    }
    if (!anyValid) {
        logEntry("WARNING: every one of " + std::to_string(masMagnetics.size()) +
                 " designs was rejected by a scoring filter; they are ranked among themselves", "MagneticAdviser", 1);
    }
    else if (keptIndexes.size() < masMagnetics.size()) {
        logEntry("Scoring dropped " + std::to_string(masMagnetics.size() - keptIndexes.size()) + " of " +
                 std::to_string(masMagnetics.size()) + " designs rejected by a scoring filter", "MagneticAdviser", 2);
    }
    for (auto& [filterConfiguration, scorings] : scoringsPerFilter) {
        std::vector<double> keptScorings;
        for (auto masIndex : keptIndexes) {
            keptScorings.push_back(scorings[masIndex]);
        }
        normalize_scoring(&masMagneticsWithScoring, keptScorings, filterConfiguration);
    }
    
    // OPTIMIZATION: Apply stack penalty - prioritize single stack designs
    // Penalty increases with number of stacks: 1 stack = 0%, 2 stacks = 15%, 3 stacks = 30%, etc.
    for (auto& [mas, scoring] : masMagneticsWithScoring) {
        auto numStacksOpt = mas.get_magnetic().get_core().get_functional_description().get_number_stacks();
        if (numStacksOpt && numStacksOpt.value() > 1) {
            double stackPenalty = (numStacksOpt.value() - 1) * 0.15;  // 15% penalty per additional stack
            scoring *= (1.0 - stackPenalty);
        }
    }
    
    return masMagneticsWithScoring;
}


void MagneticAdviser::preview_magnetic(Mas mas) {
    std::string text = "";

    text += "Core shape: " + mas.get_mutable_magnetic().get_mutable_core().get_shape_name() + "\n";
    text += "Core material: " + mas.get_mutable_magnetic().get_mutable_core().get_material_name() + "\n";
    if (mas.get_mutable_magnetic().get_mutable_core().get_functional_description().get_gapping().size() > 0) {
        text += "Core gap: " + std::to_string(mas.get_mutable_magnetic().get_mutable_core().get_functional_description().get_gapping()[0].get_length()) + "\n";
    }
    auto numberStacksOpt = mas.get_mutable_magnetic().get_mutable_core().get_functional_description().get_number_stacks();
    if (numberStacksOpt) {
        text += "Core stacks: " + std::to_string(numberStacksOpt.value()) + "\n";
    }
    for (size_t windingIndex = 0; windingIndex < mas.get_mutable_magnetic().get_mutable_coil().get_functional_description().size(); ++windingIndex) {
        auto winding = mas.get_mutable_magnetic().get_mutable_coil().get_functional_description()[windingIndex];
        auto wire = OpenMagnetics::Coil::resolve_wire(winding);
        text += "Winding: " + winding.get_name() + "\n";
        text += "\tNumber Turns: " + std::to_string(winding.get_number_turns()) + "\n";
        text += "\tNumber Parallels: " + std::to_string(winding.get_number_parallels()) + "\n";
        text += "\tWire: " + to_string(wire.get_type());
        if (wire.get_standard()) {
            text += " " + to_string(wire.get_standard().value());
        }
        if (wire.get_name()) {
            text += " " + wire.get_name().value();
        }
        text += "\n";
    }

    for (size_t operatingPointIndex = 0; operatingPointIndex < mas.get_outputs().size(); ++operatingPointIndex) {
        auto output = mas.get_outputs()[operatingPointIndex];
        text += "Operating Point: " + std::to_string(operatingPointIndex + 1) + "\n";
        // ABT #2052: a point past the end of the magnetisation curve has no inductance output.
        if (output.get_inductance()) {
            text += "\tMagnetizing Inductance: " + std::to_string(resolve_dimensional_values(output.get_inductance()->get_magnetizing_inductance().get_magnetizing_inductance())) + "\n";
        }
        
        if (output.get_core_losses()) {
            auto coreLosses = output.get_core_losses().value();
            text += "\tCore losses: " + std::to_string(coreLosses.get_core_losses()) + "\n";
            
            auto fluxDensity = coreLosses.get_magnetic_flux_density();
            if (fluxDensity && fluxDensity->get_processed() && fluxDensity->get_processed()->get_peak()) {
                text += "\tMagnetic flux density: " + std::to_string(fluxDensity->get_processed()->get_peak().value()) + "\n";
            }
            
            if (coreLosses.get_temperature() > 0) {
                text += "\tCore temperature: " + std::to_string(coreLosses.get_temperature()) + "\n";
            }
        }
        
        if (output.get_winding_losses()) {
            auto windingLosses = output.get_winding_losses().value();
            text += "\tWinding losses: " + std::to_string(windingLosses.get_winding_losses()) + "\n";
            
            if (windingLosses.get_winding_losses_per_winding()) {
                auto lossesPerWinding = windingLosses.get_winding_losses_per_winding().value();
                for (size_t windingIndex = 0; windingIndex < lossesPerWinding.size(); ++windingIndex) {
                    auto winding = mas.get_mutable_magnetic().get_mutable_coil().get_functional_description()[windingIndex];
                    auto windingLoss = lossesPerWinding[windingIndex];
                    text += "\t\tLosses for winding: " + winding.get_name() + "\n";
                    double skinEffectLosses = 0;
                    double proximityEffectLosses = 0;
                    
                    if (windingLoss.get_skin_effect_losses()) {
                        auto skinLosses = windingLoss.get_skin_effect_losses().value();
                        for (size_t i = 0; i < skinLosses.get_losses_per_harmonic().size(); ++i) {
                            skinEffectLosses += skinLosses.get_losses_per_harmonic()[i];
                        }
                    }
                    
                    if (windingLoss.get_proximity_effect_losses()) {
                        auto proximityLosses = windingLoss.get_proximity_effect_losses().value();
                        for (size_t i = 0; i < proximityLosses.get_losses_per_harmonic().size(); ++i) {
                            proximityEffectLosses += proximityLosses.get_losses_per_harmonic()[i];
                        }
                    }

                    if (windingLosses.get_dc_resistance_per_winding() && windingIndex < windingLosses.get_dc_resistance_per_winding().value().size()) {
                        text += "\t\t\tDC resistance: " + std::to_string(windingLosses.get_dc_resistance_per_winding().value()[windingIndex]) + "\n";
                    }
                    
                    if (windingLoss.get_ohmic_losses()) {
                        text += "\t\t\tOhmic losses: " + std::to_string(windingLoss.get_ohmic_losses().value().get_losses()) + "\n";
                    }
                    
                    text += "\t\t\tSkin effect losses: " + std::to_string(skinEffectLosses) + "\n";
                    text += "\t\t\tProximity effect losses: " + std::to_string(proximityEffectLosses) + "\n";

                    if (windingIndex > 0) {
                        auto leakageInductance = output.get_inductance()->get_leakage_inductance();
                        // Winding-indexed array (0 at the primary slot), same shape as the public API.
                        if (leakageInductance && windingIndex < leakageInductance->get_leakage_inductance_per_winding().size()) {
                            auto nominalOpt = leakageInductance->get_leakage_inductance_per_winding()[windingIndex].get_nominal();
                            if (nominalOpt) {
                                double value = nominalOpt.value();
                                text += "\t\t\tLeakage inductance referred to primary: " + std::to_string(value) + "\n";
                            }
                        }
                    }
                }
            }
        }
    }
}


std::map<std::string, std::map<MagneticFilters, double>> MagneticAdviser::get_scorings(){
    std::map<std::string, std::map<MagneticFilters, double>> swappedScorings;
    for (auto& [filter, aux] : _scorings) {

        MagneticFilterOperation magneticFilterOperation;
        for (auto loadedFilter : _loadedFilterFlow) {
            if (loadedFilter.get_filter() == filter) {
                magneticFilterOperation = loadedFilter;
                break;
            }
        }

        // Candidates this filter rejected are scored separately from the ones it
        // accepted (ABT #801). Their raw value is the 0.0 rejection sentinel, not
        // a measurement: left in, `invert` turns it into the BEST score, and it
        // stretches the min/max range the accepted candidates are normalized
        // against, flattening them all to nearly the full weight. So normalize
        // over the accepted candidates only, then give every rejected one 0 —
        // the worst value a normalized score can take, for any invert/log setting.
        auto failedIt = _failedScorings.find(filter);
        auto accepted = aux;
        if (failedIt != _failedScorings.end()) {
            for (const auto& name : failedIt->second) {
                accepted.erase(name);
            }
        }

        // Every candidate rejected: there is nothing to rank, and normalizing an
        // empty map would leave the scores unset. They all score 0.
        auto normalizedScorings = accepted.empty()
            ? std::map<std::string, double>{}
            : OpenMagnetics::normalize_scoring(accepted, magneticFilterOperation);

        if (failedIt != _failedScorings.end()) {
            for (const auto& name : failedIt->second) {
                normalizedScorings[name] = 0;
            }
        }

        for (auto& [name, scoring] : aux) {
            swappedScorings[name][filter] = normalizedScorings[name];
        }
    }
    return swappedScorings;
}

} // namespace OpenMagnetics

bool is_number(const std::string& s)
{
    std::string::const_iterator it = s.begin();
    while (it != s.end() && std::isdigit(*it)) ++it;
    return !s.empty() && it == s.end();
}

// int main(int argc, char* argv[]) {
//     if (argc == 1) {
//         throw std::invalid_argument("Missing inputs file");
//     }
//     else {
//         int numberMagnetics = 1;
//         std::filesystem::path inputFilepath = argv[1];
//         auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");
//         if (argc >= 3) {
//             if (is_number(argv[2])) {
//                 numberMagnetics = std::stoi(argv[2]);
//             }
//             else {
//                 outputFilePath = argv[2];
//             }
//         }
//         if (argc >= 4) {
//             if (!is_number(argv[2]) && is_number(argv[3])) {
//                 numberMagnetics = std::stoi(argv[3]);
//             }
//         }

//         std::ifstream f(inputFilepath);
//         json masJson;
//         std::string str;
//         if(static_cast<bool>(f)) {
//             std::ostringstream ss;
//             ss << f.rdbuf(); // reading data
//             masJson = json::parse(ss.str());
//         }

//         if (masJson["inputs"]["designRequirements"]["insulation"]["cti"] == "Group IIIa") {
//             masJson["inputs"]["designRequirements"]["insulation"]["cti"] = "Group IIIA";
//         }
//         if (masJson["inputs"]["designRequirements"]["insulation"]["cti"] == "Group IIIb") {
//             masJson["inputs"]["designRequirements"]["insulation"]["cti"] = "Group IIIB";
//         }

//         OpenMagnetics::Inputs inputs(masJson["inputs"]);

//         auto outputFolder = inputFilepath.parent_path();


//         OpenMagnetics::MagneticAdviser MagneticAdviser;
//         auto masMagnetics = MagneticAdviser.get_advised_magnetic(inputs, numberMagnetics);
//         for (size_t i = 0; i < masMagnetics.size(); ++i){
//             OpenMagnetics::MagneticAdviser::preview_magnetic(masMagnetics[i].first);

//             std::filesystem::path outputFilename = outputFilePath;
//             outputFilename += inputFilepath.filename();
//             outputFilename += "_design_" + std::to_string(i) + ".json";
//             std::ofstream outputFile(outputFilename);
            
//             json output;
//             to_json(output, masMagnetics[i].first);
//             outputFile << output;
            
//             outputFile.close();

//             outputFilename.replace_extension("svg");
//             OpenMagnetics::Painter painter(outputFilename);
//             settings.set_painter_mode(OpenMagnetics::PainterModes::CONTOUR);

//             settings.set_painter_number_points_x(20);
//             settings.set_painter_number_points_y(20);
//             settings.set_painter_include_fringing(false);
//             settings.set_painter_mirroring_dimension(0);

//             painter.paint_magnetic_field(masMagnetics[i].first.get_mutable_inputs().get_operating_point(0), masMagnetics[i].first.get_mutable_magnetic());
//             painter.paint_core(masMagnetics[i].first.get_mutable_magnetic());
//             painter.paint_bobbin(masMagnetics[i].first.get_mutable_magnetic());
//             painter.paint_coil_turns(masMagnetics[i].first.get_mutable_magnetic());
//             painter.export_svg();
//         }


//     }
// }