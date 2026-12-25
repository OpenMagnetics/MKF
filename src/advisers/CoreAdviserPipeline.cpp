// Phase 5 (structural cleanup, pipeline orchestration): extracted from
// CoreAdviser.cpp. This translation unit owns the four big
// filter_*_application pipelines plus the pre/post-processing helpers
// (pre_process_inputs, correct_windings, cull_to_unique_core_shapes,
// CoreAdviser::post_process_core) that they call.
//
// Sibling TU of CoreAdviser.cpp; declarations live in advisers/CoreAdviser.h
// and shared helpers in advisers/CoreAdviserInternal.h.

#include "advisers/CoreAdviser.h"
#include "support/StableSortByIndex.h"
#include "advisers/CoreAdviserInternal.h"
#include "advisers/CoilAdviser.h"             // ABT #4 proximity re-rank winds a representative coil
#include "Constants.h"                         // Constants::residualGap for the DMC gap pre-filter
#include "advisers/MagneticFilter.h"
#include "advisers/MagneticFilterInternal.h"
#include "processors/MagneticSimulator.h"     // ABT #4 proximity re-rank full-simulates the wound candidate
#include "constructive_models/Bobbin.h"
#include "constructive_models/Insulation.h"
#include "constructive_models/NumberTurns.h"
#include "constructive_models/Wire.h"
#include "physical_models/ComplexPermeability.h"
#include "physical_models/CoreTemperature.h"
#include "physical_models/MagnetizingInductance.h"
#include "support/CoilMesher.h"
#include "support/Exceptions.h"
#include "support/Logger.h"
#include "support/Settings.h"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <execution>
#include <iostream>
#include <list>
#include <map>
#include <numbers>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <magic_enum_utility.hpp>

namespace OpenMagnetics {

void correct_windings(std::vector<std::pair<Magnetic, double>> *magneticsWithScoring, const Inputs& inputs, bool sizeParallelsToCurrent) {
    MagnetizingInductance magnetizingInductance;

    // If the wizard supplied per-winding excitation names (e.g. LLC center-tap
    // halves are named "Secondary 0 Half 1" / "Secondary 0 Half 2"), reuse
    // those names on the Coil so the downstream UI shows the right labels,
    // and automatically group center-tap halves into the same section via
    // `wound_with`.
    std::vector<std::string> excitationNames;
    if (!inputs.get_operating_points().empty()) {
        auto& excs = inputs.get_operating_points()[0].get_excitations_per_winding();
        for (auto& exc : excs) {
            excitationNames.push_back(exc.get_name().value_or(""));
        }
        // Only adopt excitation names if they are all distinct (otherwise they
        // are generic labels like "Primary winding excitation" repeated for
        // every winding, which would produce duplicate winding names and
        // break downstream coil processing).
        std::set<std::string> uniq(excitationNames.begin(), excitationNames.end());
        if (uniq.size() != excitationNames.size() || uniq.count("") > 0) {
            excitationNames.clear();
        }
    }

    // The design requirements carry the per-winding isolation side (LLC and
    // other center-tapped topologies put BOTH halves of a center-tap on the
    // same side). Reuse those so the Coil virtualization step can merge the
    // wound-together halves; without this, correct_windings would emit
    // distinct sides from the generic index map and the merge would fail
    // with "Windings wound together must have the same isolation side".
    std::vector<IsolationSide> designRequirementIsolationSides;
    if (inputs.get_design_requirements().get_isolation_sides()) {
        designRequirementIsolationSides = inputs.get_design_requirements().get_isolation_sides().value();
    }
    auto isolation_side_for_index = [&](size_t windingIndex) -> IsolationSide {
        if (windingIndex < designRequirementIsolationSides.size()) {
            return designRequirementIsolationSides[windingIndex];
        }
        return get_isolation_side_from_index(windingIndex);
    };
    auto is_center_tap_pair = [](const std::string& a, const std::string& b) {
        // Detect the "<prefix> Half 1" / "<prefix> Half 2" naming pattern
        // (used by LLC) or the "<prefix>a" / "<prefix>b" pattern (used by
        // AHB CT, e.g. "Secondary 0a" / "Secondary 0b").
        const std::string h1 = " Half 1";
        const std::string h2 = " Half 2";
        if (a.size() > h1.size() && b.size() > h2.size() &&
            a.compare(a.size() - h1.size(), h1.size(), h1) == 0 &&
            b.compare(b.size() - h2.size(), h2.size(), h2) == 0 &&
            a.substr(0, a.size() - h1.size()) == b.substr(0, b.size() - h2.size())) {
            return true;
        }
        if (a.size() >= 2 && b.size() >= 2 &&
            a.back() == 'a' && b.back() == 'b' &&
            a.substr(0, a.size() - 1) == b.substr(0, b.size() - 1)) {
            return true;
        }
        return false;
    };

    for (size_t i = 0; i < (*magneticsWithScoring).size(); ++i){

        const auto& coil = (*magneticsWithScoring)[i].first.get_coil();
        NumberTurns numberTurns(coil.get_number_turns(0), inputs.get_design_requirements());
        auto numberTurnsCombination = numberTurns.get_next_number_turns_combination();

        // If a previous step (e.g. the CMC path in get_dummy_coil) already
        // populated secondaries, drop them so the loop below repopulates from
        // the design-requirements turnsRatios. Without this we'd accumulate
        // (dummy secondaries) + (turnsRatios-derived secondaries), producing
        // a coil with too many windings.
        {
            auto& fds = (*magneticsWithScoring)[i].first.get_mutable_coil().get_mutable_functional_description();
            if (fds.size() > 1) {
                fds.resize(1);
            }
        }

        Bobbin bobbin;
        if (inputs.get_wiring_technology() == WiringTechnology::PRINTED) {
            bobbin = Bobbin::create_quick_bobbin((*magneticsWithScoring)[i].first.get_core(), true);
        }
        else {
            bobbin = Bobbin::create_quick_bobbin((*magneticsWithScoring)[i].first.get_core());
        }
        (*magneticsWithScoring)[i].first.get_mutable_coil().set_bobbin(bobbin);

        // Set the PRIMARY's name from the excitation if available.
        if (!excitationNames.empty() && !excitationNames[0].empty()) {
            (*magneticsWithScoring)[i].first.get_mutable_coil().get_mutable_functional_description()[0].set_name(excitationNames[0]);
        }

        // Also align the primary's isolation side with the design requirement.
        (*magneticsWithScoring)[i].first.get_mutable_coil().get_mutable_functional_description()[0].set_isolation_side(isolation_side_for_index(0));

        // Every secondary below is a COPY of the primary winding, so it inherits
        // the primary's strand + parallel count. Resolve the shared (skin-depth)
        // wire and the temperature so each secondary's parallels can be re-sized
        // to ITS own current — otherwise a high-current secondary stays at the
        // primary's parallel count and is under-coppered (ABT #70).
        Wire sharedWire = (*magneticsWithScoring)[i].first.get_mutable_coil().resolve_wire(0);
        double windingTemperature = inputs.get_maximum_temperature();

        for (size_t windingIndex = 1; windingIndex < numberTurnsCombination.size(); ++windingIndex) {
            auto winding = coil.get_functional_description()[0];
            winding.set_number_turns(numberTurnsCombination[windingIndex]);
            winding.set_isolation_side(isolation_side_for_index(windingIndex));

            // Size this secondary's parallels to its own RMS current (both the DC
            // ~7 A/mm2 and effective ~12 A/mm2 limits), like get_dummy_coil does
            // for the primary. ABT #126: not for interference suppression — see
            // get_dummy_coil; current-sized parallels made every CMC candidate
            // unwindable and the suppression adviser returned zero results.
            // ABT #1822: the caller says so (sizeParallelsToCurrent, as for
            // get_dummy_coil); the excitation's shape does not, a 1:1 transformer
            // with equal currents being CMC-shaped too.
            if (sizeParallelsToCurrent && !inputs.get_operating_points().empty()) {
                const auto& secExcitations = inputs.get_operating_points()[0].get_excitations_per_winding();
                if (windingIndex < secExcitations.size() && secExcitations[windingIndex].get_current()) {
                    auto secCurrent = secExcitations[windingIndex].get_current().value();
                    int npEffective = Wire::calculate_number_parallels_needed(
                        secCurrent, windingTemperature, sharedWire, defaults.maximumEffectiveCurrentDensity);
                    double secDcDensity = sharedWire.calculate_dc_current_density(secCurrent);
                    int npDc = static_cast<int>(std::ceil(secDcDensity / defaults.maximumCurrentDensity));
                    winding.set_number_parallels(std::max({1, npEffective, npDc}));
                }
            }

            // Prefer the excitation name over the generic isolation-side name.
            std::string name;
            if (windingIndex < excitationNames.size() && !excitationNames[windingIndex].empty()) {
                name = excitationNames[windingIndex];
            } else {
                name = get_isolation_side_name_from_index(windingIndex);
            }
            winding.set_name(name);

            // Center-tap grouping: if the previous winding's name ends in
            // "Half 1" and this one ends in "Half 2" with a matching prefix,
            // tie them together with `wound_with` so the Coil's virtualization
            // step merges them into a single virtual winding. The 2-D viewer
            // then draws both halves in the same section / layer.
            if (windingIndex >= 1 &&
                windingIndex < excitationNames.size() &&
                (windingIndex - 1) < excitationNames.size()) {
                const auto& prev = excitationNames[windingIndex - 1];
                const auto& curr = excitationNames[windingIndex];
                if (is_center_tap_pair(prev, curr)) {
                    winding.set_wound_with(std::vector<std::string>{prev});
                }
            }

            (*magneticsWithScoring)[i].first.get_mutable_coil().get_mutable_functional_description().push_back(winding);
        }

        // The windings now carry other names and there may be more of them. A stand-in that was already wound keeps
        // the window groups of its old windings, and the winder looks those names up: every core of a centre-tapped
        // LLC was dropped as "No such a winding name: primary". Groups that do not name exactly the coil's windings
        // describe another coil, so they go and the next wind lays out its own (ABT #4091).
        auto& correctedCoil = (*magneticsWithScoring)[i].first.get_mutable_coil();
        if (correctedCoil.get_groups_description()) {
            const auto groups = correctedCoil.get_groups_description().value();
            std::set<std::string> namesInGroups;
            for (const auto& group : groups) {
                for (const auto& partialWinding : group.get_partial_windings()) {
                    namesInGroups.insert(partialWinding.get_winding());
                }
            }
            std::set<std::string> windingNames;
            for (const auto& winding : correctedCoil.get_functional_description()) {
                windingNames.insert(winding.get_name());
            }
            if (namesInGroups != windingNames) {
                correctedCoil.unwind();
                correctedCoil.set_groups_description(std::nullopt);
            }
        }
    }
}

std::string unique_core_shape_key(const Core& core, bool stacksAreDistinctShapes) {
    if (!stacksAreDistinctShapes) {
        return core.get_shape_name();
    }
    return core.get_shape_name() + " x" + std::to_string(core.get_number_stacks());
}

std::vector<std::pair<Magnetic, double>> cull_to_unique_core_shapes(std::vector<std::pair<Magnetic, double>> magneticsWithScoring, size_t maximumNumberResults) {
    if (magneticsWithScoring.size() > maximumNumberResults) {
        std::vector<std::pair<Magnetic, double>> magneticsWithScoringAndUniqueShapes;
        std::vector<std::string> usedShapes;
        for (size_t magneticIndex = 0; magneticIndex < magneticsWithScoring.size(); ++magneticIndex){
            Magnetic magnetic = magneticsWithScoring[magneticIndex].first;
            auto core = magnetic.get_core();
            if (std::find(usedShapes.begin(), usedShapes.end(), core.get_shape_name()) != usedShapes.end()) {
                continue;
            }
            else {
                magneticsWithScoringAndUniqueShapes.push_back(magneticsWithScoring[magneticIndex]);
                usedShapes.push_back(core.get_shape_name());
            }

            if (magneticsWithScoringAndUniqueShapes.size() == maximumNumberResults) {
                break;
            }
        }
        magneticsWithScoring.clear();

        return magneticsWithScoringAndUniqueShapes;
    }
    return magneticsWithScoring;
}

// The core stage's stand-in coil (get_dummy_coil + correct_windings) gives every winding the same
// round strand, two skin depths thick. That is a sensible AC conductor, but nothing ties it to the
// window: at line frequency two skin depths are centimetres (Test_CoreAdviser_Web_8, 50 Hz: an
// 18.6 mm strand, turns laid out 38 mm past an E core's window), and with a high turn count even a
// 0.42 mm strand overflows a small window (10 mH at 100 kHz: 206 turns in a PQ 20/20's 3.2 mm).
// The loss <-> temperature solve heats the wound stand-in on the full thermal network, which
// refuses copper outside the window (ABT #838), so those candidates were all dropped. A stand-in
// is not a design: the coil stage picks the real wire. So when the stand-in's turns do not fit,
// thin its strand (every winding's, parallels kept) to the thickest one whose fast_wind layout
// keeps every turn inside the winding window. That is the most copper the window can hold in this
// layout, so the stand-in's copper losses stay a lower bound of what the coil stage can reach.
// Works on a coil that fast_wind() has just wound; rewinds it. refused: the winder refused that strand by rule
// (WOUND_TOGETHER_TOO_FEW_WIRES_FOR_LAYERS, ABT #3536: windings wound together with no layer wide enough for a pair of their
// wires); a thinner strand may have the room, so it is a strand that does not fit.
// ABT #3665: "inside" is asked of the height each turn itself states too (Turn::dimensions, the height the thermal network
// refuses by), not only of the wire's outer size. With real winding a bundle of many parallels climbs steeply and each wire
// stands taller in the section than it is thick: HS 36/22's stand-in, 37 strands in one turn, fitted by 0.334 mm of wire
// and ran 2.9 um into the flange by its 0.342 mm, so every HS core was dropped.
static bool stand_in_turns_inside_window(Coil& coil) {
    if (!coil.are_turns_inside_winding_window()) {
        return false;
    }
    auto bobbin = coil.resolve_bobbin();
    if (bobbin.get_winding_window_shape() != WindingWindowShape::RECTANGULAR) {
        return true;   // a round window blocks angularly: are_turns_inside_winding_window's own reading
    }
    const auto processed = bobbin.get_processed_description();
    if (!processed || processed->get_winding_windows().empty() || !processed->get_winding_windows()[0].get_height() ||
        !processed->get_winding_windows()[0].get_coordinates()) {
        throw CoilException(ErrorCode::COIL_NOT_PROCESSED, "The stand-in coil's bobbin states no winding window height to fit the turns in");
    }
    const auto window = processed->get_winding_windows()[0];
    const double centre = window.get_coordinates().value()[1];
    const double halfHeight = window.get_height().value() / 2;
    const double tolerance = 1e-9;   // are_turns_inside_winding_window's: the grid the coordinates are stored on
    const auto turns = coil.get_turns_description().value();
    return std::all_of(turns.begin(), turns.end(), [&](const Turn& turn) {
        if (!turn.get_dimensions() || turn.get_dimensions()->size() < 2) {
            throw CoilException(ErrorCode::COIL_NOT_PROCESSED, "Stand-in turn '" + turn.get_name() + "' states no dimensions");
        }
        return std::abs(turn.get_coordinates()[1] - centre) + turn.get_dimensions().value()[1] / 2 <= halfHeight + tolerance;
    });
}

static void fit_stand_in_strand_to_window(Coil& coil, bool refused) {
    if (!refused && (!coil.get_turns_description() || stand_in_turns_inside_window(coil))) {
        return;
    }
    auto wires = coil.get_wires();
    if (wires.empty() || !wires[0].get_conducting_diameter()) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "fit_stand_in_strand_to_window: the stand-in coil's first winding has no round conducting diameter.");
    }
    const double standInDiameter = resolve_dimensional_values(wires[0].get_conducting_diameter().value());
    for (size_t windingIndex = 1; windingIndex < wires.size(); ++windingIndex) {
        if (!wires[windingIndex].get_conducting_diameter() ||
            resolve_dimensional_values(wires[windingIndex].get_conducting_diameter().value()) != standInDiameter) {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                "fit_stand_in_strand_to_window: winding " + std::to_string(windingIndex) +
                " does not carry the stand-in strand of the first winding; this is not a core-stage stand-in coil.");
        }
    }
    auto windWith = [&coil, &wires](double conductingDiameter) {
        Wire strand = Wire::get_wire_for_conducting_area(std::numbers::pi * conductingDiameter * conductingDiameter / 4,
                                                         Defaults().ambientTemperature, true);
        std::vector<Wire> strands(wires.size(), strand);
        coil.set_wires(strands);
        coil.unwind();
        SettingsGuard<bool> coilDelimitGuard(settings, &Settings::get_coil_delimit_and_compact, &Settings::set_coil_delimit_and_compact, false);
        return coil.fast_wind() && stand_in_turns_inside_window(coil);
    };

    // Bracket: halve until the layout fits (a thinner strand never needs more room in a layer or
    // more layers), then bisect between the last overflowing and the first fitting diameter.
    double overflowing = standInDiameter;
    double fitting = standInDiameter / 2;
    const size_t maximumHalvings = 30;  // 2^-30 of the skin-depth strand: far below any wire
    size_t halvings = 1;
    while (!windWith(fitting)) {
        if (++halvings > maximumHalvings) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "fit_stand_in_strand_to_window: no round strand down to " + std::to_string(fitting * 1e6) +
                " um lays every turn of the stand-in coil inside the winding window.");
        }
        overflowing = fitting;
        fitting /= 2;
    }
    const double relativeResolution = 1e-3;
    while (overflowing - fitting > relativeResolution * fitting) {
        double middle = (overflowing + fitting) / 2;
        if (windWith(middle)) {
            fitting = middle;
        }
        else {
            overflowing = middle;
        }
    }
    if (!windWith(fitting)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "fit_stand_in_strand_to_window: the " + std::to_string(fitting * 1e3) +
            " mm strand that fitted the window no longer does when rewound.");
    }
}

Mas CoreAdviser::post_process_core(Magnetic magnetic, Inputs inputs) {
    return post_process_core(std::move(magnetic), std::move(inputs), nullptr);
}

Mas CoreAdviser::post_process_core(Magnetic magnetic, Inputs inputs, const MagneticFilterTemperature* temperatureGate) {
    MagneticEnergy magneticEnergy;
    Mas mas;

    magnetic.get_reference();
    if (magnetic.get_manufacturer_info()) {
        auto manufacturerInfo = magnetic.get_manufacturer_info().value();
        manufacturerInfo.set_reference(magnetic.get_core().get_name().value_or("unnamed"));
        magnetic.set_manufacturer_info(manufacturerInfo);
    }

    bool refused = false;
    {
        // RAII (ABT #113 sweep): exception-safe replacement for the manual
        // save/set/restore — fast_wind can throw.
        SettingsGuard<bool> coilDelimitGuard(settings, &Settings::get_coil_delimit_and_compact, &Settings::set_coil_delimit_and_compact, false);
        // ABT #838: the stand-in is wound with the layout the coil stage will use (toroids CONTIGUOUS
        // sectors, not the quick bobbin's OVERLAPPING rings, which stacked a CMC's two windings radially
        // and left no room for them), and a coil that layout cannot wind is not a candidate: say why.
        CoilAdviser::apply_coil_stage_winding_layout(magnetic.get_mutable_coil(), magnetic.get_core().get_functional_description().get_type(),
                                                     bool(inputs.get_design_requirements().get_minimum_impedance()));
        const bool wound = magnetic.get_mutable_coil().fast_wind();
        // Too few wires for the sections is no matter of strand: the core is dropped below with the winder's reason.
        refused = magnetic.get_coil().get_winding_refusal_reason() == WindingRefusalReason::WOUND_TOGETHER_TOO_FEW_WIRES_FOR_LAYERS;
        if (!wound && !refused) {
            auto coreName = magnetic.get_core().get_name();
            throw CoilException(ErrorCode::COIL_WINDING_ERROR,
                "post_process_core: the stand-in coil" + (coreName ? " of '" + coreName.value() + "'" : std::string()) +
                " cannot be wound: " + magnetic.get_coil().get_last_fit_failure());
        }
    }
    fit_stand_in_strand_to_window(magnetic.get_mutable_coil(), refused);

    // Store the magnetic AFTER fast_wind so the returned Mas carries the wound
    // coil (sections/layers/turns). Previously set_magnetic ran before
    // fast_wind, so the returned Mas kept the UN-wound copy while only the
    // local `magnetic` got the turns — every fast-path result came back without
    // a turnsDescription, which later threw COIL_NOT_PROCESSED on export
    // (ABT #42). The losses below are computed on the same wound `magnetic`.
    mas.set_magnetic(magnetic);

    for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex) {
        Outputs outputs;
        auto operatingPoint = inputs.get_operating_point(operatingPointIndex);

        _magneticSimulator.set_topology(magnetizing_model_topology(inputs));
        _magneticSimulator.set_required_turns_ratios(magnetizing_model_turns_ratios(inputs));
        MagnetizingInductanceOutput magnetizingInductanceOutput = _magneticSimulator.calculate_magnetizing_inductance(operatingPoint, magnetic);
        // calculate_magnetizing_inductance() re-evaluated the magnetizing current — the flux /
        // saturation driver, which scales with 1/Lm — at THIS core's achieved inductance (Np^2 /
        // reluctance), not the seed Lm that pre_process_inputs used. Persist that recomputed operating
        // point so the exported MAS is self-consistent with its own core: otherwise every candidate
        // ships the seed-Lm magnetizing current regardless of its actual inductance, over-stating the
        // saturating current of transformers (forward/push-pull/bridge) by several-fold and falsely
        // rejecting feasible designs. Inductors are unchanged (their magnetizing current IS the
        // winding current).
        inputs.get_mutable_operating_points()[operatingPointIndex] = operatingPoint;
        double totalStorableMagneticEnergy = magneticEnergy.calculate_core_maximum_magnetic_energy(magnetic.get_core(), operatingPoint);
        auto excitation = Inputs::get_primary_excitation(inputs.get_mutable_operating_points()[operatingPointIndex]);

        magnetizingInductanceOutput.set_maximum_magnetic_energy_core(totalStorableMagneticEnergy);
        magnetizingInductanceOutput.set_method_used(_models["gapReluctance"]);
        magnetizingInductanceOutput.set_origin(ResultOrigin::SIMULATION);


        // ABT #838: DC winding losses and core losses from ONE loss <-> temperature solve, each at
        // the temperature their combined heat produces (previously the DC losses were computed
        // here at the inputs' maximum temperature, beside core losses solved with their own copy
        // of the winding losses).
        // ABT #1802: the hot spot that solve found is published with the losses, and it is what the
        // temperature gate judges the returned part on (post_process_and_cut).
        std::optional<WindingLossesOutput> solvedWindingLosses;
        std::optional<TemperatureOutput> solvedTemperature;
        CoreLossesOutput coreLossesOutput = _magneticSimulator.calculate_core_losses(operatingPoint, magnetic, &solvedWindingLosses, &solvedTemperature,
                                                                                     WindingLossesScope::OHMIC, NoThermalOperatingPointPolicy::THROW);
        WindingLossesOutput windingLossesOutput = solvedWindingLosses.value();

        InductanceOutput inductanceOutput;
        inductanceOutput.set_magnetizing_inductance(magnetizingInductanceOutput);
        outputs.set_inductance(inductanceOutput);
        outputs.set_winding_losses(windingLossesOutput);
        outputs.set_core_losses(coreLossesOutput);
        outputs.set_temperature(solvedTemperature.value());

        mas.get_mutable_outputs().push_back(outputs);
        // ABT #2244: the points solved so far already fail the caller's temperature gate, so the
        // part is rejected whatever the remaining points give: they are not solved.
        if (temperatureGate != nullptr && operatingPointIndex + 1 < inputs.get_operating_points().size() &&
            temperatureGate->solved_outputs_exceed_limit(mas.get_outputs())) {
            break;
        }
    }
    mas.set_inputs(inputs);

    return mas;
}

Inputs pre_process_inputs(Inputs inputs) {
    double magnetizingInductance = resolve_dimensional_values(inputs.get_design_requirements().get_magnetizing_inductance());
    for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex){
        auto excitation = Inputs::get_primary_excitation(inputs.get_mutable_operating_points()[operatingPointIndex]);
        if (!excitation.get_voltage()) {
            if (magnetizingInductance <= 0) continue;
            inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[0].set_voltage(Inputs::calculate_induced_voltage(excitation, magnetizingInductance));
            Inputs::set_current_as_magnetizing_current(&inputs.get_mutable_operating_points()[operatingPointIndex]);
        }
        else if (!excitation.get_magnetizing_current()) {
            if (magnetizingInductance <= 0) {
                // Lm=0 means "not specified" (e.g. LLC transformer). Use the primary
                // current as the magnetizing current so downstream code has it.
                Inputs::set_current_as_magnetizing_current(&inputs.get_mutable_operating_points()[operatingPointIndex]);
                continue;
            }
            // The decision Inputs::process_operating_point makes for the primary (ABT #1467): Faraday
            // on its voltage, DC from the currents where they give it.
            auto& operatingPoint = inputs.get_mutable_operating_points()[operatingPointIndex];
            std::vector<double> turnsRatios;
            for (auto& turnsRatio : inputs.get_design_requirements().get_turns_ratios()) {
                turnsRatios.push_back(resolve_dimensional_values(turnsRatio));
            }
            auto magnetizingCurrent = Inputs::calculate_magnetizing_current(operatingPoint, 0, magnetizingInductance, turnsRatios, false, std::nullopt, nullptr,
                                                                            inputs.get_design_requirements().get_isolation_sides());
            operatingPoint.get_mutable_excitations_per_winding()[0].set_magnetizing_current(magnetizingCurrent);
        }
    }
    return inputs;
}


std::vector<std::pair<Mas, double>> CoreAdviser::post_process_and_cut(std::vector<std::pair<Magnetic, double>>& magneticsWithScoring,
                                                                      Inputs& inputs,
                                                                      size_t maximumNumberResults,
                                                                      bool stacksAreDistinctShapes,
                                                                      bool withAlternativeMaterials,
                                                                      std::optional<double> maximumTemperature) {
    std::vector<std::pair<Mas, double>> masWithScoring;
    post_process_and_append(magneticsWithScoring, inputs, maximumNumberResults, stacksAreDistinctShapes, withAlternativeMaterials, maximumTemperature, masWithScoring);
    return masWithScoring;
}

// ABT #3036: whether the coil adviser winds at least one coil on the core of this post-processed
// candidate, from scratch (no wire, no layout: the stand-in is not a design). Logs why when it does not.
static bool coil_stage_winds_a_coil(const Mas& postProcessed, std::vector<Wire>* catalogueWires, bool checkRealWinding,
                                    const AdviserConstraints& constraints) {
    Mas mas = postProcessed;
    auto& coil = mas.get_mutable_magnetic().get_mutable_coil();
    for (auto& winding : coil.get_mutable_functional_description()) {
        winding.set_wire("Dummy");
    }
    coil.set_turns_description(std::nullopt);
    coil.set_layers_description(std::nullopt);
    coil.set_sections_description(std::nullopt);
    coil.set_groups_description(std::nullopt);
    mas.set_outputs({});
    // ABT #3536: the coils wound here are only a verdict and are discarded, so the loss solves of the coils the coil
    // adviser returns are freed with this check instead of joining the core adviser's memo for the rest of the run.
    LossSolveMemoScope coilStageLossSolves(LossSolveMemoScope::Layer{});
    // ABT #3507 (Alf, 2026-12-09: "a hybrid, so it is run without the full real winding, but making sure that the
    // real winding will fit later"): with real winding geometry on, every coil the check winds is wound with the real
    // geometry, which made it 23x slower (174 s against 7.6 s on the web's default design, about 20 candidate cores
    // checked). The check runs first with the ideal geometry; a core on which the coil adviser winds no coil even then
    // is dropped there. Only a core it keeps is checked again with the real geometry, the verdict of record: a core
    // whose real winding does not fit is still dropped and the next-scored core backfills.
    auto& settings = Settings::GetInstance();
    if (settings.get_coil_use_real_winding_geometry()) {
        std::optional<std::string> idealRefusal;
        {
            SettingsGuard<bool> idealGeometry(settings, &Settings::get_coil_use_real_winding_geometry,
                                              &Settings::set_coil_use_real_winding_geometry, false);
            CoilAdviser idealCoilAdviser;
            idealCoilAdviser.set_wire_constraints(constraints);
            if (!idealCoilAdviser.can_wind_a_coil(catalogueWires, mas)) {
                idealRefusal = idealCoilAdviser.get_last_no_results_reason().value_or("the coil adviser gave no reason");
            }
        }
        if (idealRefusal) {
            logEntry("CoreAdviser: dropping core on which the coil adviser winds no coil, even with the ideal geometry "
                     "(backfilling): " + postProcessed.get_magnetic().get_core().get_name().value_or("unnamed") + ": " +
                         idealRefusal.value(), "CoreAdviser", 2);
            return false;
        }
        // ABT #3536: the caller winds the coil with the real geometry itself and drops a core on which none fits.
        if (!checkRealWinding) {
            return true;
        }
    }
    CoilAdviser coilAdviser;
    coilAdviser.set_wire_constraints(constraints);
    if (coilAdviser.can_wind_a_coil(catalogueWires, mas)) {
        return true;
    }
    logEntry("CoreAdviser: dropping core on which the coil adviser winds no coil (backfilling): " +
                 postProcessed.get_magnetic().get_core().get_name().value_or("unnamed") + ": " +
                 coilAdviser.get_last_no_results_reason().value_or("the coil adviser gave no reason"), "CoreAdviser", 2);
    return false;
}

// ABT #4101: how many parts the ranked cores must be able to give, per part requested, for the post-processing to stop at the
// sufficient number. A pool with few to spare can still come up short (parts are dropped further down the list), and the full
// search then walks to larger cores and ranks everything again. On 50 designs, the lists that came up short after a clean start
// had up to 1.45 times the parts requested; the 31 with 1.5 or more were all completed.
static constexpr double sufficientNumberResultsPoolMargin = 1.5;

bool CoreAdviser::post_process_and_append(std::vector<std::pair<Magnetic, double>>& magneticsWithScoring,
                                          Inputs& inputs,
                                          size_t maximumNumberResults,
                                          bool stacksAreDistinctShapes,
                                          bool withAlternativeMaterials,
                                          std::optional<double> maximumTemperature,
                                          std::vector<std::pair<Mas, double>>& masWithScoring) {
    // See the declaration comment (ABT #126): walk in score order, keep the first
    // maximumNumberResults candidates that SURVIVE post-processing. Windings are
    // corrected (and alternative materials looked up) per candidate, so tail
    // candidates that are never reached cost nothing.
    std::vector<std::string> usedShapes;
    const bool uniqueShapes = get_unique_core_shapes();
    if (uniqueShapes) {
        for (const auto& [keptMas, keptScoring] : masWithScoring) {
            usedShapes.push_back(unique_core_shape_key(keptMas.get_magnetic().get_core(), stacksAreDistinctShapes));
        }
    }
    log_probe("entering post_process_and_cut", magneticsWithScoring.size());
    size_t candidatesExamined = 0;
    size_t candidatesDropped = 0;
    // ABT #4101: only the first list post-processed may stop early (see set_sufficient_number_results); one appended to
    // parts already kept is a backfill or a walk to larger cores.
    bool mayStopEarly = _sufficientNumberResults && _sufficientNumberResults.value() < maximumNumberResults && masWithScoring.empty();
    // How many parts the ranked cores from `next` on could add, one per shape not used yet with unique core shapes.
    auto count_possible_parts = [&](size_t next) {
        if (!uniqueShapes) {
            return magneticsWithScoring.size() - next;
        }
        std::set<std::string> shapesLeft;
        for (size_t index = next; index < magneticsWithScoring.size(); ++index) {
            shapesLeft.insert(unique_core_shape_key(magneticsWithScoring[index].first.get_core(), stacksAreDistinctShapes));
        }
        for (const auto& usedShape : usedShapes) {
            shapesLeft.erase(usedShape);
        }
        return shapesLeft.size();
    };
    std::map<std::string, std::vector<std::string>> alternativeMaterialsCache;
    // A core the coil stage cannot give every winding a wire within its limits would only come
    // back as INVALID coils; drop it here and let the next-scored core backfill. Wound windings
    // only: a printed winding's copper is the board's, and suppression chokes are sized by the
    // wire adviser downstream (ABT #126).
    std::optional<MagneticFilterWireWithinLimits> wireWithinLimits;
    if (MagneticFilterWindowCopperCapacity::applies_to(inputs) &&
        get_application() != MAS::MagneticApplication::INTERFERENCE_SUPPRESSION) {
        wireWithinLimits.emplace(defaults.maximumEffectiveCurrentDensity, defaults.maximumNumberParallels);
    }
    // ABT #1802: the temperature gate's verdict on a returned part is read from the loss-temperature
    // solve that post_process_core publishes. The gate's filter stage ranks and culls the pool on a
    // single pass (losses at ambient, the network solved once); a part whose losses rise with
    // temperature passed it at 124 C and was returned with its core solved at 218 C under a 130 C limit.
    std::optional<MagneticFilterTemperature> temperatureGate;
    if (maximumTemperature) {
        temperatureGate.emplace(inputs, maximumTemperature.value());
        temperatureGate->set_application(get_application());
    }
    // ABT #3036: the coil stage check below asks the wire adviser the same questions on every core of a shape (95
    // and 97 share every section); one memo serves every candidate (see WireAdviceMemoScope). The catalogue it walks
    // (CoilAdviser::get_catalogue_wires, the same for every candidate) is built once, when the first check runs, and
    // registered with the memo for the rest of the walk.
    WireAdviceMemoScope wireAdviceMemoScope;
    std::optional<std::vector<Wire>> coilStageCatalogueWires;
    std::optional<WireAdviceMemoScope> coilStageCatalogueRegistration;
    for (size_t candidateIndex = 0; candidateIndex < magneticsWithScoring.size(); ++candidateIndex) {
        auto& magneticWithScoring = magneticsWithScoring[candidateIndex];
        if (masWithScoring.size() >= maximumNumberResults) {
            break;
        }
        if (mayStopEarly && masWithScoring.size() >= _sufficientNumberResults.value()) {
            const double partsNeeded = sufficientNumberResultsPoolMargin * static_cast<double>(maximumNumberResults);
            if (candidatesDropped == 0 && static_cast<double>(masWithScoring.size() + count_possible_parts(candidateIndex)) >= partsNeeded) {
                logEntry("Post-processed the first " + std::to_string(masWithScoring.size()) + " of " + std::to_string(maximumNumberResults) +
                             " cores requested; that many are sufficient for the caller", "CoreAdviser", 2);
                _stoppedAtSufficientNumberResults = true;
                return true;
            }
            mayStopEarly = false;  // the verdict cannot improve further down the list
        }
        ++candidatesExamined;
        std::string shapeName;
        if (uniqueShapes) {
            shapeName = unique_core_shape_key(magneticWithScoring.first.get_core(), stacksAreDistinctShapes);
            if (std::find(usedShapes.begin(), usedShapes.end(), shapeName) != usedShapes.end()) {
                continue;
            }
        }
        std::vector<std::pair<Magnetic, double>> candidate{magneticWithScoring};
        correct_windings(&candidate, inputs, get_application() != MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
        if (withAlternativeMaterials) {
            add_alternative_materials(&candidate, inputs, &alternativeMaterialsCache);
        }
        try {
            auto mas = post_process_core(candidate[0].first, inputs, temperatureGate ? &temperatureGate.value() : nullptr);
            // ABT #2244: a part is kept only if it passes both gates, which read different things (the solved
            // outputs, the wound magnetic): the temperature gate, which only reads what post_process_core
            // solved, goes first, and the wire gate (a wire search per winding) runs only on the parts it keeps.
            // ABT #3528: whether the solve puts the stand-in's winding above every insulation class; recorded, typed,
            // also for a core the temperature limit drops.
            const auto aboveInsulation = MagneticFilterTemperature::find_winding_above_insulation_classes(mas.get_outputs());
            if (aboveInsulation) {
                _insulationClassRejections.push_back({mas.get_magnetic().get_core().get_name().value_or("unnamed"), aboveInsulation.value()});
            }
            if (temperatureGate) {
                auto [withinLimit, solvedMaximumTemperature] = temperatureGate->evaluate_solved_outputs(mas.get_outputs());
                if (!withinLimit) {
                    ++candidatesDropped;
                    logEntry("CoreAdviser: dropping core whose loss-temperature solve reaches " + std::to_string(solvedMaximumTemperature) +
                                 " C, above " + std::to_string(maximumTemperature.value()) + " C (backfilling): " +
                                 mas.get_magnetic().get_core().get_name().value_or("unnamed"), "CoreAdviser", 2);
                    continue;
                }
            }
            // ABT #3528 (Alf, 2026-12-10: "refuse in the adviser"): a stand-in whose winding the loss solve puts above
            // every insulation class is no part, whatever the temperature limit (or with none).
            if (aboveInsulation) {
                ++candidatesDropped;
                logEntry("CoreAdviser: dropping core whose winding runs above every insulation class (backfilling): " +
                             mas.get_magnetic().get_core().get_name().value_or("unnamed") + ": " + aboveInsulation->describe(),
                         "CoreAdviser", 2);
                continue;
            }
            if (wireWithinLimits) {
                auto magnetic = mas.get_magnetic();
                if (!wireWithinLimits->evaluate_magnetic(&magnetic, &inputs).first) {
                    ++candidatesDropped;
                    logEntry("CoreAdviser: dropping core without a wire within the coil stage's limits (backfilling): " +
                                 wireWithinLimits->get_last_reason(), "CoreAdviser", 2);
                    continue;
                }
                // ABT #3036: the gates above judge the stand-in coil, whose winding losses are ohmic only,
                // a lower bound. The coil stage judges every real coil with its full losses and rejects one
                // whose core saturates or overheats at the temperature those losses heat it to (CLLC: a
                // U 41/12/12 at 102 C here, 218 C and saturated there, so no wire was advised). A core on
                // which the coil adviser winds nothing is not returned; the next-scored core backfills.
                if (!coilStageCatalogueWires) {
                    CoilAdviser catalogue;
                    catalogue.set_wire_constraints(_coilStageConstraints);
                    coilStageCatalogueWires = catalogue.get_catalogue_wires();
                    coilStageCatalogueRegistration.emplace(&coilStageCatalogueWires.value());
                }
                if (!coil_stage_winds_a_coil(mas, &coilStageCatalogueWires.value(), _checkRealWinding, _coilStageConstraints)) {
                    ++candidatesDropped;
                    continue;
                }
            }
            // ABT #1817: the stand-in is wound by fast_wind, which leaves out the toroidal outer
            // crossings on purpose (the per-candidate hot path every filter uses). A toroid the
            // adviser RETURNS gets them here, after every gate and the ranking have spoken, so the
            // part handed on is complete and nothing it was judged on changes.
            if (mas.get_magnetic().get_core().get_functional_description().get_type() == CoreType::TOROIDAL) {
                mas.get_mutable_magnetic().get_mutable_coil().generate_toroidal_additional_coordinates();
            }
            // ABT #3066: the part comes back renamed after its core; its scores are under the name it was scored as.
            note_scoring_reference(mas.get_magnetic(), magneticWithScoring.first.get_reference());
            masWithScoring.push_back({mas, candidate[0].second});
            if (uniqueShapes) {
                usedShapes.push_back(shapeName);
            }
        } catch (const std::exception& e) {
            // A scored core that cannot actually host the winding (e.g. a toroid
            // whose turns don't physically fit) throws during post-processing --
            // drop it and let the next-scored candidate backfill (ABT #126: the
            // old resize-first order silently returned ZERO results when the
            // top-N were unwindable while windable survivors had been discarded).
            ++candidatesDropped;
            logEntry(std::string("CoreAdviser: dropping core that failed post-processing (backfilling): ") + e.what(), "CoreAdviser", 2);
        }
        log_probe("post_process candidate " + std::to_string(candidatesExamined) +
                  " (kept " + std::to_string(masWithScoring.size()) +
                  ", dropped " + std::to_string(candidatesDropped) + ")",
                  magneticsWithScoring.size());
    }
    return false;
}

std::vector<std::pair<Mas, double>> CoreAdviser::filter_available_cores_power_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults){
    inputs = pre_process_inputs(inputs);
    note_pool(magnetics->size());
    if (magnetics->empty()) {
        note_empty(EmptyAdviceCause{EmptyAdviceReason::NO_CORE_ELIGIBLE, std::nullopt});
    }

    MagneticCoreFilterAreaProduct filterAreaProduct(inputs);
    MagneticCoreFilterEnergyStored filterEnergyStored(inputs, _models);
    MagneticCoreFilterCost filterCost(inputs);
    MagneticCoreFilterLosses filterLosses(inputs, _models, get_application());
    MagneticCoreFilterDimensions filterDimensions;
    MagneticCoreFilterMagneticInductance filterMagneticInductance;

    filterAreaProduct.set_scorings(&_scorings);
    filterAreaProduct.set_filter_configuration(&_filterConfiguration);
    filterAreaProduct.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterEnergyStored.set_scorings(&_scorings);
    filterEnergyStored.set_filter_configuration(&_filterConfiguration);
    filterEnergyStored.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterCost.set_scorings(&_scorings);
    filterCost.set_filter_configuration(&_filterConfiguration);
    filterCost.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterLosses.set_scorings(&_scorings);
    filterLosses.set_filter_configuration(&_filterConfiguration);
    filterLosses.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterDimensions.set_scorings(&_scorings);
    filterDimensions.set_filter_configuration(&_filterConfiguration);
    filterDimensions.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterMagneticInductance.set_scorings(&_scorings);
    filterMagneticInductance.set_filter_configuration(&_filterConfiguration);
    filterMagneticInductance.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    // A stock core's turns are re-seeded on every pass (and the retries below), so a cached
    // verdict from an earlier seeding would judge a different turn count.
    filterMagneticInductance.set_cache_usage(false);

    // ABT #1785: filtered straight out of the dataset, which the retries below and the caller's
    // stacked second search start from again. Copying the whole dataset first and filtering the
    // copy held it twice (60 000+ candidates, each with its inline core material, in the stacked search).
    // The first-filter score-cull is applied inside the filter: only the best
    // maximumMagneticsAfterFiltering survivors are copied out of the dataset, the same pool as
    // copying every survivor and then resize() (F10), without holding the ones the cull drops.
    std::optional<size_t> firstFilterCull;
    if (settings.get_core_adviser_enable_intermediate_pruning()) {
        firstFilterCull = maximumMagneticsAfterFiltering;
    }
    std::vector<std::pair<Magnetic, double>> magneticsWithScoring = filterAreaProduct.filter_magnetics_from(*magnetics, inputs, 1.0, firstFilterCull);  // Fixed weight: pre-filtering criterion, not efficiency scoring
    note_stage("Area Product filter (+ first-filter score-cull)", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::AREA_PRODUCT});

    magneticsWithScoring = filterEnergyStored.filter_magnetics(&magneticsWithScoring, inputs, 1.0, true);  // Fixed weight: pre-filtering criterion, not efficiency scoring
    note_stage("Energy Stored filter", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::ENERGY_STORED});

    add_initial_turns_by_inductance(&magneticsWithScoring, inputs);
    filter_by_window_copper_capacity(&magneticsWithScoring, inputs, "");

    // ABT #1411: this path had no inductance gate, so a stock core whose seeded turns
    // miss the required band (powder toroids at 4.6-10.4 uH for a 28.5-38.5 uH spec)
    // reached the results. Same gate, same place as the standard-cores and fast paths:
    // after the turns are set, before saturation. Weight 0: a pure gate, so the ranking
    // of the candidates that already met their band is unchanged.
    magneticsWithScoring = filterMagneticInductance.filter_magnetics(&magneticsWithScoring, inputs, 0, true);
    note_stage("Inductance filter", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::MAGNETIZING_INDUCTANCE});

    // Add saturation filter to reject cores that exceed magnetic flux density saturation
    MagneticCoreFilterSaturation filterSaturationAvailable;
    filterSaturationAvailable.set_scorings(&_scorings);
    filterSaturationAvailable.set_filter_configuration(&_filterConfiguration);
    filterSaturationAvailable.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    magneticsWithScoring = filterSaturationAvailable.filter_magnetics(&magneticsWithScoring, inputs, 1, true);
    note_stage("Saturation filter", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::SATURATION});

    // The available-cores path has no fringing filter of its own; the gap is
    // finalized in add_initial_turns_by_inductance above and can be huge for a
    // small core forced to hit L without saturating. Reject those winding-killers.
    reject_winding_killing_gaps(&magneticsWithScoring, inputs);
    note_stage("FringingFactor (post-gap)", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::FRINGING_FACTOR});

    magneticsWithScoring = filterCost.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::COST], true);
    note_stage("Cost filter", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::COST});

    magneticsWithScoring = filterDimensions.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::DIMENSIONS], true);
    note_stage("Dimensions filter", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::DIMENSIONS});

    // Prune to top candidates by accumulated Cost+Dimensions score before the expensive
    // Loss filter (which sweeps N per core). Cores ranking poorly on cost+size are not
    // going to be promoted by losses alone.
    {
        const size_t preLossCap = std::max<size_t>(maximumNumberResults * 5, 50);
        if (settings.get_core_adviser_enable_intermediate_pruning() && magneticsWithScoring.size() > preLossCap) {
            magneticsWithScoring.resize(preLossCap);
            log_pruned("Core Losses filter", magneticsWithScoring.size());
        }
    }

    // No loss-optimal (N, gap) step here (ABT #1426, select_inductor_turns_and_gap_by_losses),
    // unlike filter_standard_cores_power_application: this is available-cores mode, and a
    // stock core's gap is part of the catalogue part, so it is excluded on purpose (Alf's
    // decision). The losses below rank each part at its own gap.
    magneticsWithScoring = filterLosses.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::EFFICIENCY], true);
    note_stage("Core Losses filter", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::LOSSES});

    if (settings.get_core_adviser_enable_temperature_filter()) {
        MagneticCoreFilterTemperature filterTemperature(
            inputs, _models, resolve_maximum_design_temperature(inputs), get_application());
        filterTemperature.set_scorings(&_scorings);
        filterTemperature.set_filter_configuration(&_filterConfiguration);
        filterTemperature.set_filter_scoring_store(&_filterScorings);  // ABT #3066
        magneticsWithScoring = filterTemperature.filter_magnetics(
            &magneticsWithScoring, inputs, weights[CoreAdviserFilters::EFFICIENCY], true);
        note_stage("Temperature filter", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::TEMPERATURE});
    }

    // Retry logic: zero results most often means the score-based intermediate
    // pruning cut the larger (saturation-proof) cores BEFORE the saturation
    // filter ran — scoring favors small/cheap cores. Following the classic
    // area-product iteration ("try the next larger core", McLyman), retry with
    // pruning disabled and the saturation filter fully active. The previous
    // behavior (skip the saturation filter entirely) returned cores that can
    // saturate in hardware with no marker.
    if (magneticsWithScoring.size() == 0) {
        logEntry("No cores found with standard filters. Retrying without intermediate pruning (keeping larger cores), saturation still enforced...", "CoreAdviser", 2);

        // Stage 1: full candidate set, saturation enforced
        magneticsWithScoring = filterAreaProduct.filter_magnetics_from(*magnetics, inputs, 1.0);  // ABT #1785: no whole-dataset copy
        magneticsWithScoring = filterEnergyStored.filter_magnetics(&magneticsWithScoring, inputs, 1.0, true);

        // ABT #926: bound the retry BY SIZE, which is the thing it is actually looking for.
        //
        // Removing the cull entirely (what this did before) sent every surviving candidate —
        // 8332 of them on the reported case — through add_initial_turns_by_inductance and the
        // saturation filter, at ~44 ms each: 6 min 10 s of a 6 min 49 s call, 90 % of the whole
        // thing. Re-instating the NORMAL cull is not the answer either, because that keeps the
        // top-N by SCORE and the score favours small, cheap cores — exactly the ones already
        // rejected, and the reason this retry exists.
        //
        // So cull on the retry's own criterion instead. The comment above states it and the
        // classic area-product iteration (McLyman) is the same rule: try the NEXT LARGER core.
        // Keeping the largest candidates preserves every core this pass could plausibly return
        // — a core that fails saturation does so because it is too small — while bounding the
        // work. Parallelising was the other candidate fix and is a dead end for users: the
        // engine ships to the browser as WASM built without pthreads, so threads would speed up
        // the CLI and leave the 6-minute wait exactly where the users are.
        // From the configured cull, not this call's argument: the stacked second pass
        // raises the argument, and the retry cap must not grow with it.
        const size_t retryCap = std::max<size_t>(settings.get_core_adviser_maximum_magnetics_after_filtering() * 4, 1000);
        auto keepLargestCores = [&](std::vector<std::pair<Magnetic, double>>& pool) {
            if (pool.size() <= retryCap) {
                return;
            }
            const size_t before = pool.size();
            stable_sort_by_index(pool,
                             [](const std::pair<Magnetic, double>& left,
                                const std::pair<Magnetic, double>& right) {
                                 return left.first.get_core().get_effective_area() >
                                        right.first.get_core().get_effective_area();
                             });
            pool.resize(retryCap);
            // Hand the rest of the pipeline the score order it expects; only the MEMBERSHIP of
            // the pool was decided by size.
            sort_magnetics_by_scoring(&pool);
            logEntry("Retry pool culled from " + std::to_string(before) + " to " +
                     std::to_string(retryCap) + " candidates, largest cores kept (the retry is "
                     "looking for a bigger core, so the smallest cannot answer it).", "CoreAdviser", 3);
        };
        keepLargestCores(magneticsWithScoring);

        add_initial_turns_by_inductance(&magneticsWithScoring, inputs);
        filter_by_window_copper_capacity(&magneticsWithScoring, inputs, " (retry)");
        magneticsWithScoring = filterMagneticInductance.filter_magnetics(&magneticsWithScoring, inputs, 0, true);
        magneticsWithScoring = filterSaturationAvailable.filter_magnetics(&magneticsWithScoring, inputs, 1, true);
        note_stage("retry Saturation (size-bounded)", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::SATURATION});

        // Stage 2: still nothing — relax the saturation MARGIN to 1.0 (still
        // physically non-saturating, just without the production headroom) and
        // tag the results so the relaxation is visible downstream.
        bool reducedSaturationMargin = false;
        if (magneticsWithScoring.size() == 0 && settings.get_core_adviser_saturation_margin() > 1.0) {
            double originalSaturationMargin = settings.get_core_adviser_saturation_margin();
            logEntry("Still no cores. Relaxing saturation margin from " + std::to_string(originalSaturationMargin) + " to 1.0 (results will be tagged)...", "CoreAdviser", 1);
            {
                // RAII (ABT #113 sweep): the retry filters below can throw; a
                // manual restore would leak the relaxed 1.0 margin.
                SettingsGuard<double> saturationMarginGuard(settings, &Settings::get_core_adviser_saturation_margin, &Settings::set_core_adviser_saturation_margin, 1.0);
                magneticsWithScoring = filterAreaProduct.filter_magnetics_from(*magnetics, inputs, 1.0);  // ABT #1785: no whole-dataset copy
                magneticsWithScoring = filterEnergyStored.filter_magnetics(&magneticsWithScoring, inputs, 1.0, true);
                // Same size bound as stage 1: this stage had none, so a design that failed
                // stage 1 sized and saturation-checked the entire pool a second time.
                keepLargestCores(magneticsWithScoring);
                add_initial_turns_by_inductance(&magneticsWithScoring, inputs);
                filter_by_window_copper_capacity(&magneticsWithScoring, inputs, " (retry, margin 1.0)");
                magneticsWithScoring = filterMagneticInductance.filter_magnetics(&magneticsWithScoring, inputs, 0, true);
                magneticsWithScoring = filterSaturationAvailable.filter_magnetics(&magneticsWithScoring, inputs, 1, true);
            }
            reducedSaturationMargin = !magneticsWithScoring.empty();
            note_stage("retry Saturation (margin 1.0)", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::SATURATION});
        }

        // Same winding-killing-gap guard as the main flow (the retry re-seeds the
        // gap via add_initial_turns_by_inductance, so it must re-check fringing).
        reject_winding_killing_gaps(&magneticsWithScoring, inputs);
        note_stage("retry FringingFactor (post-gap)", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::FRINGING_FACTOR});

        magneticsWithScoring = filterCost.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::COST], true);
        magneticsWithScoring = filterDimensions.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::DIMENSIONS], true);
        magneticsWithScoring = filterLosses.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::EFFICIENCY], true);

        if (settings.get_core_adviser_enable_temperature_filter()) {
            MagneticCoreFilterTemperature filterTemperature(
                inputs, _models, resolve_maximum_design_temperature(inputs), get_application());
            filterTemperature.set_scorings(&_scorings);
            filterTemperature.set_filter_configuration(&_filterConfiguration);
            filterTemperature.set_filter_scoring_store(&_filterScorings);  // ABT #3066
            magneticsWithScoring = filterTemperature.filter_magnetics(
                &magneticsWithScoring, inputs, weights[CoreAdviserFilters::EFFICIENCY], true);
        }

        if (reducedSaturationMargin) {
            for (auto& [magnetic, scoring] : magneticsWithScoring) {
                auto coreName = magnetic.get_mutable_core().get_name().value_or("");
                magnetic.get_mutable_core().set_name(coreName + " [SATURATION MARGIN RELAXED TO 1.0]");
            }
        }

        note_stage("retry with relaxed constraints", magneticsWithScoring.size());
    }

    if (magneticsWithScoring.size() == 0) {
        return {};
    }

    // ABT #4 added a proximity-aware re-rank of the top-K here (it wound + full-
    // simulated each candidate to reorder by total loss). ABT #14 made it
    // redundant: tightening the post-gap winding-killer fringing ceiling to 1.3
    // (reject_winding_killing_gaps) prunes the catastrophic gap-fringing cores up
    // front, so the surviving pool is already proximity-sane and the default
    // inductor lands a litz design at ~3 W without the per-advise winding cost the
    // re-rank added (~1.8 s/advise, ~96% of it coil winding). Verified: ABT #4's
    // own core-adviser regression still lands ~4.3 W (was ~3.2 W) and the
    // magnetic-adviser default inductor ~3.2 W, both with the re-rank removed.
    // ABT #126: post-process before cutting (backfill; see post_process_and_cut)
    // ABT #1802: where the temperature gate ran (enabled, and not skipped at zero EFFICIENCY weight),
    // the returned parts are held to its limit on the temperature their loss solve found.
    std::optional<double> solvedTemperatureLimit;
    if (settings.get_core_adviser_enable_temperature_filter() && weights[CoreAdviserFilters::EFFICIENCY] > 0) {
        solvedTemperatureLimit = resolve_maximum_design_temperature(inputs);
    }
    return post_process_and_cut(magneticsWithScoring, inputs, maximumNumberResults, /*stacksAreDistinctShapes=*/true, /*withAlternativeMaterials=*/false, solvedTemperatureLimit);
}

std::vector<std::pair<Mas, double>> CoreAdviser::filter_available_cores_suppression_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults){
    log_probe("entering pre_process_inputs (suppression)", magnetics->size());
    inputs = pre_process_inputs(inputs);
    log_probe("pre_process_inputs (suppression)", magnetics->size());

    MagneticCoreFilterCost filterCost(inputs);
    MagneticCoreFilterLosses filterLosses(inputs, _models, get_application());
    MagneticCoreFilterDimensions filterDimensions;
    MagneticCoreFilterMagneticInductance filterMagneticInductance;
    MagneticCoreFilterMinimumImpedance filterMinimumImpedance;
    MagneticCoreFilterSaturation filterSaturation;
    MagneticCoreFilterTurnCount filterTurnCount;

    filterCost.set_scorings(&_scorings);
    filterCost.set_filter_configuration(&_filterConfiguration);
    filterCost.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterLosses.set_scorings(&_scorings);
    filterLosses.set_filter_configuration(&_filterConfiguration);
    filterLosses.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterDimensions.set_scorings(&_scorings);
    filterDimensions.set_filter_configuration(&_filterConfiguration);
    filterDimensions.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterMagneticInductance.set_scorings(&_scorings);
    filterMagneticInductance.set_filter_configuration(&_filterConfiguration);
    filterMagneticInductance.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterMinimumImpedance.set_scorings(&_scorings);
    filterMinimumImpedance.set_filter_configuration(&_filterConfiguration);
    filterMinimumImpedance.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterSaturation.set_scorings(&_scorings);
    filterSaturation.set_filter_configuration(&_filterConfiguration);
    filterSaturation.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterTurnCount.set_scorings(&_scorings);
    filterTurnCount.set_filter_configuration(&_filterConfiguration);
    filterTurnCount.set_filter_scoring_store(&_filterScorings);  // ABT #3066

    // ABT #1897: the pool is taken over, not copied (its one caller, get_advised_core, drops it on return).
    std::vector<std::pair<Magnetic, double>> magneticsWithScoring;
    magneticsWithScoring.swap(*magnetics);

    // DMC pre-filter: differential-mode chokes carry the full line current
    // through the winding (no flux cancellation). Ungapped high-µᵢ ferrite
    // saturates immediately at typical line currents (B_sat ≈ 0.25 T vs
    // predicted 16-25 T linear B). Industry practice (Richtek AN008,
    // Magnetics CS app notes) is to use distributed-gap powder cores
    // (Sendust/KoolMu/MPP/High-Flux/iron-powder) or amorphous /
    // nanocrystalline. Gapped ferrite is acceptable too.
    // The declared role: the topology or the subApplication.
    auto declaredRole = declared_magnetic_role(inputs);
    if (declaredRole && declaredRole->role == MagneticRole::DIFFERENTIAL_MODE_CHOKE) {
        // ABT #1897: the survivors are compacted in place, in order (as evaluate_and_cull does), instead of being copied
        // into a second pool. Each core, and a material already resolved into it, is read in place; any other form of
        // material is resolved on a copy of the core, as before, so the pool's cores are left as they were.
        size_t kept = 0;
        for (size_t magneticIndex = 0; magneticIndex < magneticsWithScoring.size(); ++magneticIndex) {
            const auto& core = magneticsWithScoring[magneticIndex].first.get_core();
            std::optional<CoreMaterial> resolvedMaterial;
            if (!std::holds_alternative<CoreMaterial>(core.get_functional_description().get_material())) {
                auto coreCopy = core;
                resolvedMaterial = coreCopy.resolve_material();
            }
            const CoreMaterial& coreMaterial = resolvedMaterial ? *resolvedMaterial : std::get<CoreMaterial>(core.get_functional_description().get_material());
            auto materialType = coreMaterial.get_material();
            bool isHighSatMaterial = (materialType == MAS::MaterialType::POWDER ||
                                      materialType == MAS::MaterialType::AMORPHOUS ||
                                      materialType == MAS::MaterialType::NANOCRYSTALLINE ||
                                      materialType == MAS::MaterialType::ELECTRICAL_STEEL);
            // A REAL gap, not a residual one: ~1734 catalogue cores carry a RESIDUAL gap
            // entry (Constants::residualGap = 5e-6 m > 0) representing the unavoidable
            // ungapped-core reluctance, so the old `length > 0` test treated ungapped high-µ
            // ferrite as "gapped" and let exactly the instant-saturation cores this filter
            // exists to remove pass through.
            const auto& gapping = core.get_functional_description().get_gapping();
            bool hasGap = false;
            for (const auto& gap : gapping) {
                if (gap.get_type() != MAS::GapType::RESIDUAL &&
                    gap.get_length() > Constants().residualGap) {
                    hasGap = true;
                    break;
                }
            }
            if (isHighSatMaterial || hasGap) {
                if (kept != magneticIndex) {
                    // Moved: the source slot is only ever overwritten or dropped after this.
                    magneticsWithScoring[kept] = std::move(magneticsWithScoring[magneticIndex]);
                }
                ++kept;
            }
        }
        // Shrinking only destroys the tail: no reallocation, no copies.
        while (magneticsWithScoring.size() > kept) {
            magneticsWithScoring.pop_back();
        }
        log_probe("DMC material/gap pre-filter", magneticsWithScoring.size());
    }

    // (CMC powder pre-filter previously lived here. Removed in favour of the
    // generic TURN_COUNT scoring filter below: low-µ cores like powder
    // toroids in CMC duty need ~8× the turn count of high-µ ferrite to meet
    // Z_min, which the manufacturability proxy now penalises proportionally
    // — without hard-coding a material-type rule that may exclude legitimate
    // candidates in other suppression flows.)

    // NOTE: no add_initial_turns_by_inductance() here, unlike the power/energy
    // paths. For suppression the impedance requirement — not an inductance
    // target — sets the turn count, and filterMinimumImpedance below derives N
    // from scratch (NumberTurns(1) + the analytical Z∝N² jump) and overwrites
    // whatever N a candidate carries. Seeding turns by inductance first was
    // therefore pure waste: it never reached the output yet cost a full
    // per-candidate magnetizing-inductance/gapping solve (~157 ms each) on the
    // entire ~4.6k-core suppression set — minutes of work, and the hang behind
    // ABT #9. The impedance filter does the real culling.
    //
    // ABT #859: that last sentence used to read "the cheap impedance filter
    // (~0.3 ms/core)". It is only cheap when it runs on the FAST (OneLayer)
    // capacitance path. Measured on Test_CoreAdviser_DMC_Default_Wizard_Hang_Repro
    // (10 s budget), 4,834 candidates reaching this line:
    //
    //     full capacitance model   1,038,396 ms   (215 ms/candidate)
    //     fast OneLayer path           1,452 ms   (0.3 ms/candidate)
    //
    // The 0.3 ms figure was measured against the fast path and then quoted as if
    // it were unconditional, which is what made it look safe to run this filter
    // over the whole catalogue after MKF d424c32e flipped Impedance's DEFAULT to
    // the full model. build_magnetizing_tank WINDS THE COIL on the full path, so
    // the filter went to 17.3 of the run's 17.4 minutes while every other stage
    // together came to about 7 s. MagneticFilterCoreMinimumImpedance now pins
    // fastCapacitance=true on its member (see MagneticFilter.h); if that ever
    // reverts, this line's premise goes with it.
    magneticsWithScoring = filterMinimumImpedance.filter_magnetics(&magneticsWithScoring, inputs, 0.001, true);
    log_probe("filterMinimumImpedance", magneticsWithScoring.size());

    magneticsWithScoring = filterTurnCount.filter_magnetics(&magneticsWithScoring, inputs, 1.0, false);
    log_probe("filterTurnCount", magneticsWithScoring.size());

    // Cap before the two expensive per-candidate physical filters below
    // (saturation and losses each cost ~0.1 s/core: they wind the coil and run
    // the full magnetizing/loss model). The impedance survivors are already
    // sorted best-first (least over-dimensioned |Z|), so keeping a bounded
    // shortlist preserves the strongest candidates while keeping the default
    // suppression wizard inside its few-second budget. ABT #9.
    const size_t kMaxCandidatesAfterImpedance = std::max<size_t>(maximumNumberResults * 5, 20);
    if (magneticsWithScoring.size() > kMaxCandidatesAfterImpedance) {
        magneticsWithScoring.resize(kMaxCandidatesAfterImpedance);
    }

    magneticsWithScoring = filterSaturation.filter_magnetics(
        &magneticsWithScoring, inputs, 1, true);
    log_probe("filterSaturation", magneticsWithScoring.size());

    magneticsWithScoring = filterCost.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::COST], true);
    log_probe("filterCost", magneticsWithScoring.size());

    magneticsWithScoring = filterDimensions.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::DIMENSIONS], true);
    log_probe("filterDimensions", magneticsWithScoring.size());

    magneticsWithScoring = filterMagneticInductance.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::EFFICIENCY], true);
    log_probe("filterMagneticInductance", magneticsWithScoring.size());

    {
        // Interference-suppression materials are characterised by complex
        // permeability (for impedance), not by a power-loss model, so the loss
        // evaluator rejects all of them as unscorable. Losses are not the ranking
        // criterion for suppression designs (impedance/dimensions/cost/turns are),
        // so if the loss filter wipes out the entire set, pass the pre-loss
        // candidates through unscored rather than returning zero results. This is
        // scoped to the suppression pipeline and logged loudly — NOT the silent
        // global "all-rejected -> return everything" fallback removed earlier.
        auto beforeLosses = magneticsWithScoring;
        magneticsWithScoring = filterLosses.filter_magnetics(&magneticsWithScoring, inputs, weights[CoreAdviserFilters::EFFICIENCY], true);
        if (magneticsWithScoring.empty() && !beforeLosses.empty()) {
            logEntry("Losses filter could not score any suppression candidate (no power-loss "
                     "model for impedance-characterised materials); passing " +
                         std::to_string(beforeLosses.size()) + " candidates through unscored",
                     "CoreAdviser", 1);
            magneticsWithScoring = std::move(beforeLosses);
        }
    }

    if (magneticsWithScoring.size() == 0) {
        return {};
    }

    // ABT #126: post-process before cutting (backfill; see post_process_and_cut)
    return post_process_and_cut(magneticsWithScoring, inputs, maximumNumberResults, /*stacksAreDistinctShapes=*/true);
}

std::vector<std::pair<Mas, double>> CoreAdviser::filter_standard_cores_power_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults){
    inputs = pre_process_inputs(inputs);

    MagneticCoreFilterAreaProduct filterAreaProduct(inputs);
    MagneticCoreFilterEnergyStored filterEnergyStored(inputs, _models);
    // ABT #1891: the ferrite path's energy cull (see its call). A voltage-driven design passes it.
    MagneticCoreFilterEnergyStored filterEnergyStoredFerrite(inputs, _models);
    filterEnergyStoredFerrite.set_pass_voltage_driven(true);
    MagneticCoreFilterCost filterCost(inputs);
    MagneticCoreFilterLosses filterLosses(inputs, _models, get_application());
    MagneticCoreFilterDimensions filterDimensions;
    MagneticCoreFilterMagneticInductance filterMagneticInductance;
    MagneticCoreFilterFringingFactor filterFringingFactor(inputs, _models);
    MagneticCoreFilterSaturation filterSaturation;

    filterAreaProduct.set_scorings(&_scorings);
    filterAreaProduct.set_filter_configuration(&_filterConfiguration);
    filterAreaProduct.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterAreaProduct.set_cache_usage(false);
    filterEnergyStored.set_scorings(&_scorings);
    filterEnergyStored.set_filter_configuration(&_filterConfiguration);
    filterEnergyStored.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterEnergyStored.set_cache_usage(false);
    filterEnergyStoredFerrite.set_scorings(&_scorings);
    filterEnergyStoredFerrite.set_filter_configuration(&_filterConfiguration);
    filterEnergyStoredFerrite.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterEnergyStoredFerrite.set_cache_usage(false);
    filterCost.set_scorings(&_scorings);
    filterCost.set_filter_configuration(&_filterConfiguration);
    filterCost.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterCost.set_cache_usage(false);
    filterLosses.set_scorings(&_scorings);
    filterLosses.set_filter_configuration(&_filterConfiguration);
    filterLosses.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterLosses.set_cache_usage(false);
    filterDimensions.set_scorings(&_scorings);
    filterDimensions.set_filter_configuration(&_filterConfiguration);
    filterDimensions.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterDimensions.set_cache_usage(false);
    filterMagneticInductance.set_scorings(&_scorings);
    filterMagneticInductance.set_filter_configuration(&_filterConfiguration);
    filterMagneticInductance.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterMagneticInductance.set_cache_usage(false);
    filterFringingFactor.set_scorings(&_scorings);
    filterFringingFactor.set_filter_configuration(&_filterConfiguration);
    filterFringingFactor.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterFringingFactor.set_cache_usage(false);
    filterSaturation.set_scorings(&_scorings);
    filterSaturation.set_filter_configuration(&_filterConfiguration);
    filterSaturation.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterSaturation.set_cache_usage(false);

    log_stage("Starting", magnetics->size());
    note_pool(magnetics->size());
    if (magnetics->size() == 0) {
        note_empty(EmptyAdviceCause{EmptyAdviceReason::NO_CORE_ELIGIBLE, std::nullopt});
    }

    bool usingPowderCores = should_include_powder(inputs);

    // User weights scale the tuned per-stage constants (missing entry = 1.0,
    // which reproduces the historical hardcoded behavior). Validity gates
    // (AreaProduct, EnergyStored, Saturation, TurnCount) are not user-scaled.
    auto userWeight = [&weights](CoreAdviserFilters filter) {
        auto it = weights.find(filter);
        return it == weights.end() ? 1.0 : it->second;
    };

    // ========================================================================
    // STEP 1: Area Product filter on all cores
    // ========================================================================
    // ABT #1785: filtered straight out of the dataset; copying it whole first held it twice.
    std::vector<std::pair<Magnetic, double>> magneticsWithScoring = filterAreaProduct.filter_magnetics_from(*magnetics, inputs, 1);
    note_stage("AreaProduct", magneticsWithScoring.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::AREA_PRODUCT});

    // ========================================================================
    // STEP 2: Separate ferrite (gappable) and powder/toroidal cores
    // Process them independently to avoid cross-contamination
    // ========================================================================
    std::vector<std::pair<Magnetic, double>> ferriteCores;
    std::vector<std::pair<Magnetic, double>> powderCores;
    
    for (const auto& [mag, score] : magneticsWithScoring) {
        if (mag.get_core().get_functional_description().get_type() != CoreType::TOROIDAL) {
            ferriteCores.push_back({mag, score});
        }
    }
    
    // Prune ferrite cores if needed
    size_t ferriteLimit = maximumMagneticsAfterFiltering;
    if (settings.get_core_adviser_enable_intermediate_pruning() && ferriteCores.size() > ferriteLimit) {
        ferriteCores.resize(ferriteLimit);
    }
    logEntry("Ferrite cores after pruning: " + std::to_string(ferriteCores.size()), "CoreAdviser", 3);

    // ========================================================================
    // STEP 3: Process FERRITE cores (gapped)
    // ========================================================================
    // The temperature gate is skipped at zero EFFICIENCY weight (see
    // MagneticCoreFilterTemperature::filter_magnetics), so the walk below only
    // makes sense when the gate actually runs.
    const bool temperatureGateActive = settings.get_core_adviser_enable_temperature_filter() &&
                                       userWeight(CoreAdviserFilters::EFFICIENCY) > 0;
    // Largest core volume that reached the temperature gate. Every core up to it
    // was either pruned for ranking poorly or tried and found too hot.
    double largestVolumeAtTemperatureGate = 0;

    auto processFerriteCores = [&](std::vector<std::pair<Magnetic, double>> cores, bool pruneBeforeLosses, const std::string& stage) {
        if (cores.empty()) {
            return cores;
        }
        // ABT #3066: the gapped cores are ranked as one list, whichever batch scored them.
        RankingGroupScope rankingGroupScope(_filterScorings, RankingGroup::GAPPED_CORES);
        note_pool(cores.size());
        // Add gaps to ferrite cores
        add_gapping_standard_cores(&cores, inputs);
        note_stage("gapping ferrite" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::NO_GAP_FITS, std::nullopt});

        // Filter by fringing factor
        cores = filterFringingFactor.filter_magnetics(&cores, inputs, 1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
        note_stage("FringingFactor" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::FRINGING_FACTOR});

        // Filter by dimensions
        cores = filterDimensions.filter_magnetics(&cores, inputs, 1 * userWeight(CoreAdviserFilters::DIMENSIONS), true);
        note_stage("Dimensions (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::DIMENSIONS});

        // Assign concrete ferrite materials
        cores = add_ferrite_materials_by_losses(&cores, inputs);
        note_stage("materials (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::NO_MATERIAL_FOR_OPERATING_POINT, std::nullopt});

        // Calculate turns
        add_initial_turns_by_inductance(&cores, inputs);
        filter_by_window_copper_capacity(&cores, inputs, " (ferrite)" + stage);

        // Re-check fringing on the FINALIZED gap: add_initial_turns_by_inductance
        // can grow the gap (raising N + re-solving for L) to clear saturation, so
        // the gap the early fringing pass saw is stale. Reject winding-killers here.
        reject_winding_killing_gaps(&cores, inputs);
        note_stage("FringingFactor (post-gap, ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::FRINGING_FACTOR});

        // Filter by inductance
        cores = filterMagneticInductance.filter_magnetics(&cores, inputs, 0.1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
        note_stage("Inductance (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::MAGNETIZING_INDUCTANCE});

        // Filter by saturation
        cores = filterSaturation.filter_magnetics(&cores, inputs, 1, true);
        note_stage("Saturation (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::SATURATION});

        // ABT #1891: drop the cores whose gapped core cannot store the energy the inductor needs
        // (EnergyStored, as the powder path runs it), before the pre-loss prune ranks the pool. A cull
        // only (weight 0): it adds no score and does not re-rank. Without it, cheap cores that cannot
        // hold the energy outscored the ones that can and pushed them out of the pruned pool.
        cores = filterEnergyStoredFerrite.filter_magnetics(&cores, inputs, 0, true);
        note_stage("EnergyStored (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::ENERGY_STORED});

        // Prune to top candidates by accumulated score before the expensive Loss filter
        // (which sweeps N per core). Cores already losing on cost+dimensions+inductance
        // are not going to be promoted by losses alone.
        if (pruneBeforeLosses) {
            const size_t preLossCap = std::max<size_t>(maximumNumberResults * 5, 50);
            if (settings.get_core_adviser_enable_intermediate_pruning() && cores.size() > preLossCap) {
                cores.resize(preLossCap);
                log_pruned("Losses (ferrite)" + stage, cores.size());
            }
        }

        // ABT #1426: the seeded (N, gap) is the saturation floor; move each surviving
        // inductor to its loss-optimal pair before the losses rank it. On the pruned pool
        // only: the step is per-candidate work, and the pool has already been cut on the
        // criteria the turn count does not change (size, cost, inductance band).
        // Standard cores only. Available-cores mode (filter_available_cores_power_application)
        // is excluded on purpose: a stock core's gap is part of the catalogue part, so its
        // (N, gap) is not the adviser's to re-solve (Alf's decision).
        select_inductor_turns_and_gap_by_losses(&cores, inputs);
        note_stage("Loss-optimal turns (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::NO_TURNS_FOUND, std::nullopt});

        // Filter by losses
        cores = filterLosses.filter_magnetics(&cores, inputs, 1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
        note_stage("Losses (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::LOSSES});

        if (temperatureGateActive) {
            for (const auto& [magnetic, scoring] : cores) {
                largestVolumeAtTemperatureGate = std::max(largestVolumeAtTemperatureGate, magnetic.get_core().get_effective_volume());
            }
            MagneticCoreFilterTemperature filterTemperature(
                inputs, _models, resolve_maximum_design_temperature(inputs), get_application());
            filterTemperature.set_scorings(&_scorings);
            filterTemperature.set_filter_configuration(&_filterConfiguration);
            filterTemperature.set_filter_scoring_store(&_filterScorings);  // ABT #3066
            filterTemperature.set_cache_usage(false);
            cores = filterTemperature.filter_magnetics(&cores, inputs, 1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
            note_stage("Temperature (ferrite)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::TEMPERATURE});
        }
        return cores;
    };

    ferriteCores = processFerriteCores(ferriteCores, true, "");

    // ABT #126: post-process before cutting (backfill; see post_process_and_cut)
    // ABT #1802: where the temperature gate ran, the returned parts are held to its limit on the
    // temperature their loss solve found.
    std::optional<double> solvedTemperatureLimit;
    if (temperatureGateActive) {
        solvedTemperatureLimit = resolve_maximum_design_temperature(inputs);
    }
    // ABT #1875: the ferrite parts are post-processed here, before the walk below, because the
    // walk's "enough" is the number of parts post_process_and_cut's gates (the wire within limits and
    // the #1802 solved temperature) let through: those are the verdicts a returned part is held to.
    // Counting the single-pass temperature filter's passes instead stopped the walk on a batch the
    // solved gate then rejected almost whole (46 counted, 43 rejected; 28 counted, 30 of 30 rejected),
    // and the adviser returned 3 or 0 parts where larger cores would have passed. Ferrite parts are
    // kept first and powder parts appended after them, the order the single post-processing of the
    // ferrite-then-powder list had.
    std::vector<std::pair<Mas, double>> results;
    const bool ferriteStoppedEarly = post_process_and_append(ferriteCores, inputs, maximumNumberResults, /*stacksAreDistinctShapes=*/false, /*withAlternativeMaterials=*/true, solvedTemperatureLimit, results);
    const size_t ferriteFirstPass = ferriteCores.size();

    // ABT #1412: when losses, not saturation, size the core (a resonant inductor with no
    // DC bias swings the full flux every cycle), the ranking above favours small, cheap
    // cores and the temperature gate can reject all of them. The answer is the next larger
    // core (the classic area-product iteration, McLyman), which the ranking-based pruning
    // never let through. Walk up the area-product survivors by volume, above the largest
    // core the gate has already seen, a batch at a time, until enough pass. The walk is
    // bounded by the same maximumMagneticsAfterFiltering budget the first pass uses.
    if (temperatureGateActive && largestVolumeAtTemperatureGate > 0 && !ferriteStoppedEarly && results.size() < maximumNumberResults) {
        std::vector<std::pair<Magnetic, double>> largerCores;
        for (const auto& [magnetic, scoring] : magneticsWithScoring) {
            if (magnetic.get_core().get_functional_description().get_type() != CoreType::TOROIDAL &&
                magnetic.get_core().get_effective_volume() > largestVolumeAtTemperatureGate) {
                largerCores.push_back({magnetic, scoring});
            }
        }
        std::stable_sort(largerCores.begin(), largerCores.end(),
                         [](const std::pair<Magnetic, double>& left, const std::pair<Magnetic, double>& right) {
                             return left.first.get_core().get_effective_volume() < right.first.get_core().get_effective_volume();
                         });
        const size_t budget = std::min(largerCores.size(), maximumMagneticsAfterFiltering);
        const size_t batchSize = std::max<size_t>(maximumNumberResults * 5, 50);
        size_t examined = 0;
        while (examined < budget && results.size() < maximumNumberResults) {
            size_t end = std::min(examined + batchSize, budget);
            std::vector<std::pair<Magnetic, double>> batch(largerCores.begin() + examined, largerCores.begin() + end);
            examined = end;
            auto passed = processFerriteCores(batch, false, " (larger cores)");
            ferriteCores.insert(ferriteCores.end(), passed.begin(), passed.end());
            post_process_and_append(passed, inputs, maximumNumberResults, /*stacksAreDistinctShapes=*/false, /*withAlternativeMaterials=*/true, solvedTemperatureLimit, results);
        }
        logEntry("Temperature walk to larger ferrite cores examined " + std::to_string(examined) + " of " +
                 std::to_string(largerCores.size()) + " larger cores (budget " + std::to_string(budget) + "); " +
                 std::to_string(ferriteCores.size()) + " ferrite cores pass the filters (" + std::to_string(ferriteFirstPass) +
                 " before the walk) and " + std::to_string(results.size()) + " pass post-processing" +
                 (results.size() < maximumNumberResults ? " - fewer than requested, budget or catalogue exhausted." : "."),
                 "CoreAdviser", 2);
    }
    // ABT #3066: the first pass and each batch of the walk scored their cores against that batch
    // only (the coolest of 4 first-pass survivors got the whole temperature credit); the gapped
    // parts are ranked together, each filter's score normalised over every core it scored.
    rank_on_common_scale(results, 0, results.size());
    if (ferriteStoppedEarly) {
        return results;  // ABT #4101: the gapped cores complete the request; the powder cores only backfill
    }

    // ========================================================================
    // STEP 4: Process POWDER cores (ungapped toroidal) - if appropriate or if toroidal cores explicitly requested
    // ========================================================================
    // Largest powder core volume that reached the temperature gate (the powder counterpart of
    // largestVolumeAtTemperatureGate).
    double largestPowderVolumeAtTemperatureGate = 0;

    auto processPowderCores = [&](std::vector<std::pair<Magnetic, double>> cores, const std::string& stage) {
        if (cores.empty()) {
            return cores;
        }
        // ABT #3066: the toroids are ranked as one list, after the gapped cores.
        RankingGroupScope rankingGroupScope(_filterScorings, RankingGroup::TOROIDAL_CORES);
        note_pool(cores.size());
        // Add powder materials
        cores = add_powder_materials(&cores, inputs);
        note_stage("powder materials" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::NO_MATERIAL_FOR_OPERATING_POINT, std::nullopt});

        // Filter by energy stored
        cores = filterEnergyStored.filter_magnetics(&cores, inputs, 1, true);
        note_stage("EnergyStored (powder)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::ENERGY_STORED});

        // Filter by dimensions
        cores = filterDimensions.filter_magnetics(&cores, inputs, 1 * userWeight(CoreAdviserFilters::DIMENSIONS), true);
        note_stage("Dimensions (powder)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::DIMENSIONS});

        // Prune to top candidates by accumulated score before the
        // expensive `add_initial_turns_by_inductance` +
        // `filterMagneticInductance` pair. `add_powder_materials` blows
        // the candidate set up by an order of magnitude (one entry per
        // core × powder material — e.g. 400 cores × 10 materials = 4000)
        // and the inductance step takes ~70 ms per candidate. Without
        // this cap the powder path dominates PFC's 5-minute runtime
        // (≈4 min on Inductance alone, profiled). Use the same
        // top-K-by-score policy that the ferrite path already applies
        // before its Losses filter.
        {
            const size_t preInductanceCap = std::max<size_t>(maximumNumberResults * 5, 50);
            if (settings.get_core_adviser_enable_intermediate_pruning() && cores.size() > preInductanceCap) {
                cores.resize(preInductanceCap);
                log_pruned("Inductance (powder)" + stage, cores.size());
            }
        }

        // Calculate turns
        add_initial_turns_by_inductance(&cores, inputs);
        filter_by_window_copper_capacity(&cores, inputs, " (powder)" + stage);

        // Filter by inductance
        cores = filterMagneticInductance.filter_magnetics(&cores, inputs, 0.1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
        note_stage("Inductance (powder)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::MAGNETIZING_INDUCTANCE});

        // Filter by saturation
        cores = filterSaturation.filter_magnetics(&cores, inputs, 1, true);
        note_stage("Saturation (powder)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::SATURATION});

        // Prune to top candidates by accumulated score before the expensive Loss filter.
        {
            const size_t preLossCap = std::max<size_t>(maximumNumberResults * 5, 50);
            if (settings.get_core_adviser_enable_intermediate_pruning() && cores.size() > preLossCap) {
                cores.resize(preLossCap);
                log_pruned("Losses (powder)" + stage, cores.size());
            }
        }

        // Filter by losses
        cores = filterLosses.filter_magnetics(&cores, inputs, 1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
        note_stage("Losses (powder)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::LOSSES});

        if (settings.get_core_adviser_enable_temperature_filter()) {
            for (const auto& [magnetic, scoring] : cores) {
                largestPowderVolumeAtTemperatureGate = std::max(largestPowderVolumeAtTemperatureGate, magnetic.get_core().get_effective_volume());
            }
            MagneticCoreFilterTemperature filterTemperature(
                inputs, _models, resolve_maximum_design_temperature(inputs), get_application());
            filterTemperature.set_scorings(&_scorings);
            filterTemperature.set_filter_configuration(&_filterConfiguration);
            filterTemperature.set_filter_scoring_store(&_filterScorings);  // ABT #3066
            filterTemperature.set_cache_usage(false);
            cores = filterTemperature.filter_magnetics(&cores, inputs, 1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
            note_stage("Temperature (powder)" + stage, cores.size(), EmptyAdviceCause{EmptyAdviceReason::FILTERED_OUT, MagneticFilters::TEMPERATURE});
        }
        return cores;
    };

    if (usingPowderCores || settings.get_use_toroidal_cores()) {
        // Get toroidal cores from original set
        for (const auto& [mag, score] : magneticsWithScoring) {
            if (mag.get_core().get_functional_description().get_type() == CoreType::TOROIDAL) {
                powderCores.push_back({mag, score});
            }
        }
        
        // Prune powder cores
        size_t powderLimit = maximumMagneticsAfterFiltering;
        if (settings.get_core_adviser_enable_intermediate_pruning() && powderCores.size() > powderLimit) {
            powderCores.resize(powderLimit);
        }

        powderCores = processPowderCores(powderCores, "");
    }

    // ========================================================================
    // STEP 5: Combine ferrite and powder results
    // ========================================================================
    // Ferrite parts first (they typically perform better for gapped applications), already
    // post-processed above; the powder parts backfill what the ferrite ones left.
    // ABT #4's proximity-aware re-rank was removed here in ABT #14; the post-gap
    // fringing ceiling (1.3) now prunes the catastrophic gap-fringing cores up
    // front, making the per-advise re-rank winding cost redundant. See the
    // matching note in the standard-cores pipeline above.
    const size_t ferriteResults = results.size();
    const bool powderStoppedEarly = post_process_and_append(powderCores, inputs, maximumNumberResults, /*stacksAreDistinctShapes=*/false, /*withAlternativeMaterials=*/true, solvedTemperatureLimit, results);

    // The ABT #1412 walk to larger cores, for the powder toroids. Their pre-inductance prune keeps the best-scored
    // candidates, which are the small toroids, and the temperature gate can reject all of them (a 100 uH, 600 Vpp,
    // 100 kHz point: the 100 kept, all T 25 mm or smaller, reached 270-620 C against 130 C, while T 60..100 mm
    // mu 60 toroids pass). Walk up the area-product toroids by volume, above the largest one the gate has seen, a
    // batch at a time, through the same filters and gate, until enough pass; bounded by the same budget.
    // The catalogue holds thousands of toroids above the first pass and most of them differ by a few per cent
    // in volume, so a budget spent one core after the next stays within a few millimetres of the cores that
    // already failed (400 of 3381 reached only T 32 mm). When the budget cannot cover them all, each batch
    // starts one fixed volume ratio above the previous one instead (Alf, 2026-10-31: sample the sizes up the
    // range), the ratio chosen so the budget's last batch is the largest cores: the walk spans the whole range
    // with the same number of cores examined.
    if (temperatureGateActive && largestPowderVolumeAtTemperatureGate > 0 && !powderStoppedEarly && results.size() < maximumNumberResults) {
        std::vector<std::pair<Magnetic, double>> largerCores;
        for (const auto& [magnetic, scoring] : magneticsWithScoring) {
            if (magnetic.get_core().get_functional_description().get_type() == CoreType::TOROIDAL &&
                magnetic.get_core().get_effective_volume() > largestPowderVolumeAtTemperatureGate) {
                largerCores.push_back({magnetic, scoring});
            }
        }
        std::stable_sort(largerCores.begin(), largerCores.end(),
                         [](const std::pair<Magnetic, double>& left, const std::pair<Magnetic, double>& right) {
                             return left.first.get_core().get_effective_volume() < right.first.get_core().get_effective_volume();
                         });
        const size_t budget = std::min(largerCores.size(), maximumMagneticsAfterFiltering);
        const size_t batchSize = std::max<size_t>(maximumNumberResults * 5, 50);
        const size_t powderFirstPass = powderCores.size();
        const auto volumeOf = [&](size_t index) { return largerCores[index].first.get_core().get_effective_volume(); };
        const size_t numberBatches = (budget + batchSize - 1) / batchSize;
        // Consecutive batches when the budget covers every larger core; otherwise batch k starts at the first
        // core whose volume reaches smallest x ratio^k, where the last batch's start is the core that leaves
        // exactly one batch of the largest cores.
        const bool sampleTheRange = budget < largerCores.size() && numberBatches > 1;
        double volumeRatio = 1;
        if (sampleTheRange) {
            const double smallestVolume = volumeOf(0);
            const double lastBatchVolume = volumeOf(largerCores.size() - batchSize);
            if (!(smallestVolume > 0)) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR,
                    "Toroid walk to larger powder cores: a candidate has no positive effective volume");
            }
            volumeRatio = std::pow(lastBatchVolume / smallestVolume, 1.0 / static_cast<double>(numberBatches - 1));
        }
        size_t examined = 0;
        size_t nextStart = 0;
        size_t batchIndex = 0;
        while (examined < budget && nextStart < largerCores.size() && results.size() < maximumNumberResults) {
            size_t begin = nextStart;
            if (sampleTheRange) {
                const double floorVolume = volumeOf(0) * std::pow(volumeRatio, static_cast<double>(batchIndex));
                while (begin < largerCores.size() && volumeOf(begin) < floorVolume) {
                    ++begin;
                }
                if (begin >= largerCores.size()) {
                    break;
                }
            }
            const size_t end = std::min({begin + batchSize, begin + (budget - examined), largerCores.size()});
            std::vector<std::pair<Magnetic, double>> batch(largerCores.begin() + begin, largerCores.begin() + end);
            examined += end - begin;
            nextStart = end;
            ++batchIndex;
            auto passed = processPowderCores(batch, " (larger cores)");
            powderCores.insert(powderCores.end(), passed.begin(), passed.end());
            post_process_and_append(passed, inputs, maximumNumberResults, /*stacksAreDistinctShapes=*/false, /*withAlternativeMaterials=*/true, solvedTemperatureLimit, results);
        }
        logEntry("Temperature walk to larger powder cores examined " + std::to_string(examined) + " of " +
                 std::to_string(largerCores.size()) + " larger cores (budget " + std::to_string(budget) + "); " +
                 std::to_string(powderCores.size()) + " powder cores pass the filters (" + std::to_string(powderFirstPass) +
                 " before the walk) and " + std::to_string(results.size()) + " results pass post-processing" +
                 (results.size() < maximumNumberResults ? " - fewer than requested, budget or catalogue exhausted." : "."),
                 "CoreAdviser", 2);
    }
    // ABT #3066: the toroids too, among themselves, after the gapped parts.
    rank_on_common_scale(results, ferriteResults, results.size());
    logEntry("Combined results: " + std::to_string(results.size()) +
             " (ferrite: " + std::to_string(ferriteResults) + " of " + std::to_string(ferriteCores.size()) +
             ", powder: " + std::to_string(results.size() - ferriteResults) + " of " + std::to_string(powderCores.size()) + ")", "CoreAdviser", 2);
    return results;
}

std::vector<std::pair<Mas, double>> CoreAdviser::filter_standard_cores_interference_suppression_application(std::vector<std::pair<Magnetic, double>>* magnetics, Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumMagneticsAfterFiltering, size_t maximumNumberResults){
    inputs = pre_process_inputs(inputs);

    MagneticCoreFilterLosses filterLosses(inputs, _models, get_application());
    MagneticCoreFilterDimensions filterDimensions;
    MagneticCoreFilterMinimumImpedance filterMinimumImpedance;
    MagneticCoreFilterMagneticInductance filterMagneticInductance;
    MagneticCoreFilterCost filterCost(inputs);
    MagneticCoreFilterTurnCount filterTurnCount;


    filterLosses.set_scorings(&_scorings);
    filterLosses.set_filter_configuration(&_filterConfiguration);
    filterLosses.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterLosses.set_cache_usage(false);
    filterDimensions.set_scorings(&_scorings);
    filterDimensions.set_filter_configuration(&_filterConfiguration);
    filterDimensions.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterDimensions.set_cache_usage(false);
    filterMinimumImpedance.set_scorings(&_scorings);
    filterMinimumImpedance.set_filter_configuration(&_filterConfiguration);
    filterMinimumImpedance.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterMinimumImpedance.set_cache_usage(false);
    filterMagneticInductance.set_scorings(&_scorings);
    filterMagneticInductance.set_filter_configuration(&_filterConfiguration);
    filterMagneticInductance.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterMagneticInductance.set_cache_usage(false);
    filterCost.set_scorings(&_scorings);
    filterCost.set_filter_configuration(&_filterConfiguration);
    filterCost.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterCost.set_cache_usage(false);
    filterTurnCount.set_scorings(&_scorings);
    filterTurnCount.set_filter_configuration(&_filterConfiguration);
    filterTurnCount.set_filter_scoring_store(&_filterScorings);  // ABT #3066
    filterTurnCount.set_cache_usage(false);

    std::vector<std::pair<Magnetic, double>> magneticsWithScoring = *magnetics;

    // if (magneticsWithScoring.size() > maximumMagneticsAfterFiltering) {
    //     magneticsWithScoring.resize(maximumMagneticsAfterFiltering); // F10 FIX: resize instead of copy-construct
    // }


    magneticsWithScoring = add_ferrite_materials_by_impedance(&magneticsWithScoring, inputs);

    add_initial_turns_by_inductance(&magneticsWithScoring, inputs);

    // User weights scale the tuned per-stage constants (missing entry = 1.0,
    // reproducing the historical hardcoded behavior).
    auto userWeight = [&weights](CoreAdviserFilters filter) {
        auto it = weights.find(filter);
        return it == weights.end() ? 1.0 : it->second;
    };

    // Same logic as filter_available_cores_suppression_application: use a tiny
    // weight so the impedance filter is a pure gate (no score contribution).
    magneticsWithScoring = filterMinimumImpedance.filter_magnetics(&magneticsWithScoring, inputs, 0.001, true);
    magneticsWithScoring = filterCost.filter_magnetics(&magneticsWithScoring, inputs, 1 * userWeight(CoreAdviserFilters::COST), true);
    magneticsWithScoring = filterDimensions.filter_magnetics(&magneticsWithScoring, inputs, 1 * userWeight(CoreAdviserFilters::DIMENSIONS), true);
    magneticsWithScoring = filterMagneticInductance.filter_magnetics(&magneticsWithScoring, inputs, 1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
    {
        // See filter_available_cores_suppression_application: suppression materials
        // have no power-loss model, so the loss filter can reject every candidate.
        // Losses don't rank suppression designs — pass the pre-loss set through
        // unscored (logged) rather than returning zero results.
        auto beforeLosses = magneticsWithScoring;
        magneticsWithScoring = filterLosses.filter_magnetics(&magneticsWithScoring, inputs, 1 * userWeight(CoreAdviserFilters::EFFICIENCY), true);
        if (magneticsWithScoring.empty() && !beforeLosses.empty()) {
            logEntry("Losses filter could not score any suppression candidate (no power-loss "
                     "model for impedance-characterised materials); passing " +
                         std::to_string(beforeLosses.size()) + " candidates through unscored",
                     "CoreAdviser", 1);
            magneticsWithScoring = std::move(beforeLosses);
        }
    }
    // Manufacturability proxy — see filter_available_cores_suppression_application
    // for rationale. Same internal weight (1.0) here.
    magneticsWithScoring = filterTurnCount.filter_magnetics(&magneticsWithScoring, inputs, 1.0, true);

    if (magneticsWithScoring.size() == 0) {
        return {};
    }

    // ABT #126: post-process before cutting (backfill; see post_process_and_cut)
    return post_process_and_cut(magneticsWithScoring, inputs, maximumNumberResults, /*stacksAreDistinctShapes=*/false, /*withAlternativeMaterials=*/true);
}

} // namespace OpenMagnetics
