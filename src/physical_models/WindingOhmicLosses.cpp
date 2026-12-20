#include "support/NumberFormat.h"
#include "physical_models/WindingOhmicLosses.h"
#include "physical_models/MagneticField.h"
#include "physical_models/Resistivity.h"
#include "processors/Inputs.h"
#include "Constants.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numbers>
#include <streambuf>
#include <vector>
#include "support/Exceptions.h"
#include "support/Settings.h"

namespace OpenMagnetics {

std::vector<std::vector<double>> WindingOhmicLosses::calculate_connection_length_per_winding_per_parallel(Coil coil) {
    // ABT #3574: a section of the coil at some way round has the leads and links of the coil it was taken from.
    if (coil.get_drawn_coil()) {
        return calculate_connection_length_per_winding_per_parallel(*coil.get_drawn_coil());
    }
    auto windings = coil.get_functional_description();
    std::vector<std::vector<double>> connectionLength;
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        connectionLength.push_back(std::vector<double>(coil.get_number_parallels(windingIndex), 0.0));
    }

    // Connections only contribute when real winding geometry is enabled (otherwise ideal mode keeps
    // historical results untouched).
    if (!Settings::GetInstance().get_coil_use_real_winding_geometry()) {
        return connectionLength;
    }

    auto wirePerWinding = coil.get_wires();

    // ABT #978: planar wires are PCBs. Their terminal connections are copper traces drawn by the PCB generator
    // (MPB), which writes each trace length into MAS connections[].length; MKF has no lead-routing model for
    // them and must not invent one. Layer-to-layer vias are not part of this length (their resistance is not
    // modelled here yet).
    bool planar = false;
    for (const auto& wire : wirePerWinding) if (wire.get_type() == WireType::PLANAR) planar = true;
    if (planar) {
        for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
            double provided = 0.0;
            bool any = false;
            const auto connections = windings[windingIndex].get_connections();   // by-value optional: copy, never bind a reference
            if (connections) {
                for (const auto& connection : connections.value()) {
                    if (connection.get_length()) { provided += connection.get_length().value(); any = true; }
                }
            }
            if (!any) {
                throw std::runtime_error(
                    "Planar (PCB) winding '" + windings[windingIndex].get_name() + "' has no connection length: the terminal "
                    "traces are drawn by the PCB generator (MPB), which must annotate connections[].length; MKF has no lead "
                    "model for planar coils");
            }
            // connections[].length is the copper of ONE parallel's path to its terminal (every parallel has its own,
            // identical, connection copper on its layers): each parallel carries the full length, not a share of it.
            for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
                connectionLength[windingIndex][parallelIndex] = provided;
            }
        }
        return connectionLength;
    }

    // Provided terminal-lead lengths from the design requirements apply to the winding as a whole;
    // split evenly across its parallels (each parallel reaches the same terminal).
    std::vector<double> providedTerminalLength(windings.size(), 0.0);
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        if (windings[windingIndex].get_connections()) {
            auto connections = windings[windingIndex].get_connections().value();
            for (const auto& connection : connections) {
                if (connection.get_length()) {
                    providedTerminalLength[windingIndex] += connection.get_length().value();
                }
            }
        }
    }

    // Geometric lead lengths from the reserved-space model, PER PARALLEL: inter-layer crossings
    // (radial climb) and terminal leads (routed out to the window border). Each parallel is its own
    // conductor, so the lengths are accumulated per (winding, parallel).
    std::vector<std::vector<double>> crossingLength;
    std::vector<std::vector<double>> geometricTerminalLength;
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        crossingLength.push_back(std::vector<double>(coil.get_number_parallels(windingIndex), 0.0));
        geometricTerminalLength.push_back(std::vector<double>(coil.get_number_parallels(windingIndex), 0.0));
    }
    // ABT #492 loss-reader audit: every marker carries its centerline copper length EXPLICITLY in
    // routedLength, set by its emitter from its own geometry — nothing is inferred from the
    // rectangle here any more. The old inference was structurally wrong in two ways: an
    // orientation-derived index misread every segment running along the OTHER axis (a U-route
    // vertical stub counted as one wire width instead of its climb), and any shape-based rule
    // (long-axis, per-plane index) misreads a radial climb of a tall RECTANGULAR/FOIL wire whose
    // height exceeds the climb's run. Space-only squeeze markers carry 0 — their copper is the
    // DRAWN segments of the same route. An unset routedLength is an emitter bug (markers are
    // always freshly emitted at runtime) and throws per the no-fallback rule.
    for (const auto& space : coil.get_connection_reserved_spaces()) {
        auto windingIndex = coil.get_winding_index_by_name(space.winding);
        int64_t parallelIndex = space.parallel;
        if (parallelIndex < 0 || parallelIndex >= int64_t(coil.get_number_parallels(windingIndex))) {
            continue;  // a winding-level lead with no parallel; cannot attribute to a branch
        }
        if (!space.routedLength) {
            throw std::runtime_error(
                "Connection marker without routedLength (winding '" + space.winding + "', section '" +
                space.section + "'): every emitter in Coil::get_connection_reserved_spaces must set "
                "the centerline copper length it charges — this is an emitter bug");
        }
        double runLength = space.routedLength.value();
        if (space.isTerminal) {
            geometricTerminalLength[windingIndex][parallelIndex] += runLength;
        }
        else {
            crossingLength[windingIndex][parallelIndex] += runLength;
        }
    }

    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        int64_t numberParallels = int64_t(coil.get_number_parallels(windingIndex));
        for (int64_t parallelIndex = 0; parallelIndex < numberParallels; ++parallelIndex) {
            // The terminal-lead length is taken from the design requirements when provided (shared
            // across the parallels), otherwise from the per-parallel geometric routing to the window
            // border (never both, to avoid double counting).
            double terminalLength = providedTerminalLength[windingIndex] > 0
                ? providedTerminalLength[windingIndex] / double(numberParallels)
                : geometricTerminalLength[windingIndex][parallelIndex];
            connectionLength[windingIndex][parallelIndex] = crossingLength[windingIndex][parallelIndex] + terminalLength;
        }
    }

    return connectionLength;
}

const std::vector<std::vector<double>>& WindingOhmicLosses::resolve_connection_length(const Coil& coil, std::optional<std::vector<std::vector<double>>>& connectionLength) {
    if (!connectionLength) {
        connectionLength = calculate_connection_length_per_winding_per_parallel(coil);
    }
    return connectionLength.value();
}

std::vector<std::vector<double>> WindingOhmicLosses::calculate_connection_resistance_per_winding_per_parallel(Coil coil, double temperature,
    std::optional<std::vector<std::vector<double>>>* connectionLengthOfCoil) {
    // DC resistance of the connection copper. The AC (skin) increment of the same lengths is added
    // by WindingSkinEffectLosses::calculate_skin_effect_losses from the SAME length source, so the
    // DC and AC stages can never disagree about what copper exists.
    std::optional<std::vector<std::vector<double>>> ownConnectionLength;
    const auto& connectionLength = resolve_connection_length(coil, connectionLengthOfCoil ? *connectionLengthOfCoil : ownConnectionLength);
    auto wirePerWinding = coil.get_wires();
    std::vector<std::vector<double>> connectionResistance;
    for (size_t windingIndex = 0; windingIndex < connectionLength.size(); ++windingIndex) {
        connectionResistance.push_back(std::vector<double>(connectionLength[windingIndex].size(), 0.0));
        bool anyLength = false;
        for (double length : connectionLength[windingIndex]) {
            if (length > 0) {
                anyLength = true;
            }
        }
        if (!anyLength) {
            continue;
        }
        double resistancePerMeter = calculate_dc_resistance_per_meter(wirePerWinding[windingIndex], temperature);
        for (size_t parallelIndex = 0; parallelIndex < connectionLength[windingIndex].size(); ++parallelIndex) {
            connectionResistance[windingIndex][parallelIndex] =
                resistancePerMeter * connectionLength[windingIndex][parallelIndex];
        }
    }

    return connectionResistance;
}

double WindingOhmicLosses::calculate_dc_resistance(Turn turn, const Wire& wire, double temperature, bool toroidal) {
    return calculate_dc_resistance(calculate_turn_conductor_length(turn, wire, toroidal), wire, temperature);
}

double WindingOhmicLosses::calculate_band_length(double turnLength, double lowerOffset, double upperOffset) {
    if (std::isnan(turnLength) || std::isnan(lowerOffset) || std::isnan(upperOffset)) {
        throw NaNResultException("NaN found in a band of a turn's conductor");
    }
    if (upperOffset < lowerOffset) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "A band of a turn's conductor runs from offset " + std::to_string(lowerOffset) +
                                    " m to " + std::to_string(upperOffset) + " m");
    }
    if (turnLength == 0) {
        return 0;
    }
    const double innerLength = turnLength + 2 * std::numbers::pi * lowerOffset;
    if (!(innerLength > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "A turn " + std::to_string(turnLength) + " m long cannot carry a conductor reaching " +
                                    std::to_string(-lowerOffset) + " m inwards of its centre line: that loop would be " +
                                    std::to_string(innerLength) + " m long");
    }
    const double growth = 2 * std::numbers::pi * (upperOffset - lowerOffset) / innerLength;
    if (growth == 0) {
        return innerLength;
    }
    return 2 * std::numbers::pi * (upperOffset - lowerOffset) / std::log1p(growth);
}

double WindingOhmicLosses::calculate_turn_conductor_length(const Turn& turn, const Wire& wire, bool toroidal) {
    const double turnLength = turn.get_length();
    if (std::isnan(turnLength)) {
        throw NaNResultException("NaN found in wireLength value");
    }
    if (turnLength == 0) {
        return 0;
    }
    switch (wire.get_type()) {
        case WireType::ROUND: {
            if (!wire.get_conducting_diameter()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "Round wire of turn " + turn.get_name() + " has no conducting diameter");
            }
            const double perimeterOfWire = std::numbers::pi * resolve_dimensional_values(wire.get_conducting_diameter().value());
            if (!(turnLength > perimeterOfWire)) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Turn " + turn.get_name() + " is " + std::to_string(turnLength) +
                                            " m long, not longer than its wire's own circumference " + std::to_string(perimeterOfWire) + " m");
            }
            return (turnLength + std::sqrt(turnLength * turnLength - perimeterOfWire * perimeterOfWire)) / 2;
        }
        case WireType::RECTANGULAR:
        case WireType::FOIL:
        case WireType::PLANAR: {
            if (toroidal) {
                return turnLength;
            }
            if (!wire.get_conducting_width() || !wire.get_conducting_height()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "The wire of turn " + turn.get_name() + " has no conducting width or height");
            }
            double extentAlongX = resolve_dimensional_values(wire.get_conducting_width().value());
            const double quarterTurns = turn.get_rotation().value_or(0.0) / 90.0;
            if (std::abs(quarterTurns - std::round(quarterTurns)) > 1e-9) {
                throw NotImplementedException("Turn " + turn.get_name() + " is rotated " + std::to_string(turn.get_rotation().value()) +
                                              " degrees; the conductor length of a flat conductor is taken for axis-aligned ones only");
            }
            if (static_cast<int64_t>(std::llround(quarterTurns)) % 2 != 0) {
                extentAlongX = resolve_dimensional_values(wire.get_conducting_height().value());
            }
            return calculate_band_length(turnLength, -extentAlongX / 2, extentAlongX / 2);
        }
        default:
            return turnLength;
    }
}

double WindingOhmicLosses::calculate_dc_resistance(double wireLength, const Wire& wire, double temperature) {
    if (std::isnan(wireLength)) {
        throw NaNResultException("NaN found in wireLength value");
    }

    return calculate_dc_resistance_per_meter(wire, temperature) * wireLength;
}

double WindingOhmicLosses::calculate_dc_resistance_per_meter(Wire wire, double temperature) {

    WireMaterial wireMaterial = wire.resolve_material();

    auto resistivityModel = ResistivityModel::factory(ResistivityModels::WIRE_MATERIAL);
    auto resistivity = (*resistivityModel).get_resistivity(wireMaterial, temperature);

    double wireConductingArea = wire.calculate_conducting_area();

    double dcResistancePerMeter = resistivity / wireConductingArea;

    if (std::isnan(dcResistancePerMeter)) {
        throw NaNResultException("NaN found in dcResistancePerMeter value");
    }
    if (dcResistancePerMeter <= 0) {
        throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT, "dcResistancePerMeter must be positive");
    }
    return dcResistancePerMeter;
};

double WindingOhmicLosses::calculate_effective_resistance_per_meter(Wire wire, double frequency, double temperature) {
    WireMaterial wireMaterial = wire.resolve_material();

    auto resistivityModel = ResistivityModel::factory(ResistivityModels::WIRE_MATERIAL);
    auto resistivity = (*resistivityModel).get_resistivity(wireMaterial, temperature);

    double wireEffectiveConductingArea = wire.calculate_effective_conducting_area(frequency, temperature);

    // Check for invalid conducting area that would cause division issues
    if (std::isnan(wireEffectiveConductingArea) || std::isinf(wireEffectiveConductingArea) || wireEffectiveConductingArea <= 0) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, 
            "Invalid wire effective conducting area: " + std::to_string(wireEffectiveConductingArea));
    }

    double dcResistancePerMeter = resistivity / wireEffectiveConductingArea;
    return dcResistancePerMeter;
};

namespace {

// ABT #1615: a turn's parallel index addresses a per-parallel array sized from
// functionalDescription; a turnsDescription that names a parallel the winding does not
// have (a stale or hand-edited wind) wrote past it. Refuse it, naming the turn.
size_t checked_parallel_index(Coil& coil, const Turn& turn, size_t windingIndex) {
    auto parallelIndex = static_cast<size_t>(turn.get_parallel());
    if (parallelIndex >= coil.get_number_parallels(windingIndex)) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "Turn '" + turn.get_name() + "' belongs to parallel " + std::to_string(parallelIndex) + " of winding '" +
            coil.get_functional_description()[windingIndex].get_name() + "', which declares only " +
            std::to_string(coil.get_number_parallels(windingIndex)) + " parallels. The coil must be re-wound.");
    }
    return parallelIndex;
}

// ABT #246: a parallel branch whose series resistance is zero (or non-finite) has no
// turns of that parallel in turnsDescription — an inconsistent coil, e.g. a stale or
// corrupted wind. The parallel-combination arithmetic then runs 1/0 -> infinite
// conductance -> zero parallel resistance -> 0/0 branch current = NaN, and that NaN
// propagates into the winding-losses TOTAL, which nlohmann serialises as JSON null.
// The emitted MAS then fails MAS's own schema (outputs.windingLosses.windingLosses is
// a required number). Fail loudly, naming the branch, instead of emitting the NaN.
std::map<std::pair<size_t, size_t>, size_t> count_turns_per_winding_per_parallel(Coil& coil, const std::vector<Turn>& turns) {
    std::map<std::pair<size_t, size_t>, size_t> counts;
    for (auto& turn : turns) {
        counts[{coil.get_winding_index_by_name(turn.get_winding()), turn.get_parallel()}]++;
    }
    return counts;
}

void check_parallel_branch(Coil& coil,
                           size_t windingIndex,
                           size_t parallelIndex,
                           double seriesResistance,
                           const std::map<std::pair<size_t, size_t>, size_t>& turnCounts) {
    if (std::isfinite(seriesResistance) && seriesResistance > 0) {
        return;
    }
    auto found = turnCounts.find({windingIndex, parallelIndex});
    size_t turnsThisParallel = found == turnCounts.end() ? 0 : found->second;
    throw CoilException(ErrorCode::COIL_WINDING_ERROR,
        (coil.get_number_parallels(windingIndex) > 1 ? "Parallel " + std::to_string(parallelIndex + 1) + " of winding '"
                                                       : std::string("Winding '")) +
        coil.get_functional_description()[windingIndex].get_name() + "' has " +
        (turnsThisParallel == 0 ? std::string("no wound turns") : std::to_string(turnsThisParallel) + " wound turns") +
        " and a series resistance of " + format_quantity(seriesResistance, "Ohm") + ", while the winding is declared with " +
        std::to_string(coil.get_number_turns(windingIndex)) + " turns over " + std::to_string(coil.get_number_parallels(windingIndex)) +
        (coil.get_number_parallels(windingIndex) == 1 ? " parallel" : " parallels") + ", so its losses cannot be calculated. "
        "Wind the coil again.");
}

}  // namespace

std::vector<double> WindingOhmicLosses::calculate_dc_resistance_per_winding(Coil coil, double temperature) {
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Missing turns description");
    }
    auto turns = coil.get_turns_description().value();
    std::vector<std::vector<double>> seriesResistancePerWindingPerParallel;
    auto wirePerWinding = coil.get_wires();
    const bool toroidal = coil.resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        seriesResistancePerWindingPerParallel.push_back(std::vector<double>(coil.get_number_parallels(windingIndex), 0));
    }

    std::vector<double> dcResistancePerWinding;
    for (auto& turn : turns) {
        auto windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        auto parallelIndex = checked_parallel_index(coil, turn, windingIndex);

        double turnResistance = calculate_dc_resistance(turn, wirePerWinding[windingIndex], temperature, toroidal);
        seriesResistancePerWindingPerParallel[windingIndex][parallelIndex] += turnResistance;
    }

    // Terminal/connection leads add series resistance to each parallel branch (zero in ideal mode):
    // a parallel's leads are in series with its turns, then the branches combine in parallel.
    auto connectionResistancePerWindingPerParallel = calculate_connection_resistance_per_winding_per_parallel(coil, temperature);
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
            seriesResistancePerWindingPerParallel[windingIndex][parallelIndex] += connectionResistancePerWindingPerParallel[windingIndex][parallelIndex];
        }
    }

    auto turnCounts = count_turns_per_winding_per_parallel(coil, turns);
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        double conductance = 0;
        for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
            check_parallel_branch(coil, windingIndex, parallelIndex,
                                  seriesResistancePerWindingPerParallel[windingIndex][parallelIndex], turnCounts);
            conductance += 1. / seriesResistancePerWindingPerParallel[windingIndex][parallelIndex];
        }
        double parallelResistance = 1. / conductance;
        dcResistancePerWinding.push_back(parallelResistance);
    }

    return dcResistancePerWinding;
}

WindingLossesOutput WindingOhmicLosses::calculate_ohmic_losses(Coil coil, OperatingPoint operatingPoint, double temperature,
    std::optional<std::vector<std::vector<double>>>* connectionLength) {
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Missing turns description");
    }
    auto turns = coil.get_turns_description().value();
    std::vector<std::vector<double>> seriesResistancePerWindingPerParallel;
    std::vector<std::vector<double>> dcCurrentPerWindingPerParallel;
    std::vector<double> dcCurrentPerWinding;
    auto wirePerWinding = coil.get_wires();
    const bool toroidal = coil.resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;
    
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        seriesResistancePerWindingPerParallel.push_back(std::vector<double>(coil.get_number_parallels(windingIndex), 0));
        dcCurrentPerWindingPerParallel.push_back(std::vector<double>(coil.get_number_parallels(windingIndex), 0));
        
        if (windingIndex >= operatingPoint.get_excitations_per_winding().size()) {
            dcCurrentPerWinding.push_back(0);
            continue;
        }
        
        auto& exc = operatingPoint.get_excitations_per_winding()[windingIndex];
        if (!exc.get_current()) {
            // No current specified for this winding: genuinely zero current.
            dcCurrentPerWinding.push_back(0);
            continue;
        }
        auto current = exc.get_current().value();
        double currentRms;
        if (current.get_processed() && current.get_processed()->get_rms()) {
            currentRms = current.get_processed()->get_rms().value();
        }
        else if (current.get_waveform() && !current.get_waveform()->get_data().empty()) {
            // A missing RMS is derivable from the caller's own waveform
            // (ABT #598: it used to be silently read as 0 A, returning
            // windingLosses=0.0 labelled "Ohm").
            auto waveform = current.get_waveform().value();
            if (!Inputs::is_waveform_sampled(waveform)) {
                waveform = Inputs::calculate_sampled_waveform(waveform, exc.get_frequency());
            }
            // includeAdvancedData=true: the RMS is only computed on that path.
            auto processed = Inputs::calculate_processed_data(waveform, exc.get_frequency(), true);
            if (!processed.get_rms()) {
                throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                    "Could not derive RMS from the waveform of winding " + std::to_string(windingIndex));
            }
            currentRms = processed.get_rms().value();
        }
        else {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                "Current for winding " + std::to_string(windingIndex) +
                " has neither a processed RMS nor a waveform to derive it from");
        }
        dcCurrentPerWinding.push_back(currentRms);
    }

    std::vector<double> dcResistancePerTurn;
    dcResistancePerTurn.reserve(turns.size());
    std::vector<double> dcResistancePerWinding;
    // calculate_dc_resistance per turn: the resistance per meter of a winding's wire at this temperature is the same
    // for all its turns, so it is computed at the winding's first turn (after that turn's length check, as before).
    std::vector<std::optional<double>> dcResistancePerMeterPerWinding(wirePerWinding.size());
    for (auto& turn : turns) {
        auto windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        auto parallelIndex = checked_parallel_index(coil, turn, windingIndex);

        double wireLength = calculate_turn_conductor_length(turn, wirePerWinding[windingIndex], toroidal);
        if (!dcResistancePerMeterPerWinding[windingIndex]) {
            dcResistancePerMeterPerWinding[windingIndex] = calculate_dc_resistance_per_meter(wirePerWinding[windingIndex], temperature);
        }
        double turnResistance = dcResistancePerMeterPerWinding[windingIndex].value() * wireLength;
        dcResistancePerTurn.push_back(turnResistance);
        seriesResistancePerWindingPerParallel[windingIndex][parallelIndex] += turnResistance;
    }

    // Terminal/connection leads add series resistance to each parallel branch (zero in ideal mode):
    // each parallel's leads are in series with its own turns, then the branches combine in parallel.
    auto connectionResistancePerWindingPerParallel = calculate_connection_resistance_per_winding_per_parallel(coil, temperature, connectionLength);
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
            seriesResistancePerWindingPerParallel[windingIndex][parallelIndex] += connectionResistancePerWindingPerParallel[windingIndex][parallelIndex];
        }
    }

    auto turnCounts = count_turns_per_winding_per_parallel(coil, turns);
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        double conductance = 0;
        for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
            check_parallel_branch(coil, windingIndex, parallelIndex,
                                  seriesResistancePerWindingPerParallel[windingIndex][parallelIndex], turnCounts);
            conductance += 1. / seriesResistancePerWindingPerParallel[windingIndex][parallelIndex];
        }
        double parallelResistance = 1. / conductance;
        for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
            dcCurrentPerWindingPerParallel[windingIndex][parallelIndex] = dcCurrentPerWinding[windingIndex] * parallelResistance / seriesResistancePerWindingPerParallel[windingIndex][parallelIndex];
        }
        dcResistancePerWinding.push_back(parallelResistance);
    }
    std::vector<WindingLossesPerElement> windingLossesPerTurn;
    windingLossesPerTurn.reserve(turns.size());
    std::vector<double> currentDividerPerTurn;
    currentDividerPerTurn.reserve(turns.size());
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        const Turn& turn = turns[turnIndex];
        auto windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        auto parallelIndex = checked_parallel_index(coil, turn, windingIndex);

        // A parallel's share of its winding's current is its conductance share, also when the winding carries no current
        // (ABT #1314: a field mesh of that winding at 1 A, for the circulating current of a parallel split, needs it).
        auto currentDividerThisTurn = dcCurrentPerWinding[windingIndex] == 0 ?
            dcResistancePerWinding[windingIndex] / seriesResistancePerWindingPerParallel[windingIndex][parallelIndex] :
            dcCurrentPerWindingPerParallel[windingIndex][parallelIndex] / dcCurrentPerWinding[windingIndex];

        double windingOhmicLossesInTurn = pow(dcCurrentPerWindingPerParallel[windingIndex][parallelIndex], 2) * dcResistancePerTurn[turnIndex];
        OhmicLosses ohmicLosses;
        WindingLossesPerElement windingLossesThisTurn;
        ohmicLosses.set_losses(windingOhmicLossesInTurn);
        ohmicLosses.set_method_used("Ohm");
        ohmicLosses.set_origin(ResultOrigin::SIMULATION);
        windingLossesThisTurn.set_ohmic_losses(ohmicLosses);
        windingLossesThisTurn.set_name(turn.get_name());
        windingLossesPerTurn.push_back(windingLossesThisTurn);

        if (std::isnan(currentDividerThisTurn)) {
            throw NaNResultException("NaN found in currentDividerThisTurn value");
        }
        currentDividerPerTurn.push_back(currentDividerThisTurn);
    }

    double windingOhmicLossesTotal = 0;

    std::vector<WindingLossesPerElement> windingLossesPerWinding;
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        double windingOhmicLossesInWinding = 0;

        for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
            // seriesResistance already includes this parallel's connection-lead resistance.
            windingOhmicLossesInWinding += seriesResistancePerWindingPerParallel[windingIndex][parallelIndex] * pow(dcCurrentPerWindingPerParallel[windingIndex][parallelIndex], 2);
        }

        OhmicLosses ohmicLosses;
        WindingLossesPerElement windingLossesThisWinding;
        ohmicLosses.set_losses(windingOhmicLossesInWinding);
        ohmicLosses.set_method_used("Ohm");
        ohmicLosses.set_origin(ResultOrigin::SIMULATION);
        windingLossesThisWinding.set_ohmic_losses(ohmicLosses);
        windingLossesThisWinding.set_name(coil.get_functional_description()[windingIndex].get_name());
        windingLossesPerWinding.push_back(windingLossesThisWinding);
        windingOhmicLossesTotal += windingOhmicLossesInWinding;
    }

    WindingLossesOutput result;
    result.set_winding_losses_per_winding(windingLossesPerWinding);
    result.set_winding_losses_per_turn(windingLossesPerTurn);
    result.set_winding_losses(windingOhmicLossesTotal);
    result.set_temperature(temperature);
    result.set_temperature(temperature);
    result.set_origin(ResultOrigin::SIMULATION);
    result.set_dc_resistance_per_turn(dcResistancePerTurn);
    result.set_dc_resistance_per_winding(dcResistancePerWinding);
    result.set_current_per_winding(operatingPoint);
    result.set_current_divider_per_turn(currentDividerPerTurn);

    return result;
}

WindingLossesOutput WindingOhmicLosses::apply_parallel_current_split(Coil coil, WindingLossesOutput windingLossesOutput, const ParallelCurrentSplit& parallelCurrentSplit, double temperature,
    std::optional<std::vector<std::vector<double>>>* connectionLength) {
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Parallel current split losses: the coil has no turns description");
    }
    const auto turns = coil.get_turns_description().value();
    if (!windingLossesOutput.get_winding_losses_per_turn() || !windingLossesOutput.get_winding_losses_per_winding() ||
        !windingLossesOutput.get_dc_resistance_per_turn() || !windingLossesOutput.get_current_divider_per_turn()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split losses: the split needs the losses per turn and per winding, "
                                    "the DC resistance per turn and the current divider per turn");
    }
    auto windingLossesPerTurn = windingLossesOutput.get_winding_losses_per_turn().value();
    auto windingLossesPerWinding = windingLossesOutput.get_winding_losses_per_winding().value();
    const auto dcResistancePerTurn = windingLossesOutput.get_dc_resistance_per_turn().value();
    const auto currentDividerPerTurn = windingLossesOutput.get_current_divider_per_turn().value();
    if (windingLossesPerTurn.size() != turns.size() || dcResistancePerTurn.size() != turns.size() || currentDividerPerTurn.size() != turns.size() ||
        parallelCurrentSplit.strandPerTurn.size() != turns.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split losses: the losses, resistances, dividers or split do not cover every turn");
    }
    const size_t numberWindings = coil.get_functional_description().size();
    const size_t numberFrequencies = parallelCurrentSplit.frequencies.size();
    auto connectionResistance = calculate_connection_resistance_per_winding_per_parallel(coil, temperature, connectionLength);

    // Excess over the DC split of the mean square current of each turn's strand, per solved harmonic:
    // (|I_strand,h|^2 - (divider |I_winding,h|)^2) / 2 (peak phasors).
    std::vector<std::vector<double>> excessMeanSquarePerTurnPerFrequency(turns.size(), std::vector<double>(numberFrequencies, 0.0));
    std::vector<size_t> windingPerTurn(turns.size());
    std::map<std::pair<size_t, int64_t>, size_t> turnPerParallel;
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        size_t windingIndex = coil.get_winding_index_by_name(turns[turnIndex].get_winding());
        windingPerTurn[turnIndex] = windingIndex;
        turnPerParallel[{windingIndex, turns[turnIndex].get_parallel()}] = turnIndex;
        if (coil.get_number_parallels(windingIndex) == 1) {
            continue;
        }
        for (size_t splitIndex = 0; splitIndex < numberFrequencies; ++splitIndex) {
            const double strandAmplitude = std::abs(parallelCurrentSplit.currentPerTurnPerFrequency[splitIndex].at(turnIndex));
            const double dcSplitAmplitude = currentDividerPerTurn[turnIndex] * std::abs(parallelCurrentSplit.currentPerWindingPerFrequency[splitIndex].at(windingIndex));
            excessMeanSquarePerTurnPerFrequency[turnIndex][splitIndex] = (strandAmplitude * strandAmplitude - dcSplitAmplitude * dcSplitAmplitude) / 2;
        }
    }

    // Adds `lossPerFrequency` (indexed as the split's frequencies) to the AC element's entry for that harmonic: the entry at
    // any frequency the windings' lists give it. An element's list follows its winding's harmonics, which the operating
    // point's pruning can leave out of frequency order, so the entry is searched, not bisected.
    // ParallelCurrentSplit::find_frequency_index of a harmonic frequency, searched once per distinct frequency value:
    // every turn of a winding lists the same harmonics.
    std::map<double, std::optional<size_t>> splitIndexPerFrequency;
    auto split_index_of = [&](double frequency) {
        auto found = splitIndexPerFrequency.find(frequency);
        if (found == splitIndexPerFrequency.end()) {
            found = splitIndexPerFrequency.emplace(frequency, parallelCurrentSplit.find_frequency_index(frequency)).first;
        }
        return found->second;
    };
    auto add_to_harmonics = [&](LossElementPerHarmonic& element, const std::vector<double>& lossPerFrequency, const std::string& owner) {
        auto& harmonicFrequencies = element.get_mutable_harmonic_frequencies();
        auto& lossesPerHarmonic = element.get_mutable_losses_per_harmonic();
        if (harmonicFrequencies.size() != lossesPerHarmonic.size()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split losses: the AC losses of " + owner + " list " +
                                        std::to_string(harmonicFrequencies.size()) + " frequencies for " + std::to_string(lossesPerHarmonic.size()) + " losses");
        }
        // Every solved harmonic gets its entry, whatever this strand's share of it: the turns of a winding are combined
        // into layers, sections and windings entry by entry, so they must all list the same harmonics. Entering only the
        // harmonics a strand had a non-zero excess at left the turns of one winding with lists of different lengths
        // (34 and 41 on a flyback candidate of the coil adviser), which the combination wrote past the end of (ABT #1759).
        // The split index of each listed harmonic (none for a frequency that is not positive), looked up once per
        // element and kept in step with the insertions below: the search for each split index then compares
        // indices instead of searching the split's frequencies again for every harmonic.
        std::vector<std::optional<size_t>> splitIndexPerHarmonic(harmonicFrequencies.size());
        for (size_t harmonicIndex = 0; harmonicIndex < harmonicFrequencies.size(); ++harmonicIndex) {
            if (harmonicFrequencies[harmonicIndex] > 0) {
                splitIndexPerHarmonic[harmonicIndex] = split_index_of(harmonicFrequencies[harmonicIndex]);
            }
        }
        for (size_t splitIndex = 0; splitIndex < numberFrequencies; ++splitIndex) {
            std::optional<size_t> position;
            for (size_t harmonicIndex = 0; harmonicIndex < harmonicFrequencies.size() && !position; ++harmonicIndex) {
                if (splitIndexPerHarmonic[harmonicIndex] == splitIndex) {
                    position = harmonicIndex;
                }
            }
            if (!position) {
                // A harmonic its own winding does not carry can still circulate between the parallels (driven by another winding).
                const double frequency = parallelCurrentSplit.frequencies[splitIndex];
                auto after = std::find_if(harmonicFrequencies.begin(), harmonicFrequencies.end(), [&](double listed) { return listed > frequency; });
                position = static_cast<size_t>(after - harmonicFrequencies.begin());
                harmonicFrequencies.insert(after, frequency);
                lossesPerHarmonic.insert(lossesPerHarmonic.begin() + static_cast<std::ptrdiff_t>(position.value()), 0.0);
                splitIndexPerHarmonic.insert(splitIndexPerHarmonic.begin() + static_cast<std::ptrdiff_t>(position.value()),
                                             frequency > 0 ? split_index_of(frequency) : std::optional<size_t>());
            }
            lossesPerHarmonic.at(position.value()) += lossPerFrequency[splitIndex];
        }
    };

    double excessLossTotal = 0;
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        if (coil.get_number_parallels(windingPerTurn[turnIndex]) == 1) {
            continue;
        }
        auto skinEffectLosses = windingLossesPerTurn[turnIndex].get_skin_effect_losses();
        if (!skinEffectLosses) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split losses: turn " + std::to_string(turnIndex) + " has no skin effect losses to charge the split to");
        }
        std::vector<double> excessLossPerFrequency(numberFrequencies);
        for (size_t splitIndex = 0; splitIndex < numberFrequencies; ++splitIndex) {
            excessLossPerFrequency[splitIndex] = dcResistancePerTurn[turnIndex] * excessMeanSquarePerTurnPerFrequency[turnIndex][splitIndex];
            excessLossTotal += excessLossPerFrequency[splitIndex];
        }
        add_to_harmonics(skinEffectLosses.value(), excessLossPerFrequency, "turn " + std::to_string(turnIndex));
        windingLossesPerTurn[turnIndex].set_skin_effect_losses(skinEffectLosses);
    }
    // The connection leads of a parallel are in series with its strand; their AC losses live on the per-winding element.
    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
        if (coil.get_number_parallels(windingIndex) == 1) {
            continue;
        }
        std::vector<double> excessLossPerFrequency(numberFrequencies, 0.0);
        bool anyConnection = false;
        for (const auto& [key, turnIndex] : turnPerParallel) {
            if (key.first != windingIndex) {
                continue;
            }
            const double resistance = connectionResistance.at(key.first).at(static_cast<size_t>(key.second));
            if (resistance == 0) {
                continue;
            }
            anyConnection = true;
            for (size_t splitIndex = 0; splitIndex < numberFrequencies; ++splitIndex) {
                excessLossPerFrequency[splitIndex] += resistance * excessMeanSquarePerTurnPerFrequency[turnIndex][splitIndex];
            }
        }
        if (!anyConnection) {
            continue;
        }
        auto skinEffectLosses = windingLossesPerWinding.at(windingIndex).get_skin_effect_losses();
        if (!skinEffectLosses) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split losses: winding " + std::to_string(windingIndex) +
                                        " has connection resistance but no connection skin effect losses to charge the split to");
        }
        add_to_harmonics(skinEffectLosses.value(), excessLossPerFrequency, "winding " + std::to_string(windingIndex) + " connections");
        windingLossesPerWinding.at(windingIndex).set_skin_effect_losses(skinEffectLosses);
        for (double loss : excessLossPerFrequency) {
            excessLossTotal += loss;
        }
    }
    windingLossesOutput.set_winding_losses_per_turn(windingLossesPerTurn);
    windingLossesOutput.set_winding_losses_per_winding(windingLossesPerWinding);
    windingLossesOutput.set_winding_losses(windingLossesOutput.get_winding_losses() + excessLossTotal);
    return windingLossesOutput;
}

double WindingOhmicLosses::calculate_ohmic_losses_per_meter(Wire wire, SignalDescriptor current, double temperature) {

    double dcResistancePerMeter = calculate_dc_resistance_per_meter(wire, temperature);
    if (!current.get_processed()) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current is not processed");
    }
    if (!current.get_processed()->get_rms()) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current processed is missing field RMS");
    }
    auto currentRms = current.get_processed()->get_rms().value();

    double windingOhmicLossesPerMeter = pow(currentRms, 2) * dcResistancePerMeter;

    return windingOhmicLossesPerMeter;
};
} // namespace OpenMagnetics
