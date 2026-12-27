#include "advisers/MagneticFilter.h"
#include "advisers/WireAdviser.h"
#include "constructive_models/Wire.h"
#include "constructive_models/Coil.h"
#include "physical_models/WindingLosses.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include <list>
#include <bit>
#include <memory>
#include <unordered_map>
#include <set>
#include <numeric>
#include <sstream>
#include <iomanip>
#include <magic_enum.hpp>
#include "support/Exceptions.h"
#include "support/Logger.h"


namespace OpenMagnetics {

namespace {
    struct WireAdviceMemoEntry {
        std::vector<std::pair<Winding, double>> advisedWires;
        double maximumOuterAreaProportion;
        size_t realWindingPackingRefusals;
        std::string firstRealWindingPackingRefusal;
    };
    struct WireAdviceMemo {
        // Every catalogue registered while the memo lived, serialized; a catalogue is known by its index here.
        std::vector<std::string> catalogues;
        const std::vector<Wire>* registeredWires = nullptr;
        size_t registeredCatalogue = 0;
        std::unordered_map<std::string, WireAdviceMemoEntry> entries;
        std::unordered_map<std::string, std::pair<bool, std::string>> realWindingPackingVerdicts;
    };
    thread_local std::unique_ptr<WireAdviceMemo> activeWireAdviceMemo;

    std::string exact_double_key(double value) {
        return std::to_string(std::bit_cast<uint64_t>(value));
    }
}

std::unordered_map<std::string, std::pair<bool, std::string>>* real_winding_packing_verdicts() {
    return activeWireAdviceMemo ? &activeWireAdviceMemo->realWindingPackingVerdicts : nullptr;
}

WireAdviceMemoScope::WireAdviceMemoScope() {
    if (!activeWireAdviceMemo) {
        activeWireAdviceMemo = std::make_unique<WireAdviceMemo>();
        _owner = true;
    }
}

WireAdviceMemoScope::WireAdviceMemoScope(const std::vector<Wire>* wires) {
    // Only a memo some caller keeps alive is given the catalogue: alone, one advise has no repeats worth serializing it.
    if (!activeWireAdviceMemo || activeWireAdviceMemo->registeredWires == wires) {
        return;
    }
    // The catalogue as the advice reads it: each wire serialized, and its outer dimensions, which for a litz bundle
    // can come from a wound footprint that is not serialized.
    std::string catalogue;
    for (const auto& wire : *wires) {
        json wireJson;
        to_json(wireJson, wire);
        catalogue += wireJson.dump();
        catalogue += "|" + exact_double_key(wire.get_maximum_outer_width()) + "|" + exact_double_key(wire.get_maximum_outer_height()) + "\n";
    }
    auto& memo = *activeWireAdviceMemo;
    auto known = std::find(memo.catalogues.begin(), memo.catalogues.end(), catalogue);
    size_t catalogueIndex = static_cast<size_t>(known - memo.catalogues.begin());
    if (known == memo.catalogues.end()) {
        memo.catalogues.push_back(std::move(catalogue));
    }
    _registers = true;
    _previousWires = memo.registeredWires;
    _previousCatalogue = memo.registeredCatalogue;
    memo.registeredWires = wires;
    memo.registeredCatalogue = catalogueIndex;
}

WireAdviceMemoScope::~WireAdviceMemoScope() {
    if (_registers) {
        activeWireAdviceMemo->registeredWires = _previousWires;
        activeWireAdviceMemo->registeredCatalogue = _previousCatalogue;
    }
    if (_owner) {
        activeWireAdviceMemo.reset();
    }
}
// ABT #1496: the lead conductor a winding end is given as a connection: START and FINISH, every
// parallel, leaving radially. An end the user already stated (a lead conductor or an exit, for any
// parallel) is the user's and is left as it is.
static void write_lead_conductor(Winding& winding, const Wire& leadConductor) {
    std::vector<ConnectionElement> connections;
    if (winding.get_connections()) {
        connections = winding.get_connections().value();
    }
    for (End end : {End::START, End::FINISH}) {
        bool stated = false;
        for (const auto& connection : connections) {
            // A junction end is spliced inside the part and has no lead: none is written for it.
            if (connection.get_end() && connection.get_end().value() == end &&
                (connection.get_lead_conductor() || connection.get_exit() || is_junction_connection(connection))) {
                stated = true;
                break;
            }
        }
        if (stated) {
            continue;
        }
        bool written = false;
        for (auto& connection : connections) {
            if (connection.get_end() && connection.get_end().value() == end && !connection.get_parallel()) {
                connection.set_lead_conductor(MAS::WireDataOrNameUnion(MAS::Wire(leadConductor)));
                connection.set_exit(LeadExit::RADIAL);
                written = true;
                break;
            }
        }
        if (!written) {
            ConnectionElement connection;
            connection.set_end(end);
            connection.set_lead_conductor(MAS::WireDataOrNameUnion(MAS::Wire(leadConductor)));
            connection.set_exit(LeadExit::RADIAL);
            connections.push_back(connection);
        }
    }
    winding.set_connections(connections);
}

void WireAdviser::copy_lead_conductors(const Winding& from, Winding& to) {
    // The ends' all-parallel entries carry the lead the adviser chose; parallel-specific entries are
    // the user's and stay.
    std::vector<ConnectionElement> fromConnections;
    if (from.get_connections()) {
        fromConnections = from.get_connections().value();
    }
    std::vector<ConnectionElement> toConnections;
    if (to.get_connections()) {
        toConnections = to.get_connections().value();
    }
    for (End end : {End::START, End::FINISH}) {
        std::optional<MAS::WireDataOrNameUnion> leadConductor;
        std::optional<LeadExit> exit;
        for (const auto& connection : fromConnections) {
            if (connection.get_end() && connection.get_end().value() == end && !connection.get_parallel()) {
                leadConductor = connection.get_lead_conductor();
                exit = connection.get_exit();
                break;
            }
        }
        bool written = false;
        for (auto& connection : toConnections) {
            if (connection.get_end() && connection.get_end().value() == end && !connection.get_parallel()) {
                connection.set_lead_conductor(leadConductor);
                connection.set_exit(exit);
                written = true;
                break;
            }
        }
        if (!written && (leadConductor || exit)) {
            ConnectionElement connection;
            connection.set_end(end);
            connection.set_lead_conductor(leadConductor);
            connection.set_exit(exit);
            toConnections.push_back(connection);
        }
    }
    if (toConnections.empty()) {
        to.set_connections(std::nullopt);
    }
    else {
        to.set_connections(toConnections);
    }
}

// Phase 1 tie-break: when two candidates end up with strictly-equal final
// scores (e.g. "Round 16.5 - Single Build" vs "Round 16.5 - Heavy Build"
// have identical conductor geometry and so identical resistance/skin/
// proximity contributions), break the tie by preferring the wire with the
// SMALLER outer dimension. That biases toward thinner insulation /
// unserved litz, which is the right default (better packing factor, less
// material cost). Strictly stable for non-tied pairs.
static double wire_outer_metric(const Winding& winding) {
    auto wire = OpenMagnetics::Coil::resolve_wire(winding);
    if (wire.get_outer_diameter()) {
        return resolve_dimensional_values(wire.get_outer_diameter().value());
    }
    if (wire.get_outer_width() && wire.get_outer_height()) {
        return resolve_dimensional_values(wire.get_outer_width().value())
             + resolve_dimensional_values(wire.get_outer_height().value());
    }
    if (wire.get_outer_width()) {
        return resolve_dimensional_values(wire.get_outer_width().value());
    }
    if (wire.get_outer_height()) {
        return resolve_dimensional_values(wire.get_outer_height().value());
    }
    // No outer dimension known — return +inf so this candidate is deprioritised
    // among ties (i.e., a candidate WITH a known outer dim wins).
    return std::numeric_limits<double>::infinity();
}

// Reorders the candidates by a permutation. A candidate is expensive to move: Winding carries its
// Wire twice, and the generated MAS classes declare a virtual destructor, so they have no move
// operations and every "move" is a deep copy. Sorting the candidates themselves cost n*log(n) such
// copies per filter; sorting their indices and placing each candidate once costs n.
static void apply_order(std::vector<std::pair<Winding, double>>* coilsWithScoring, const std::vector<size_t>& order) {
    bool identity = true;
    for (size_t i = 0; i < order.size(); ++i) {
        if (order[i] != i) {
            identity = false;
            break;
        }
    }
    if (identity) {
        return;
    }
    std::vector<std::pair<Winding, double>> reordered;
    reordered.reserve(order.size());
    for (auto index : order) {
        reordered.push_back(std::move((*coilsWithScoring)[index]));
    }
    *coilsWithScoring = std::move(reordered);
}

static void break_score_ties(std::vector<std::pair<Winding, double>>* coilsWithScoring, bool fewestStrandsFirst = false) {
    if (coilsWithScoring->size() < 2) return;
    // Same ordering as a stable_sort of the candidates by (score desc, outer metric asc), with the
    // metric computed once per candidate instead of twice per comparison.
    std::vector<double> outerMetrics;
    std::vector<int64_t> strands(coilsWithScoring->size(), 0);
    outerMetrics.reserve(coilsWithScoring->size());
    for (const auto& candidate : *coilsWithScoring) {
        if (fewestStrandsFirst) {
            const auto wire = Coil::resolve_wire(candidate.first);
            strands[outerMetrics.size()] = wire.get_type() == WireType::LITZ ? wire.get_number_conductors().value() * candidate.first.get_number_parallels() : candidate.first.get_number_parallels();
        }
        outerMetrics.push_back(wire_outer_metric(candidate.first));
    }
    std::vector<size_t> order(coilsWithScoring->size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        const double scoreA = (*coilsWithScoring)[a].second;
        const double scoreB = (*coilsWithScoring)[b].second;
        if (scoreA != scoreB) return scoreA > scoreB;
        if (strands[a] != strands[b]) return strands[a] < strands[b];
        return outerMetrics[a] < outerMetrics[b];
    });
    apply_order(coilsWithScoring, order);
}

void normalize_scoring(std::vector<std::pair<Winding, double>>* coilsWithScoring, std::vector<double>* newScoring, bool invert=true, const std::string& filterName="") {
    // Debug: Check for NaN values before normalization
    for (size_t i = 0; i < newScoring->size(); ++i) {
        if (std::isnan((*newScoring)[i]) || std::isinf((*newScoring)[i])) {
            auto wire = OpenMagnetics::Coil::resolve_wire((*coilsWithScoring)[i].first);
            std::string wireInfo = "Wire type: " + std::string(magic_enum::enum_name(wire.get_type()));
            if (wire.get_name()) {
                wireInfo += ", name: " + wire.get_name().value();
            }
            if (wire.get_conducting_width()) {
                wireInfo += ", conducting_width: " + std::to_string(OpenMagnetics::resolve_dimensional_values(wire.get_conducting_width().value()));
            }
            else {
                wireInfo += ", conducting_width: MISSING";
            }
            if (wire.get_conducting_height()) {
                wireInfo += ", conducting_height: " + std::to_string(OpenMagnetics::resolve_dimensional_values(wire.get_conducting_height().value()));
            }
            else {
                wireInfo += ", conducting_height: MISSING";
            }
            throw std::invalid_argument("NaN/Inf scoring detected in filter '" + filterName + "' at index " + std::to_string(i) + 
                                       ". Scoring value: " + std::to_string((*newScoring)[i]) + 
                                       ". " + wireInfo);
        }
    }
    
    auto normalizedScorings = OpenMagnetics::normalize_scoring(*newScoring, 1, invert, false);

    for (size_t i = 0; i < (*coilsWithScoring).size(); ++i) {
        (*coilsWithScoring)[i].second += normalizedScorings[i];
    }
    // F12 FIX: stable ordering for reproducible results (sorted by index, see apply_order).
    std::vector<size_t> order((*coilsWithScoring).size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t b1, size_t b2) {
        return (*coilsWithScoring)[b1].second > (*coilsWithScoring)[b2].second;
    });
    apply_order(coilsWithScoring, order);
}

std::vector<std::pair<Winding, double>>  WireAdviser::filter_by_area_no_parallels(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                    Section section) {
    std::vector<std::pair<Winding, double>> filteredCoilsWithScoring;
    std::vector<double> newScoring;

    std::list<size_t> listOfIndexesToErase;

    auto filter = MagneticFilterAreaNoParallels(_maximumNumberParallels);

    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        auto [valid, scoring] = filter.evaluate_magnetic((*unfilteredCoils)[coilIndex].first, section);

        if (valid) {
            newScoring.push_back(scoring);
        }
        else {
            listOfIndexesToErase.push_back(coilIndex);
        }
    }

    // The survivors are copied once each: Winding has no move operations (see apply_order), so a
    // growing vector deep-copied every survivor already placed at each reallocation.
    filteredCoilsWithScoring.reserve((*unfilteredCoils).size() - listOfIndexesToErase.size());
    for (size_t i = 0; i < (*unfilteredCoils).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoilsWithScoring.push_back((*unfilteredCoils)[i]);
        }
    }
    // (*unfilteredCoils).clear();

    if (filteredCoilsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoils: " + std::to_string(filteredCoilsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoilsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoilsWithScoring, &newScoring, true, "area_no_parallels");
    }
    return filteredCoilsWithScoring;
}

std::vector<std::pair<Winding, double>>  WireAdviser::filter_by_area_with_parallels(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                    Section section,
                                                                                                    double numberSections,
                                                                                                    bool allowNotFit) {
    std::vector<std::pair<Winding, double>> filteredCoilsWithScoring;
    std::vector<double> newScoring;

    double sectionArea;
    if (!section.get_coordinate_system() || section.get_coordinate_system().value() == CoordinateSystem::CARTESIAN) {
        sectionArea = section.get_dimensions()[0] * section.get_dimensions()[1];
    }
    else {
        sectionArea = std::numbers::pi * pow(section.get_dimensions()[0], 2) * section.get_dimensions()[1] / 360;
    }

    auto filter = MagneticFilterAreaWithParallels();

    std::list<size_t> listOfIndexesToErase;
    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        auto [valid, scoring] = filter.evaluate_magnetic((*unfilteredCoils)[coilIndex].first, section, numberSections, sectionArea, allowNotFit);

        if (valid) {
            newScoring.push_back(scoring);
        }
        else {
            listOfIndexesToErase.push_back(coilIndex);
        }
    }
    if (filter.get_real_winding_refusals() > 0) {
        if (_realWindingPackingRefusals == 0) {
            _firstRealWindingPackingRefusal = filter.get_first_real_winding_refusal();
        }
        _realWindingPackingRefusals += filter.get_real_winding_refusals();
    }

    // The survivors are copied once each: Winding has no move operations (see apply_order), so a
    // growing vector deep-copied every survivor already placed at each reallocation.
    filteredCoilsWithScoring.reserve((*unfilteredCoils).size() - listOfIndexesToErase.size());
    for (size_t i = 0; i < (*unfilteredCoils).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoilsWithScoring.push_back((*unfilteredCoils)[i]);
        }
    }
    // (*unfilteredCoils).clear();

    if (filteredCoilsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoils: " + std::to_string(filteredCoilsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoilsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoilsWithScoring, &newScoring, false, "area_with_parallels");
    }
    return filteredCoilsWithScoring;
}

std::vector<std::pair<Winding, double>> WireAdviser::filter_by_effective_resistance(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                      SignalDescriptor current,
                                                                                                      double temperature) {
    std::vector<std::pair<Winding, double>> filteredCoilsWithScoring;
    std::vector<double> newScoring;

    if (!current.get_processed()->get_effective_frequency()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Current processed is missing field effective frequency");
    }
    auto currentEffectiveFrequency = current.get_processed()->get_effective_frequency().value();

    auto filter = MagneticFilterEffectiveResistance();

    std::list<size_t> listOfIndexesToErase;
    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        auto [valid, scoring] = filter.evaluate_magnetic((*unfilteredCoils)[coilIndex].first, currentEffectiveFrequency, temperature);

        if (valid) {
            newScoring.push_back(scoring);
        }
        else {
            listOfIndexesToErase.push_back(coilIndex);
        }
    }

    // The survivors are copied once each: Winding has no move operations (see apply_order), so a
    // growing vector deep-copied every survivor already placed at each reallocation.
    filteredCoilsWithScoring.reserve((*unfilteredCoils).size() - listOfIndexesToErase.size());
    for (size_t i = 0; i < (*unfilteredCoils).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoilsWithScoring.push_back((*unfilteredCoils)[i]);
        }
    }
    // (*unfilteredCoils).clear();

    if (filteredCoilsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoils: " + std::to_string(filteredCoilsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoilsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoilsWithScoring, &newScoring, true, "effective_resistance");
    }
    return filteredCoilsWithScoring;
}

std::vector<std::pair<Winding, double>> WireAdviser::filter_by_skin_losses_density(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                     SignalDescriptor current,
                                                                                                     double temperature) {
    std::vector<std::pair<Winding, double>> filteredCoilsWithScoring;
    std::vector<double> newScoring;

    auto filter = MagneticFilterSkinLossesDensity();

    std::list<size_t> listOfIndexesToErase;
    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        auto [valid, scoring] = filter.evaluate_magnetic((*unfilteredCoils)[coilIndex].first, current, temperature);

        if (valid) {
            newScoring.push_back(scoring);
        }
        else {
            listOfIndexesToErase.push_back(coilIndex);
        }
    }

    // The survivors are copied once each: Winding has no move operations (see apply_order), so a
    // growing vector deep-copied every survivor already placed at each reallocation.
    filteredCoilsWithScoring.reserve((*unfilteredCoils).size() - listOfIndexesToErase.size());
    for (size_t i = 0; i < (*unfilteredCoils).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoilsWithScoring.push_back((*unfilteredCoils)[i]);
        }
    }
    // (*unfilteredCoils).clear();

    if (filteredCoilsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoils: " + std::to_string(filteredCoilsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoilsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoilsWithScoring, &newScoring, true, "skin_losses_density");
    }
    return filteredCoilsWithScoring;
}

std::vector<std::pair<Winding, double>> WireAdviser::filter_by_proximity_factor(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                                                      SignalDescriptor current,
                                                                                                      double temperature) {
    std::vector<std::pair<Winding, double>> filteredCoilsWithScoring;
    std::vector<double> newScoring;

    if (!current.get_processed()->get_effective_frequency()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Current processed is missing field effective frequency");
    }
    auto currentEffectiveFrequency = current.get_processed()->get_effective_frequency().value();

    auto filter = MagneticFilterProximityFactor();

    std::list<size_t> listOfIndexesToErase;
    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        // ABT #3476: the filter reads a skin depth, the conductor's own at the current's effective frequency (it was
        // handed the frequency itself).
        const auto& winding = (*unfilteredCoils)[coilIndex].first;
        double effectiveSkinDepth = WindingSkinEffectLosses::calculate_skin_depth(Coil::resolve_wire(winding), currentEffectiveFrequency, temperature);
        auto [valid, scoring] = filter.evaluate_magnetic(winding, effectiveSkinDepth, temperature);

        if (valid) {
            newScoring.push_back(scoring);
        }
        else {
            listOfIndexesToErase.push_back(coilIndex);
        }
    }

    // The survivors are copied once each: Winding has no move operations (see apply_order), so a
    // growing vector deep-copied every survivor already placed at each reallocation.
    filteredCoilsWithScoring.reserve((*unfilteredCoils).size() - listOfIndexesToErase.size());
    for (size_t i = 0; i < (*unfilteredCoils).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoilsWithScoring.push_back((*unfilteredCoils)[i]);
        }
    }
    // (*unfilteredCoils).clear();

    if (filteredCoilsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoils: " + std::to_string(filteredCoilsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoilsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoilsWithScoring, &newScoring, true, "proximity_factor");
    }
    return filteredCoilsWithScoring;
}

static bool is_polar(const Section& section) {
    return section.get_coordinate_system() && section.get_coordinate_system().value() == CoordinateSystem::POLAR;
}

std::vector<std::pair<Winding, double>> WireAdviser::filter_by_section_losses(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                              Section section,
                                                                              uint8_t numberSections,
                                                                              SignalDescriptor current,
                                                                              double temperature) {
    auto filteredCoilsWithScoring = *unfilteredCoils;
    if (filteredCoilsWithScoring.empty()) {
        return filteredCoilsWithScoring;
    }
    // Every candidate is a wire for the same winding in the same section: the current's harmonics and the field are theirs all.
    const auto drive = MagneticFilterSectionLosses::calculate_drive(static_cast<double>(filteredCoilsWithScoring[0].first.get_number_turns()), section, numberSections, current);
    std::vector<double> newScoring;
    newScoring.reserve(filteredCoilsWithScoring.size());
    for (const auto& candidate : filteredCoilsWithScoring) {
        newScoring.push_back(MagneticFilterSectionLosses::calculate_losses_per_meter(candidate.first, drive, temperature));
    }
    const double lowestLosses = *std::min_element(newScoring.begin(), newScoring.end());
    if (!(lowestLosses > 0)) {
        // No current: no wire loses anything, and the loss says nothing about them.
        return filteredCoilsWithScoring;
    }
    // Ranked by ratios of loss, which span decades, and not by differences.
    for (auto& losses : newScoring) {
        losses = losses <= lowestLosses * (1 + defaults.wireAdviserLossTolerance) ? lowestLosses : losses;
    }
    const auto normalizedScoring = OpenMagnetics::normalize_scoring(newScoring, 3, true, true);
    for (size_t index = 0; index < filteredCoilsWithScoring.size(); ++index) {
        filteredCoilsWithScoring[index].second += normalizedScoring[index];
    }
    return filteredCoilsWithScoring;
}

std::vector<std::pair<Winding, double>> WireAdviser::filter_by_layer_parity(std::vector<std::pair<Winding, double>>* unfilteredCoils,
                                                                            Section section) {
    std::vector<std::pair<Winding, double>> filteredCoilsWithScoring;
    std::vector<double> newScoring;

    auto filter = MagneticFilterLayerParity();

    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        // The parity filter never rejects a candidate: an odd layer count is manufacturable,
        // just worse, so every candidate survives and only the scoring moves.
        auto [valid, scoring] = filter.evaluate_magnetic((*unfilteredCoils)[coilIndex].first, section);
        if (!valid) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "MagneticFilterLayerParity must never reject a candidate");
        }
        newScoring.push_back(scoring);
        filteredCoilsWithScoring.push_back((*unfilteredCoils)[coilIndex]);
    }

    if (filteredCoilsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoilsWithScoring, &newScoring, true, "layer_parity");
    }
    return filteredCoilsWithScoring;
}

std::vector<std::pair<Winding, double>> WireAdviser::filter_by_solid_insulation_requirements(std::vector<std::pair<Winding, double>>* unfilteredCoils, WireSolidInsulationRequirements wireSolidInsulationRequirements) {
    std::vector<std::pair<Winding, double>> filteredCoilsWithScoring;
    std::vector<double> newScoring;

    auto filter = MagneticFilterSolidInsulationRequirements();

    std::list<size_t> listOfIndexesToErase;
    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        auto [valid, scoring] = filter.evaluate_magnetic((*unfilteredCoils)[coilIndex].first, wireSolidInsulationRequirements);

        if (valid) {
            newScoring.push_back(scoring);
        }
        else {
            listOfIndexesToErase.push_back(coilIndex);
        }
    }

    // The survivors are copied once each: Winding has no move operations (see apply_order), so a
    // growing vector deep-copied every survivor already placed at each reallocation.
    filteredCoilsWithScoring.reserve((*unfilteredCoils).size() - listOfIndexesToErase.size());
    for (size_t i = 0; i < (*unfilteredCoils).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoilsWithScoring.push_back((*unfilteredCoils)[i]);
        }
    }
    // (*unfilteredCoils).clear();

    if (filteredCoilsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoils: " + std::to_string(filteredCoilsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoilsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoilsWithScoring, &newScoring, true, "solid_insulation_requirements");
    }
    return filteredCoilsWithScoring;
}

std::vector<std::pair<OpenMagnetics::Winding, double>> WireAdviser::get_advised_wire(OpenMagnetics ::Winding winding,
                                                                                        Section section,
                                                                                        SignalDescriptor current,
                                                                                        double temperature,
                                                                                        uint8_t numberSections,
                                                                                        size_t maximumNumberResults){
    std::vector<Wire> wires;
    auto& settings = OpenMagnetics::Settings::GetInstance();

    // See CoilAdviser::get_advised_coil: never lazily refill wireDatabase
    // while a LibraryContext scope is active — the scoped contents ARE the
    // library, even when empty.
    if (wireDatabase.empty() && !LibraryContext::Scope::anyActive()) {
        load_wires();
    }

    for (auto [name, wire] : wireDatabase) {
        if ((settings.get_wire_adviser_include_foil() || wire.get_type() != WireType::FOIL) &&
            (settings.get_wire_adviser_include_planar() ||  wire.get_type() != WireType::PLANAR) &&
            ((settings.get_wire_adviser_include_rectangular() && (settings.get_wire_adviser_allow_rectangular_in_toroidal_cores() || section.get_coordinate_system() == CoordinateSystem::CARTESIAN)) || wire.get_type() != WireType::RECTANGULAR) &&
            (settings.get_wire_adviser_include_litz() || wire.get_type() != WireType::LITZ) &&
            (settings.get_wire_adviser_include_round() || wire.get_type() != WireType::ROUND)) {

            if (!_commonWireStandard || !wire.get_standard()) {
                wires.push_back(wire);
            }
            else if (wire.get_standard().value() == _commonWireStandard){
                wires.push_back(wire);
            }
        }
    }
    return get_advised_wire(&wires, winding, section, current, temperature, numberSections, maximumNumberResults);
}

std::vector<std::pair<Winding, double>> WireAdviser::get_advised_wire(
        Winding winding,
        Section section,
        SignalDescriptor current,
        double temperature,
        uint8_t numberSections,
        size_t maximumNumberResults,
        const LibraryContext* ctx,
        const AdviserConstraints& constraints) {
    auto scope = ctx ? ctx->applyScoped() : LibraryContext::Scope{};

    if (constraints.wireType.empty()) {
        return get_advised_wire(winding, section, current, temperature,
                                numberSections, maximumNumberResults);
    }

    if (wireDatabase.empty() && !LibraryContext::Scope::anyActive()) load_wires();

    std::vector<Wire> wires;
    for (auto& [name, wire] : wireDatabase) {
        if (!acceptsWireType(constraints.wireType, wire.get_type())) continue;
        if (_commonWireStandard && wire.get_standard()
            && wire.get_standard().value() != _commonWireStandard) {
            continue;
        }
        wires.push_back(wire);
    }
    return get_advised_wire(&wires, winding, section, current, temperature,
                            numberSections, maximumNumberResults);
}

std::vector<std::pair<Winding, double>> WireAdviser::create_planar_dataset(Winding winding,
                                                                                       Section section,
                                                                                       SignalDescriptor current,
                                                                                       double temperature,
                                                                                       uint8_t numberLayers) {
    std::vector<std::pair<Winding, double>> windings;
    auto planarWires = get_wires(WireType::PLANAR);
    if (numberLayers == 0) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Planar wire dataset: the winding has no layers to place its turns in");
    }
    const auto numberTurns = winding.get_number_turns();

    // The winding's turns spread over its layers in series, and each parallel takes layers of its own (Alf 2026-11-12):
    // with P parallels every parallel has floor(layers / P) layers and each of them holds ceil(N / those layers) tracks
    // side by side, which sets the track width (it was N per layer whatever the layers: 112 turns on ELP 43 gave 27 um
    // tracks). More parallels than layers do not fit. A track narrower than max(minimumPlanarTrackWidth, its copper
    // thickness) cannot be etched and is not a candidate (fabricators' minimum trace grows with copper weight, about one
    // copper thickness).
    auto tracks_per_layer = [&](int64_t numberParallels) {
        const int64_t layersPerParallel = static_cast<int64_t>(numberLayers) / numberParallels;
        if (layersPerParallel < 1) {
            return 0.0;
        }
        return std::ceil(double(numberTurns) / double(layersPerParallel));
    };
    // The widest track when `tracksPerLayer` of them sit side by side in the section, with the border and the
    // wire-to-wire gaps.
    auto width_for_tracks = [&](double tracksPerLayer) {
        const double widthForCopper = section.get_dimensions()[0] - 2 * get_border_to_wire_distance() - (tracksPerLayer - 1) * get_wire_to_wire_distance();
        return widthForCopper / tracksPerLayer;
    };
    auto etchable = [&](double trackWidth, double copperThickness) {
        return trackWidth >= std::max(defaults.minimumPlanarTrackWidth, copperThickness);
    };
    auto set_track = [&](Wire& wire, double trackWidth, double copperThickness) {
        wire.set_nominal_value_outer_height(copperThickness);
        wire.set_nominal_value_conducting_width(trackWidth);
        wire.set_nominal_value_outer_width(trackWidth);
        wire.set_nominal_value_conducting_area(trackWidth * copperThickness);
    };

    // Track widths from the widest the layer allows down to the narrowest that can be etched, doubling the tracks per
    // layer each time and fitting them exactly with their gaps (Alf 2026-11-12): a narrower track carries less of the field's eddy current (beside a gap a full-width track can run far
    // hotter), a wider one less DC resistance; the losses and the temperature pick. Parallels first, as before.
    auto add_candidates = [&](Wire wire, const std::string& baseName, double conductingHeight, int64_t numberParallels) {
        const double fewestTracksPerLayer = tracks_per_layer(numberParallels);
        const double fullWidth = width_for_tracks(fewestTracksPerLayer);
        for (double tracksPerLayer = fewestTracksPerLayer, trackWidth = fullWidth;
             tracksPerLayer <= std::max(fewestTracksPerLayer, double(numberTurns)) && trackWidth > 0 && etchable(trackWidth, conductingHeight);
             tracksPerLayer *= 2, trackWidth = width_for_tracks(tracksPerLayer)) {
            set_track(wire, trackWidth, conductingHeight);
            // A track must carry the current with these parallels; narrowing only raises the density.
            if (Wire::calculate_number_parallels_needed(current, temperature, wire, _maximumEffectiveCurrentDensity) > numberParallels) {
                break;
            }
            // Parallels and width in the display name: the same catalogue entry appears at several of each, with
            // different downstream scores ("Planar 243.59 um" twice in the top-N before).
            std::ostringstream name;
            name << baseName << " " << std::setprecision(3) << trackWidth * 1e3 << " mm";
            if (numberParallels > 1) {
                name << " x" << numberParallels << " parallels";
            }
            wire.set_name(name.str());
            winding.set_wire(wire);
            winding.set_number_parallels(numberParallels);
            // No copper-thickness penalty: heavier copper is not ranked below its electrical merit.
            windings.push_back(std::pair<Winding, double>{winding, 0});
        }
    };
    // Parallels first (each in layers of its own), then one parallel.
    for (bool withParallels : {true, false}) {
        for (auto wire : planarWires) {
            const std::string baseName = wire.get_name().value_or("Planar");
            const double conductingHeight = resolve_dimensional_values(wire.get_conducting_height().value());
            if (conductingHeight >= section.get_dimensions()[1]) {
                continue;
            }
            if (!withParallels) {
                add_candidates(wire, baseName, conductingHeight, 1);
                continue;
            }
            for (size_t parallels = 2; parallels <= _maximumNumberParallels; ++parallels) {
                if (tracks_per_layer(static_cast<int64_t>(parallels)) <= 0) {
                    break;  // more parallels than layers
                }
                add_candidates(wire, baseName, conductingHeight, static_cast<int64_t>(parallels));
            }
        }
    }
    return windings;
}

// ABT #5: synthesize fine-strand litz candidates per Sullivan (strand << skin
// depth) so the WireAdviser pool contains low-proximity options for HF AC
// designs. The existing proximity/skin-aware scoring already PREFERS such litz
// when it is present — the bug was that no fine-enough litz was ever in the pool
// (catalog litz is too coarse or doesn't fit small cores). Each synthesized
// bundle carries ~the per-bundle copper; create_dataset's parallels logic sizes
// the rest. Cheap: a few wire constructions, no extra simulation. Gated to the
// regime where a solid conductor would exceed the skin depth (AC losses matter),
// so DC/LF designs are unaffected. The exact Sullivan closed-form optimum is not
// hard-coded; the strand grid spans delta/2..delta/4 and the loss-aware scoring
// (and #4's core re-rank simulate) select the empirical optimum.
// With a preferred wire standard (ABT #2883), the strand is the catalogue's enamelled round wire of that standard
// nearest the target diameter, and the bundle is sized from that strand's own diameter and carries the standard.
// Before, the strand was the nearest wire of any standard (IEC in practice) and the bundle had no standard, so the
// adviser's standard filter let it through: under NEMA MW 1000 C (the web's imperial units) it offered IEC litz.
static std::vector<Wire> synthesize_litz_candidates(const SignalDescriptor& current,
                                                    double temperature,
                                                    double maximumEffectiveCurrentDensity,
                                                    std::optional<WireStandard> wireStandard) {
    std::vector<Wire> out;
    auto& settings = Settings::GetInstance();
    if (!settings.get_wire_adviser_include_litz()) return out;
    if (!current.get_processed()) return out;
    auto processed = current.get_processed().value();
    if (!processed.get_effective_frequency() || !processed.get_rms()) return out;
    double effectiveFrequency = processed.get_effective_frequency().value();
    double rms = processed.get_rms().value();
    if (effectiveFrequency <= 0 || rms <= 0 || maximumEffectiveCurrentDensity <= 0) return out;

    // Skin depth in copper at the effective frequency (lightly temp-corrected).
    const double rhoCu = 1.724e-8 * (1.0 + 0.00393 * (temperature - 20.0));
    const double mu0 = 4e-7 * std::numbers::pi;
    double skinDepth = std::sqrt(rhoCu / (std::numbers::pi * effectiveFrequency * mu0));

    // Copper one bundle should carry (parallels multiply to meet the current).
    double targetCopperArea = rms / maximumEffectiveCurrentDensity;
    if (targetCopperArea <= 0) return out;

    // Gate: only when a solid conductor of that area would exceed the skin depth
    // (skin/proximity actually matter). Below that, solid round is already fine.
    double solidDiameter = std::sqrt(4.0 * targetCopperArea / std::numbers::pi);
    if (solidDiameter <= skinDepth) return out;

    // Sullivan-seeded grid: strand diameter = skinDepth/k (k=2..4), strand count
    // chosen to fill the bundle copper area. Strand << skin depth -> low proximity.
    for (int k : {2, 3, 4}) {
        double strandDiameter = skinDepth / k;
        if (strandDiameter < 25e-6) continue;                 // impractically fine
        try {
            std::optional<WireRound> strand;
            if (wireStandard) {
                strand = Wire::convert_from_wire_to_strand(find_wire_by_dimension(
                    strandDiameter, WireType::ROUND, wireStandard, false, InsulationWireCoatingType::ENAMELLED));
                strandDiameter = resolve_dimensional_values(strand->get_conducting_diameter());
            }
            double strandArea = std::numbers::pi * strandDiameter * strandDiameter / 4.0;
            int64_t numberStrands = std::max<int64_t>(3, static_cast<int64_t>(std::ceil(targetCopperArea / strandArea)));
            if (numberStrands > 2000) continue;               // unbuildable bundle
            auto litz = Wire::create_quick_litz_wire(strandDiameter, numberStrands);
            if (strand) {
                litz.set_strand(strand.value());
                litz.set_standard(wireStandard);
            }
            // Name it so MAS/frontend show a meaningful label (create_quick_litz_wire
            // leaves the name unset). e.g. "Synthesized Litz 76x0.070mm".
            std::ostringstream name;
            name << "Synthesized Litz " << numberStrands << "x"
                 << std::fixed << std::setprecision(3) << (strandDiameter * 1e3) << "mm";
            litz.set_name(name.str());
            out.push_back(litz);
        }
        catch (const std::exception&) {
            // create_quick_litz_wire may reject a non-standard strand size; skip it.
        }
    }
    return out;
}

std::vector<std::pair<Winding, double>> WireAdviser::create_dataset(Winding winding,
                                                                                      std::vector<Wire>* wires,
                                                                                      Section section,
                                                                                      SignalDescriptor current,
                                                                                      double temperature){
    auto& settings = Settings::GetInstance();
    std::vector<std::pair<Winding, double>> windings;

    // The first thing get_advised_wire does with this dataset is filter_by_area_no_parallels: a
    // per-wire geometric verdict (does one wire fit the section at all) under which every survivor
    // scores 0. Applying that same verdict here, before a Winding is built, keeps exactly the same
    // candidates in the same order, and stops every call from deep-copying the whole catalogue: the
    // coil adviser calls this once per winding, pattern, insulation combination and wire
    // configuration of every core it tries (~1000 calls of ~8000 wires for a Magnetic Adviser run),
    // and on a small core nearly all of those copies were thrown away by that first filter.
    auto areaNoParallelsFilter = MagneticFilterAreaNoParallels(_maximumNumberParallels);
    // Likewise filter_by_solid_insulation_requirements, which runs next: its verdict is per wire, and
    // its scores are normalised over the wires it keeps, which are the same wires either way.
    auto solidInsulationFilter = MagneticFilterSolidInsulationRequirements();

    // ABT #1496: with real winding geometry on, a foil end that leaves across the layers wound over
    // it is taken out by a separate conductor joined to the sheet (the real winder throws for a foil
    // end with none). The adviser chooses it by its own rules: a round or rectangular wire of this
    // same catalogue that the include settings allow here and that passes the solid insulation
    // requirement, carrying one parallel's current alone within the maximum effective current
    // density; the smallest outer section wins. Ranked once per call, and only if a foil candidate
    // turns up; each wire's effective current density (it scales with the current) is computed when
    // first needed.
    const bool adviseLeads = settings.get_coil_use_real_winding_geometry();
    std::optional<std::vector<std::pair<double, Wire>>> leadCandidates;
    std::vector<std::optional<double>> leadCurrentDensities;
    auto choose_lead_conductor = [&](int64_t numberParallels) -> std::optional<Wire> {
        if (!leadCandidates) {
            leadCandidates.emplace();
            for (auto& catalogueWire : *wires) {
                if (catalogueWire.get_type() == WireType::ROUND) {
                    if (!settings.get_wire_adviser_include_round()) {
                        continue;
                    }
                }
                else if (catalogueWire.get_type() == WireType::RECTANGULAR) {
                    if (!(settings.get_wire_adviser_include_rectangular() &&
                          (settings.get_wire_adviser_allow_rectangular_in_toroidal_cores() || section.get_coordinate_system() == CoordinateSystem::CARTESIAN))) {
                        continue;
                    }
                }
                else {
                    continue;
                }
                if (_wireSolidInsulationRequirements && !solidInsulationFilter.evaluate_wire(catalogueWire, _wireSolidInsulationRequirements.value()).first) {
                    continue;
                }
                Wire leadWire = catalogueWire;
                double outerSection = leadWire.get_maximum_outer_width() * leadWire.get_maximum_outer_height();
                leadCandidates->push_back({outerSection, leadWire});
            }
            std::stable_sort(leadCandidates->begin(), leadCandidates->end(),
                             [](const auto& a, const auto& b) { return a.first < b.first; });
            leadCurrentDensities.assign(leadCandidates->size(), std::nullopt);
        }
        for (size_t index = 0; index < leadCandidates->size(); ++index) {
            if (!leadCurrentDensities[index]) {
                leadCurrentDensities[index] = (*leadCandidates)[index].second.calculate_effective_current_density(current, temperature);
            }
            if (leadCurrentDensities[index].value() <= numberParallels * _maximumEffectiveCurrentDensity) {
                return (*leadCandidates)[index].second;
            }
        }
        return std::nullopt;
    };

    auto add_candidates = [&](Wire& catalogueWire) {
        if ((!settings.get_wire_adviser_include_foil() && catalogueWire.get_type() == WireType::FOIL) ||
            (!settings.get_wire_adviser_include_planar() &&  catalogueWire.get_type() == WireType::PLANAR) ||
            (!(settings.get_wire_adviser_include_rectangular() && (settings.get_wire_adviser_allow_rectangular_in_toroidal_cores() || section.get_coordinate_system() == CoordinateSystem::CARTESIAN)) && catalogueWire.get_type() == WireType::RECTANGULAR) ||
            (!settings.get_wire_adviser_include_litz() && catalogueWire.get_type() == WireType::LITZ) ||
            (!settings.get_wire_adviser_include_round() && catalogueWire.get_type() == WireType::ROUND)) {
            return;
        }
        // Round and rectangular wires are judged as they are in the catalogue; litz, foil and planar
        // first get the same preparation as before (resolved strand, cut to the section), because
        // their outer dimensions depend on it.
        const bool needsPreparation = catalogueWire.get_type() == WireType::LITZ ||
                                      catalogueWire.get_type() == WireType::FOIL ||
                                      catalogueWire.get_type() == WireType::PLANAR;
        if (!needsPreparation) {
            if (!areaNoParallelsFilter.wire_fits(catalogueWire, 1, winding.get_number_turns(), section)) {
                return;
            }
            if (_wireSolidInsulationRequirements && !solidInsulationFilter.evaluate_wire(catalogueWire, _wireSolidInsulationRequirements.value()).first) {
                return;
            }
        }
        Wire wire = catalogueWire;
        if (wire.get_type() == WireType::LITZ) {
            wire.set_strand(wire.resolve_strand());
        }
        if (wire.get_type() == WireType::FOIL) {
            wire.cut_foil_wire_to_section(section);
        }
        if (wire.get_type() == WireType::PLANAR) {
            wire.cut_planar_wire_to_section(section);
        }

        int numberParallelsNeeded;
        if (wire.get_type() == WireType::RECTANGULAR) {
            numberParallelsNeeded = 1;
        }
        else {
            numberParallelsNeeded = Wire::calculate_number_parallels_needed(current, temperature, wire, _maximumEffectiveCurrentDensity);
            if (numberParallelsNeeded > _maximumNumberParallels) {
                // Over the current density at the most parallels allowed: the coil adviser refuses every coil wound
                // with it (EFFECTIVE_CURRENT_DENSITY is strict), so it is not offered (ABT #3612: offered capped at the
                // maximum, such wires took the coil adviser's places and it returned 1 coil of 6 on the web flyback).
                return;
            }
        }

        const bool fits = areaNoParallelsFilter.wire_fits(wire, numberParallelsNeeded, winding.get_number_turns(), section);
        const bool addAnotherParallel = numberParallelsNeeded < _maximumNumberParallels;
        // Only a foil's verdict depends on the number of parallels.
        const bool fitsWithAnotherParallel = addAnotherParallel &&
            areaNoParallelsFilter.wire_fits(wire, numberParallelsNeeded + 1, winding.get_number_turns(), section);
        if (!fits && !fitsWithAnotherParallel) {
            return;
        }
        if (needsPreparation && _wireSolidInsulationRequirements && !solidInsulationFilter.evaluate_wire(wire, _wireSolidInsulationRequirements.value()).first) {
            return;
        }
        const bool needsLead = adviseLeads && wire.get_type() == WireType::FOIL;
        const double effectiveCurrentDensity = wire.calculate_effective_current_density(current, temperature);
        winding.set_wire(std::move(wire));
        // A foil candidate keeps its lead only in its own copy: the caller's winding is reused for
        // every catalogue wire.
        auto push_candidate = [&](int64_t numberParallels) {
            // The coil adviser's EFFECTIVE_CURRENT_DENSITY filter refuses any wire type over the limit, a rectangular
            // one included, so none is offered here (ABT #3612).
            if (effectiveCurrentDensity / _maximumEffectiveCurrentDensity > numberParallels) {
                return;
            }
            Winding candidate = winding;
            candidate.set_number_parallels(numberParallels);
            if (needsLead) {
                auto leadConductor = choose_lead_conductor(numberParallels);
                if (!leadConductor) {
                    return;
                }
                write_lead_conductor(candidate, leadConductor.value());
            }
            windings.push_back(std::pair<Winding, double>{std::move(candidate), 0});
        };
        if (fits) {
            push_candidate(numberParallelsNeeded);
        }
        if (fitsWithAnotherParallel) {
            push_candidate(numberParallelsNeeded + 1);
        }
    };

    for (auto& wire : *wires) {
        add_candidates(wire);
    }
    // Extend the candidate pool with synthesized fine-strand litz (ABT #5), after the catalogue as
    // before; the caller's wire list is not mutated.
    if (_synthesizeLitz) {
        auto synthesizedLitz = synthesize_litz_candidates(current, temperature, _maximumEffectiveCurrentDensity, _commonWireStandard);
        for (auto& wire : synthesizedLitz) {
            add_candidates(wire);
        }
    }

    return windings;
}

void WireAdviser::set_maximum_area_proportion(std::vector<std::pair<Winding, double>>* unfilteredCoils, Section section, uint8_t numberSections) {
    double sectionArea;

    if (!section.get_coordinate_system() || section.get_coordinate_system().value() == CoordinateSystem::CARTESIAN) {
        sectionArea = section.get_dimensions()[0] * section.get_dimensions()[1];
    }
    else {
        sectionArea = std::numbers::pi * pow(section.get_dimensions()[0], 2) * section.get_dimensions()[1] / 360;
    }

    for (size_t coilIndex = 0; coilIndex < (*unfilteredCoils).size(); ++coilIndex){
        auto wire = Coil::resolve_wire((*unfilteredCoils)[coilIndex].first);
        if (!Coil::resolve_wire((*unfilteredCoils)[coilIndex].first).get_conducting_area()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Conducting area is missing");
        }
        auto neededOuterAreaNoCompact = wire.get_maximum_outer_width() * wire.get_maximum_outer_height();

        neededOuterAreaNoCompact *= (*unfilteredCoils)[coilIndex].first.get_number_parallels() * (*unfilteredCoils)[coilIndex].first.get_number_turns() / static_cast<double>(numberSections);

        double areaProportion = neededOuterAreaNoCompact / sectionArea;
        _maximumOuterAreaProportion = std::max(_maximumOuterAreaProportion, areaProportion);

        // if (areaProportion > 1) {
        //     throw std::runtime_error("areaProportion cannot be bigger than 1");
        // }
    }
}

// Puts the best planar candidate of each track width and parallel count first (in score order), then the rest, so a
// cut to the first few keeps every width the wire adviser offered and the wound coils' losses pick among them (Alf
// 2026-11-12: its score cannot see the gap's fringing field, which can make a full-width track the hottest).
std::vector<std::pair<Winding, double>> WireAdviser::first_of_each_track_width(std::vector<std::pair<Winding, double>> candidates, size_t* numberTrackWidths) {
    std::vector<std::pair<Winding, double>> firstOfEachWidth, others;
    std::set<std::pair<double, int64_t>> seenWidths;
    for (auto& candidate : candidates) {
        auto candidateWire = std::get<Wire>(candidate.first.get_wire());
        const double trackWidth = resolve_dimensional_values(candidateWire.get_conducting_width().value());
        const auto key = std::pair<double, int64_t>{std::round(trackWidth * 1e7), candidate.first.get_number_parallels()};
        if (seenWidths.insert(key).second) {
            firstOfEachWidth.push_back(std::move(candidate));
        }
        else {
            others.push_back(std::move(candidate));
        }
    }
    if (numberTrackWidths) {
        *numberTrackWidths = firstOfEachWidth.size();
    }
    std::move(others.begin(), others.end(), std::back_inserter(firstOfEachWidth));
    return firstOfEachWidth;
}

std::vector<std::pair<Winding, double>> WireAdviser::get_advised_planar_wire(Winding winding,
                                                                                               Section section,
                                                                                               SignalDescriptor current,
                                                                                               double temperature,
                                                                                               uint8_t numberLayers,
                                                                                               size_t maximumNumberResults) {
    auto coilsWithScoring = create_planar_dataset(winding, section, current, temperature, numberLayers);

    logEntry("We start the search with " + std::to_string(coilsWithScoring.size()) + " wires", "WireAdviser", 3);

    coilsWithScoring = filter_by_effective_resistance(&coilsWithScoring, current, temperature);
    logEntry("There are " + std::to_string(coilsWithScoring.size()) + " planar wires after filtering by effective resistance.", "WireAdviser", 3);

    // WA-BUG-1 FIX: guard with harmonics check (matches get_advised_wire)
    if (current.get_harmonics()) {
        coilsWithScoring = filter_by_skin_losses_density(&coilsWithScoring, current, temperature);
        logEntry("There are " + std::to_string(coilsWithScoring.size()) + " planar wires after filtering by skin losses density.", "WireAdviser", 3);
    }

    coilsWithScoring = filter_by_proximity_factor(&coilsWithScoring, current, temperature);
    logEntry("There are " + std::to_string(coilsWithScoring.size()) + " planar wires after filtering by proximity factor.", "WireAdviser", 3);

    break_score_ties(&coilsWithScoring);
    // Every track width is kept, whatever maximumNumberResults: the wound coils' losses choose among them. The kept
    // ones are returned in score order, as every wire adviser result is.
    {
        size_t numberTrackWidths = 0;
        coilsWithScoring = first_of_each_track_width(std::move(coilsWithScoring), &numberTrackWidths);
        maximumNumberResults = std::max(maximumNumberResults, numberTrackWidths);
        if (coilsWithScoring.size() > maximumNumberResults) {
            coilsWithScoring.resize(maximumNumberResults);
        }
        std::stable_sort(coilsWithScoring.begin(), coilsWithScoring.end(), [](const std::pair<Winding, double>& left, const std::pair<Winding, double>& right) {
            return left.second > right.second;
        });
    }

    if (coilsWithScoring.size() > maximumNumberResults) {
        auto finalCoilsWithScoring = std::vector<std::pair<Winding, double>>(coilsWithScoring.begin(), coilsWithScoring.end() - (coilsWithScoring.size() - maximumNumberResults));
        set_maximum_area_proportion(&finalCoilsWithScoring, section, numberLayers);
        return finalCoilsWithScoring;
    }
    else {
        set_maximum_area_proportion(&coilsWithScoring, section, numberLayers);
    }


    return coilsWithScoring;
}

std::vector<std::pair<Winding, double>> WireAdviser::get_advised_wire(std::vector<Wire>* wires,
                                                                                        Winding winding,
                                                                                        Section section,
                                                                                        SignalDescriptor current,
                                                                                        double temperature,
                                                                                        uint8_t numberSections,
                                                                                        size_t maximumNumberResults){
    if (!activeWireAdviceMemo || activeWireAdviceMemo->registeredWires != wires) {
        return compute_advised_wire(wires, winding, section, current, temperature, numberSections, maximumNumberResults);
    }
    auto& memo = *activeWireAdviceMemo;
    // Every input of the advice (see WireAdviceMemoScope).
    std::string key = std::to_string(memo.registeredCatalogue);
    {
        json inputs;
        to_json(inputs["winding"], winding);
        to_json(inputs["section"], section);
        to_json(inputs["current"], current);
        inputs["temperature"] = exact_double_key(temperature);
        inputs["numberSections"] = numberSections;
        inputs["maximumNumberResults"] = maximumNumberResults;
        inputs["maximumEffectiveCurrentDensity"] = exact_double_key(_maximumEffectiveCurrentDensity);
        inputs["maximumNumberParallels"] = _maximumNumberParallels;
        if (_wireSolidInsulationRequirements) {
            to_json(inputs["wireSolidInsulationRequirements"], _wireSolidInsulationRequirements.value());
        }
        inputs["commonWireStandard"] = _commonWireStandard;
        inputs["wireToWireDistance"] = exact_double_key(_wireToWireDistance);
        inputs["borderToWireDistance"] = exact_double_key(_borderToWireDistance);
        inputs["synthesizeLitz"] = _synthesizeLitz;
        if (_synthesizeLitz) {
            // The litz create_dataset adds after the catalogue, built from the wire database.
            json synthesizedLitz = json::array();
            for (const auto& wire : synthesize_litz_candidates(current, temperature, _maximumEffectiveCurrentDensity, _commonWireStandard)) {
                json wireJson;
                to_json(wireJson, wire);
                synthesizedLitz.push_back(wireJson);
            }
            inputs["synthesizedLitz"] = synthesizedLitz;
        }
        inputs["settings"] = Settings::GetInstance().fingerprint();
        key += "|" + inputs.dump();
    }
    auto stored = memo.entries.find(key);
    if (stored != memo.entries.end()) {
        const auto& entry = stored->second;
        _maximumOuterAreaProportion = entry.maximumOuterAreaProportion;
        if (entry.realWindingPackingRefusals > 0) {
            if (_realWindingPackingRefusals == 0) {
                _firstRealWindingPackingRefusal = entry.firstRealWindingPackingRefusal;
            }
            _realWindingPackingRefusals += entry.realWindingPackingRefusals;
        }
        return entry.advisedWires;
    }
    // This call's own packing refusals, merged into the adviser's afterwards exactly as the filter merges them.
    const size_t refusalsBefore = _realWindingPackingRefusals;
    const std::string firstRefusalBefore = _firstRealWindingPackingRefusal;
    _realWindingPackingRefusals = 0;
    _firstRealWindingPackingRefusal.clear();
    auto merge_refusals = [&]() {
        const size_t refusalsOfThisCall = _realWindingPackingRefusals;
        std::string firstRefusalOfThisCall = _firstRealWindingPackingRefusal;
        _realWindingPackingRefusals = refusalsBefore + refusalsOfThisCall;
        _firstRealWindingPackingRefusal = refusalsBefore > 0 ? firstRefusalBefore : firstRefusalOfThisCall;
        return std::pair<size_t, std::string>{refusalsOfThisCall, std::move(firstRefusalOfThisCall)};
    };
    std::vector<std::pair<Winding, double>> advisedWires;
    try {
        advisedWires = compute_advised_wire(wires, winding, section, current, temperature, numberSections, maximumNumberResults);
    }
    catch (...) {
        merge_refusals();
        throw;
    }
    auto [refusalsOfThisCall, firstRefusalOfThisCall] = merge_refusals();
    memo.entries.emplace(std::move(key), WireAdviceMemoEntry{advisedWires, _maximumOuterAreaProportion, refusalsOfThisCall, std::move(firstRefusalOfThisCall)});
    return advisedWires;
}

std::vector<std::pair<Winding, double>> WireAdviser::compute_advised_wire(std::vector<Wire>* wires,
                                                                          Winding winding,
                                                                          Section section,
                                                                          SignalDescriptor current,
                                                                          double temperature,
                                                                          uint8_t numberSections,
                                                                          size_t maximumNumberResults){
    // WireAdviser instances are long-lived (CoilAdviser holds one across cores);
    // without this reset the reported maximum accumulates across advise calls.
    _maximumOuterAreaProportion = 0;
    auto coilsWithScoring = create_dataset(winding, wires, section, current, temperature);


    logEntry("We start the search with " + std::to_string(coilsWithScoring.size()) + " wires", "WireAdviser", 3);
    coilsWithScoring = filter_by_area_no_parallels(&coilsWithScoring, section);
    logEntry("There are " + std::to_string(coilsWithScoring.size()) + " after filtering by area no parallels.", "WireAdviser", 3);

    if (_wireSolidInsulationRequirements) {
        coilsWithScoring = filter_by_solid_insulation_requirements(&coilsWithScoring, _wireSolidInsulationRequirements.value());
        logEntry("There are " + std::to_string(coilsWithScoring.size()) + " after filtering by solid insulation.", "WireAdviser", 3);
    }

    auto tempCoilsWithScoring = filter_by_area_with_parallels(&coilsWithScoring, section, numberSections, false);
    logEntry("There are " + std::to_string(tempCoilsWithScoring.size()) + " after filtering by area with parallels.", "WireAdviser", 3);

    if (tempCoilsWithScoring.size() == 0) {
        coilsWithScoring = filter_by_area_with_parallels(&coilsWithScoring, section, numberSections, true);
        logEntry("There are " + std::to_string(coilsWithScoring.size()) + " after filtering by area with parallels, allowing not fitting.", "WireAdviser", 3);
    }
    else{
        coilsWithScoring = tempCoilsWithScoring;
    }

    if (is_polar(section)) {
        coilsWithScoring = filter_by_effective_resistance(&coilsWithScoring, current, temperature);
        logEntry("There are " + std::to_string(coilsWithScoring.size()) + " after filtering by effective resistance.", "WireAdviser", 3);

        // Skin losses density filter requires harmonics data
        if (current.get_harmonics()) {
            coilsWithScoring = filter_by_skin_losses_density(&coilsWithScoring, current, temperature);
            logEntry("There are " + std::to_string(coilsWithScoring.size()) + " after filtering by skin losses density.", "WireAdviser", 3);
        }

        coilsWithScoring = filter_by_proximity_factor(&coilsWithScoring, current, temperature);
        logEntry("There are " + std::to_string(coilsWithScoring.size()) + " after filtering by proximity factor.", "WireAdviser", 3);
    }
    else {
        coilsWithScoring = filter_by_section_losses(&coilsWithScoring, section, numberSections, current, temperature);
        logEntry("Scored " + std::to_string(coilsWithScoring.size()) + " wires by their estimated losses in the section.", "WireAdviser", 3);
    }

    // ABT #1177 (WP8, DFM rule R1): opt-in, default off. Prefers a wire that fills the section
    // in an even number of layers, so the winding does not end on a drag-back.
    if (Settings::GetInstance().get_wire_adviser_penalize_odd_layer_count()) {
        coilsWithScoring = filter_by_layer_parity(&coilsWithScoring, section);
        logEntry("Scored " + std::to_string(coilsWithScoring.size()) + " wires by layer parity (DFM rule R1).", "WireAdviser", 3);
    }

    break_score_ties(&coilsWithScoring, !is_polar(section));

    if (coilsWithScoring.size() > maximumNumberResults) {
        auto finalCoilsWithScoring = std::vector<std::pair<Winding, double>>(coilsWithScoring.begin(), coilsWithScoring.end() - (coilsWithScoring.size() - maximumNumberResults));
        set_maximum_area_proportion(&finalCoilsWithScoring, section, numberSections);
        return finalCoilsWithScoring;
    }
    else {
        set_maximum_area_proportion(&coilsWithScoring, section, numberSections);
    }


    return coilsWithScoring;
}

std::vector<std::pair<Winding, double>> WireAdviser::get_most_compact_wires(std::vector<Wire>* wires,
                                                                            Winding winding,
                                                                            Section section,
                                                                            SignalDescriptor current,
                                                                            double temperature) {
    auto candidates = create_dataset(winding, wires, section, current, temperature);
    if (_wireSolidInsulationRequirements) {
        candidates = filter_by_solid_insulation_requirements(&candidates, _wireSolidInsulationRequirements.value());
    }
    std::map<std::tuple<WireType, int64_t, int64_t>, size_t> mostCompactPerPacking;  // type, insulation layers, parallels
    for (size_t index = 0; index < candidates.size(); ++index) {
        auto& [candidate, score] = candidates[index];
        auto wire = Coil::resolve_wire(candidate);
        score = -(wire.get_maximum_outer_width() * wire.get_maximum_outer_height() * static_cast<double>(candidate.get_number_parallels()) *
                  static_cast<double>(candidate.get_number_turns()));
        const auto coating = wire.resolve_coating();
        const int64_t insulationLayers = coating && coating->get_number_layers() ? coating->get_number_layers().value() : 0;
        auto [kept, isFirst] = mostCompactPerPacking.emplace(std::tuple{wire.get_type(), insulationLayers, candidate.get_number_parallels()}, index);
        if (!isFirst && score > candidates[kept->second].second) {
            kept->second = index;
        }
    }
    std::vector<std::pair<Winding, double>> mostCompact;
    mostCompact.reserve(mostCompactPerPacking.size());
    for (const auto& [packing, index] : mostCompactPerPacking) {
        mostCompact.push_back(candidates[index]);
    }
    std::stable_sort(mostCompact.begin(), mostCompact.end(), [](const auto& left, const auto& right) { return left.second > right.second; });
    std::string names;
    for (const auto& [candidate, score] : mostCompact) {
        names += (names.empty() ? ": " : ", ") + std::to_string(candidate.get_number_parallels()) + " x " +
                 Coil::resolve_wire(candidate).get_name().value_or("unnamed wire");
    }
    logEntry("Most compact of " + std::to_string(candidates.size()) + " wires" + names, "WireAdviser", 3);
    return mostCompact;
}
} // namespace OpenMagnetics
