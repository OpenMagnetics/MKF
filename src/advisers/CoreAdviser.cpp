#include "processors/CurrentSignConvention.h"
#include "support/LogOnceScope.h"
#include "advisers/CoreAdviser.h"
#include "support/Utils.h"
#include "support/StableSortByIndex.h"
#include "advisers/CoreMaterialCrossReferencer.h"
#include "advisers/MagneticFilter.h"
#include "advisers/MagneticFilterInternal.h"
#include "advisers/CoreAdviserInternal.h"      // log_stage/log_pruned, make_sinusoidal_excitation, CoreLossesModelPair
#include "constructive_models/Bobbin.h"
#include "physical_models/CoreTemperature.h"
#include "physical_models/ComplexPermeability.h"
#include "physical_models/MagnetizingInductance.h"
#include "support/CoilMesher.h"
#include "constructive_models/NumberTurns.h"
#include "constructive_models/Wire.h"
#include "constructive_models/Insulation.h"
#include "constructive_models/Bobbin.h"
#include <algorithm>
#include <cctype>
#include <set>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <cfloat>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <execution>
#include <magic_enum_utility.hpp>
#include <list>
#include <cmrc/cmrc.hpp>
#include "support/Exceptions.h"
#include "support/Logger.h"
#include "support/Settings.h"

CMRC_DECLARE(data);


namespace OpenMagnetics {

double resolve_maximum_design_temperature(Inputs& inputs) {
    auto operatingTemperature = inputs.get_design_requirements().get_operating_temperature();
    if (operatingTemperature) {
        return resolve_dimensional_values(operatingTemperature.value(), DimensionalValues::MAXIMUM);
    }
    return Settings::GetInstance().get_core_adviser_maximum_temperature();
}

namespace {
// ABT #153: marker appended to a result's manufacturer reference and core name
// when the synthetic STANDARD_CORES catalogue produced nothing and the adviser
// fell through to the AVAILABLE_CORES manufacturer catalogue. The whole point of
// the STANDARD_CORES catalogue is a broad synthesised set, yet it only pairs
// ferrite materials with concentric (E/U/PQ…) shapes and powder materials with
// toroids — so an off-the-shelf powder concentric core (e.g. a Kool Mµ E-core,
// the natural pick for a high-energy line-frequency PFC boost inductor) is never
// synthesised, even though AVAILABLE_CORES lists exactly such parts. Rather than
// returning "no core can be advised", fall through to the real manufacturer
// catalogue and TAG every result so the mode substitution is explicit in the
// returned MAS — never a silent fallback (house rule).
const std::string kAvailableFallbackTag =
    " [advised from available-cores catalogue: no standard core met this spec]";

void tag_results_as_available_fallback(std::vector<std::pair<Mas, double>>& results) {
    for (auto& [mas, scoring] : results) {
        auto& magnetic = mas.get_mutable_magnetic();
        if (magnetic.get_manufacturer_info()) {
            auto info = magnetic.get_manufacturer_info().value();
            info.set_reference(info.get_reference().value_or("unnamed") + kAvailableFallbackTag);
            magnetic.set_manufacturer_info(info);
        }
        auto& core = magnetic.get_mutable_core();
        core.set_name(core.get_name().value_or("unnamed") + kAvailableFallbackTag);
    }
}
}  // namespace


void CoreAdviser::set_unique_core_shapes(bool value) {
    _uniqueCoreShapes = value;
}

bool CoreAdviser::get_unique_core_shapes() {
    return _uniqueCoreShapes;
}

void CoreAdviser::set_application(MAS::MagneticApplication value) {
    _application = value;
}

MAS::MagneticApplication CoreAdviser::get_application() {
    return _application;
}

void CoreAdviser::set_mode(CoreAdviser::CoreAdviserModes value) {
    _mode = value;
}

CoreAdviser::CoreAdviserModes CoreAdviser::get_mode() {
    return _mode;
}

void CoreAdviser::set_weights(std::map<CoreAdviserFilters, double> weights) {
    _weights = weights;
}

void CoreAdviser::FilterScoringStore::record(MagneticFilters filter, CoreAdviserFilters bucket, double weight,
                                             std::map<std::string, bool> configuration, bool halfWeightWhenAllEqual,
                                             const std::vector<std::string>& references, const std::vector<double>& rawValues) {
    if (references.size() != rawValues.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "CoreAdviser: filter " + std::string(magic_enum::enum_name(filter)) + " gave " + std::to_string(rawValues.size()) +
            " raw values for " + std::to_string(references.size()) + " candidates");
    }
    if (!configuration.contains("invert") || !configuration.contains("log")) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "CoreAdviser: no normalisation configuration (invert, log) for the bucket of filter " + std::string(magic_enum::enum_name(filter)));
    }
    auto& groupRecords = records[group];
    auto found = groupRecords.find(filter);
    if (found == groupRecords.end()) {
        FilterScoring scoring{bucket, weight, configuration.at("invert"), configuration.at("log"), halfWeightWhenAllEqual, {}};
        found = groupRecords.emplace(filter, std::move(scoring)).first;
        order[group].push_back(filter);
    }
    else {
        const auto& existing = found->second;
        if (existing.bucket != bucket || existing.weight != weight || existing.invert != configuration.at("invert") ||
            existing.log != configuration.at("log") || existing.halfWeightWhenAllEqual != halfWeightWhenAllEqual) {
            // One filter, one way of scoring per pool, or its scores cannot be put on one scale.
            throw CalculationException(ErrorCode::CALCULATION_ERROR,
                "CoreAdviser: filter " + std::string(magic_enum::enum_name(filter)) + " scored one pool with two weights (" +
                std::to_string(existing.weight) + " and " + std::to_string(weight) + ") or two normalisations");
        }
    }
    ++numberPools[group][filter];
    for (size_t index = 0; index < references.size(); ++index) {
        if (std::isnan(rawValues[index])) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR,
                "CoreAdviser: filter " + std::string(magic_enum::enum_name(filter)) + " gave a NaN for " + references[index]);
        }
        // A candidate scored again (the stacked search, the retry without pruning) is the same
        // candidate: its latest value is the one it was kept with.
        found->second.rawValues[references[index]] = rawValues[index];
    }
}

void CoreAdviser::FilterScoringStore::inherit(const std::string& parentReference, const std::string& childReference) {
    for (auto& [recordGroup, groupRecords] : records) {
        for (auto& [filter, scoring] : groupRecords) {
            auto parent = scoring.rawValues.find(parentReference);
            if (parent != scoring.rawValues.end()) {
                scoring.rawValues[childReference] = parent->second;
            }
        }
    }
}

std::map<CoreAdviser::RankingGroup, std::map<MagneticFilters, std::map<std::string, double>>> CoreAdviser::FilterScoringStore::normalised() const {
    std::map<RankingGroup, std::map<MagneticFilters, std::map<std::string, double>>> result;
    for (const auto& [recordGroup, groupRecords] : records) {
        for (const auto& [filter, scoring] : groupRecords) {
            std::vector<std::string> references;
            std::vector<double> values;
            references.reserve(scoring.rawValues.size());
            values.reserve(scoring.rawValues.size());
            for (const auto& [reference, value] : scoring.rawValues) {
                references.push_back(reference);
                values.push_back(value);
            }
            // The same normalisation the filter applied to its batch (OpenMagnetics::normalize_scoring),
            // over every candidate it scored.
            std::vector<double> normalisedValues;
            const bool allEqual = !values.empty() &&
                                  *std::min_element(values.begin(), values.end()) == *std::max_element(values.begin(), values.end());
            if (scoring.halfWeightWhenAllEqual && allEqual) {
                normalisedValues.assign(values.size(), scoring.weight * 0.5);
            }
            else {
                normalisedValues = OpenMagnetics::normalize_scoring(values, scoring.weight, scoring.invert, scoring.log);
            }
            auto& filterResult = result[recordGroup][filter];
            for (size_t index = 0; index < references.size(); ++index) {
                filterResult[references[index]] = normalisedValues[index];
            }
        }
    }
    return result;
}

double CoreAdviser::FilterScoringStore::total(const std::string& reference,
                                              const std::map<RankingGroup, std::map<MagneticFilters, std::map<std::string, double>>>& normalisedScorings) const {
    double sum = 0;  // a candidate's score starts at 0 (create_magnetic_dataset)
    bool scored = false;
    auto addGroup = [&](RankingGroup addedGroup) {
        auto groupOrder = order.find(addedGroup);
        auto groupScorings = normalisedScorings.find(addedGroup);
        if (groupOrder == order.end() || groupScorings == normalisedScorings.end()) {
            return;
        }
        for (auto filter : groupOrder->second) {
            const auto& filterScorings = groupScorings->second.at(filter);
            auto found = filterScorings.find(reference);
            if (found != filterScorings.end()) {
                sum += found->second;
                scored = true;
            }
        }
    };
    addGroup(RankingGroup::ALL_CANDIDATES);
    addGroup(RankingGroup::GAPPED_CORES);
    addGroup(RankingGroup::TOROIDAL_CORES);
    if (!scored) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "CoreAdviser: no filter scored candidate " + reference + ", so it cannot be ranked");
    }
    return sum;
}

std::string CoreAdviser::result_identity(const Magnetic& magnetic) {
    auto numberStacks = magnetic.get_core().get_functional_description().get_number_stacks();
    return magnetic.get_reference() + " | stacks " + (numberStacks ? std::to_string(numberStacks.value()) : std::string("unset"));
}

void CoreAdviser::note_scoring_reference(const Magnetic& result, const std::string& scoringReference) {
    auto [found, inserted] = _scoringReferenceOfResult.emplace(result_identity(result), ScoredResult{result.get_reference(), scoringReference});
    if (!inserted && found->second.scoringReference != scoringReference) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR,
            "CoreAdviser: two returned parts named " + result.get_reference() + " were scored as different candidates (" +
            found->second.scoringReference + ", " + scoringReference + "); they cannot be told apart in the ranking");
    }
}

void CoreAdviser::rank_on_common_scale(std::vector<std::pair<Mas, double>>& results, size_t begin, size_t end) {
    if (begin > end || end > results.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "CoreAdviser: rank_on_common_scale range out of the results");
    }
    if (begin == end) {
        return;
    }
    const auto normalisedScorings = _filterScorings.normalised();
    for (size_t index = begin; index < end; ++index) {
        const auto& magnetic = results[index].first.get_magnetic();
        auto scored = _scoringReferenceOfResult.find(result_identity(magnetic));
        if (scored == _scoringReferenceOfResult.end()) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR,
                "CoreAdviser: returned part " + magnetic.get_reference() + " has no record of the candidate it was scored as");
        }
        results[index].second = _filterScorings.total(scored->second.scoringReference, normalisedScorings);
    }
    std::stable_sort(results.begin() + static_cast<std::ptrdiff_t>(begin), results.begin() + static_cast<std::ptrdiff_t>(end),
                     [](const std::pair<Mas, double>& left, const std::pair<Mas, double>& right) {
                         return left.second > right.second;
                     });
}

std::map<std::string, std::map<MagneticFilters, double>> CoreAdviser::get_filter_scorings() {
    std::map<std::string, std::map<MagneticFilters, double>> perCandidate;
    for (const auto& [recordGroup, groupScorings] : _filterScorings.normalised()) {
        for (const auto& [filter, filterScorings] : groupScorings) {
            for (const auto& [reference, scoring] : filterScorings) {
                perCandidate[reference][filter] = scoring;
            }
        }
    }
    // A returned part is renamed after it is scored (post_process_core): list it under its name too.
    for (const auto& [identity, scored] : _scoringReferenceOfResult) {
        auto found = perCandidate.find(scored.scoringReference);
        if (found != perCandidate.end() && scored.resultReference != scored.scoringReference) {
            auto scorings = found->second;
            perCandidate[scored.resultReference] = std::move(scorings);
        }
    }
    return perCandidate;
}

size_t CoreAdviser::get_number_scored_pools(RankingGroup group, MagneticFilters filter) const {
    auto groupPools = _filterScorings.numberPools.find(group);
    if (groupPools == _filterScorings.numberPools.end()) {
        return 0;
    }
    auto pools = groupPools->second.find(filter);
    return pools == groupPools->second.end() ? 0 : pools->second;
}

std::map<std::string, std::map<CoreAdviser::CoreAdviserFilters, double>> CoreAdviser::get_scorings(bool weighted){
    // ABT #3066: per bucket, the SUM of the scores of its filters (area product, fringing, inductance,
    // losses and temperature all count as EFFICIENCY), each on the common scale; it used to be the
    // last filter's batch-relative score. Then, as before, rescaled over the candidates to [0, 1]
    // (or [0, the bucket's weight] when weighted).
    std::map<MagneticFilters, CoreAdviserFilters> bucketOfFilter;
    for (const auto& [recordGroup, groupRecords] : _filterScorings.records) {
        for (const auto& [filter, scoring] : groupRecords) {
            bucketOfFilter[filter] = scoring.bucket;
        }
    }
    std::map<CoreAdviserFilters, std::map<std::string, double>> perBucket;
    for (const auto& [reference, scoringPerFilter] : get_filter_scorings()) {
        for (const auto& [filter, scoring] : scoringPerFilter) {
            perBucket[bucketOfFilter.at(filter)][reference] += scoring;
        }
    }
    std::map<std::string, std::map<CoreAdviser::CoreAdviserFilters, double>> swappedScorings;
    for (auto& [bucket, aux] : perBucket) {
        auto normalizedScorings = OpenMagnetics::normalize_scoring(aux, weighted? _weights[bucket] : 1, false, false);
        for (auto& [name, scoring] : aux) {
            swappedScorings[name][bucket] = normalizedScorings[name];
        }
    }
    return swappedScorings;
}

std::vector<double> normalize_scoring(std::vector<std::pair<Magnetic, double>>* magneticsWithScoring, std::vector<double> newScoring, double weight, std::map<std::string, bool> filterConfiguration) {
    auto normalizedScorings = OpenMagnetics::normalize_scoring(newScoring, weight, filterConfiguration);

    for (size_t i = 0; i < (*magneticsWithScoring).size(); ++i) {
        (*magneticsWithScoring)[i].second += normalizedScorings[i];
    }

    // stable_sort((*magneticsWithScoring).begin(), (*magneticsWithScoring).end(), [](std::pair<Magnetic, double>& b1, std::pair<Magnetic, double>& b2) {
    //     return b1.second > b2.second;
    // });

    return normalizedScorings;
}

void sort_magnetics_by_scoring(std::vector<std::pair<Magnetic, double>>* magneticsWithScoring) {
    stable_sort_by_index(*magneticsWithScoring, [](const std::pair<Magnetic, double>& b1, const std::pair<Magnetic, double>& b2) {
        return b1.second > b2.second;
    }); // F12 FIX: stable_sort for reproducible results
}



void CoreAdviser::note_empty(EmptyAdviceCause cause) {
    if (std::find(_emptyAdvice.begin(), _emptyAdvice.end(), cause) == _emptyAdvice.end()) {
        _emptyAdvice.push_back(cause);
    }
}

void CoreAdviser::note_stage(const std::string& stage, size_t count, std::optional<EmptyAdviceCause> cause) {
    log_stage(stage, count);
    if (count == 0 && _stagePool > 0 && cause) {
        note_empty(cause.value());
    }
    _stagePool = count;
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(Inputs inputs, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);
    std::map<CoreAdviserFilters, double> weights;
    magic_enum::enum_for_each<CoreAdviserFilters>([&] (auto val) {
        CoreAdviserFilters filter = val;
        weights[filter] = 1.0;
    });
    return get_advised_core(inputs, weights, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(
        Inputs inputs,
        std::map<CoreAdviserFilters, double> weights,
        size_t maximumNumberResults,
        const LibraryContext* ctx,
        const AdviserConstraints& constraints) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);
    // Apply per-call library override (RAII swap on the global *Database maps).
    auto scope = ctx ? ctx->applyScoped() : LibraryContext::Scope{};

    if (constraints.empty()) {
        return get_advised_core(inputs, weights, maximumNumberResults);
    }
    struct CoilStageConstraintsGuard {
        AdviserConstraints& current;
        AdviserConstraints before;
        ~CoilStageConstraintsGuard() { current = before; }
    } coilStageConstraintsGuard{_coilStageConstraints, _coilStageConstraints};
    _coilStageConstraints = constraints;

    // Type pre-filter at the top of the pipeline. Only AVAILABLE_CORES mode
    // operates on explicit Core instances; STANDARD_CORES / CUSTOM_CORES
    // expand from shape lists, so the shape-family filter is applied by
    // filtering coreShapeDatabase indirectly via constraints on the cores
    // dataset later in the flow (see filter inside the shapes branch).
    if (get_mode() == CoreAdviserModes::AVAILABLE_CORES) {
        if (coreDatabase.empty() && !LibraryContext::Scope::anyActive()) {
            load_cores();
        }
        auto filtered = filterCoresByConstraints(coreDatabase, constraints);
        if (filtered.empty()) {
            note_empty(EmptyAdviceCause{EmptyAdviceReason::NO_CORES_IN_CATALOGUE, std::nullopt});
            return {};
        }
        return get_advised_core(inputs, weights, &filtered, maximumNumberResults);
    }

    if (get_mode() == CoreAdviserModes::STANDARD_CORES) {
        if (coreMaterialDatabase.empty()) load_core_materials();
        if (coreShapeDatabase.empty())    load_core_shapes();

        std::vector<MAS::CoreShape> shapes;
        std::set<std::string> seen;
        for (auto& [key, shape] : coreShapeDatabase) {
            if (!constraints.shapeFamily.empty()
                && !acceptsCoreShapeFamily(constraints.shapeFamily, shape.get_family())) {
                continue;
            }
            auto canonical = shape.get_name().value_or("");
            if (canonical.empty() || !seen.insert(canonical).second) continue;
            shapes.push_back(shape);
        }
        // Material-type constraint is applied later in the pipeline by
        // add_powder_materials / add_ferrite_materials_by_losses; for now we
        // pass the trimmed shape set in and rely on the existing material
        // selection logic. (Future refinement: thread coreMaterialType into
        // those helpers explicitly.)
        if (shapes.empty()) {
            note_empty(EmptyAdviceCause{EmptyAdviceReason::NO_CORES_IN_CATALOGUE, std::nullopt});
            return {};
        }
        _weights = weights; // the shapes overload consumes _weights
        return get_advised_core(inputs, &shapes, maximumNumberResults);
    }

    // CUSTOM_CORES and any other mode: fall back to default flow (constraints
    // do not currently affect synthetic shape generation).
    return get_advised_core(inputs, weights, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(Inputs inputs, std::map<CoreAdviserFilters, double> weights, size_t maximumNumberResults){
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);
    if (get_mode() == CoreAdviserModes::AVAILABLE_CORES) {
        if (coreDatabase.empty() && !LibraryContext::Scope::anyActive()) {
            load_cores();
        }
        return get_advised_core(inputs, weights, &coreDatabase, maximumNumberResults);
    }
    else if (get_mode() == CoreAdviserModes::STANDARD_CORES) {
        if (coreMaterialDatabase.empty()) {
            load_core_materials();
        }
        if (coreShapeDatabase.empty()) {
            load_core_shapes();
        }
        std::vector<MAS::CoreShape> shapes;
        // Phase 1 fix: coreShapeDatabase is keyed by canonical-name AND by
        // each alias (see Utils.cpp:255-260), so a naive iteration yields the
        // same CoreShape (1 + #aliases) times. That was the root cause of
        // CoreAdviser STANDARD_CORES × POWER returning duplicate top-N
        // entries with identical names and scores (e.g. three copies of
        // "95 PQ 27/15 gapped 0.36 mm" in slots 0-2). Dedupe by canonical
        // shape.get_name() before feeding the dataset builder.
        std::set<std::string> seenShapeNames;
        for (auto& [key, shape] : coreShapeDatabase) {
            auto canonical = shape.get_name().value_or("");
            if (canonical.empty()) {
                throw std::runtime_error("CoreShape in coreShapeDatabase has no name");
            }
            if (!seenShapeNames.insert(canonical).second) {
                continue;
            }
            shapes.push_back(shape);
        }
        _weights = weights; // the shapes overload consumes _weights
        auto standardResults = get_advised_core(inputs, &shapes, maximumNumberResults);
        // ABT #153: if the synthetic standard-core catalogue served the design,
        // return it. Otherwise (a POWER design the standard synthesis cannot
        // build — see kAvailableFallbackTag) fall through to the AVAILABLE_CORES
        // manufacturer catalogue and tag the results loudly instead of returning
        // an empty set ("No core can be advised. You are on your own.").
        if (!standardResults.empty() || get_application() != MAS::MagneticApplication::POWER) {
            return standardResults;
        }
        logEntry("STANDARD_CORES synthesis returned no candidates for this power design; "
                 "falling through to the AVAILABLE_CORES manufacturer catalogue "
                 "(results are tagged to make the mode substitution explicit).", "CoreAdviser", 1);
        if (coreDatabase.empty() && !LibraryContext::Scope::anyActive()) {
            load_cores();
        }
        // ABT #3066: the standard search returned nothing; its scores are not a pool the catalogue's
        // parts are ranked against.
        _filterScorings.clear();
        _scoringReferenceOfResult.clear();
        auto fallbackResults = get_advised_core(inputs, weights, &coreDatabase, maximumNumberResults);
        tag_results_as_available_fallback(fallbackResults);
        return fallbackResults;
    }
    else if (get_mode() == CoreAdviserModes::CUSTOM_CORES) {
        if (coreMaterialDatabase.empty()) {
            load_core_materials();
        }
        if (coreShapeDatabase.empty()) {
            load_core_shapes();
        }
        auto customShapes = create_custom_core_shapes(inputs);
        _weights = weights; // the shapes overload consumes _weights
        return get_advised_core(inputs, &customShapes, maximumNumberResults);
    }
    else {
        throw NotImplementedException("Unknown CoreAdviserMode");
    }
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(Inputs inputs, std::vector<Core>* cores, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);
    std::map<CoreAdviserFilters, double> weights;
    magic_enum::enum_for_each<CoreAdviserFilters>([&] (auto val) {
        CoreAdviserFilters filter = val;
        weights[filter] = 1.0;
    });
    return get_advised_core(inputs, weights, cores, maximumNumberResults);
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(Inputs inputs, std::vector<Core>* cores, size_t maximumNumberResults, size_t maximumNumberCores) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);
    std::map<CoreAdviserFilters, double> weights;
    magic_enum::enum_for_each<CoreAdviserFilters>([&] (auto val) {
        CoreAdviserFilters filter = val;
        weights[filter] = 1.0;
    });
    return get_advised_core(inputs, weights, cores, maximumNumberResults, maximumNumberCores);
}

// The adviser pipeline needs each excitation's DERIVED current data — effectiveFrequency drives
// the wire adviser's skin-depth work, rms its current density. Those are computed by
// Inputs::process(), which the json constructor runs by default; an Inputs assembled field by
// field carries only what the caller filled in, and nothing derives the rest until process() is
// called. Without this check the omission surfaced several layers down, as
// "[INVALID_WIRE_DATA] Current is missing effective frequency" out of Wire — naming neither the
// winding, nor the operating point, nor the thing the caller actually needed to do.
static void throw_if_inputs_are_not_processed(Inputs& inputs) {
    auto operatingPoints = inputs.get_operating_points();
    for (size_t operatingPointIndex = 0; operatingPointIndex < operatingPoints.size(); ++operatingPointIndex) {
        auto excitations = operatingPoints[operatingPointIndex].get_excitations_per_winding();
        for (size_t windingIndex = 0; windingIndex < excitations.size(); ++windingIndex) {
            auto& excitation = excitations[windingIndex];
            if (!excitation.get_current()) {
                continue;  // a voltage-only excitation is completed later, from the inductance
            }
            std::string where = describe_operating_point_for_people(operatingPoints[operatingPointIndex], operatingPointIndex) +
                                ", winding " + std::to_string(windingIndex + 1) +
                                (excitation.get_name() ? " ('" + excitation.get_name().value() + "')" : std::string());
            auto missing = [&](const std::string& field) {
                return InvalidInputException(ErrorCode::MISSING_DATA,
                    "CoreAdviser needs the processed current data for " + where + ", but " + field +
                    " is missing. These values are derived, not supplied: call Inputs::process() "
                    "before advising (the json Inputs constructor does this for you).");
            };
            if (!excitation.get_current()->get_processed()) {
                throw missing("the whole processed block");
            }
            if (!excitation.get_current()->get_processed()->get_effective_frequency()) {
                throw missing("effectiveFrequency");
            }
            if (!excitation.get_current()->get_processed()->get_rms()) {
                throw missing("rms");
            }
        }
    }
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(Inputs inputs, std::map<CoreAdviserFilters, double> weights, std::vector<Core>* cores, size_t maximumNumberResults, size_t maximumNumberCores) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);

    throw_if_inputs_are_not_processed(inputs);

    // ABT #4101: the batches are ranked together below, so each is post-processed in full.
    struct SufficientNumberResultsGuard {
        std::optional<size_t>& current;
        std::optional<size_t> before;
        ~SufficientNumberResultsGuard() { current = before; }
    } sufficientNumberResultsGuard{_sufficientNumberResults, _sufficientNumberResults};
    _sufficientNumberResults = std::nullopt;

    std::vector<std::pair<Mas, double>> results;


    for(size_t i = 0; i < (*cores).size(); i += maximumNumberCores) {
        auto last = std::min((*cores).size(), i + maximumNumberCores);
        std::vector<Core> partialCores;
        partialCores.reserve(last - i);

        // ABT #164: COPY (not move) the batch out of the caller's vector. The
        // batching entry point is fed &coreDatabase (the process-shared core
        // catalog) by get_advised_core(...) above, so moving elements out gutted
        // the shared database for every subsequent caller — even a sequential
        // same-thread reuse — and silently corrupted the parallel fan-out. The
        // extra memory is bounded to ONE batch (<= maximumNumberCores cores),
        // transient per iteration, not a full-database copy.
        std::copy((*cores).begin() + i, (*cores).begin() + last, std::back_inserter(partialCores));

        auto partialResult = get_advised_core(inputs, weights, &partialCores, maximumNumberResults);
        std::move(partialResult.begin(), partialResult.end(), std::back_inserter(results));
    }

    // ABT #3066: each batch scored its parts against its own cores; ranked together, on one scale.
    rank_on_common_scale(results, 0, results.size());

    if (results.size() > maximumNumberResults) {
        results = std::vector<std::pair<Mas, double>>(results.begin(), results.end() - (results.size() - maximumNumberResults));
    }
    return results;
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(Inputs inputs, std::map<CoreAdviserFilters, double> weights, std::vector<Core>* cores, size_t maximumNumberResults){
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);
    // ABT #1718: the loss filters integrate the primary voltage of every candidate; an unbalanced
    // voltage is rejected once, here, instead of culling every core.
    Inputs::check_adviser_inputs_volt_second_balance(inputs);
    CurrentSignConvention::check_adviser_inputs(inputs);  // ABT #3527
    _weights = weights;
 
    size_t maximumMagneticsAfterFiltering = settings.get_core_adviser_maximum_magnetics_after_filtering();
    std::vector<std::pair<Magnetic, double>> magnetics;

    log_probe("entering create_magnetic_dataset", cores->size());
    magnetics = create_magnetic_dataset(inputs, cores, false);
    log_probe("create_magnetic_dataset", magnetics.size());

    // logEntry("We start the search with " + std::to_string(magnetics.size()) + " magnetics for the first filter, culling to " + std::to_string(maximumMagneticsAfterFiltering) + " for the remaining filters.", "CoreAdviser");
    // logEntry("We don't include stacks of cores in our search.", "CoreAdviser");
    std::vector<std::pair<Mas, double>> filteredMagnetics;
    
    if (get_application() == MAS::MagneticApplication::POWER) {
        filteredMagnetics = filter_available_cores_power_application(&magnetics, inputs, weights, maximumMagneticsAfterFiltering, maximumNumberResults);
        if (filteredMagnetics.size() >= maximumNumberResults || _stoppedAtSufficientNumberResults) {
            return filteredMagnetics;
        }

        auto globalIncludeStacks = settings.get_core_adviser_include_stacks();
        if (globalIncludeStacks) {
            expand_magnetic_dataset_with_stacks(inputs, cores, &magnetics);
        }

        logEntry("First attempt produced not enough results, so now we are searching again with " + std::to_string(magnetics.size()) + " magnetics, including up to " + std::to_string(defaults.coreAdviserMaximumNumberStacks) + " cores stacked when possible.", "CoreAdviser", 2);
        // The stacked pool is up to coreAdviserMaximumNumberStacks times the single-core
        // one, so scale the score-cull by the same factor. This used to be the WHOLE pool
        // (maximumMagneticsAfterFiltering = magnetics.size()), which disabled the cull
        // altogether: every candidate (8514 single cores on a Weinberg transformer, 60887
        // with stacks) was gapped, sized and saturation-checked, which took minutes, peaked
        // near 8 GB natively and ran the browser engine out of memory (std::bad_alloc).
        maximumMagneticsAfterFiltering = std::min<size_t>(magnetics.size(),
            maximumMagneticsAfterFiltering * defaults.coreAdviserMaximumNumberStacks);
        auto widerSearchMagnetics = filter_available_cores_power_application(&magnetics, inputs, weights, maximumMagneticsAfterFiltering, maximumNumberResults);

        // Merge both searches. The wider search is a RETRY for more results, not a
        // replacement: its pre-loss cap ranks a 5x larger pool by cost/size score, so it can
        // cull designs the first search had already validated (No_Toroids_Two_Windings: the
        // first search returned 9 cores under the temperature limit, the wider one 1). Returning
        // only the wider search therefore made the adviser return FEWER designs after asking for
        // more. Both lists are fully post-processed, valid designs: rank them together by
        // score, drop the duplicates (a single core both searches returned), cut to the limit.
        const bool uniqueShapes = get_unique_core_shapes();
        auto mergeKey = [&](const std::pair<Mas, double>& result) {
            const auto& magnetic = result.first.get_magnetic();
            if (uniqueShapes) {
                return unique_core_shape_key(magnetic.get_core(), /*stacksAreDistinctShapes=*/true);  // the available-cores (stock) search
            }
            if (!magnetic.get_manufacturer_info() || !magnetic.get_manufacturer_info()->get_reference()) {
                throw std::runtime_error("CoreAdviser: cannot merge the stacked search with the first one: an advised magnetic has no reference to identify it by");
            }
            return magnetic.get_manufacturer_info()->get_reference().value();
        };
        std::move(widerSearchMagnetics.begin(), widerSearchMagnetics.end(), std::back_inserter(filteredMagnetics));
        // ABT #3066: the two searches scored their parts against different pools; ranked together,
        // on one scale (stable: the first search's copy of a part both returned stays the one kept).
        rank_on_common_scale(filteredMagnetics, 0, filteredMagnetics.size());
        std::vector<std::pair<Mas, double>> mergedMagnetics;
        std::set<std::string> usedKeys;
        for (auto& result : filteredMagnetics) {
            if (mergedMagnetics.size() >= maximumNumberResults) {
                break;
            }
            if (usedKeys.insert(mergeKey(result)).second) {
                mergedMagnetics.push_back(std::move(result));
            }
        }
        return mergedMagnetics;
    }
    else {
        filteredMagnetics = filter_available_cores_suppression_application(&magnetics, inputs, weights, maximumMagneticsAfterFiltering, maximumNumberResults);
        return filteredMagnetics;
    }
}

std::vector<std::pair<Mas, double>> CoreAdviser::get_advised_core(Inputs inputs, std::vector<CoreShape>* shapes, size_t maximumNumberResults) {
    LossSolveMemoScope lossSolveMemoScope;  // exact repeats of a loss solve are answered from this run's memo
    CandidateMemoScope candidateMemoScope;  // and a candidate's turns seeding and loss-filter verdict (ABT #2244)
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per advise (ABT #2160)
    AdviseScoringScope adviseScoringScope(*this);
    throw_if_inputs_are_not_processed(inputs);
    Inputs::check_adviser_inputs_volt_second_balance(inputs);  // ABT #1718
    CurrentSignConvention::check_adviser_inputs(inputs);  // ABT #3527
    auto globalIncludeStacks = settings.get_core_adviser_include_stacks();
    auto magnetics = create_magnetic_dataset(inputs, shapes, globalIncludeStacks);

    size_t maximumMagneticsAfterFiltering = settings.get_core_adviser_maximum_magnetics_after_filtering();
    if (get_application() == MAS::MagneticApplication::POWER) {
        return filter_standard_cores_power_application(&magnetics, inputs, _weights, maximumMagneticsAfterFiltering, maximumNumberResults);
    }
    else {
        return filter_standard_cores_interference_suppression_application(&magnetics, inputs, _weights, maximumMagneticsAfterFiltering, maximumNumberResults);
    }
}

}