#include "constructive_models/Core.h"
#include "physical_models/InitialPermeability.h"
#include "advisers/CoreMaterialCrossReferencer.h"
#include "advisers/CrossReferencerCommon.h"
#include "Defaults.h"
#include "support/Settings.h"
#include <algorithm>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <cfloat>
#include <cmath>
#include <string>
#include <vector>
#include <execution>
#include <magic_enum_utility.hpp>
#include <list>
#include <set>
#include <cmrc/cmrc.hpp>
#include "support/Exceptions.h"
#include "support/Logger.h"

CMRC_DECLARE(data);


namespace OpenMagnetics {


std::map<std::string, std::map<CoreMaterialCrossReferencerFilters, double>> CoreMaterialCrossReferencer::get_scorings(bool weighted){
    // Phase 7 (Option D): same inline log-normalisation as CoreCross
    // Referencer::get_scorings was duplicated here. Both bodies now
    // forward to CrossReferencerCommon.h::compute_normalized_scorings.
    // The new common path includes this file's NaN-guard fixes plus
    // CCR's data-relative floor (B8/F4) and named-constant neutral
    // score (was 0.5 hardcoded here).
    return compute_normalized_scorings<CoreMaterialCrossReferencerFilters>(
        _scorings, _filterConfiguration, _weights, weighted);
}

void normalize_scoring(std::vector<std::pair<CoreMaterial, double>>* rankedCoreMaterials, std::vector<double>* newScoring, double weight, std::map<std::string, bool> filterConfiguration) {
    // Phase 3 (F2+F3): forwards to the shared templated implementation
    // in CrossReferencerCommon.h. CoreCrossReferencer carried a
    // byte-identical second copy; both fix histories (F5/B8/XC-6/F12)
    // now live in one place.
    normalize_scoring<CoreMaterial>(rankedCoreMaterials, newScoring, weight, filterConfiguration);
}

std::map<std::string, std::map<CoreMaterialCrossReferencerFilters, double>> CoreMaterialCrossReferencer::get_scored_values(){
    std::map<std::string, std::map<CoreMaterialCrossReferencerFilters, double>> swappedScoredValues;
    for (auto& [filter, aux] : _scoredValues) {
        auto filterConfiguration = _filterConfiguration[filter];

        for (auto& [name, scoredValue] : aux) {
            swappedScoredValues[name][filter] = scoredValue;
        }
    }
    return swappedScoredValues;
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::MagneticCoreFilterInitialPermeability::filter_core_materials(std::vector<std::pair<CoreMaterial, double>>* unfilteredCoreMaterials, CoreMaterial referenceCoreMaterial, double temperature, double weight) {
    if (weight <= 0) {
        return *unfilteredCoreMaterials;
    }
    std::vector<double> newScoring;
    OpenMagnetics::InitialPermeability initialPermeability;

    double referenceInitialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(referenceCoreMaterial, temperature, std::nullopt, std::nullopt);
    add_scored_value("Reference", CoreMaterialCrossReferencerFilters::INITIAL_PERMEABILITY, referenceInitialPermeabilityValueWithTemperature);


    std::vector<std::pair<CoreMaterial, double>> filteredCoreMaterialsWithScoring;
    for (size_t coreMaterialIndex = 0; coreMaterialIndex < (*unfilteredCoreMaterials).size(); ++coreMaterialIndex){
        CoreMaterial coreMaterial = (*unfilteredCoreMaterials)[coreMaterialIndex].first;

        // ABT #1739: a candidate with no mu_i data at this temperature (below its Curie point but
        // outside its mu_i(T) table), or whose table gives mu_i < 1 there, cannot be compared on
        // permeability. That is the candidate's refusal, not the cross-reference's: it is culled
        // with its reason. Nothing is substituted for the missing value.
        double initialPermeabilityValueWithTemperature;
        try {
            initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(coreMaterial, temperature, std::nullopt, std::nullopt);
        }
        catch (const MaterialException& e) {
            if (e.code() != ErrorCode::MATERIAL_TEMPERATURE_OUT_OF_RANGE && e.code() != ErrorCode::MATERIAL_INVALID_PROPERTY) {
                throw;
            }
            _refusals[coreMaterial.get_name()] = e.what();
            logEntry("CoreMaterialCrossReferencer: candidate material '" + coreMaterial.get_name() +
                         "' refused, its initial permeability cannot be evaluated at " + std::to_string(temperature) +
                         " C: " + e.what(),
                     "CoreMaterialCrossReferencer", 2);
            continue;
        }

        double scoring = fabs(referenceInitialPermeabilityValueWithTemperature - initialPermeabilityValueWithTemperature);
        newScoring.push_back(scoring);
        add_scoring(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::INITIAL_PERMEABILITY, scoring);
        add_scored_value(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::INITIAL_PERMEABILITY, initialPermeabilityValueWithTemperature);
        filteredCoreMaterialsWithScoring.push_back((*unfilteredCoreMaterials)[coreMaterialIndex]);
    }

    if (filteredCoreMaterialsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of filteredCoreMaterials: " + std::to_string(filteredCoreMaterialsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoreMaterialsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoreMaterialsWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreMaterialCrossReferencerFilters::INITIAL_PERMEABILITY]);
    }
    return filteredCoreMaterialsWithScoring;
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::MagneticCoreFilterRemanence::filter_core_materials(std::vector<std::pair<CoreMaterial, double>>* unfilteredCoreMaterials, CoreMaterial referenceCoreMaterial, double temperature, double weight) {
    if (weight <= 0) {
        return *unfilteredCoreMaterials;
    }
    std::vector<double> newScoring;

    double referenceRemanenceWithTemperature = Core::get_remanence(referenceCoreMaterial, temperature, true);
    add_scored_value("Reference", CoreMaterialCrossReferencerFilters::REMANENCE, referenceRemanenceWithTemperature);

 
    for (size_t coreMaterialIndex = 0; coreMaterialIndex < (*unfilteredCoreMaterials).size(); ++coreMaterialIndex){
        CoreMaterial coreMaterial = (*unfilteredCoreMaterials)[coreMaterialIndex].first;

        double remanenceWithTemperature = Core::get_remanence(coreMaterial, temperature, true);

        double scoring = fabs(referenceRemanenceWithTemperature - remanenceWithTemperature);
        newScoring.push_back(scoring);
        add_scoring(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::REMANENCE, scoring);
        add_scored_value(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::REMANENCE, remanenceWithTemperature);
    }

    if ((*unfilteredCoreMaterials).size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoreMaterials: " + std::to_string((*unfilteredCoreMaterials).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if ((*unfilteredCoreMaterials).size() > 0) {
        normalize_scoring(unfilteredCoreMaterials, &newScoring, weight, (*_filterConfiguration)[CoreMaterialCrossReferencerFilters::REMANENCE]);
    }
    return *unfilteredCoreMaterials;
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::MagneticCoreFilterCoerciveForce::filter_core_materials(std::vector<std::pair<CoreMaterial, double>>* unfilteredCoreMaterials, CoreMaterial referenceCoreMaterial, double temperature, double weight) {
    if (weight <= 0) {
        return *unfilteredCoreMaterials;
    }
    std::vector<double> newScoring;

    double referenceCoerciveForceWithTemperature = Core::get_coercive_force(referenceCoreMaterial, temperature, true);
    add_scored_value("Reference", CoreMaterialCrossReferencerFilters::COERCIVE_FORCE, referenceCoerciveForceWithTemperature);


    for (size_t coreMaterialIndex = 0; coreMaterialIndex < (*unfilteredCoreMaterials).size(); ++coreMaterialIndex){
        CoreMaterial coreMaterial = (*unfilteredCoreMaterials)[coreMaterialIndex].first;

        double coerciveForceWithTemperature = Core::get_coercive_force(coreMaterial, temperature, true);

        double scoring = fabs(referenceCoerciveForceWithTemperature - coerciveForceWithTemperature);
        newScoring.push_back(scoring);
        add_scoring(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::COERCIVE_FORCE, scoring);
        add_scored_value(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::COERCIVE_FORCE, coerciveForceWithTemperature);
    }

    if ((*unfilteredCoreMaterials).size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoreMaterials: " + std::to_string((*unfilteredCoreMaterials).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if ((*unfilteredCoreMaterials).size() > 0) {
        normalize_scoring(unfilteredCoreMaterials, &newScoring, weight, (*_filterConfiguration)[CoreMaterialCrossReferencerFilters::COERCIVE_FORCE]);
    }
    return *unfilteredCoreMaterials;
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::MagneticCoreFilterSaturation::filter_core_materials(std::vector<std::pair<CoreMaterial, double>>* unfilteredCoreMaterials, CoreMaterial referenceCoreMaterial, double temperature, double weight) {
    if (weight <= 0) {
        return *unfilteredCoreMaterials;
    }
    std::vector<double> newScoring;

    double referenceSaturationWithTemperature = Core::get_magnetic_flux_density_saturation(referenceCoreMaterial, temperature);
    add_scored_value("Reference", CoreMaterialCrossReferencerFilters::SATURATION, referenceSaturationWithTemperature);


    for (size_t coreMaterialIndex = 0; coreMaterialIndex < (*unfilteredCoreMaterials).size(); ++coreMaterialIndex){
        CoreMaterial coreMaterial = (*unfilteredCoreMaterials)[coreMaterialIndex].first;

        double saturationWithTemperature = Core::get_magnetic_flux_density_saturation(coreMaterial, temperature);

        double scoring = fabs(referenceSaturationWithTemperature - saturationWithTemperature);
        newScoring.push_back(scoring);
        add_scoring(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::SATURATION, scoring);
        add_scored_value(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::SATURATION, saturationWithTemperature);
    }

    if ((*unfilteredCoreMaterials).size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCoreMaterials: " + std::to_string((*unfilteredCoreMaterials).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if ((*unfilteredCoreMaterials).size() > 0) {
        normalize_scoring(unfilteredCoreMaterials, &newScoring, weight, (*_filterConfiguration)[CoreMaterialCrossReferencerFilters::SATURATION]);
    }
    return *unfilteredCoreMaterials;
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::MagneticCoreFilterCurieTemperature::filter_core_materials(std::vector<std::pair<CoreMaterial, double>>* unfilteredCoreMaterials, CoreMaterial referenceCoreMaterial, double temperature, double weight) {
    if (weight <= 0) {
        return *unfilteredCoreMaterials;
    }
    std::vector<double> newScoring;

    double referenceCurieTemperatureWithTemperature = Core::get_curie_temperature(referenceCoreMaterial);
    if (std::isnan(referenceCurieTemperatureWithTemperature)) {
        // The reference material has no Curie temperature in the database. Rather than
        // abort the whole cross-reference, skip this dimension and let the remaining
        // dimensions rank the alternatives — same contract as the volumetric-losses
        // filter. Logged, scoped pass-through.
        logEntry("CoreMaterialCrossReferencer: reference material '" + referenceCoreMaterial.get_name() +
                     "' has no Curie temperature; skipping the Curie dimension and cross-referencing on "
                     "the remaining filters",
                 "CoreMaterialCrossReferencer", 1);
        return *unfilteredCoreMaterials;
    }
    add_scored_value("Reference", CoreMaterialCrossReferencerFilters::CURIE_TEMPERATURE, referenceCurieTemperatureWithTemperature);

    std::vector<std::pair<CoreMaterial, double>> filteredCoreMaterialsWithScoring;
    for (size_t coreMaterialIndex = 0; coreMaterialIndex < (*unfilteredCoreMaterials).size(); ++coreMaterialIndex){
        CoreMaterial coreMaterial = (*unfilteredCoreMaterials)[coreMaterialIndex].first;

        double curieTemperatureWithTemperature = Core::get_curie_temperature(coreMaterial);
        if (std::isnan(curieTemperatureWithTemperature)) {
            // No Curie temperature in the database for this candidate (e.g. Poco NPU
            // powders): cull it, matching the volumetric-losses filter — a NaN score
            // would abort the whole run and a DBL_MAX score would blow up the min-max
            // normalization for every other candidate in the batch.
            continue;
        }

        double scoring = fabs(referenceCurieTemperatureWithTemperature - curieTemperatureWithTemperature);
        newScoring.push_back(scoring);
        add_scoring(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::CURIE_TEMPERATURE, scoring);
        add_scored_value(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::CURIE_TEMPERATURE, curieTemperatureWithTemperature);
        filteredCoreMaterialsWithScoring.push_back((*unfilteredCoreMaterials)[coreMaterialIndex]);
    }

    if (filteredCoreMaterialsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of filteredCoreMaterials: " + std::to_string(filteredCoreMaterialsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoreMaterialsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoreMaterialsWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreMaterialCrossReferencerFilters::CURIE_TEMPERATURE]);
    }
    return filteredCoreMaterialsWithScoring;
}

// CMCR-OPT-1 NOTE: This computes losses at 25 (B,f) points per material.
// Consider pre-computing reference losses once, then using ratio-based comparison.
// Or use Steinmetz equation for initial screening before detailed model.
std::shared_ptr<CoreLossesModel> CoreMaterialCrossReferencer::MagneticCoreFilterVolumetricLosses::select_core_losses_model(const CoreMaterial& coreMaterial) {
    auto availableMethodsForMaterial = CoreLossesModel::get_methods(coreMaterial);
    for (auto& [modelName, coreLossesModel] : _coreLossesModels) {
        if (std::find(availableMethodsForMaterial.begin(), availableMethodsForMaterial.end(), modelName) != availableMethodsForMaterial.end()) {
            return coreLossesModel;
        }
    }
    return nullptr;
}

std::vector<double> CoreMaterialCrossReferencer::MagneticCoreFilterVolumetricLosses::get_comparison_frequencies(const CoreMaterial& referenceCoreMaterial) {
    auto coreLossesModel = select_core_losses_model(referenceCoreMaterial);
    if (coreLossesModel == nullptr || !CoreLossesModel::evaluates_steinmetz_ranges(coreLossesModel.get())) {
        return _frequencies;
    }
    auto [spanMinimum, spanMaximum] = CoreLossesModel::get_steinmetz_fitted_span(referenceCoreMaterial);
    std::vector<double> frequencies;
    for (auto frequency : _frequencies) {
        if (frequency >= spanMinimum && frequency <= spanMaximum) {
            frequencies.push_back(frequency);
        }
    }
    return frequencies;
}

double CoreMaterialCrossReferencer::MagneticCoreFilterVolumetricLosses::calculate_average_volumetric_losses(CoreMaterial coreMaterial, double temperature, std::map<std::string, std::string> models, const std::vector<double>& frequencies) {
    if (frequencies.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "calculate_average_volumetric_losses: no comparison frequencies");
    }
    if (models.find("coreLosses") == models.end()) {
        models["coreLosses"] = to_string(Defaults().coreLossesModelDefault);
    }

    OperatingPointExcitation excitation;
    SignalDescriptor magneticFluxDensity;
    ProcessedWaveform magneticFluxDensityProcessed;
    magneticFluxDensityProcessed.set_label(WaveformLabel::SINUSOIDAL);
    magneticFluxDensityProcessed.set_offset(0);
    magneticFluxDensityProcessed.set_duty_cycle(0.5);
    try {
        auto coreLossesModelForMaterial = select_core_losses_model(coreMaterial);
        if (coreLossesModelForMaterial == nullptr) {
            throw ModelNotAvailableException("No model found for material: " + coreMaterial.get_name());
        }
        if (CoreLossesModel::evaluates_steinmetz_ranges(coreLossesModelForMaterial.get())) {
            // A candidate fitted over a different band than the reference cannot be compared at the
            // reference's frequencies: its model would throw MaterialFrequencyOutOfSpanException there.
            // Uncomputable -> NaN, which the caller culls (ABT #1456).
            auto [spanMinimum, spanMaximum] = CoreLossesModel::get_steinmetz_fitted_span(coreMaterial);
            for (auto frequency : frequencies) {
                if (frequency < spanMinimum || frequency > spanMaximum) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
            }
        }

        double averageVolumetricLosses = 0;
        for (auto magneticFluxDensityPeak : _magneticFluxDensities) {
            magneticFluxDensityProcessed.set_peak(magneticFluxDensityPeak);
            magneticFluxDensityProcessed.set_peak_to_peak(magneticFluxDensityPeak * 2);
            magneticFluxDensity.set_processed(magneticFluxDensityProcessed);
            for (auto frequency : frequencies) {
                magneticFluxDensity.set_waveform(Inputs::create_waveform(magneticFluxDensityProcessed, frequency));
                excitation.set_frequency(frequency);
                excitation.set_magnetic_flux_density(magneticFluxDensity);
                double coreVolumetricLosses = coreLossesModelForMaterial->get_core_volumetric_losses(coreMaterial, excitation, temperature);
                averageVolumetricLosses += coreVolumetricLosses;
            }
        }
        averageVolumetricLosses /= _magneticFluxDensities.size() * frequencies.size();
        return averageVolumetricLosses;
    }
    catch(const ModelNotAvailableException& re)
    {
        // Phase 1: NaN sentinel for "uncomputable" — caller in filter_core_materials
        // (line ~403) explicitly std::isnan-checks and converts to DBL_MAX score.
        // Narrow exception type so unexpected throws still surface.
        return std::numeric_limits<double>::quiet_NaN();
    }
    catch(const InvalidInputException& re)
    {
        // Same as above — explicit NaN-as-uncomputable contract.
        return std::numeric_limits<double>::quiet_NaN();
    }
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::MagneticCoreFilterVolumetricLosses::filter_core_materials(std::vector<std::pair<CoreMaterial, double>>* unfilteredCoreMaterials, CoreMaterial referenceCoreMaterial, double temperature, std::map<std::string, std::string> models, double weight) {
    if (weight <= 0) {
        return *unfilteredCoreMaterials;
    }
    std::vector<double> newScoring;

    try {
        auto comparisonFrequencies = get_comparison_frequencies(referenceCoreMaterial);
        if (comparisonFrequencies.empty()) {
            // The reference's loss model is fitted entirely outside the comparison grid
            // (20 kHz - 500 kHz), e.g. a 3-10 MHz NiZn grade: there is no frequency at which
            // the reference itself can be evaluated, so the loss dimension cannot rank anything.
            logEntry("CoreMaterialCrossReferencer: reference material '"
                         + referenceCoreMaterial.get_name()
                         + "' has a Steinmetz span outside every comparison frequency; skipping the "
                         "loss dimension and cross-referencing on the remaining filters",
                     "CoreMaterialCrossReferencer", 1);
            return *unfilteredCoreMaterials;
        }
        double referenceVolumetricLossesWithTemperature = calculate_average_volumetric_losses(referenceCoreMaterial, temperature, models, comparisonFrequencies);
        if (std::isnan(referenceVolumetricLossesWithTemperature)) {
            // The reference material has no usable volumetric-loss model (e.g. an
            // interference-suppression ferrite characterised only by a loss factor
            // or complex permeability). Rather than abort the whole cross-reference,
            // skip the loss dimension and let the remaining dimensions (initial
            // permeability, etc.) rank the alternatives. Logged, scoped pass-through.
            logEntry("CoreMaterialCrossReferencer: reference material '"
                         + referenceCoreMaterial.get_name()
                         + "' has uncomputable volumetric losses at "
                         + std::to_string(temperature) + " degC; skipping the loss "
                         "dimension and cross-referencing on the remaining filters",
                     "CoreMaterialCrossReferencer", 1);
            return *unfilteredCoreMaterials;
        }
        add_scored_value("Reference", CoreMaterialCrossReferencerFilters::VOLUMETRIC_LOSSES, referenceVolumetricLossesWithTemperature);


        OperatingPointExcitation excitation;
        SignalDescriptor magneticFluxDensity;
        ProcessedWaveform magneticFluxDensityProcessed;
        magneticFluxDensityProcessed.set_label(WaveformLabel::SINUSOIDAL);
        magneticFluxDensityProcessed.set_offset(0);
        magneticFluxDensityProcessed.set_duty_cycle(0.5);

        std::vector<std::pair<CoreMaterial, double>> filteredCoreMaterialsWithScoring;
        std::map<std::vector<double>, double> referenceLossesBySharedFrequencies;
        for (size_t coreMaterialIndex = 0; coreMaterialIndex < (*unfilteredCoreMaterials).size(); ++coreMaterialIndex){
            CoreMaterial coreMaterial = (*unfilteredCoreMaterials)[coreMaterialIndex].first;
            // Compare where BOTH materials have loss data: the reference's in-span grid points that
            // also lie inside the candidate's fitted span. A candidate that shares none is culled.
            // A good equivalent must not be dropped only because its datasheet stops at 200 kHz
            // while the reference's goes to 500 kHz (ABT #1456).
            std::vector<double> sharedFrequencies;
            auto candidateModel = select_core_losses_model(coreMaterial);
            if (candidateModel != nullptr && CoreLossesModel::evaluates_steinmetz_ranges(candidateModel.get())) {
                auto [spanMinimum, spanMaximum] = CoreLossesModel::get_steinmetz_fitted_span(coreMaterial);
                for (auto frequency : comparisonFrequencies) {
                    if (frequency >= spanMinimum && frequency <= spanMaximum) {
                        sharedFrequencies.push_back(frequency);
                    }
                }
            }
            else {
                sharedFrequencies = comparisonFrequencies;
            }
            if (sharedFrequencies.empty()) {
                continue;
            }
            double referenceOnSharedFrequencies = referenceVolumetricLossesWithTemperature;
            if (sharedFrequencies != comparisonFrequencies) {
                auto cached = referenceLossesBySharedFrequencies.find(sharedFrequencies);
                if (cached == referenceLossesBySharedFrequencies.end()) {
                    cached = referenceLossesBySharedFrequencies.emplace(sharedFrequencies, calculate_average_volumetric_losses(referenceCoreMaterial, temperature, models, sharedFrequencies)).first;
                }
                referenceOnSharedFrequencies = cached->second;
            }
            double volumetricLossesOnSharedFrequencies = calculate_average_volumetric_losses(coreMaterial, temperature, models, sharedFrequencies);
            // Distance measured on the shared frequencies, rescaled to the reference's full-grid
            // magnitude so candidates compared on different subsets stay on one scale; a candidate
            // sharing the whole grid gets exactly the unscaled distance.
            double volumetricLossesWithTemperature = volumetricLossesOnSharedFrequencies * referenceVolumetricLossesWithTemperature / referenceOnSharedFrequencies;
            if (std::isnan(volumetricLossesWithTemperature)) {
                // Uncomputable losses for this candidate: cull it (like the core
                // cross-referencer) rather than assigning DBL_MAX, which would blow up the
                // min-max/log normalization for every other candidate in the batch.
                continue;
            }

            // Score by absolute distance from the reference ALWAYS. The old branch hardcoded
            // scoring=0 ("perfect distance") for every better-than-reference material, tying
            // them all at the normalized maximum — the same score-ceiling bug the core
            // cross-referencer already fixed (CoreCrossReferencer Phase 1).
            double scoring = fabs(referenceVolumetricLossesWithTemperature - volumetricLossesWithTemperature);
            newScoring.push_back(scoring);
            add_scoring(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::VOLUMETRIC_LOSSES, scoring);

            add_scored_value(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::VOLUMETRIC_LOSSES, volumetricLossesWithTemperature);
            filteredCoreMaterialsWithScoring.push_back((*unfilteredCoreMaterials)[coreMaterialIndex]);
        }

        if (filteredCoreMaterialsWithScoring.size() != newScoring.size()) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of filteredCoreMaterials: " + std::to_string(filteredCoreMaterialsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
        }

        if (filteredCoreMaterialsWithScoring.size() > 0) {
            normalize_scoring(&filteredCoreMaterialsWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreMaterialCrossReferencerFilters::VOLUMETRIC_LOSSES]);
        }
        return filteredCoreMaterialsWithScoring;
    }
    catch(const std::invalid_argument& re)
    {
        // Phase 1 fix: previously silently `return *unfilteredCoreMaterials;` —
        // an exception here meant the entire filter became a no-op pass-through,
        // disabling the volumetric-losses cross-reference ranking with no
        // signal to the caller. That's a textbook silent shortcut. Per
        // policy: propagate. If the reference material's losses can't be
        // computed, the whole cross-reference can't proceed honestly.
        throw;
    }
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::MagneticCoreFilterResistivity::filter_core_materials(std::vector<std::pair<CoreMaterial, double>>* unfilteredCoreMaterials, CoreMaterial referenceCoreMaterial, double temperature, double weight) {
    if (weight <= 0) {
        return *unfilteredCoreMaterials;
    }
    std::vector<double> newScoring;

    // Resistivity is OPTIONAL on a core material since MAS b56fd13, so this dimension has to
    // behave like the Curie-temperature one above rather than abort the whole cross-reference:
    // no reference value -> skip the dimension; no candidate value -> cull that candidate from
    // this filter. Nothing is substituted for a missing resistivity.
    if (!referenceCoreMaterial.get_resistivity()) {
        logEntry("CoreMaterialCrossReferencer: reference material '" + referenceCoreMaterial.get_name() +
                     "' has no resistivity; skipping the resistivity dimension and cross-referencing on "
                     "the remaining filters",
                 "CoreMaterialCrossReferencer", 1);
        return *unfilteredCoreMaterials;
    }
    double referenceResistivityWithTemperature = Core::get_resistivity(referenceCoreMaterial, temperature);
    add_scored_value("Reference", CoreMaterialCrossReferencerFilters::RESISTIVITY, referenceResistivityWithTemperature);

    std::vector<std::pair<CoreMaterial, double>> filteredCoreMaterialsWithScoring;
    for (size_t coreMaterialIndex = 0; coreMaterialIndex < (*unfilteredCoreMaterials).size(); ++coreMaterialIndex){
        CoreMaterial coreMaterial = (*unfilteredCoreMaterials)[coreMaterialIndex].first;

        if (!coreMaterial.get_resistivity()) {
            // The maker does not publish it (e.g. Yean Shing N7). Cull rather than score: a
            // substituted value would rank the material on a number nobody measured.
            continue;
        }

        double resistivityWithTemperature = Core::get_resistivity(coreMaterial, temperature);

        double scoring = fabs(referenceResistivityWithTemperature - resistivityWithTemperature);
        newScoring.push_back(scoring);
        add_scoring(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::RESISTIVITY, scoring);
        add_scored_value(coreMaterial.get_name(), CoreMaterialCrossReferencerFilters::RESISTIVITY, resistivityWithTemperature);
        filteredCoreMaterialsWithScoring.push_back((*unfilteredCoreMaterials)[coreMaterialIndex]);
    }

    if (filteredCoreMaterialsWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of filteredCoreMaterials: " + std::to_string(filteredCoreMaterialsWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }
    if (filteredCoreMaterialsWithScoring.size() > 0) {
        normalize_scoring(&filteredCoreMaterialsWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreMaterialCrossReferencerFilters::RESISTIVITY]);
    }
    return filteredCoreMaterialsWithScoring;
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::get_cross_referenced_core_material(CoreMaterial referenceCoreMaterial, double temperature, size_t maximumNumberResults) {
    return get_cross_referenced_core_material(referenceCoreMaterial, temperature, _weights, maximumNumberResults);
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::get_cross_referenced_core_material(CoreMaterial referenceCoreMaterial, double temperature, std::map<CoreMaterialCrossReferencerFilters, double> weights, size_t maximumNumberResults) {
    auto defaults = Defaults();
    _weights = weights;
    // ABT #1620: the scores are distances to THIS reference material; they used to survive across calls.
    _scorings.clear();
    _scoredValues.clear();

    std::vector<std::pair<CoreMaterial, double>> coreMaterials;

    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }

    // Records that differ only in who sells them and what they are called (same physics in every field the
    // material carries) are one material: they score identically, so each copy would take a shortlist place
    // from a genuinely different alternative (ABT #398). Only the first by name is kept, and the copies are
    // not named anywhere in the result. The full record is serialised only when the (small) saturation data
    // already matches an earlier candidate's, which keeps the check cheap.
    auto physics_of = [](const CoreMaterial& coreMaterial) {
        json physics;
        to_json(physics, coreMaterial);
        for (const auto& identityField : {"name", "manufacturerInfo", "provenance", "family", "commercialName", "alternatives"}) {
            physics.erase(identityField);
        }
        return physics.dump();
    };
    std::map<std::string, std::vector<size_t>> candidatesBySaturation;
    std::map<size_t, std::string> physicsOfCandidate;
    for (const auto& [name, coreMaterial] : coreMaterialDatabase){
        if (name == referenceCoreMaterial.get_name() || !core_material_selectable_by_advisers(coreMaterial)) {
            continue;
        }
        if (_onlyManufacturer && coreMaterial.get_manufacturer_info().get_name() != _onlyManufacturer.value()) {
            continue;
        }
        json saturation;
        to_json(saturation, coreMaterial.get_saturation());
        auto& sameSaturation = candidatesBySaturation[saturation.dump()];
        bool copy = false;
        if (!sameSaturation.empty()) {
            auto physics = physics_of(coreMaterial);
            for (auto index : sameSaturation) {
                if (!physicsOfCandidate.count(index)) {
                    physicsOfCandidate[index] = physics_of(coreMaterials[index].first);
                }
                if (physicsOfCandidate[index] == physics) {
                    copy = true;
                    break;
                }
            }
        }
        if (!copy) {
            sameSaturation.push_back(coreMaterials.size());
            coreMaterials.push_back({coreMaterial, 0.0});
        }
    }

    auto filteredCoreMaterials = apply_filters(&coreMaterials, referenceCoreMaterial, temperature, weights, maximumNumberResults);
    return filteredCoreMaterials;
}

std::vector<std::pair<CoreMaterial, double>> CoreMaterialCrossReferencer::apply_filters(std::vector<std::pair<CoreMaterial, double>>* coreMaterials, CoreMaterial referenceCoreMaterial, double temperature, std::map<CoreMaterialCrossReferencerFilters, double> weights, size_t maximumNumberResults) {
    MagneticCoreFilterInitialPermeability filterInitialPermeability;
    MagneticCoreFilterRemanence filterRemanence;
    MagneticCoreFilterCoerciveForce filterCoerciveForce;
    MagneticCoreFilterSaturation filterSaturation;
    MagneticCoreFilterCurieTemperature filterCurieTemperature;

    json modelJson = _models["coreLosses"];
    OpenMagnetics::CoreLossesModels coreLossesModel;
    from_json(modelJson, coreLossesModel);
    MagneticCoreFilterVolumetricLosses filterVolumetricLosses(coreLossesModel);
    MagneticCoreFilterResistivity filterResistivity;

    wire_cross_referencer_filters<CoreMaterialCrossReferencerFilters>(
        {&filterInitialPermeability, &filterRemanence, &filterCoerciveForce, &filterSaturation,
         &filterCurieTemperature, &filterVolumetricLosses, &filterResistivity},
        &_scorings, /*validScorings=*/nullptr, &_scoredValues, &_filterConfiguration);

    std::vector<std::pair<CoreMaterial, double>> rankedCoreMaterials;

    auto referenceCoreMaterialApplication = Core::guess_material_application(referenceCoreMaterial);
    auto referenceCoreMaterialType = referenceCoreMaterial.get_material();
    for (const auto& [coreMaterial, scoring] : (*coreMaterials)) {
        // ABT #2885: at or above its Curie temperature a material is not ferromagnetic, it has no saturation flux
        // density (Core::get_magnetic_flux_density_saturation refuses it) and no loop, so it is no alternative to
        // anything at that temperature. Decided on the material's stated Curie temperature, before any filter asks
        // it for a property. At 100 C that drops 15 catalogue grades (Curie 80-100 C, e.g. D40, T66, K25), which
        // otherwise made every adviser call that lists alternatives throw.
        if (coreMaterial.get_curie_temperature() && temperature >= coreMaterial.get_curie_temperature().value()) {
            logEntry("CoreMaterialCrossReferencer: '" + coreMaterial.get_name() + "' is past its Curie temperature (" +
                         std::to_string(coreMaterial.get_curie_temperature().value()) + " C) at " +
                         std::to_string(temperature) + " C; not an alternative",
                     "CoreMaterialCrossReferencer", 2);
            continue;
        }
        auto coreMaterialType = coreMaterial.get_material();
        auto coreMaterialApplication = Core::guess_material_application(coreMaterial);

        if (coreMaterialApplication == referenceCoreMaterialApplication && (settings.get_core_cross_referencer_allow_different_core_material_type() || coreMaterialType == referenceCoreMaterialType)) {
            rankedCoreMaterials.push_back({coreMaterial, scoring}); 
        }
    }

    using F = CoreMaterialCrossReferencerFilters;
    std::vector<CrossReferencerStep<CoreMaterial, F>> steps = {
        {F::INITIAL_PERMEABILITY,
         [&](auto* r){ return filterInitialPermeability.filter_core_materials(r, referenceCoreMaterial, temperature, weights[F::INITIAL_PERMEABILITY]); }},
        {F::REMANENCE,
         [&](auto* r){ return filterRemanence.filter_core_materials(r, referenceCoreMaterial, temperature, weights[F::REMANENCE]); }},
        {F::COERCIVE_FORCE,
         [&](auto* r){ return filterCoerciveForce.filter_core_materials(r, referenceCoreMaterial, temperature, weights[F::COERCIVE_FORCE]); }},
        {F::SATURATION,
         [&](auto* r){ return filterSaturation.filter_core_materials(r, referenceCoreMaterial, temperature, weights[F::SATURATION]); }},
        {F::CURIE_TEMPERATURE,
         [&](auto* r){ return filterCurieTemperature.filter_core_materials(r, referenceCoreMaterial, temperature, weights[F::CURIE_TEMPERATURE]); }},
        {F::VOLUMETRIC_LOSSES,
         [&](auto* r){ return filterVolumetricLosses.filter_core_materials(r, referenceCoreMaterial, temperature, _models, weights[F::VOLUMETRIC_LOSSES]); }},
        {F::RESISTIVITY,
         [&](auto* r){ return filterResistivity.filter_core_materials(r, referenceCoreMaterial, temperature, weights[F::RESISTIVITY]); }},
    };
    _refusals.clear();
    rankedCoreMaterials = run_cross_referencer_pipeline(rankedCoreMaterials, steps, "CoreMaterialCrossReferencer");
    _refusals = filterInitialPermeability.get_refusals();

    if (rankedCoreMaterials.size() > maximumNumberResults) {
        rankedCoreMaterials.resize(maximumNumberResults);
    }
    return rankedCoreMaterials;
}

} // namespace OpenMagnetics
