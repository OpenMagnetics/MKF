#include "constructive_models/Core.h"
#include "physical_models/InitialPermeability.h"
#include "advisers/CoreCrossReferencer.h"
#include "physical_models/Impedance.h"
#include "physical_models/ComplexPermeability.h"
#include "constructive_models/Bobbin.h"
#include "advisers/CrossReferencerCommon.h"
#include "processors/MagneticSimulator.h"
#include "physical_models/Reluctance.h"
#include <algorithm>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <cfloat>
#include <cmath>
#include <string>
#include <vector>
#include <set>
#include <execution>
#include <magic_enum_utility.hpp>
#include <list>
#include <cmrc/cmrc.hpp>
#include "support/Exceptions.h"
#include "support/Logger.h"

CMRC_DECLARE(data);


namespace OpenMagnetics {


std::map<std::string, std::map<CoreCrossReferencerFilters, double>> CoreCrossReferencer::get_scorings(bool weighted){
    // Phase 7 (Option D): the ~65 LOC inline log-normalisation that lived
    // here and in CoreMaterialCrossReferencer::get_scorings is now in
    // CrossReferencerCommon.h::compute_normalized_scorings. The CCR-side
    // behaviour is preserved verbatim (F4/B8/F7/XC-6 FIX history), with
    // the additional NaN guards CMCR carried independently.
    return compute_normalized_scorings<CoreCrossReferencerFilters>(
        _scorings, _filterConfiguration, _weights, weighted);
}
std::map<std::string, std::map<CoreCrossReferencerFilters, double>> CoreCrossReferencer::get_scored_values(){
    std::map<std::string, std::map<CoreCrossReferencerFilters, double>> swappedScoredValues;
    for (auto& [filter, aux] : _scoredValues) {
        auto filterConfiguration = _filterConfiguration[filter];

        for (auto& [name, scoredValue] : aux) {
            swappedScoredValues[name][filter] = scoredValue;
        }
    }
    return swappedScoredValues;
}

void normalize_scoring(std::vector<std::pair<Core, double>>* rankedCores, std::vector<double>* newScoring, double weight, std::map<std::string, bool> filterConfiguration) {
    // Phase 3 (F2+F3): forwards to the shared templated implementation
    // in CrossReferencerCommon.h. CoreMaterialCrossReferencer carried a
    // byte-identical second copy; both fix histories (F5/B8/XC-6/F12)
    // now live in one place.
    normalize_scoring<Core>(rankedCores, newScoring, weight, filterConfiguration);
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::MagneticCoreFilterPermeance::filter_core(std::vector<std::pair<Core, double>>* unfilteredCores, Core referenceCore, Inputs inputs, std::map<std::string, std::string> models, double weight, double limit) {
    if (weight <= 0) {
        return *unfilteredCores;
    }
    if (models.find("gapReluctance") == models.end()) {
        models["gapReluctance"] = to_string(defaults.reluctanceModelDefault);
    }

    std::vector<double> newScoring;
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(models);
    std::vector<std::pair<Core, double>> filteredCoresWithScoring;
    double referencePermeance = 0;

    if (inputs.get_operating_points()[0].get_excitations_per_winding().size() > 0) {
        for (const auto& operatingPoint : inputs.get_operating_points()) {
            referencePermeance += 1.0 / reluctanceModel->get_core_reluctance(referenceCore, operatingPoint).get_core_reluctance();
        }
        referencePermeance /= inputs.get_operating_points().size();
    }
    else {
        referencePermeance = 1.0 / reluctanceModel->get_core_reluctance(referenceCore).get_core_reluctance();
    }
    add_scored_value("Reference", CoreCrossReferencerFilters::PERMEANCE, referencePermeance);


    std::list<size_t> listOfIndexesToErase;
    for (size_t coreIndex = 0; coreIndex < (*unfilteredCores).size(); ++coreIndex){
        Core core = (*unfilteredCores)[coreIndex].first;

        if ((*_validScorings).contains(CoreCrossReferencerFilters::PERMEANCE)) {
            if ((*_validScorings)[CoreCrossReferencerFilters::PERMEANCE].contains(core.get_name().value())) {
                if ((*_validScorings)[CoreCrossReferencerFilters::PERMEANCE][core.get_name().value()]) {
                    newScoring.push_back((*_scorings)[CoreCrossReferencerFilters::PERMEANCE][core.get_name().value()]);
                }
                else {
                    listOfIndexesToErase.push_back(coreIndex);
                }
                continue;
            }
        }

        double reluctance = 0;
        if (inputs.get_operating_points()[0].get_excitations_per_winding().size() > 0) {
            for (const auto& operatingPoint : inputs.get_operating_points()) {
                reluctance += 1.0 / reluctanceModel->get_core_reluctance(core, operatingPoint).get_core_reluctance();
            }
            reluctance /= inputs.get_operating_points().size();
        }
        else {
            reluctance = 1.0 / reluctanceModel->get_core_reluctance(core).get_core_reluctance();
        }

        if (referencePermeance != 0 && fabs(referencePermeance - reluctance) / referencePermeance < limit) {
            double scoring = fabs(referencePermeance - reluctance);
            newScoring.push_back(scoring);
            add_scoring(core.get_name().value(), CoreCrossReferencerFilters::PERMEANCE, scoring);
            add_scored_value(core.get_name().value(), CoreCrossReferencerFilters::PERMEANCE, reluctance);
        }
        else {
            listOfIndexesToErase.push_back(coreIndex);
        }

    }

    for (size_t i = 0; i < (*unfilteredCores).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoresWithScoring.push_back((*unfilteredCores)[i]);
        }
    }

    if (filteredCoresWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCores: " + std::to_string((*unfilteredCores).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoresWithScoring.size() > 0) {
        normalize_scoring(&filteredCoresWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreCrossReferencerFilters::PERMEANCE]);
    }
    return filteredCoresWithScoring;
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::MagneticCoreFilterWindingWindowArea::filter_core(std::vector<std::pair<Core, double>>* unfilteredCores, Core referenceCore, double weight, double limit) {
    if (weight <= 0) {
        return *unfilteredCores;
    }

    std::vector<double> newScoring;
    std::vector<std::pair<Core, double>> filteredCoresWithScoring;
    if (!referenceCore.get_winding_windows()[0].get_area()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Winding window is missing area");
    }
    double referenceWindingWindowArea = referenceCore.get_winding_windows()[0].get_area().value();
    add_scored_value("Reference", CoreCrossReferencerFilters::WINDING_WINDOW_AREA, referenceWindingWindowArea);

    std::list<size_t> listOfIndexesToErase;
    for (size_t coreIndex = 0; coreIndex < (*unfilteredCores).size(); ++coreIndex){
        Core core = (*unfilteredCores)[coreIndex].first;

        if ((*_validScorings).contains(CoreCrossReferencerFilters::WINDING_WINDOW_AREA)) {
            if ((*_validScorings)[CoreCrossReferencerFilters::WINDING_WINDOW_AREA].contains(core.get_name().value())) {
                if ((*_validScorings)[CoreCrossReferencerFilters::WINDING_WINDOW_AREA][core.get_name().value()]) {
                    newScoring.push_back((*_scorings)[CoreCrossReferencerFilters::WINDING_WINDOW_AREA][core.get_name().value()]);
                }
                else {
                    listOfIndexesToErase.push_back(coreIndex);
                }
                continue;
            }
        }
        if (!core.get_winding_windows()[0].get_area()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Winding window is missing area");
        }
        double windingWindowArea = core.get_winding_windows()[0].get_area().value();

        if (referenceWindingWindowArea != 0 && fabs(referenceWindingWindowArea - windingWindowArea) / referenceWindingWindowArea < limit) {
            double scoring = fabs(referenceWindingWindowArea - windingWindowArea);
            newScoring.push_back(scoring);
            add_scoring(core.get_name().value(), CoreCrossReferencerFilters::WINDING_WINDOW_AREA, scoring);
            add_scored_value(core.get_name().value(), CoreCrossReferencerFilters::WINDING_WINDOW_AREA, windingWindowArea);
        }
        else {
            listOfIndexesToErase.push_back(coreIndex);
        }

    }

    for (size_t i = 0; i < (*unfilteredCores).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoresWithScoring.push_back((*unfilteredCores)[i]);
        }
    }

    if (filteredCoresWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCores: " + std::to_string((*unfilteredCores).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoresWithScoring.size() > 0) {
        normalize_scoring(&filteredCoresWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreCrossReferencerFilters::WINDING_WINDOW_AREA]);
    }
    return filteredCoresWithScoring;
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::MagneticCoreFilterEffectiveArea::filter_core(std::vector<std::pair<Core, double>>* unfilteredCores, Core referenceCore, double weight, double limit) {
    if (weight <= 0) {
        return *unfilteredCores;
    }

    std::vector<double> newScoring;
    std::vector<std::pair<Core, double>> filteredCoresWithScoring;
    if (!referenceCore.get_processed_description()) {
        throw CoreNotProcessedException();
    }
    double referenceEffectiveArea = referenceCore.get_processed_description()->get_effective_parameters().get_effective_area();
    add_scored_value("Reference", CoreCrossReferencerFilters::EFFECTIVE_AREA, referenceEffectiveArea);

    std::list<size_t> listOfIndexesToErase;
    for (size_t coreIndex = 0; coreIndex < (*unfilteredCores).size(); ++coreIndex){
        Core core = (*unfilteredCores)[coreIndex].first;

        if ((*_validScorings).contains(CoreCrossReferencerFilters::EFFECTIVE_AREA)) {
            if ((*_validScorings)[CoreCrossReferencerFilters::EFFECTIVE_AREA].contains(core.get_name().value())) {
                if ((*_validScorings)[CoreCrossReferencerFilters::EFFECTIVE_AREA][core.get_name().value()]) {
                    newScoring.push_back((*_scorings)[CoreCrossReferencerFilters::EFFECTIVE_AREA][core.get_name().value()]);
                }
                else {
                    listOfIndexesToErase.push_back(coreIndex);
                }
                continue;
            }
        }
        if (!core.get_processed_description()) {
            throw CoreNotProcessedException();
        }
        double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();

        if (referenceEffectiveArea != 0 && fabs(referenceEffectiveArea - effectiveArea) / referenceEffectiveArea < limit) {
            double scoring = fabs(referenceEffectiveArea - effectiveArea);
            newScoring.push_back(scoring);
            add_scoring(core.get_name().value(), CoreCrossReferencerFilters::EFFECTIVE_AREA, scoring);
            add_scored_value(core.get_name().value(), CoreCrossReferencerFilters::EFFECTIVE_AREA, effectiveArea);
        }
        else {
            listOfIndexesToErase.push_back(coreIndex);
        }

    }

    for (size_t i = 0; i < (*unfilteredCores).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoresWithScoring.push_back((*unfilteredCores)[i]);
        }
    }

    if (filteredCoresWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCores: " + std::to_string((*unfilteredCores).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoresWithScoring.size() > 0) {
        normalize_scoring(&filteredCoresWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreCrossReferencerFilters::EFFECTIVE_AREA]);
    }
    return filteredCoresWithScoring;
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::MagneticCoreFilterEnvelopingVolume::filter_core(std::vector<std::pair<Core, double>>* unfilteredCores, Core referenceCore, double weight, double limit) {
    if (weight <= 0) {
        return *unfilteredCores;
    }

    std::vector<double> newScoring;
    std::vector<std::pair<Core, double>> filteredCoresWithScoring;
    double referenceDepth = referenceCore.get_depth();
    double referenceHeight = referenceCore.get_height();
    double referenceWidth = referenceCore.get_width();

    // F6 FIX: Guard against zero-dimension reference cores
    if (referenceDepth <= 0 || referenceHeight <= 0 || referenceWidth <= 0) {
        return *unfilteredCores;
    }

    add_scored_value("Reference", CoreCrossReferencerFilters::ENVELOPING_VOLUME, std::max(referenceDepth, std::max(referenceHeight, referenceWidth)));

    std::list<size_t> listOfIndexesToErase;
    for (size_t coreIndex = 0; coreIndex < (*unfilteredCores).size(); ++coreIndex){
        Core core = (*unfilteredCores)[coreIndex].first;
        if ((*_validScorings).contains(CoreCrossReferencerFilters::ENVELOPING_VOLUME)) {
            if ((*_validScorings)[CoreCrossReferencerFilters::ENVELOPING_VOLUME].contains(core.get_name().value())) {
                if ((*_validScorings)[CoreCrossReferencerFilters::ENVELOPING_VOLUME][core.get_name().value()]) {
                    newScoring.push_back((*_scorings)[CoreCrossReferencerFilters::ENVELOPING_VOLUME][core.get_name().value()]);
                }
                else {
                    listOfIndexesToErase.push_back(coreIndex);
                }
                continue;
            }
        }
        double depth = core.get_depth();
        double height = core.get_height();
        double width = core.get_width();

        if (referenceDepth != 0 && referenceHeight != 0 && referenceWidth != 0 &&
            fabs(referenceDepth - depth) / referenceDepth < limit && fabs(referenceHeight - height) / referenceHeight < limit && fabs(referenceWidth - width) / referenceWidth < limit) {
            double scoring = fabs(referenceDepth - depth)/referenceDepth + fabs(referenceHeight - height)/referenceHeight + fabs(referenceWidth - width)/referenceWidth; // B20 FIX: normalize dims
            newScoring.push_back(scoring);
            add_scoring(core.get_name().value(), CoreCrossReferencerFilters::ENVELOPING_VOLUME, scoring);
            add_scored_value(core.get_name().value(), CoreCrossReferencerFilters::ENVELOPING_VOLUME, std::max(depth, std::max(height, width)));
        }
        else {
            listOfIndexesToErase.push_back(coreIndex);
        }

    }

    for (size_t i = 0; i < (*unfilteredCores).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoresWithScoring.push_back((*unfilteredCores)[i]);
        }
    }

    if (filteredCoresWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCores: " + std::to_string((*unfilteredCores).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoresWithScoring.size() > 0) {
        normalize_scoring(&filteredCoresWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreCrossReferencerFilters::ENVELOPING_VOLUME]);
    }
    return filteredCoresWithScoring;
}

std::pair<double, double> CoreCrossReferencer::MagneticCoreFilterCoreLosses::calculate_average_core_losses_and_magnetic_flux_density(Core core, int64_t numberTurns, Inputs inputs, std::map<std::string, std::string> models) {
    auto temperature = inputs.get_maximum_temperature();

    OperatingPointExcitation excitation;
    SignalDescriptor magneticFluxDensity;
    ProcessedWaveform magneticFluxDensityProcessed;
    magneticFluxDensityProcessed.set_label(WaveformLabel::SINUSOIDAL);
    magneticFluxDensityProcessed.set_offset(0);
    magneticFluxDensityProcessed.set_duty_cycle(0.5);
    std::shared_ptr<CoreLossesModel> coreLossesModelForMaterial = nullptr;

    auto reluctanceModelName = defaults.reluctanceModelDefault;
    if (models.find("reluctance") != models.end()) {
        from_json(models["reluctance"], reluctanceModelName);
    }
    auto coreLossesModelName = defaults.coreLossesModelDefault;
    if (models.find("coreLosses") != models.end()) {
        from_json(models["coreLosses"], coreLossesModelName);
    }
    OpenMagnetics::MagneticSimulator magneticSimulator;
    magneticSimulator.set_core_losses_model_name(coreLossesModelName);
    magneticSimulator.set_reluctance_model_name(reluctanceModelName);

    try {

        auto availableMethodsForMaterial = CoreLossesModel::get_methods(CoreLossesModel::resolve_loss_material(core));
        for (auto& [modelName, coreLossesModel] : _coreLossesModels) {
            if (std::find(availableMethodsForMaterial.begin(), availableMethodsForMaterial.end(), modelName) != availableMethodsForMaterial.end()) {
                coreLossesModelForMaterial = coreLossesModel;
                break;
            }
        }

        if (coreLossesModelForMaterial == nullptr) {
            throw ModelNotAvailableException("No model found for material: " + core.resolve_material().get_name());
        }
        double averageCoreLosses = 0;
        double maximumMagneticFluxDensitySaturationPeak = 0;

        if (inputs.get_operating_points()[0].get_excitations_per_winding().size() > 0) {
            Magnetic magnetic;
            magnetic.set_core(core);
            Coil coil;
            coil.set_bobbin(DUMMY_SENTINEL_NAME);
            Winding winding;
            winding.set_number_turns(numberTurns);
            winding.set_wire(DUMMY_SENTINEL_NAME);
            coil.set_functional_description({winding});
            magnetic.set_coil(coil);
            for (auto operatingPoint : inputs.get_operating_points()) {
                magneticSimulator.set_topology(magnetizing_model_topology(inputs));
                magneticSimulator.set_required_turns_ratios(magnetizing_model_turns_ratios(inputs));
                auto coreLossesOutput = magneticSimulator.calculate_core_losses(operatingPoint, magnetic, nullptr, nullptr,
                                                                                WindingLossesScope::FULL, NoThermalOperatingPointPolicy::THROW);
                averageCoreLosses += coreLossesOutput.get_core_losses();
                double magneticFluxDensityPeak = coreLossesOutput.get_magnetic_flux_density()->get_processed()->get_peak().value();
                maximumMagneticFluxDensitySaturationPeak = std::max(maximumMagneticFluxDensitySaturationPeak, magneticFluxDensityPeak);
            }
            averageCoreLosses /= inputs.get_operating_points().size();
        }
        else {
            for (auto magneticFluxDensityPeak : _magneticFluxDensities) {
                magneticFluxDensityProcessed.set_peak(magneticFluxDensityPeak);
                magneticFluxDensityProcessed.set_peak_to_peak(magneticFluxDensityPeak * 2);
                magneticFluxDensity.set_processed(magneticFluxDensityProcessed);
                for (auto frequency : _frequencies) {
                    magneticFluxDensity.set_waveform(Inputs::create_waveform(magneticFluxDensityProcessed, frequency));
                    excitation.set_frequency(frequency);
                    excitation.set_magnetic_flux_density(magneticFluxDensity);
                    double coreVolumetricLosses = coreLossesModelForMaterial->get_core_volumetric_losses(CoreLossesModel::resolve_loss_material(core), excitation, temperature);
                    averageCoreLosses += coreVolumetricLosses * core.get_processed_description()->get_effective_parameters().get_effective_volume();
                }
            }
            averageCoreLosses /= _magneticFluxDensities.size() * _frequencies.size();
        }
        
        return {averageCoreLosses, maximumMagneticFluxDensitySaturationPeak};
    }
    catch (const std::exception&)
    {
        // Phase 1 fix: NaN sentinel kept (was a bare `catch(...)` originally —
        // narrowed to std::exception so unexpected non-std errors surface).
        // NaN signals "core losses uncomputable for this candidate" — the
        // immediate caller in filter_core (see ~line 552) MUST std::isnan-check
        // and convert to an explicit rejection / penalty. Not a default value
        // substitution: NaN propagates poisonously through any arithmetic, so
        // failing to handle it produces a NaN result downstream rather than a
        // plausible-looking wrong number.
        return {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
    }
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::MagneticCoreFilterCoreLosses::filter_core(std::vector<std::pair<Core, double>>* unfilteredCores, Core referenceCore, int64_t referenceNumberTurns, Inputs inputs, std::map<std::string, std::string> models, double weight, double limit, double saturationWeight) {
    if (weight <= 0) {
        return *unfilteredCores;
    }
    std::vector<double> newScoring;
    std::vector<double> saturationScoring;

    auto temperature = inputs.get_maximum_temperature();
    auto [referenceCoreLossesWithTemperature, referenceCoreMagneticFluxDensitySaturationPeak] = calculate_average_core_losses_and_magnetic_flux_density(referenceCore, referenceNumberTurns, inputs, models);
    if (std::isnan(referenceCoreLossesWithTemperature)) {
        // The reference core's losses are uncomputable (its material has no usable loss
        // model). `calculate_average_core_losses_and_magnetic_flux_density`'s contract says
        // the caller MUST isnan-check the NaN sentinel — without this, every candidate hit
        // `fabs(NaN - x)/NaN < limit` (always false) and the whole set was silently culled.
        // Mirror the logged pass-through the material cross-referencer already does.
        logEntry("CoreCrossReferencer: reference core '" + referenceCore.get_name().value_or("?")
                     + "' has uncomputable core losses at " + std::to_string(temperature)
                     + " degC; skipping the loss dimension and cross-referencing on the remaining filters",
                 "CoreCrossReferencer", 1);
        return *unfilteredCores;
    }
    auto referenceMaterialMagneticFluxDensitySaturationPeak = referenceCore.get_magnetic_flux_density_saturation(temperature, true);
    double referenceSaturationRatio = 1 + (referenceCoreMagneticFluxDensitySaturationPeak - referenceMaterialMagneticFluxDensitySaturationPeak) / referenceMaterialMagneticFluxDensitySaturationPeak;
    add_scored_value("Reference", CoreCrossReferencerFilters::CORE_LOSSES, referenceCoreLossesWithTemperature);
    add_scored_value("Reference", CoreCrossReferencerFilters::SATURATION, referenceSaturationRatio);

    OperatingPointExcitation excitation;
    SignalDescriptor magneticFluxDensity;
    ProcessedWaveform magneticFluxDensityProcessed;
    magneticFluxDensityProcessed.set_label(WaveformLabel::SINUSOIDAL);
    magneticFluxDensityProcessed.set_offset(0);
    magneticFluxDensityProcessed.set_duty_cycle(0.5);

    std::vector<std::pair<Core, double>> filteredCoresWithScoring;
    std::list<size_t> listOfIndexesToErase;

    for (size_t coreIndex = 0; coreIndex < (*unfilteredCores).size(); ++coreIndex){
        Core core = (*unfilteredCores)[coreIndex].first;
        if ((*_validScorings).contains(CoreCrossReferencerFilters::CORE_LOSSES)) {
            if ((*_validScorings)[CoreCrossReferencerFilters::CORE_LOSSES].contains(core.get_name().value())) {
                if ((*_validScorings)[CoreCrossReferencerFilters::CORE_LOSSES][core.get_name().value()]) {
                    newScoring.push_back((*_scorings)[CoreCrossReferencerFilters::CORE_LOSSES][core.get_name().value()]);
                    if ((*_validScorings).contains(CoreCrossReferencerFilters::SATURATION) &&
                        (*_validScorings)[CoreCrossReferencerFilters::SATURATION].contains(core.get_name().value()) &&
                        (*_validScorings)[CoreCrossReferencerFilters::SATURATION][core.get_name().value()]) {
                        saturationScoring.push_back((*_scorings)[CoreCrossReferencerFilters::SATURATION][core.get_name().value()]);
                    }
                    else {
                        saturationScoring.push_back(std::numeric_limits<double>::quiet_NaN());
                    }
                }
                else {
                    listOfIndexesToErase.push_back(coreIndex);
                }
                continue;
            }
        }

        auto materialMagneticFluxDensitySaturationPeak = core.get_magnetic_flux_density_saturation(temperature, true);

        auto [coreLossesWithTemperature, coreMagneticFluxDensitySaturationPeak] = calculate_average_core_losses_and_magnetic_flux_density(core, referenceNumberTurns, inputs, models);
        double candidateSaturationRatio = 1 + (coreMagneticFluxDensitySaturationPeak - materialMagneticFluxDensitySaturationPeak) / materialMagneticFluxDensitySaturationPeak;
        add_scored_value(core.get_name().value(), CoreCrossReferencerFilters::CORE_LOSSES, coreLossesWithTemperature);
        add_scored_value(core.get_name().value(), CoreCrossReferencerFilters::SATURATION, candidateSaturationRatio);

        // CCR-BUG-2 NOTE: Saturation check is coupled with loss comparison.
        // Cores with lower losses but B > Bsat are excluded even if they're valid.
        // TODO: Separate saturation check from loss comparison for better results.
        if (coreMagneticFluxDensitySaturationPeak < materialMagneticFluxDensitySaturationPeak &&
            ((fabs(referenceCoreLossesWithTemperature - coreLossesWithTemperature) / referenceCoreLossesWithTemperature < limit) || limit >= 1)) {
            // Phase 1 fix: previously the "losses < reference" branch
            // hardcoded scoring = 0 (i.e. "perfect distance"), so every
            // candidate with better-than-reference losses tied at the same
            // normalised maximum. That produced the visible "score ceiling
            // at 2.6" where top-N powder candidates were all tied — the
            // CORE_LOSSES filter (weight 0.5) was pegged at 1.0 × 0.5 = 0.5
            // for every better-than-reference candidate regardless of how
            // much better. Score by absolute distance always; the invert
            // normalisation then rewards closeness to the reference
            // monotonically, which is the correct similarity ranking for a
            // cross-referencer.
            double scoring = fabs(referenceCoreLossesWithTemperature - coreLossesWithTemperature);
            newScoring.push_back(scoring);
            add_scoring(core.get_name().value(), CoreCrossReferencerFilters::CORE_LOSSES, scoring);

            // Phase 1 fix: SATURATION filter was never wired up. The enum
            // value existed and a scored_value was computed here, but the
            // apply_filters switch had no SATURATION case and no
            // MagneticCoreFilterSaturation class existed -- so the weight=0.5
            // was completely unused. Effect: candidates were ranked on
            // geometry + losses only, so very-high-Bsat powder cores
            // competed equally with low-Bsat ferrites despite the very
            // different saturation headroom, biasing ferrite references
            // toward powder cross-references. Score saturation here (where
            // the values are already computed) by absolute distance of the
            // Bpeak/Bsat ratio from the reference -- a candidate with the
            // same saturation margin as the reference is most similar.
            double saturationDistance = fabs(referenceSaturationRatio - candidateSaturationRatio);
            saturationScoring.push_back(saturationDistance);
            add_scoring(core.get_name().value(), CoreCrossReferencerFilters::SATURATION, saturationDistance);
        }
        else {
            listOfIndexesToErase.push_back(coreIndex);
        }
    }


    for (size_t i = 0; i < (*unfilteredCores).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoresWithScoring.push_back((*unfilteredCores)[i]);
        }
    }

    if (filteredCoresWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering, size of unfilteredCores: " + std::to_string((*unfilteredCores).size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }
    if (filteredCoresWithScoring.size() != saturationScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Saturation scoring size mismatch: cores=" + std::to_string(filteredCoresWithScoring.size()) + ", saturationScoring=" + std::to_string(saturationScoring.size()));
    }

    if (filteredCoresWithScoring.size() > 0) {
        normalize_scoring(&filteredCoresWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreCrossReferencerFilters::CORE_LOSSES]);
        // Apply SATURATION weight from the same place; the filter has no
        // standalone class so we normalise its scoring here against the
        // same candidate set used by CORE_LOSSES.
        normalize_scoring(&filteredCoresWithScoring, &saturationScoring, saturationWeight, (*_filterConfiguration)[CoreCrossReferencerFilters::SATURATION]);
    }
    return filteredCoresWithScoring;
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::MagneticCoreFilterImpedance::filter_core(std::vector<std::pair<Core, double>>* unfilteredCores, Core referenceCore, int64_t referenceNumberTurns, double weight, double limit) {
    if (weight <= 0) {
        return *unfilteredCores;
    }

    // Build the reference curve once. Both reference and candidates are wound with the
    // SAME turn count and the same dummy wire/bobbin, so the only thing that varies
    // between them is the core -- which is the whole point of a core cross-reference.
    // Fast (one-layer) stray capacitance, the same choice MagneticFilterImpedance makes when
    // it SCORES rather than verifies. The full model needs a wound coil, and the dummy coil
    // below is deliberately not windable on every candidate geometry -- a bare-core window
    // that rejects the preset sections makes the winder return no turns and the full model
    // throw (ABT #850), which would drop candidates for a reason that has nothing to do with
    // their impedance. Every core here is compared under the same capacitance model, so the
    // ranking is unaffected.
    constexpr bool kFastCapacitanceForScoring = true;
    auto impedanceModel = Impedance(kFastCapacitanceForScoring);
    // Candidates are compared on their materials' tabulated complex permeability only: one whose
    // data do not cover a sampled frequency drops out of this filter (the catch below), and is never
    // ranked on an estimate (ABT #1861, proposal D5).
    impedanceModel.set_tabulated_complex_permeability_only(true);
    // The placeholder winding is the one MagnetizingInductance uses for its coil-less shim:
    // a quick bobbin built from the core itself and one real wire. A DUMMY_SENTINEL_NAME
    // bobbin is rejected outright by the capacitance model ("Bobbin is dummy"), and the
    // impedance of a core under a fixed turn count does not depend on the gauge, so the
    // concrete wire biases nothing -- it only has to exist.
    auto windMagnetic = [referenceNumberTurns](Core core) {
        Magnetic magnetic;
        magnetic.set_core(core);
        Coil coil;
        coil.set_bobbin(Bobbin::create_quick_bobbin(core));
        Winding winding;
        winding.set_name("winding 0");
        winding.set_number_turns(referenceNumberTurns);
        winding.set_number_parallels(1);
        winding.set_isolation_side_from_index(0);
        winding.set_wire("Round 0.475 - Grade 1");
        coil.set_functional_description({winding});
        magnetic.set_coil(coil);
        return magnetic;
    };

    // The reference is compared only where its material has complex permeability: outside
    // the tabulated span there is no data (get_complex_permeability throws), so a sampled
    // frequency past it (e.g. 100 MHz and 1 GHz on 3C91, whose table ends at 30 MHz) cannot
    // carry a reference value. A reference whose data covers none of the sampled
    // frequencies cannot be cross-referenced by impedance at all.
    std::vector<double> sampledFrequencies;
    {
        auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(referenceCore.resolve_material());
        for (auto frequency : _frequencies) {
            if (frequency >= minimumMaterialFrequency && frequency <= maximumMaterialFrequency) {
                sampledFrequencies.push_back(frequency);
            }
        }
        if (sampledFrequencies.empty()) {
            throw InvalidInputException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN, "Reference core material " + referenceCore.resolve_material().get_name() + ": complex permeability (" + std::to_string(minimumMaterialFrequency) + " Hz to " +
                                     std::to_string(maximumMaterialFrequency) + " Hz) covers none of the impedance cross-reference frequencies");
        }
    }
    std::vector<double> referenceImpedances;
    {
        auto referenceMagnetic = windMagnetic(referenceCore);
        for (auto frequency : sampledFrequencies) {
            referenceImpedances.push_back(std::abs(impedanceModel.calculate_impedance(referenceMagnetic, frequency)));
        }
    }
    // A reference that reads zero at every frequency carries no curve to match against;
    // scoring every candidate against it would rank by nothing. Fail loudly instead of
    // returning an arbitrary order.
    if (std::all_of(referenceImpedances.begin(), referenceImpedances.end(), [](double z){ return z <= 0; })) {
        throw std::runtime_error("Reference core has no impedance at any sampled frequency; cannot cross-reference by impedance");
    }
    add_scored_value("Reference", CoreCrossReferencerFilters::IMPEDANCE, 0);

    std::vector<double> newScoring;
    std::vector<std::pair<Core, double>> filteredCoresWithScoring;
    std::list<size_t> listOfIndexesToErase;

    for (size_t coreIndex = 0; coreIndex < (*unfilteredCores).size(); ++coreIndex){
        Core core = (*unfilteredCores)[coreIndex].first;

        if ((*_validScorings).contains(CoreCrossReferencerFilters::IMPEDANCE)) {
            if ((*_validScorings)[CoreCrossReferencerFilters::IMPEDANCE].contains(core.get_name().value())) {
                if ((*_validScorings)[CoreCrossReferencerFilters::IMPEDANCE][core.get_name().value()]) {
                    newScoring.push_back((*_scorings)[CoreCrossReferencerFilters::IMPEDANCE][core.get_name().value()]);
                }
                else {
                    listOfIndexesToErase.push_back(coreIndex);
                }
                continue;
            }
        }

        double deviation = 0;
        size_t sampled = 0;
        bool usable = true;
        try {
            auto candidateMagnetic = windMagnetic(core);
            for (size_t i = 0; i < sampledFrequencies.size(); ++i) {
                double candidateImpedance = std::abs(impedanceModel.calculate_impedance(candidateMagnetic, sampledFrequencies[i]));
                // Skip a frequency where either side is zero rather than treating it as a
                // perfect or infinite match: log10 of a ratio with a zero in it is not a
                // number, and silently substituting one would invent a score.
                if (candidateImpedance <= 0 || referenceImpedances[i] <= 0) {
                    continue;
                }
                deviation += std::abs(std::log10(candidateImpedance / referenceImpedances[i]));
                ++sampled;
            }
        }
        catch (const std::exception& e) {
            // A material without the complex permeability the impedance model needs cannot
            // be compared on impedance. That is a data gap, not a reason to rank it
            // arbitrarily, so it drops out of THIS filter's results.
            usable = false;
        }

        if (!usable || sampled == 0) {
            listOfIndexesToErase.push_back(coreIndex);
            continue;
        }

        double meanDeviation = deviation / sampled;
        newScoring.push_back(meanDeviation);
        add_scoring(core.get_name().value(), CoreCrossReferencerFilters::IMPEDANCE, meanDeviation);
        add_scored_value(core.get_name().value(), CoreCrossReferencerFilters::IMPEDANCE, meanDeviation);
    }

    for (size_t i = 0; i < (*unfilteredCores).size(); ++i) {
        if (listOfIndexesToErase.size() > 0 && i == listOfIndexesToErase.front()) {
            listOfIndexesToErase.pop_front();
        }
        else {
            filteredCoresWithScoring.push_back((*unfilteredCores)[i]);
        }
    }

    if (filteredCoresWithScoring.size() != newScoring.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened while filtering by impedance, size of filteredCoresWithScoring: " + std::to_string(filteredCoresWithScoring.size()) + ", size of newScoring: " + std::to_string(newScoring.size()));
    }

    if (filteredCoresWithScoring.size() > 0) {
        normalize_scoring(&filteredCoresWithScoring, &newScoring, weight, (*_filterConfiguration)[CoreCrossReferencerFilters::IMPEDANCE]);
    }
    return filteredCoresWithScoring;
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::get_cross_referenced_core(Core referenceCore, int64_t referenceNumberTurns, Inputs inputs, size_t maximumNumberResults) {
    return get_cross_referenced_core(referenceCore, referenceNumberTurns, inputs, _weights, maximumNumberResults);
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::get_cross_referenced_core(Core referenceCore, int64_t referenceNumberTurns, Inputs inputs, std::map<CoreCrossReferencerFilters, double> weights, size_t maximumNumberResults) {
    _weights = weights;
    // ABT #1620: the scores are distances to THIS reference core. The filters cache a candidate's
    // valid score in these maps, which used to survive across calls, so a second reference core
    // was ranked by the first one's distances.
    _scorings.clear();
    _validScorings.clear();
    _scoredValues.clear();

    if (coreDatabase.empty()) {
        load_cores();
    }

    std::vector<std::pair<Core, double>> cores;
    std::string referenceShapeName = referenceCore.get_shape_name();
    std::string referenceMaterialName = referenceCore.get_material_name();

    if (!referenceCore.get_name()) {
        referenceCore.set_name("Custom");
    }

    MaximumDimensions maximumDimensions;
    bool useMaximumDimensions = false;
    if (inputs.get_design_requirements().get_maximum_dimensions()) {
        maximumDimensions = inputs.get_design_requirements().get_maximum_dimensions().value();
        useMaximumDimensions = true;
    }

    // Cores in a proprietary material are for hand use only (see core_material_selectable_by_advisers).
    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }
    std::set<std::string> unselectableMaterialNames;
    for (const auto& [materialName, coreMaterial] : coreMaterialDatabase) {
        if (!core_material_selectable_by_advisers(coreMaterial)) {
            unselectableMaterialNames.insert(materialName);
        }
    }

    for (auto core : coreDatabase){
        if (unselectableMaterialNames.count(core.get_material_name())) {
            continue;
        }
        if (referenceShapeName != core.get_shape_name() || referenceMaterialName != core.get_material_name()) {
            if (_onlyManufacturer && !core.get_manufacturer_info()) {
                // Was an unchecked ->get_name() on an empty optional (ABT #1616).
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                            "Core " + core.get_name().value_or("(unnamed)") + " in the cross-referencer database has no manufacturerInfo to filter by manufacturer " + _onlyManufacturer.value());
            }
            if (!_onlyManufacturer || core.get_manufacturer_info()->get_name() == _onlyManufacturer.value()) {
                if (!_onlyReferenceMaterial || referenceMaterialName == core.get_material_name()) {
                    if (!core.get_processed_description()) {
                        core.process_data();
                        core.process_gap_or_throw();
                    }
                    if (!useMaximumDimensions || core.fits(maximumDimensions, false)) {
                        cores.push_back({core, 0.0});
                    }
                }
            }
        }
    }

    if (!referenceCore.get_processed_description()) {
        referenceCore.process_data();
        referenceCore.process_gap_or_throw();
    }

    // One pass at the fixed _limit, over the whole pool. The ranking must not depend on how many
    // results the caller asked for: asking for N and for M > N gives the same first N entries with
    // the same scores. A widening loop that stops as soon as N candidates survive would make the
    // pool (and so the pool-relative min-max scores) depend on N.
    auto filteredCores = apply_filters(&cores, referenceCore, referenceNumberTurns, inputs, weights, maximumNumberResults, _limit);

    return filteredCores;
}

std::vector<std::pair<Core, double>> CoreCrossReferencer::apply_filters(std::vector<std::pair<Core, double>>* cores, Core referenceCore, int64_t referenceNumberTurns, Inputs inputs, std::map<CoreCrossReferencerFilters, double> weights, size_t maximumNumberResults, double limit) {
    MagneticCoreFilterPermeance filterPermeance;
    MagneticCoreFilterCoreLosses filterVolumetricLosses;
    MagneticCoreFilterWindingWindowArea filterWindingWindowArea; // CCR-BUG-1 FIX: names now match types
    MagneticCoreFilterEffectiveArea filterEffectiveArea; // CCR-BUG-1 FIX: names now match types
    MagneticCoreFilterEnvelopingVolume filterEnvelopingVolume;
    MagneticCoreFilterImpedance filterImpedance;

    wire_cross_referencer_filters<CoreCrossReferencerFilters>(
        {&filterPermeance, &filterVolumetricLosses, &filterWindingWindowArea, &filterEffectiveArea, &filterEnvelopingVolume, &filterImpedance},
        &_scorings, &_validScorings, &_scoredValues, &_filterConfiguration);

    using F = CoreCrossReferencerFilters;
    // Order matches the prior magic_enum::enum_for_each iteration of
    // CoreCrossReferencerFilters (PERMEANCE → WINDING_WINDOW_AREA →
    // ENVELOPING_VOLUME → EFFECTIVE_AREA). CORE_LOSSES and SATURATION
    // are intentionally absent from this list — CORE_LOSSES runs as a
    // separate trailing step on the whole geometric pool, and SATURATION
    // is consumed by CORE_LOSSES as a saturationWeight argument.
    std::vector<CrossReferencerStep<Core, F>> steps = {
        {F::PERMEANCE,
         [&](auto* r){ return filterPermeance.filter_core(r, referenceCore, inputs, _models, weights[F::PERMEANCE], limit); }},
        {F::WINDING_WINDOW_AREA,
         [&](auto* r){ return filterWindingWindowArea.filter_core(r, referenceCore, weights[F::WINDING_WINDOW_AREA], limit); }},
        {F::ENVELOPING_VOLUME,
         [&](auto* r){ return filterEnvelopingVolume.filter_core(r, referenceCore, weights[F::ENVELOPING_VOLUME], limit); }},
        {F::EFFECTIVE_AREA,
         [&](auto* r){ return filterEffectiveArea.filter_core(r, referenceCore, weights[F::EFFECTIVE_AREA], limit); }},
    };

    auto rankedCores = run_cross_referencer_pipeline(*cores, steps, "CoreCrossReferencer");

    // CORE_LOSSES (and SATURATION, which it scores) run on the whole geometric pool, not on a
    // pre-pruned top slice: their scores are min-max normalised over the set they see, so pruning
    // that set by the requested result count would make every score depend on that count.
    rankedCores = filterVolumetricLosses.filter_core(
        &rankedCores, referenceCore, referenceNumberTurns, inputs, _models,
        weights[F::CORE_LOSSES], limit, weights[F::SATURATION]);

    // IMPEDANCE is costlier still -- a curve per candidate rather than a scalar -- so it
    // runs last, and only when a caller asked for it. Its own
    // filter_core returns early when the weight is 0, so the cost is not paid by the
    // cross-references that do not want it.
    rankedCores = filterImpedance.filter_core(
        &rankedCores, referenceCore, referenceNumberTurns, weights[F::IMPEDANCE], limit);
    logEntry("There are " + std::to_string(rankedCores.size())
                 + " after filtering by " + to_string(F::IMPEDANCE) + ".",
             "CoreCrossReferencer", 2);
    logEntry("There are " + std::to_string(rankedCores.size())
                 + " after filtering by " + to_string(F::CORE_LOSSES) + ".",
             "CoreCrossReferencer", 2);

    if (rankedCores.size() > maximumNumberResults) {
        rankedCores.resize(maximumNumberResults);
    }

    return rankedCores;
}

} // namespace OpenMagnetics
