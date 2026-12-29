#include "advisers/MagneticFilter.h"
#include "support/Settings.h"
#include <numbers>
#include "physical_models/WireBend.h"
#include "advisers/MagneticFilterInternal.h"
#include "physical_models/Temperature.h"
#include "constructive_models/NumberTurns.h"
#include "physical_models/MagneticEnergy.h"
#include "physical_models/WindingLosses.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "physical_models/CoreTemperature.h"
#include "physical_models/Impedance.h"
#include "physical_models/LeakageInductance.h"
#include <magic_enum.hpp>

#include <cfloat>
#include <cmath>
#include <limits>
#include <algorithm>
#include "support/Exceptions.h"
#include "support/Logger.h"
#include "processors/ResultsAnalyzer.h"

namespace OpenMagnetics {

std::string inductance_flux_cache_key(const Magnetic& magnetic) {
    std::string key = magnetic.get_reference() + "|material " + magnetic.get_core().get_material_name() + "|turns";
    for (const auto& winding : magnetic.get_coil().get_functional_description()) {
        key += " " + std::to_string(winding.get_number_turns());
    }
    key += "|gaps";
    for (const auto& gap : magnetic.get_core().get_gapping()) {
        key += " " + std::to_string(gap.get_length());
    }
    return key;
}

// Phase 5: helpers previously defined in this file (is_pqi_or_ui_shape,
// default_loss_filter_models, compute_maximum_power_mean_and_maybe_force_steinmetz,
// prepare_bobbin_for_non_pqi, CoreLossesPick/compute_core_losses_with_negative_guard,
// finalize_losses_scoring, cached_or_compute_scoring) now live in
// advisers/MagneticFilterInternal.h so future split-out filter .cpp files
// can share them without duplicating code or losing the documentation.

std::shared_ptr<MagneticFilter> MagneticFilter::factory(MagneticFilters filterName, std::optional<Inputs> inputs) {
    switch(filterName) {
        case MagneticFilters::AREA_PRODUCT:
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter AREA_PRODUCT");
            }
            return std::make_shared<MagneticFilterAreaProduct>(inputs.value());
        case MagneticFilters::ENERGY_STORED:
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter ENERGY_STORED");
            }
            return std::make_shared<MagneticFilterEnergyStored>(inputs.value());
        case MagneticFilters::ESTIMATED_COST:
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter ESTIMATED_COST");
            }
            return std::make_shared<MagneticFilterEstimatedCost>(inputs.value());
        case MagneticFilters::COST:
            return std::make_shared<MagneticFilterCost>();
        case MagneticFilters::CORE_AND_DC_LOSSES:
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter CORE_AND_DC_LOSSES");
            }
            return std::make_shared<MagneticFilterCoreAndDcLosses>(inputs.value());
        case MagneticFilters::CORE_DC_AND_SKIN_LOSSES:
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter CORE_DC_AND_SKIN_LOSSES");
            }
            return std::make_shared<MagneticFilterCoreDcAndSkinLosses>(inputs.value());
        case MagneticFilters::LOSSES:
            return std::make_shared<MagneticFilterLosses>();
        case MagneticFilters::LOSSES_NO_PROXIMITY:
            return std::make_shared<MagneticFilterLossesNoProximity>();
        case MagneticFilters::DIMENSIONS:
            return std::make_shared<MagneticFilterDimensions>();
        case MagneticFilters::CORE_MINIMUM_IMPEDANCE:
            return std::make_shared<MagneticFilterCoreMinimumImpedance>();
        case MagneticFilters::AREA_NO_PARALLELS:
            return std::make_shared<MagneticFilterAreaNoParallels>();
        case MagneticFilters::AREA_WITH_PARALLELS:
            return std::make_shared<MagneticFilterAreaWithParallels>();
        case MagneticFilters::EFFECTIVE_RESISTANCE:
            return std::make_shared<MagneticFilterEffectiveResistance>();
        case MagneticFilters::PROXIMITY_FACTOR:
            return std::make_shared<MagneticFilterProximityFactor>();
        case MagneticFilters::SOLID_INSULATION_REQUIREMENTS:
            return std::make_shared<MagneticFilterSolidInsulationRequirements>();
        case MagneticFilters::TURNS_RATIOS:
            return std::make_shared<MagneticFilterTurnsRatios>();
        case MagneticFilters::MAXIMUM_DIMENSIONS:
            return std::make_shared<MagneticFilterMaximumDimensions>();
        case MagneticFilters::SATURATION:
            return std::make_shared<MagneticFilterSaturation>();
        case MagneticFilters::DC_CURRENT_DENSITY:
            return std::make_shared<MagneticFilterDcCurrentDensity>();
        case MagneticFilters::EFFECTIVE_CURRENT_DENSITY:
            return std::make_shared<MagneticFilterEffectiveCurrentDensity>();
        case MagneticFilters::IMPEDANCE:
            return std::make_shared<MagneticFilterImpedance>();
        case MagneticFilters::MAGNETIZING_INDUCTANCE:
            return std::make_shared<MagneticFilterMagnetizingInductance>();
        case MagneticFilters::SKIN_LOSSES_DENSITY:
            return std::make_shared<MagneticFilterSkinLossesDensity>();
        case MagneticFilters::FRINGING_FACTOR:
            // Phase 1 fix: previously used default ctor, leaving
            // _reluctanceModel null → SIGSEGV in evaluate_magnetic.
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter FRINGING_FACTOR");
            }
            return std::make_shared<MagneticFilterFringingFactor>(inputs.value());
        case MagneticFilters::VOLUME:
            return std::make_shared<MagneticFilterVolume>();
        case MagneticFilters::AREA:
            return std::make_shared<MagneticFilterArea>();
        case MagneticFilters::HEIGHT:
            return std::make_shared<MagneticFilterHeight>();
        case MagneticFilters::TEMPERATURE_RISE:
            return std::make_shared<MagneticFilterTemperatureRise>();
        case MagneticFilters::LOSSES_TIMES_VOLUME:
            return std::make_shared<MagneticFilterLossesTimesVolume>();
        case MagneticFilters::VOLUME_TIMES_TEMPERATURE_RISE:
            return std::make_shared<MagneticFilterVolumeTimesTemperatureRise>();
        case MagneticFilters::LOSSES_TIMES_VOLUME_TIMES_TEMPERATURE_RISE:
            return std::make_shared<MagneticFilterLossesTimesVolumeTimesTemperatureRise>();
        case MagneticFilters::LOSSES_NO_PROXIMITY_TIMES_VOLUME:
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter LOSSES_NO_PROXIMITY_TIMES_VOLUME");
            }
            return std::make_shared<MagneticFilterLossesNoProximityTimesVolume>();
        case MagneticFilters::LOSSES_NO_PROXIMITY_TIMES_VOLUME_TIMES_TEMPERATURE_RISE:
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter LOSSES_NO_PROXIMITY_TIMES_VOLUME_TIMES_TEMPERATURE_RISE");
            }
            return std::make_shared<MagneticFilterLossesNoProximityTimesVolumeTimesTemperatureRise>();
        case MagneticFilters::MAGNETOMOTIVE_FORCE:
            return std::make_shared<MagnetomotiveForce>();
        case MagneticFilters::LEAKAGE_INDUCTANCE:
            return std::make_shared<MagneticFilterLeakageInductance>(LeakageInductanceFilterMode::MINIMIZE_LEAKAGE_RATIO);
        case MagneticFilters::LEAKAGE_INDUCTANCE_TARGET:
            return std::make_shared<MagneticFilterLeakageInductance>(LeakageInductanceFilterMode::TARGET);
        case MagneticFilters::TEMPERATURE:
            // Phase 1 fix: previously used default ctor, leaving
            // _coreLossesModel null → NPE in evaluate_magnetic.
            // _maximumTemperature defaults to 130 °C as before.
            if (!inputs) {
                throw InvalidInputException("Inputs needed for filter TEMPERATURE");
            }
            return std::make_shared<MagneticFilterTemperature>(inputs.value(), 130.0);
        case MagneticFilters::TURN_COUNT:
            return std::make_shared<MagneticFilterTurnCount>();
        case MagneticFilters::WINDABILITY:
            // Needs no Inputs: whether a wire can be bent around its former is a property of the
            // magnetic alone.
            return std::make_shared<MagneticFilterWindability>();
        case MagneticFilters::LOSS_MODEL_FREQUENCY_SPAN:
            // Needs no Inputs at construction: the span is the material's, the frequencies are read
            // per call from the `inputs` argument of evaluate_magnetic.
            return std::make_shared<MagneticFilterLossModelFrequencySpan>();
        case MagneticFilters::DATASHEET_LIMITS:
            // No Inputs needed at construction — datasheet limits are read per
            // call from the candidate magnetic, operating values from the
            // `inputs` argument of evaluate_magnetic.
            return std::make_shared<MagneticFilterDatasheetLimits>();
        default:
            throw ModelNotAvailableException("Unknown filter, available options are: {AREA_PRODUCT, ENERGY_STORED, ESTIMATED_COST, COST, CORE_AND_DC_LOSSES, CORE_DC_AND_SKIN_LOSSES, LOSSES, LOSSES_NO_PROXIMITY, DIMENSIONS, CORE_MINIMUM_IMPEDANCE, AREA_NO_PARALLELS, AREA_WITH_PARALLELS, EFFECTIVE_RESISTANCE, PROXIMITY_FACTOR, SOLID_INSULATION_REQUIREMENTS, TURNS_RATIOS, MAXIMUM_DIMENSIONS, SATURATION, DC_CURRENT_DENSITY, EFFECTIVE_CURRENT_DENSITY, IMPEDANCE, MAGNETIZING_INDUCTANCE, FRINGING_FACTOR, SKIN_LOSSES_DENSITY, VOLUME, AREA, HEIGHT, TEMPERATURE_RISE, LOSSES_TIMES_VOLUME, VOLUME_TIMES_TEMPERATURE_RISE, LOSSES_TIMES_VOLUME_TIMES_TEMPERATURE_RISE, LOSSES_NO_PROXIMITY_TIMES_VOLUME, LOSSES_NO_PROXIMITY_TIMES_VOLUME_TIMES_TEMPERATURE_RISE, LEAKAGE_INDUCTANCE, TEMPERATURE, TURN_COUNT, DATASHEET_LIMITS, WINDABILITY, LEAKAGE_INDUCTANCE_TARGET, LOSS_MODEL_FREQUENCY_SPAN}");
    }
}

bool MagneticFilter::lacks_windings(const Magnetic& magnetic, const Inputs& inputs) {
    if (inputs.get_operating_points().empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Completing a stand-in coil needs an operating point");
    }
    const size_t numberWindings = inputs.get_operating_points()[0].get_excitations_per_winding().size();
    const size_t numberCoilWindings = magnetic.get_coil().get_functional_description().size();
    const bool standIn = std::holds_alternative<std::string>(magnetic.get_coil().get_bobbin());
    return !(numberCoilWindings == numberWindings && (numberWindings == 1 || !standIn));
}

Magnetic MagneticFilterCoreLossesBased::complete_stand_in(const Magnetic& magnetic, const Inputs& inputs) const {
    if (!lacks_windings(magnetic, inputs)) {
        return magnetic;
    }
    if (!_application) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Completing the stand-in coil of candidate " + magnetic.get_reference() +
            " needs the adviser's application (set_application): it decides whether the added windings are sized to their current");
    }
    return with_every_winding(magnetic, inputs, _application.value());
}

Magnetic MagneticFilter::with_every_winding(const Magnetic& magnetic, const Inputs& inputs, MAS::MagneticApplication application) {
    if (!lacks_windings(magnetic, inputs)) {
        return magnetic;
    }
    const size_t numberWindings = inputs.get_operating_points()[0].get_excitations_per_winding().size();
    const size_t numberCoilWindings = magnetic.get_coil().get_functional_description().size();
    if (numberCoilWindings == 0 || numberCoilWindings > numberWindings) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Completing a stand-in coil: candidate " + magnetic.get_reference() + " carries " + std::to_string(numberCoilWindings) +
            " windings for an input with " + std::to_string(numberWindings));
    }
    std::vector<std::pair<Magnetic, double>> completed = {{magnetic, 0.0}};
    // The same rule as the core and magnetic advisers (ABT #1822): the parallels are sized to the
    // current unless the application is interference suppression.
    correct_windings(&completed, inputs, application != MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    if (completed[0].first.get_coil().get_functional_description().size() != numberWindings) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Completing a stand-in coil: candidate " + magnetic.get_reference() + " came back with " +
            std::to_string(completed[0].first.get_coil().get_functional_description().size()) + " windings for an input with " +
            std::to_string(numberWindings) + " (the turns ratios do not give every winding)");
    }
    return completed[0].first;
}

double MagneticFilter::get_conducting_area_for_current(const SignalDescriptor& current, double upperArea, double temperature,
                                                       double maximumEffectiveCurrentDensity) {
    if (!current.get_processed() || !current.get_processed()->get_rms()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Sizing a conductor to its current: the current has no processed rms");
    }
    if (!(maximumEffectiveCurrentDensity > 0) || !(upperArea > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Sizing a conductor to its current: the maximum effective current density and the upper area must be positive");
    }
    // The search depends on the current's rms and effective frequency and the strand only:
    // memoised per thread (the core adviser asks it per candidate and winding).
    const double rms = current.get_processed()->get_rms().value();
    if (!current.get_processed()->get_effective_frequency()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Sizing a conductor to its current: the current has no effective frequency");
    }
    const auto cacheKey = std::make_tuple(rms, current.get_processed()->get_effective_frequency().value(), upperArea, temperature,
                                          maximumEffectiveCurrentDensity);
    thread_local std::map<std::tuple<double, double, double, double, double>, double> conductingAreaCache;
    if (auto cached = conductingAreaCache.find(cacheKey); cached != conductingAreaCache.end()) {
        return cached->second;
    }
    double lowerArea = rms / maximumEffectiveCurrentDensity;
    if (!(lowerArea > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Sizing a conductor to its current: the current has no rms to size copper for");
    }
    auto density_at = [&](double conductingArea) {
        return Wire::get_wire_for_conducting_area(conductingArea, temperature, true).calculate_effective_current_density(current, temperature);
    };
    if (lowerArea >= upperArea || density_at(lowerArea) <= maximumEffectiveCurrentDensity) {
        return conductingAreaCache[cacheKey] = std::min(lowerArea, upperArea);
    }
    while (upperArea / lowerArea > 1.001) {
        const double middleArea = std::sqrt(lowerArea * upperArea);
        if (density_at(middleArea) > maximumEffectiveCurrentDensity) {
            lowerArea = middleArea;
        }
        else {
            upperArea = middleArea;
        }
    }
    return conductingAreaCache[cacheKey] = upperArea;
}

Magnetic MagneticFilter::with_copper_sized_to_current(const Magnetic& magnetic, const Inputs& inputs, double maximumEffectiveCurrentDensity,
                                                       bool fillWindow) {
    const auto& operatingPoints = inputs.get_operating_points();
    if (operatingPoints.empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Sizing stand-in copper: the inputs have no operating points");
    }
    const auto windings = magnetic.get_coil().get_functional_description();
    const double temperature = inputs.get_maximum_temperature();
    // Per winding: the copper the maximum effective current density asks for (minimumArea) and the
    // stand-in strand's (strandArea), for the windings one strand carries with copper to spare.
    std::map<size_t, std::pair<double, double>> spareWindings;
    double fixedWindowArea = 0;
    double spareWindowArea = 0;
    std::map<size_t, int64_t> bundleWindings;
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        auto winding = windings[windingIndex];
        Wire strand = winding.resolve_wire();
        const double strandConductingArea = strand.calculate_conducting_area();
        const double strandDiameter = strand.get_conducting_diameter() ? resolve_dimensional_values(strand.get_conducting_diameter().value()) : 0;
        const double windingCopper = static_cast<double>(winding.get_number_turns()) * winding.get_number_parallels() * strandConductingArea;
        bool spare = winding.get_number_parallels() == 1 && strand.get_type() == WireType::ROUND && strandDiameter > 0;
        double minimumArea = 0;
        for (size_t operatingPointIndex = 0; spare && operatingPointIndex < operatingPoints.size(); ++operatingPointIndex) {
            const auto& excitations = operatingPoints[operatingPointIndex].get_excitations_per_winding();
            if (windingIndex >= excitations.size() || !excitations[windingIndex].get_current()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA,
                    "Sizing stand-in copper: operating point " + std::to_string(operatingPointIndex) + " has no current for winding " +
                    std::to_string(windingIndex));
            }
            const SignalDescriptor current = excitations[windingIndex].get_current().value();
            if (strand.calculate_effective_current_density(current, temperature) > maximumEffectiveCurrentDensity) {
                spare = false;
                break;
            }
            minimumArea = std::max(minimumArea,
                get_conducting_area_for_current(current, strandConductingArea, temperature, maximumEffectiveCurrentDensity));
        }
        if (spare && minimumArea < strandConductingArea) {
            spareWindings[windingIndex] = {minimumArea, strandConductingArea};
            const double minimumDiameter = std::sqrt(4 * minimumArea / std::numbers::pi);
            spareWindowArea += static_cast<double>(winding.get_number_turns()) * minimumArea / Wire::get_filling_factor_round(minimumDiameter);
        }
        else if (strandDiameter > 0) {
            // Strands sized to the current (parallels at the maximum density): more parallels of
            // the same strand are as windable, so they scale with the window too.
            bundleWindings[windingIndex] = winding.get_number_parallels();
            spareWindowArea += windingCopper / Wire::get_filling_factor_round(strandDiameter);
        }
        else {
            fixedWindowArea += windingCopper;
        }
    }
    if (spareWindings.empty() && bundleWindings.empty()) {
        return magnetic;
    }

    // The coil stage may wind those windings with any round wire between that minimum and the
    // strand, and thicker copper runs cooler: the copper is the thickest that still fits, the
    // window filled as MagneticFilterWindowCopperCapacity fills it (round-wire filling factor
    // times the bobbin filling factor), then checked laid out as whole layers (fast_wind).
    const auto& core = magnetic.get_core();
    if (core.get_winding_windows().empty() || !core.get_winding_windows()[0].get_area()) {
        throw CoreNotProcessedException("Sizing stand-in copper: core " + magnetic.get_reference() + " has no winding window area");
    }
    const double usableWindowArea = core.get_winding_windows()[0].get_area().value() *
                                    MagneticFilterAreaProduct::get_bobbin_filling_factor(core, inputs.get_wiring_technology());
    const double maximumScale = std::max(1.0, (usableWindowArea - fixedWindowArea) / spareWindowArea);
    const std::string shapeName = core.get_shape_name();
    const bool windable = !is_pqi_or_ui_shape(shapeName);

    auto sized_with = [&](double scale) {
        Magnetic sized = magnetic;
        auto sizedWindings = windings;
        for (const auto& [windingIndex, areas] : spareWindings) {
            const double conductingArea = std::min(areas.second, areas.first * scale);
            sizedWindings[windingIndex].set_wire(Wire::get_wire_for_conducting_area(conductingArea, temperature, true));
        }
        for (const auto& [windingIndex, numberParallels] : bundleWindings) {
            sizedWindings[windingIndex].set_number_parallels(
                std::max<int64_t>(numberParallels, static_cast<int64_t>(std::floor(static_cast<double>(numberParallels) * scale))));
        }
        sized.get_mutable_coil().set_functional_description(sizedWindings);
        return sized;
    };
    // Fits: the strand coil (losses) AND its merged-strand copy (thermal network) both lay out
    // as whole layers inside the window.
    const double mergeTemperature = saturation_derating_temperature(operatingPoints[0].get_conditions().get_ambient_temperature());
    auto fits = [&](Magnetic sized) {
        SettingsGuard<bool> coilDelimitGuard(settings, &Settings::get_coil_delimit_and_compact, &Settings::set_coil_delimit_and_compact, false);
        if (std::holds_alternative<std::string>(sized.get_coil().get_bobbin())) {
            prepare_bobbin_for_non_pqi(&sized, shapeName);
        }
        Magnetic merged = with_merged_strands(sized, mergeTemperature);
        // The merged copy first: one conductor per turn lays out faster than the strand bundle,
        // and a merged coil that does not fit settles the question without the strand layout.
        for (auto* laidOut : {&merged, &sized}) {
            laidOut->get_mutable_coil().fast_wind();
            if (!laidOut->get_coil().get_turns_description().has_value() || !laidOut->get_mutable_coil().are_sections_and_layers_fitting()) {
                return false;
            }
        }
        return true;
    };
    if (!fillWindow) {
        return sized_with(1.0);
    }
    if (!windable || maximumScale == 1.0) {
        return sized_with(maximumScale);
    }
    // The window fill, else the geometric middle between it and the minimum copper, else the
    // minimum copper (its fit is the caller's to judge): at most two layouts per candidate.
    for (double scale : {maximumScale, std::sqrt(maximumScale)}) {
        auto sized = sized_with(scale);
        if (fits(sized)) {
            return sized;
        }
    }
    return sized_with(1.0);
}

Magnetic MagneticFilter::with_merged_strands(const Magnetic& magnetic, double temperature) {
    Magnetic merged = magnetic;
    auto windings = merged.get_coil().get_functional_description();
    bool changed = false;
    for (auto& winding : windings) {
        if (winding.get_number_parallels() > 1) {
            auto strand = winding.resolve_wire();
            const double copperArea = strand.calculate_conducting_area() * winding.get_number_parallels();
            winding.set_wire(Wire::get_wire_for_conducting_area(copperArea, temperature, true));
            winding.set_number_parallels(1);
            changed = true;
        }
    }
    if (changed) {
        merged.get_mutable_coil().set_functional_description(windings);
    }
    return merged;
}

std::optional<std::string> MagneticFilter::core_losses_not_evaluable_reason(Magnetic* magnetic) {
    if (!magnetic->has_core()) {
        return std::nullopt;
    }
    auto material = CoreLossesModel::resolve_loss_material(magnetic->get_core());
    if (!CoreLossesModel::get_methods(material).empty()) {
        return std::nullopt;
    }
    return "core material '" + material.get_name() +
           "' carries no core-loss data any model can evaluate (no Steinmetz, Roshen, proprietary or loss-factor "
           "method in its volumetricLosses, and no massLosses)";
}

bool MagneticFilterLossModelFrequencySpan::is_material_evaluable(const CoreMaterial& material, const Inputs& inputs,
                                                                 std::optional<CoreLossesModels> model) {
    return !material_not_evaluable_reason(material, inputs, model);
}

std::optional<std::string> MagneticFilterLossModelFrequencySpan::material_not_evaluable_reason(const CoreMaterial& material, const Inputs& inputs,
                                                                                              std::optional<CoreLossesModels> model) {
    auto availableModels = CoreLossesModel::get_methods(material);
    // Why `modelName` cannot be evaluated at every operating frequency, or nullopt when it can. Only
    // the Steinmetz family reads the fitted ranges (see CoreLossesModel::evaluates_steinmetz_ranges).
    auto operatingFrequenciesOutsideSpan = [&](CoreLossesModels modelName) -> std::optional<std::string> {
        auto coreLossesModel = CoreLossesModel::factory(modelName);
        if (!CoreLossesModel::evaluates_steinmetz_ranges(coreLossesModel.get())) {
            return std::nullopt;
        }
        // Settings::allowMaterialDataExtrapolation (on by default, Alf 2026-10-25): a frequency outside the span is
        // evaluated by extrapolating the nearest fitted range, and get_steinmetz_coefficients logs a
        // WARNING for it when the losses are computed, so the span no longer bars the material. Its
        // data must still be well formed: get_steinmetz_fitted_span throws for missing range bounds.
        // Under an adviser the getter reads false (ABT #1652, MaterialDataExtrapolationBarrier), so
        // there the span keeps barring the material whatever the caller set.
        auto [spanMinimum, spanMaximum] = CoreLossesModel::get_steinmetz_fitted_span(material);
        if (Settings::GetInstance().get_allow_material_data_extrapolation()) {
            return std::nullopt;
        }
        std::vector<double> outside;
        for (auto& operatingPoint : inputs.get_operating_points()) {
            for (auto& excitation : operatingPoint.get_excitations_per_winding()) {
                double frequency = excitation.get_frequency();
                if ((frequency < spanMinimum || frequency > spanMaximum) &&
                    std::find(outside.begin(), outside.end(), frequency) == outside.end()) {
                    outside.push_back(frequency);
                }
            }
        }
        if (outside.empty()) {
            return std::nullopt;
        }
        std::string frequencies;
        for (auto frequency : outside) {
            frequencies += (frequencies.empty() ? "" : ", ") + std::to_string(frequency) + " Hz";
        }
        return "core material '" + material.get_name() + "': its " + std::string(magic_enum::enum_name(modelName)) +
               " core-loss coefficients are fitted over " + std::to_string(spanMinimum) + " Hz to " +
               std::to_string(spanMaximum) + " Hz, and the operating frequency " + frequencies +
               " lies outside that span; its core losses there would be an extrapolation of the fit";
    };
    // An explicitly requested model (ABT #1497) is the only one CoreLosses runs, and it throws for a
    // material that cannot run it: such a material is not evaluable, never judged by another model.
    auto requestedModel = Settings::GetInstance().get_core_losses_requested_model();
    if (requestedModel) {
        if (!CoreLosses::can_run_requested_model(requestedModel.value(), availableModels)) {
            return "core material '" + material.get_name() + "' cannot run the requested core-loss model " +
                   std::string(magic_enum::enum_name(requestedModel.value()));
        }
        if (auto reason = operatingFrequenciesOutsideSpan(requestedModel.value())) {
            return reason;
        }
    }
    // The model the default cascade runs: the first of its order the material supports. A caller's
    // model heads that order exactly as CoreLosses::set_core_losses_model_name puts it there, so asking
    // IGSE of a Roshen-only material judges the Roshen model that will run, not a Steinmetz span the
    // material does not have.
    auto modelOrder = Settings::GetInstance().get_core_losses_model_names();
    if (model) {
        modelOrder.front() = model.value();
    }
    std::optional<CoreLossesModels> modelThatRuns;
    for (auto modelName : modelOrder) {
        if (std::find(availableModels.begin(), availableModels.end(), modelName) != availableModels.end()) {
            modelThatRuns = modelName;
            break;
        }
    }
    if (!modelThatRuns) {
        // No model can evaluate this material at all (e.g. raw loss points only): not evaluable. The
        // loss calculation itself still throws for it.
        return "core material '" + material.get_name() + "' supports none of the core-loss models in the settings' order";
    }
    return operatingFrequenciesOutsideSpan(modelThatRuns.value());
}

std::pair<bool, double> MagneticFilterLossModelFrequencySpan::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    if (inputs == nullptr) {
        throw InvalidInputException("Inputs needed for filter LOSS_MODEL_FREQUENCY_SPAN");
    }
    bool valid = is_material_evaluable(magnetic->get_core().resolve_material(), *inputs);
    return {valid, valid ? 1.0 : 0.0};
}

std::pair<bool, double> MagneticFilterWindability::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    auto coil = magnetic->get_mutable_coil();
    auto bobbin = coil.resolve_bobbin();
    if (!bobbin.get_processed_description()) {
        // Nothing to wind around yet. A candidate without a resolved bobbin is not the place to
        // decide windability, and inventing a former here would be inventing the answer.
        return {true, 0.0};
    }

    const auto columnShape = bobbin.get_processed_description()->get_column_shape();
    if (columnShape != ColumnShape::RECTANGULAR && columnShape != ColumnShape::IRREGULAR) {
        // A round or oblong column is all corner: its radius is its own, and every turn follows
        // it by construction. There is no tighter bend anywhere on the turn to judge.
        return {true, 0.0};
    }

    // A former that does not state its corner follows the column of the core it is wound on
    // (the magnetic's own core, before any catalogue interpolation). For an EFD the corner is the
    // chamfer leg q, which makes this judgement optimistic there (see
    // Bobbin::get_core_column_corner_radius).
    if (!bobbin.get_processed_description()->get_column_corner_radius() && magnetic->has_core() &&
        magnetic->get_core().get_processed_description()) {
        bobbin.set_column_corner_radius_from_core(magnetic->get_core());
    }
    const double cornerRadius = bobbin.get_column_corner_radius();
    // Read the window off the processed description rather than through
    // Bobbin::get_winding_window_shape(), which throws when a bobbin carries no winding windows
    // at all. This filter runs over the whole core catalogue, and a candidate that cannot answer
    // the question is one to abstain on, never one to fail the run on.
    //
    // get_processed_description() hands back the optional BY VALUE and get_winding_windows()
    // returns a reference INTO it, so the description has to be a named local: binding the vector
    // straight off the call would leave a reference into a temporary that is already gone.
    const auto processedDescription = bobbin.get_processed_description().value();
    const auto& windingWindows = processedDescription.get_winding_windows();
    // An absent shape reads as RECTANGULAR, which is the convention
    // Bobbin::get_winding_window_shape() itself uses; an absent WINDOW says nothing either way,
    // so it abstains.
    const bool wrapsACoreSection =
        windingWindows.empty() || (windingWindows[0].get_shape() &&
                                   windingWindows[0].get_shape().value() ==
                                       WindingWindowShape::ROUND);
    if (cornerRadius <= 0 && wrapsACoreSection) {
        // A toroid whose ring edge is not stated. A round winding window means the turn wraps a
        // core cross-section rather than a moulded former, and create_quick_bobbin resolves that
        // edge from the part's coating -- so a zero here is a hand-authored toroidal bobbin that
        // carries no coating and no corner datum, i.e. nothing that says what the wire is pulled
        // over. Rejecting on a radius nobody stated would be inventing the answer, so the filter
        // abstains, as it does on an unresolved bobbin above. A zero on a RECTANGULAR window is a
        // different statement: that former really is specified sharp, and is judged as such.
        return {true, 0.0};
    }

    bool valid = true;
    double scoring = 0;
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        auto wire = coil.resolve_wire(windingIndex);
        if (wire.get_type() != WireType::ROUND && wire.get_type() != WireType::RECTANGULAR) {
            continue;  // no standardised bend data; see MagneticFilterWindability's note
        }

        // The turn laid against the column stands off by its own outer half-dimension, which is
        // how the coil places it.
        const double standoff = 0.5 * (wire.get_type() == WireType::ROUND
                                           ? Wire::calculate_outer_diameter(wire)
                                           : Wire::calculate_outer_width(wire));
        const auto axis = wire.get_type() == WireType::ROUND
                              ? BendAxis::ROUND
                              : WireBend::axis_from_bend_plane_dimension(wire, true);

        // THE QUESTION THIS FILTER ASKS: with the winding laid where the coil lays it -- tangent
        // to the former -- is the bend the wire is put through legal? That is evaluate() of the
        // radius it would actually follow, NOT solve(): solve never returns an illegal bend,
        // because it moves the wire instead, and a winding that only works by standing off the
        // former is exactly what this filter exists to catch.
        WoundCorner asLaid;
        try {
            asLaid = WireBend::evaluate(cornerRadius + standoff, wire, axis);
        }
        catch (const std::exception&) {
            // The standards stop somewhere (a conductor above 1,600 mm, a missing dimension).
            // Rejecting the whole candidate for that would reject designs this filter has no
            // opinion on, so it abstains on that winding and says nothing about it.
            continue;
        }

        if (asLaid.verdict == BendVerdict::BELOW_FLEXIBILITY && axis != BendAxis::EDGEWISE) {
            // Not windable: that wire cannot be bent around that former without cracking.
            // ABT #2004 (Alf, 2026-10-22): an EDGEWISE bend of rectangular wire below the
            // IEC 60317-0-2 Table 6 mandrel stays valid, exactly as real winding draws it
            // (Coil::refuse_turns_bent_tighter_than_the_wire_allows): that table qualifies the
            // coating, it is not a forming limit for edgewise winding. analyze_results reports it.
            // (IEC 60317-0-2 9 gives no edgewise heat-shock bend, so the scoring below adds nothing.)
            valid = false;
        }
        // How far the bend falls short of the comfortable (heat-shock) radius, as a fraction of
        // it: 0 when comfortable, approaching 1 as the bend collapses onto the wire itself.
        if (asLaid.heatShockRadius) {
            scoring += std::max(0.0, (asLaid.heatShockRadius.value() - asLaid.bendRadius) /
                                         asLaid.heatShockRadius.value());
        }
    }

    return {valid, scoring};
}

std::pair<bool, double> MagneticFilterSolidInsulationRequirements::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    bool valid = false;
    double scoring = 0;
    auto coreType = magnetic->get_core().get_functional_description().get_type();
    auto patterns = Coil::get_patterns(*inputs, coreType);
    auto repetitions = Coil::get_repetitions(*inputs, coreType);

    for (auto repetition : repetitions) {
        for (auto pattern : patterns) {
            auto aux = magnetic->get_mutable_coil().check_pattern_and_repetitions_integrity(pattern, repetition);
            pattern = aux.first;
            repetition = aux.second;
            auto combinationsSolidInsulationRequirementsForWires = InsulationCoordinator::get_solid_insulation_requirements_for_wires(*inputs, pattern, repetition);
            for(size_t insulationIndex = 0; insulationIndex < combinationsSolidInsulationRequirementsForWires.size(); ++insulationIndex) {
                auto solidInsulationRequirementsForWires = combinationsSolidInsulationRequirementsForWires[insulationIndex];
                bool combinationValid = true;
                double combinationScoring = 0;
                for (size_t windingIndex = 0; windingIndex < magnetic->get_coil().get_functional_description().size(); ++windingIndex) {
                    auto winding = magnetic->get_coil().get_functional_description()[windingIndex];
                    auto [auxValid, auxScoring] = evaluate_magnetic(winding, solidInsulationRequirementsForWires[windingIndex]);
                    combinationValid &= auxValid;
                    combinationScoring += auxScoring;
                }

                valid |= combinationValid;
                if (valid) {
                    scoring = std::max(scoring, combinationScoring);
                    return {valid, scoring};
                }
            }
        }
    }
    return {valid, scoring};
}

std::pair<bool, double> MagneticFilterSolidInsulationRequirements::evaluate_magnetic(Winding winding, WireSolidInsulationRequirements wireSolidInsulationRequirements) {
    auto wire = Coil::resolve_wire(winding);
    return evaluate_wire(wire, wireSolidInsulationRequirements);
}

std::pair<bool, double> MagneticFilterSolidInsulationRequirements::evaluate_wire(Wire& wire, const WireSolidInsulationRequirements& wireSolidInsulationRequirements) {

    if (wire.get_type() == WireType::FOIL || wire.get_type() == WireType::PLANAR) {
        return {true, 0.0};
    }

    if (!wire.resolve_coating()) {
        return {false, 0.0};
    }

    auto coating = wire.resolve_coating().value();

    if (wire.get_type() == WireType::LITZ) {
        auto strand = wire.resolve_strand();
        auto strandCoating = Wire::resolve_coating(strand);
        if (!strandCoating) {
            // Was an unchecked .value(): a bare bad_optional_access escaped the adviser's error handling (ABT #1616).
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                        "Litz wire " + wire.get_name().value_or("(unnamed)") + " has a strand with no coating");
        }
        coating = strandCoating.value();
    }

    if (!coating.get_breakdown_voltage()) {
        return {false, 0.0};
        // throw std::runtime_error("Wire " + wire.get_name().value() + " is missing breakdown voltage");
    }

    if (coating.get_breakdown_voltage().value() < wireSolidInsulationRequirements.get_minimum_breakdown_voltage()) {
        return {false, 0.0};
    }

    if (wireSolidInsulationRequirements.get_minimum_grade() && coating.get_grade()) {
        if (coating.get_grade().value() < wireSolidInsulationRequirements.get_minimum_grade().value()) {
            return {false, 0.0};
        }
    }
    else if (wireSolidInsulationRequirements.get_minimum_number_layers() && coating.get_number_layers()) {
        if (coating.get_number_layers().value() < wireSolidInsulationRequirements.get_minimum_number_layers().value()) {
            return {false, 0.0};
        }
    }
    else if (wireSolidInsulationRequirements.get_minimum_number_layers() || wireSolidInsulationRequirements.get_minimum_grade()) {
        return {false, 0.0};
    }

    // A maximum-insulation restriction is set (see CoilAdviser, needsMargin path)
    // to forbid reinforced/insulated wire on designs with no isolation barrier,
    // which will use margin tape instead. For litz the `coating` resolved above
    // is a single strand's enamel, never the OUTER serving, so a fully-insulated
    // (reinforced) serving would slip through the strand-based maximum checks
    // below. Whenever any maximum is in effect, reject a fully-insulated outer
    // coating explicitly (this also covers fully-insulated round wire).
    if (wireSolidInsulationRequirements.get_maximum_number_layers() ||
        wireSolidInsulationRequirements.get_maximum_grade()) {
        auto outerCoating = wire.resolve_coating();
        if (outerCoating && outerCoating->get_type() &&
            outerCoating->get_type().value() == InsulationWireCoatingType::INSULATED) {
            return {false, 0.0};
        }
    }

    if (wireSolidInsulationRequirements.get_maximum_grade() && coating.get_grade()) {
        if (coating.get_grade().value() > wireSolidInsulationRequirements.get_maximum_grade().value()) {
            return {false, 0.0};
        }
    }
    else if (wireSolidInsulationRequirements.get_maximum_number_layers() && coating.get_number_layers()) {
        if (coating.get_number_layers().value() > wireSolidInsulationRequirements.get_maximum_number_layers().value()) {
            return {false, 0.0};
        }
    }
    else if (wireSolidInsulationRequirements.get_maximum_number_layers() || wireSolidInsulationRequirements.get_maximum_grade()) {
        return {false, 0.0};
    }

    double scoring = 0;
    if (wireSolidInsulationRequirements.get_minimum_breakdown_voltage() > 0) {
        scoring = wireSolidInsulationRequirements.get_minimum_breakdown_voltage() - coating.get_breakdown_voltage().value();
    }

    return {true, scoring};
}



bool MagneticFilterMagnetizingInductance::applies_to(Magnetic* magnetic) const {
    if (magnetic->has_core() && magnetic->has_coil()) {
        return true;
    }
    auto electrical = magnetic->get_datasheet_inductor_electrical();
    return electrical && (electrical->get_inductance() || (electrical->get_inductance_points() && !electrical->get_inductance_points()->empty()));
}

std::pair<bool, double> MagneticFilterMagnetizingInductance::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    bool valid = true;
    double scoring = 0;
    _lastRejectionReason.reset();

    // If no inductance requirement is set (e.g. CMC/DMC with only impedance requirements),
    // this filter has nothing to check — pass with neutral score.
    {
        auto& lmReq = inputs->get_design_requirements().get_magnetizing_inductance();
        if (!lmReq.get_minimum() && !lmReq.get_nominal() && !lmReq.get_maximum()) {
            return {true, 0};
        }
        // Lm = 0 means "not specified" (same convention as pre_process_inputs
        // in CoreAdviserPipeline.cpp): LLC inputs export nominal 0 when Lm is
        // left free. Zero inductance is not a designable target, and a literal
        // check would build an empty [0, 0] acceptance band and reject every
        // core (Test_FastAdviser_LLC_Lm_Zero).
        if (lmReq.get_nominal() && lmReq.get_nominal().value() <= 0 &&
            !lmReq.get_minimum() && !lmReq.get_maximum()) {
            return {true, 0};
        }
    }

    // For interference-suppression topologies (CMC, DMC), the inductance requirement was
    // derived from Z/(2πf). The correct gate is the impedance filter, which already checked
    // the complex permeability at the noise frequency. Checking inductance here would use
    // DC-biased real permeability (which rolls off significantly), producing a false rejection
    // of physically valid cores. The impedance check is authoritative for these topologies.
    //
    // Detect suppression by EITHER the topology tag OR the INTERFERENCE_SUPPRESSION
    // application: the web CMC/DMC wizards tag designRequirements.application =
    // interferenceSuppression (+ subApplication) but do NOT set designRequirements.topology,
    // so a topology-only check silently misses every web-generated CMC/DMC and the derived
    // Z/(2πf) inductance floor false-rejects the entire candidate set (ABT #236).
    {
        // The declared role: the topology, or the subApplication the wizards set.
        auto declaredRole = declared_magnetic_role(*inputs);
        bool topologyIsSuppression = declaredRole &&
            (declaredRole->role == MagneticRole::COMMON_MODE_CHOKE ||
             declaredRole->role == MagneticRole::DIFFERENTIAL_MODE_CHOKE);
        auto application = inputs->get_design_requirements().get_application();
        bool applicationIsSuppression = application.has_value() &&
            application.value() == "interferenceSuppression";
        if (topologyIsSuppression || applicationIsSuppression) {
            return {true, 0};
        }
    }

    // A datasheet-only catalogue part: the inductance its datasheet gives at each operating
    // point's DC bias and ambient temperature, from the vendor's measured L(I). There is no
    // construction to compute one from, and no reluctance to report, so no output is written.
    if (!(magnetic->has_core() && magnetic->has_coil())) {
        for (const auto& operatingPoint : inputs->get_operating_points()) {
            const auto& excitations = operatingPoint.get_excitations_per_winding();
            if (excitations.empty() || !excitations[0].get_current() || !excitations[0].get_current()->get_processed()) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "MagneticFilterMagnetizingInductance: the operating point has no processed current to read the DC bias of '" + magnetic->get_reference() + "' from");
            }
            double dcBias = excitations[0].get_current()->get_processed()->get_offset();
            if (magnetic->is_datasheet_coupled_inductor()) {
                // Two windings on one core: the L(I) is read at the DC of their ampere-turn current.
                // Its signed mean may be negative (a net DC against the reference winding's dot);
                // calculate_datasheet_inductance takes its magnitude, as L(I) is tabulated on |I|.
                auto ampereTurnCurrent = Inputs::calculate_ampere_turn_current(operatingPoint, design_turns_ratios(*inputs), design_isolation_sides(*inputs, magnetic));
                dcBias = ampereTurnCurrent.get_processed()->get_offset();
            }
            auto inductance = magnetic->calculate_datasheet_inductance(dcBias, operatingPoint.get_conditions().get_ambient_temperature());
            if (!inductance) {
                // The bias lies beyond the vendor's measured curve, past its deepest saturation.
                return {false, 0};
            }
            scoring += fabs(resolve_dimensional_values(inputs->get_design_requirements().get_magnetizing_inductance()) - inductance.value());
            if (!check_requirement(inputs->get_design_requirements().get_magnetizing_inductance(), inductance.value())) {
                valid = false;
            }
        }
        scoring /= inputs->get_operating_points().size();
        return {valid, scoring};
    }

    // The inductance at each operating point, with the DC bias of the magnetizing current the model
    // stamps there, for every design: the model derives a transformer's magnetizing current from its
    // volt-seconds at the inductance it evaluates (the flux they impose, ABT #1902/#1942), so no
    // classification picks between a biased and an unbiased inductance.
    for (size_t operatingPointIndex = 0; operatingPointIndex < inputs->get_operating_points().size(); ++operatingPointIndex) {
        auto operatingPoint = inputs->get_operating_points()[operatingPointIndex];
        OpenMagnetics::MagnetizingInductance magnetizingInductanceModel("ZHANG");
        // ABT #2560 (Alf, 2026-11-25): the core adviser's one-winding stand-in coil has no turns ratios, so the
        // balance test of the magnetizing current's DC reads the design requirements'.
        magnetizingInductanceModel.set_required_turns_ratios(magnetizing_model_turns_ratios(*inputs));

        // ABT #2124 (Alf, 2026-10-28): a saturated part fails this filter on the verdict the other filters give
        // (ResultsAnalyzer::check_saturation, ABT #1855), at the point's temperature with the model's DC point. It
        // used to be failed by a caught SaturationException, which the model no longer throws since ABT #1855
        // (mu_r = 1 past the knee), so fully saturated parts were scored on their air-core inductance.
        auto [aux, magneticFluxDensity] = magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(
            magnetic->get_mutable_core(), magnetic->get_mutable_coil(), &operatingPoint);
        auto saturation = ResultsAnalyzer::check_saturation(magnetic->get_mutable_core().resolve_material(),
            ResultsAnalyzer::get_peak_flux_density(magneticFluxDensity), operatingPoint.get_conditions().get_ambient_temperature(),
            1.0, magnetizingInductanceModel.get_last_dc_bias_point());
        if (saturation.saturates) {
            _lastRejectionReason = saturation.message;
            logEntry(std::string("Magnetizing inductance filter: rejecting candidate: ") + saturation.message, "MagneticFilter", 2);
            return {false, 0};
        }
        double magnetizingInductance = resolve_dimensional_values(aux.get_magnetizing_inductance());
        double requiredInductance = resolve_dimensional_values(inputs->get_design_requirements().get_magnetizing_inductance());
        scoring += fabs(requiredInductance - magnetizingInductance);

        bool reqOk = check_requirement(inputs->get_design_requirements().get_magnetizing_inductance(), magnetizingInductance);

        if (!reqOk) {
            valid = false;
        }
        else {
            if (outputs != nullptr) {
                while (outputs->size() < operatingPointIndex + 1) {
                    outputs->push_back(Outputs());
                }
                InductanceOutput inductanceOutput;
                if ((*outputs)[operatingPointIndex].get_inductance()) {
                    inductanceOutput = *(*outputs)[operatingPointIndex].get_inductance();
                }
                inductanceOutput.set_magnetizing_inductance(aux);
                (*outputs)[operatingPointIndex].set_inductance(inductanceOutput);
            }
        }
    }

    scoring /= inputs->get_operating_points().size();

    return {valid, scoring};
}

MagneticFilterFringingFactor::MagneticFilterFringingFactor(Inputs inputs, std::map<std::string, std::string> models) {
    _models = models;
    _magneticEnergy = MagneticEnergy(models);
    _requiredMagneticEnergy = resolve_dimensional_values(_magneticEnergy.calculate_required_magnetic_energy(inputs));
    ReluctanceModels reluctanceModel;
    from_json(_models["gapReluctance"], reluctanceModel);
    _reluctanceModel = ReluctanceModel::factory(reluctanceModel);
}

MagneticFilterFringingFactor::MagneticFilterFringingFactor(Inputs inputs) {
    _requiredMagneticEnergy = resolve_dimensional_values(_magneticEnergy.calculate_required_magnetic_energy(inputs));
    _reluctanceModel = ReluctanceModel::factory();
}

std::pair<bool, double> MagneticFilterFringingFactor::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    const auto& core = magnetic->get_core();

    if (core.get_shape_family() == CoreShapeFamily::T) {
        return {true, 1};
    }
    else if (core.get_gapping().size() == 0) {
        return {true, 1};
    }
    else {
        // get_gapping_by_fringing_factor depends only on gap/column GEOMETRY and
        // the fringing limit (it overwrites the gap length internally), so its
        // result is identical across all materials/turns of a given shape. Cache
        // it by (name, stacks, gap count, limit); the per-core gapLength comparison
        // below is unchanged, so the accept/reject decision is byte-identical.
        // Key on the SHAPE name (geometry), NOT the core name — the latter embeds
        // the assigned material/gap, which would make every material of a shape a
        // distinct key and defeat the cache. An empty shape name can't disambiguate
        // geometry, so such cores skip the cache and compute directly.
        const std::string shapeName = core.get_shape_name();
        const bool cacheable = !shapeName.empty();
        std::string key;
        if (cacheable) {
            key = shapeName + "|"
                + std::to_string(core.get_functional_description().get_number_stacks().value_or(1)) + "|"
                + std::to_string(core.get_gapping().size()) + "|"
                + std::to_string(_fringingFactorLitmit);
        }

        double maximumGapLength;
        if (cacheable) {
            auto it = _fringingFactorCache.find(key);
            if (it != _fringingFactorCache.end()) {
                maximumGapLength = it->second;
            }
            else {
                maximumGapLength = _reluctanceModel->get_gapping_by_fringing_factor(core, _fringingFactorLitmit);
                _fringingFactorCache[key] = maximumGapLength;
            }
        }
        else {
            maximumGapLength = _reluctanceModel->get_gapping_by_fringing_factor(core, _fringingFactorLitmit);
        }

        double gapLength = core.get_gapping()[0].get_length();
        bool valid = gapLength <= maximumGapLength;
        if (!valid) {
            return {false, 1};
        }
        else {
            return {true, 1};
        }
    }
}

std::pair<bool, double> MagneticFilterSkinLossesDensity::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    bool valid = true;
    double scoring = 0;
    auto temperature = inputs->get_maximum_temperature();

    if (inputs->get_operating_points().size() > 0 && magnetic->get_mutable_coil().get_functional_description().size() != inputs->get_operating_points()[0].get_excitations_per_winding().size()) {
        return {false, 0.0};        
    }

    for (const auto& operatingPoint : inputs->get_operating_points()) {
        for (size_t windingIndex = 0; windingIndex < magnetic->get_mutable_coil().get_functional_description().size(); ++windingIndex) {
            auto excitation = operatingPoint.get_excitations_per_winding()[windingIndex];
            if (!excitation.get_current()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "Current is missing in excitation");
            }
            auto current = excitation.get_current().value();
            auto winding = magnetic->get_coil().get_functional_description()[windingIndex];
            auto [auxValid, auxScoring] = evaluate_magnetic(winding, current, temperature);
            valid &= auxValid;
            scoring += auxScoring;
        }
    }

    scoring /= inputs->get_operating_points().size();

    return {valid, scoring};
}

std::pair<bool, double> MagneticFilterSkinLossesDensity::evaluate_magnetic(Winding winding, SignalDescriptor current, double temperature) {
    auto wire = Coil::resolve_wire(winding);

    double skinEffectLossesPerMeter = WindingSkinEffectLosses::calculate_skin_effect_losses_per_meter(wire, current, temperature).first;
    double valid = true;
    return {valid, skinEffectLossesPerMeter};
}












} // namespace OpenMagnetics
