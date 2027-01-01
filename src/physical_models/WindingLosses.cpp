#include <algorithm>
#include "support/Settings.h"
#include "physical_models/WindingLosses.h"
#include "physical_models/WindingLossesModelSets.h"
#include <magic_enum.hpp>
#include "physical_models/Inductance.h"
#include "MAS.hpp"
#include "physical_models/MagnetizingInductance.h"
#include "support/Exceptions.h"
#include "processors/WaveformProcessor.h"

namespace OpenMagnetics {

double WindingLosses::get_total_winding_losses(WindingLossesPerElement windingLossesThisElement) {
    double totalLossses = 0;
    if (windingLossesThisElement.get_ohmic_losses()) {
        totalLossses += windingLossesThisElement.get_ohmic_losses()->get_losses();
    }

    if (windingLossesThisElement.get_skin_effect_losses()) {
        auto skinEffectLossesPerHarmonic = windingLossesThisElement.get_skin_effect_losses()->get_losses_per_harmonic();
        for (size_t harmonicIndex = 0; harmonicIndex < skinEffectLossesPerHarmonic.size(); ++harmonicIndex) {
            totalLossses += skinEffectLossesPerHarmonic[harmonicIndex];
        }
    }

    if (windingLossesThisElement.get_proximity_effect_losses()) {
        auto proximityEffectLossesPerHarmonic = windingLossesThisElement.get_proximity_effect_losses()->get_losses_per_harmonic();
        for (size_t harmonicIndex = 0; harmonicIndex < proximityEffectLossesPerHarmonic.size(); ++harmonicIndex) {
            totalLossses += proximityEffectLossesPerHarmonic[harmonicIndex];
        }
    }
    return totalLossses;
}

double WindingLosses::get_total_winding_losses(std::vector<WindingLossesPerElement> windingLossesPerElement) {
    double totalLossses = 0;
    for (auto windingLossesThisElement : windingLossesPerElement) {
        totalLossses += WindingLosses::get_total_winding_losses(windingLossesThisElement);
    }
    return totalLossses;
}

WindingLossesPerElement combine_turn_losses_per_element(std::vector<WindingLossesPerElement> windingLossesPerTurn, std::vector<size_t> turnIndexesToCombine,
                                                        const std::string& elementDescription) {
    // Only conducting elements are combined (insulation layers and sections are not), and a conducting layer, section or
    // winding always holds turns: one without any is a coil that was not wound consistently.
    if (turnIndexesToCombine.empty()) {
        throw CoilNotProcessedException("Winding losses: " + elementDescription + " has no turns");
    }
    WindingLossesPerElement windingLossesThisElement;
    OhmicLosses ohmicLossesThisElement;
    LossElementPerHarmonic skinEffectLossesThisElement;
    LossElementPerHarmonic proximityEffectLossesThisElement;

    for (auto turnIndex : turnIndexesToCombine) {
        auto windingLossesThisTurn = windingLossesPerTurn[turnIndex];

        if (!windingLossesThisElement.get_ohmic_losses()) {
            ohmicLossesThisElement.set_losses(0);
            ohmicLossesThisElement.set_method_used(windingLossesThisTurn.get_ohmic_losses()->get_method_used());
            ohmicLossesThisElement.set_origin(windingLossesThisTurn.get_ohmic_losses()->get_origin());
            windingLossesThisElement.set_ohmic_losses(ohmicLossesThisElement);
        }
        ohmicLossesThisElement.get_mutable_losses() += windingLossesThisTurn.get_ohmic_losses()->get_losses();

        auto skinEffectHarmonicFrequencies = windingLossesThisTurn.get_skin_effect_losses()->get_harmonic_frequencies();
        auto skinEffectLossesPerHarmonic = windingLossesThisTurn.get_skin_effect_losses()->get_losses_per_harmonic();

        if (!windingLossesThisElement.get_skin_effect_losses()) {
            skinEffectLossesThisElement.set_method_used(windingLossesThisTurn.get_skin_effect_losses()->get_method_used());
            skinEffectLossesThisElement.set_origin(windingLossesThisTurn.get_skin_effect_losses()->get_origin());
            skinEffectLossesThisElement.set_harmonic_frequencies(skinEffectHarmonicFrequencies);
            skinEffectLossesThisElement.set_losses_per_harmonic(std::vector<double>(skinEffectLossesPerHarmonic.size(), 0));
            windingLossesThisElement.set_skin_effect_losses(skinEffectLossesThisElement);
        }
        if (skinEffectLossesPerHarmonic.size() != skinEffectHarmonicFrequencies.size() ||
            skinEffectLossesThisElement.get_losses_per_harmonic().size() != skinEffectLossesPerHarmonic.size()) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Winding losses: turn " + std::to_string(turnIndex) + " carries " + std::to_string(skinEffectLossesPerHarmonic.size()) + " skin-effect losses for " + std::to_string(skinEffectHarmonicFrequencies.size()) + " harmonic frequencies, and the element it is combined into " + std::to_string(skinEffectLossesThisElement.get_losses_per_harmonic().size()));
        }
        for (size_t harmonicIndex = 0; harmonicIndex < skinEffectHarmonicFrequencies.size(); ++harmonicIndex) {
            skinEffectLossesThisElement.get_mutable_losses_per_harmonic()[harmonicIndex] += skinEffectLossesPerHarmonic[harmonicIndex];
        }

        auto proximityEffectHarmonicFrequencies = windingLossesThisTurn.get_proximity_effect_losses()->get_harmonic_frequencies();
        auto proximityEffectLossesPerHarmonic = windingLossesThisTurn.get_proximity_effect_losses()->get_losses_per_harmonic();

        if (!windingLossesThisElement.get_proximity_effect_losses()) {
            proximityEffectLossesThisElement.set_method_used(windingLossesThisTurn.get_proximity_effect_losses()->get_method_used());
            proximityEffectLossesThisElement.set_origin(windingLossesThisTurn.get_proximity_effect_losses()->get_origin());
            proximityEffectLossesThisElement.set_harmonic_frequencies(proximityEffectHarmonicFrequencies);
            proximityEffectLossesThisElement.set_losses_per_harmonic(std::vector<double>(proximityEffectLossesPerHarmonic.size(), 0));
            windingLossesThisElement.set_proximity_effect_losses(proximityEffectLossesThisElement);
        }
        if (proximityEffectLossesPerHarmonic.size() != proximityEffectHarmonicFrequencies.size() ||
            proximityEffectLossesThisElement.get_losses_per_harmonic().size() != proximityEffectLossesPerHarmonic.size()) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Winding losses: turn " + std::to_string(turnIndex) + " carries " + std::to_string(proximityEffectLossesPerHarmonic.size()) + " proximity-effect losses for " + std::to_string(proximityEffectHarmonicFrequencies.size()) + " harmonic frequencies, and the element it is combined into " + std::to_string(proximityEffectLossesThisElement.get_losses_per_harmonic().size()));
        }
        for (size_t harmonicIndex = 0; harmonicIndex < proximityEffectHarmonicFrequencies.size(); ++harmonicIndex) {
            proximityEffectLossesThisElement.get_mutable_losses_per_harmonic()[harmonicIndex] += proximityEffectLossesPerHarmonic[harmonicIndex];
        }

    }
    windingLossesThisElement.set_ohmic_losses(ohmicLossesThisElement);
    windingLossesThisElement.set_skin_effect_losses(skinEffectLossesThisElement);
    windingLossesThisElement.set_proximity_effect_losses(proximityEffectLossesThisElement);

    return windingLossesThisElement;
}

WindingLossesOutput WindingLosses::combine_turn_losses(WindingLossesOutput windingLossesOutput, Coil coil,
    std::optional<std::vector<std::vector<double>>>* connectionLength) {
    auto windingLossesPerTurn = windingLossesOutput.get_winding_losses_per_turn().value();
    auto layers = coil.get_layers_description_conduction();

    std::vector<WindingLossesPerElement> windingLossesPerLayer;
    for (size_t layerIndex = 0; layerIndex < layers.size(); ++layerIndex)
    {
        OhmicLosses ohmicLossesThisLayer;
        LossElementPerHarmonic skinEffectLossesThisLayer;
        LossElementPerHarmonic proximityEffectLossesThisLayer;

        auto layer = layers[layerIndex];
        auto turnsIndexes = coil.get_turns_indexes_by_layer(layer.get_name());
        WindingLossesPerElement windingLossesThisLayer = combine_turn_losses_per_element(windingLossesPerTurn, turnsIndexes, "conduction layer '" + layer.get_name() + "'");
        windingLossesThisLayer.set_name(layer.get_name());
        windingLossesPerLayer.push_back(windingLossesThisLayer);
    }
    windingLossesOutput.set_winding_losses_per_layer(windingLossesPerLayer);

    auto sections = coil.get_sections_description_conduction();
    std::vector<WindingLossesPerElement> windingLossesPerSection;
    for (size_t sectionIndex = 0; sectionIndex < sections.size(); ++sectionIndex)
    {
        OhmicLosses ohmicLossesThisSection;
        LossElementPerHarmonic skinEffectLossesThisSection;
        LossElementPerHarmonic proximityEffectLossesThisSection;

        auto section = sections[sectionIndex];
        auto turnsIndexes = coil.get_turns_indexes_by_section(section.get_name());
        WindingLossesPerElement windingLossesThisSection = combine_turn_losses_per_element(windingLossesPerTurn, turnsIndexes, "conduction section '" + section.get_name() + "'");
        windingLossesThisSection.set_name(section.get_name());
        windingLossesPerSection.push_back(windingLossesThisSection);
    }
    windingLossesOutput.set_winding_losses_per_section(windingLossesPerSection);

    // Connection copper (terminal leads, layer-to-layer links) is not a turn: the ohmic step books its DC loss on the
    // per-winding element (whose ohmic loss is the whole branch, turns plus connections) and the skin step books its AC
    // loss there as the per-winding skin element. The per-winding breakdown keeps both, so it sums to the total.
    std::optional<std::vector<std::vector<double>>> ownConnectionLength;
    const auto& connectionLengthPerWindingPerParallel =
        WindingOhmicLosses::resolve_connection_length(coil, connectionLength ? *connectionLength : ownConnectionLength);
    std::optional<std::vector<WindingLossesPerElement>> incomingLossesPerWinding = windingLossesOutput.get_winding_losses_per_winding();
    std::vector<WindingLossesPerElement> windingLossesPerWinding;
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        auto winding = coil.get_functional_description()[windingIndex];
        auto turnsIndexes = coil.get_turns_indexes_by_winding(winding.get_name());
        WindingLossesPerElement windingLossesThisWinding = combine_turn_losses_per_element(windingLossesPerTurn, turnsIndexes, "winding '" + winding.get_name() + "'");
        windingLossesThisWinding.set_name(winding.get_name());

        bool hasConnectionCopper = false;
        for (double length : connectionLengthPerWindingPerParallel[windingIndex]) {
            if (length > 0) {
                hasConnectionCopper = true;
            }
        }
        if (hasConnectionCopper) {
            if (!incomingLossesPerWinding || incomingLossesPerWinding->size() != coil.get_functional_description().size() ||
                !incomingLossesPerWinding->at(windingIndex).get_ohmic_losses()) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Winding losses: winding '" + winding.get_name() +
                    "' has connection copper but no per-winding ohmic loss carrying it");
            }
            const auto& incoming = incomingLossesPerWinding->at(windingIndex);
            auto ohmicLosses = windingLossesThisWinding.get_ohmic_losses().value();
            ohmicLosses.set_losses(incoming.get_ohmic_losses()->get_losses());
            windingLossesThisWinding.set_ohmic_losses(ohmicLosses);
            if (incoming.get_skin_effect_losses()) {
                const auto connectionSkin = incoming.get_skin_effect_losses().value();
                auto skinEffectLosses = windingLossesThisWinding.get_skin_effect_losses().value();
                auto& frequencies = skinEffectLosses.get_mutable_harmonic_frequencies();
                auto& losses = skinEffectLosses.get_mutable_losses_per_harmonic();
                for (size_t harmonicIndex = 0; harmonicIndex < connectionSkin.get_harmonic_frequencies().size(); ++harmonicIndex) {
                    double loss = connectionSkin.get_losses_per_harmonic().at(harmonicIndex);
                    if (loss == 0) {
                        continue;
                    }
                    double frequency = connectionSkin.get_harmonic_frequencies()[harmonicIndex];
                    auto found = std::find(frequencies.begin(), frequencies.end(), frequency);
                    if (found == frequencies.end()) {
                        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Winding losses: the connections of winding '" +
                            winding.get_name() + "' carry skin-effect loss at " + std::to_string(frequency) +
                            " Hz, a harmonic none of its turns lists");
                    }
                    losses[static_cast<size_t>(found - frequencies.begin())] += loss;
                }
                windingLossesThisWinding.set_skin_effect_losses(skinEffectLosses);
            }
        }
        windingLossesPerWinding.push_back(windingLossesThisWinding);
    }
    windingLossesOutput.set_winding_losses_per_winding(windingLossesPerWinding);
    return windingLossesOutput;
}

namespace {
// The operating point calculate_effective_resistance_of_winding drives: 1 A rms in the first winding and the turns-ratio
// scaled currents in the others, sinusoidal. It does not depend on which winding is reported.
OperatingPoint effective_resistance_operating_point(Magnetic& magnetic, double frequency, double temperature) {
    auto magnetizingInductanceModel = MagnetizingInductance();
    auto turnsRatios = magnetic.get_mutable_coil().get_turns_ratios();
    auto magnetizingInductance = resolve_dimensional_values(magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
    double virtualCurrentRms = 1;
    std::vector<double> currentMask = {virtualCurrentRms * sqrt(2)};
    for (auto turnsRatio : turnsRatios) {
        currentMask.push_back(virtualCurrentRms * sqrt(2) * turnsRatio);
    }

    return Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, magnetizingInductance, temperature, turnsRatios, currentMask);
}

double effective_resistance_from_losses(const OperatingPoint& operatingPoint, const WindingLossesOutput& windingLossesOutput, size_t windingIndex) {
    auto windingLossesPerWinding = windingLossesOutput.get_winding_losses_per_winding().value();

    auto proximityLossesPerharmonic = windingLossesPerWinding[windingIndex].get_proximity_effect_losses()->get_losses_per_harmonic();
    double proximityLosses = std::accumulate(proximityLossesPerharmonic.begin(), proximityLossesPerharmonic.end(), 0.0);
    auto skinLossesPerharmonic = windingLossesPerWinding[windingIndex].get_skin_effect_losses()->get_losses_per_harmonic();
    double skinLosses = std::accumulate(skinLossesPerharmonic.begin(), skinLossesPerharmonic.end(), 0.0);
    double lossesThisWinding = windingLossesPerWinding[windingIndex].get_ohmic_losses()->get_losses() + proximityLosses + skinLosses;

    double effectiveResistance = lossesThisWinding / pow(operatingPoint.get_excitations_per_winding()[windingIndex].get_current()->get_processed()->get_rms().value(), 2);

    return effectiveResistance;
}
}  // namespace

double WindingLosses::calculate_effective_resistance_of_winding(Magnetic magnetic, size_t windingIndex, double frequency, double temperature) {
    auto operatingPoint = effective_resistance_operating_point(magnetic, frequency, temperature);
    auto windingLossesOutput = WindingLosses().calculate_losses(magnetic, operatingPoint, temperature);
    return effective_resistance_from_losses(operatingPoint, windingLossesOutput, windingIndex);
}

std::vector<double> WindingLosses::calculate_effective_resistance_of_windings(Magnetic magnetic, double frequency, double temperature) {
    auto operatingPoint = effective_resistance_operating_point(magnetic, frequency, temperature);
    auto windingLossesOutput = WindingLosses().calculate_losses(magnetic, operatingPoint, temperature);
    std::vector<double> effectiveResistances;
    for (size_t windingIndex = 0; windingIndex < magnetic.get_coil().get_functional_description().size(); ++windingIndex) {
        effectiveResistances.push_back(effective_resistance_from_losses(operatingPoint, windingLossesOutput, windingIndex));
    }
    return effectiveResistances;
}


WindingLossesOutput WindingLosses::calculate_losses(Magnetic magnetic, OperatingPoint operatingPoint, double temperature) {
    auto field = calculate_magnetic_field(magnetic, operatingPoint, temperature);
    return calculate_losses(magnetic, field, temperature);
}

bool WindingLosses::use_quick_harmonic_threshold(const Magnetic& magnetic) const {
    int64_t totalNumberPhysicalTurns = 0;
    for (auto winding : magnetic.get_coil().get_functional_description()) {
        totalNumberPhysicalTurns += winding.get_number_turns() * winding.get_number_parallels();
    }
    return Settings::GetInstance().get_harmonic_amplitude_threshold_quick_mode() && totalNumberPhysicalTurns > _quickModeForManyTurnsThreshold;
}

const WindingLossesModelSet* WindingLosses::resolve_model_set(Magnetic& magnetic) const {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    // ABT #1304: a named model set fixes every model -- one field solution for the magnetic, skin and proximity per wire
    // type -- after checking it models this magnetic. CUSTOM keeps the individually selected models.
    // ABT #1759: with no set named and no model chosen (here or in Settings), the default set for this core
    // (get_default_winding_losses_model_set), resolved exactly as the Painter resolves the field it plots.
    const bool anyModelChosenHere = _models.magneticFieldStrengthModel || _models.magneticFieldStrengthFringingEffectModel ||
                                    _models.skinEffectModel || _models.proximityEffectModel;
    WindingLossesModelSets modelSetId;
    if (_models.modelSet) {
        modelSetId = _models.modelSet.value();
    }
    else if (anyModelChosenHere) {
        modelSetId = settings.get_winding_losses_model_set();
    }
    else {
        modelSetId = resolve_winding_losses_model_set_from_settings(magnetic, settings.get_magnetic_field_include_fringing());
    }
    const WindingLossesModelSet* modelSet = nullptr;
    if (modelSetId != WindingLossesModelSets::CUSTOM) {
        if (anyModelChosenHere) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Winding-loss model set " + std::string(magic_enum::enum_name(modelSetId)) +
                                        " fixes every model; choose models individually only with the CUSTOM set");
        }
        modelSet = &get_winding_losses_model_set(modelSetId);
        check_winding_losses_model_set_applies(*modelSet, magnetic);
    }
    return modelSet;
}

WindingLosses::WindingLossesField WindingLosses::calculate_magnetic_field(Magnetic magnetic, OperatingPoint operatingPoint, double temperature, const std::optional<Field>& inducedField) {
    auto& settings = OpenMagnetics::Settings::GetInstance();

    // ABT #3574: the conductors are the turns at a section of the way round, not the crossings the coil is drawn with.
    if (magnetic.get_coil().has_opening_crossings()) {
        const Coil drawnCoil = magnetic.get_coil();
        std::vector<WindingLossesField> sections;
        sections.reserve(Coil::azimuthSamples.size());  // growing the list would copy the fields it holds
        for (double fraction : Coil::azimuthSamples) {
            magnetic.set_coil(drawnCoil.section_at_azimuth(fraction).coil);
            sections.push_back(calculate_magnetic_field(magnetic, operatingPoint, temperature, inducedField));
            sections.back().azimuthFraction = fraction;
        }
        WindingLossesField field = std::move(sections.front());
        field.otherSections.assign(std::make_move_iterator(sections.begin() + 1), std::make_move_iterator(sections.end()));
        return field;
    }

    // Normalise under-specified excitations the same way core losses does
    // (Inputs(json) runs process()): derive waveform/harmonics/processed from
    // the caller's own signal instead of throwing bad_optional_access or
    // silently reading 0 A (ABT #598/#599). Fully-processed operating points
    // pass through untouched.
    bool needsProcessing = false;
    for (const auto& excitation : operatingPoint.get_excitations_per_winding()) {
        if (excitation.get_current() &&
            (!excitation.get_current()->get_waveform() ||
             !excitation.get_current()->get_harmonics() ||
             !excitation.get_current()->get_processed() ||
             !excitation.get_current()->get_processed()->get_rms())) {
            needsProcessing = true;
            break;
        }
        // Harmonics are derived from the waveform. A list not labelled k * frequency (written by MKF before ABT #1880,
        // so found in saved MAS files) cannot be read by order: it is derived again from the waveform it came from, as
        // an under-specified excitation is. Without a waveform there is nothing to derive it from.
        const std::vector<std::optional<SignalDescriptor>> signals = {excitation.get_current(), excitation.get_voltage(),
                                                                      excitation.get_magnetizing_current()};
        for (const auto& signal : signals) {
            if (signal && signal->get_harmonics() &&
                !WaveformProcessor::harmonics_are_labelled_by_order(signal->get_harmonics().value(), excitation.get_frequency())) {
                if (!signal->get_waveform()) {
                    throw InvalidInputException(ErrorCode::INVALID_INPUT,
                        "An excitation of " + std::to_string(excitation.get_frequency()) + " Hz lists harmonics that are not at multiples of "
                        "that frequency and has no waveform to derive them from");
                }
                needsProcessing = true;
            }
        }
        if (needsProcessing) {
            break;
        }
    }
    if (needsProcessing) {
        auto magnetizingInductance = resolve_dimensional_values(
            MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(
                magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
        operatingPoint = Inputs::process_operating_point(operatingPoint, magnetizingInductance,
                                                         magnetic.get_mutable_coil().get_turns_ratios(), false,
                                                         magnetic.get_mutable_coil().get_isolation_sides());
    }

    // ABT #1314: the parallels of a winding share its harmonic currents as their impedances dictate (empty without
    // parallels). Solved once, at the conductors' temperature, and charged consistently to the skin (AC) and field
    // (proximity) losses; the ohmic losses keep the DC (resistive) split. The split feeds the field, so with parallels
    // the field step belongs to that temperature (WindingLossesField::temperature).
    const WindingLossesModelSet* modelSet = resolve_model_set(magnetic);

    auto isPlanar = true;
    auto isRectangular = true;
    auto isFoil = true;
    for (auto wire : magnetic.get_mutable_coil().get_wires()) {
        if (wire.get_type() != WireType::PLANAR) {
            isPlanar = false;
            break;
        }
    }
    for (auto wire : magnetic.get_mutable_coil().get_wires()) {
        if (wire.get_type() != WireType::RECTANGULAR) {
            isRectangular = false;
            break;
        }
    }
    for (auto wire : magnetic.get_mutable_coil().get_wires()) {
        if (wire.get_type() != WireType::FOIL) {
            isFoil = false;
            break;
        }
    }
    // Only auto-select model if not explicitly specified in _models
    // First check _models, then Settings, then auto-select based on wire type
    MagneticFieldStrengthModels modelToUse;
    if (modelSet) {
        modelToUse = resolve_winding_losses_field_model(*modelSet, magnetic);
    }
    else if (_models.magneticFieldStrengthModel.has_value()) {
        modelToUse = _models.magneticFieldStrengthModel.value();
    }
    else if (settings.get_magnetic_field_strength_model() != Defaults().magneticFieldStrengthModelDefault) {
        // User set a model in Settings, use it
        modelToUse = settings.get_magnetic_field_strength_model();
    }
    else if ((_models.magneticFieldStrengthFringingEffectModel.has_value() ?
                  _models.magneticFieldStrengthFringingEffectModel.value() :
                  settings.get_magnetic_field_strength_fringing_effect_model()) == MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY) {
        // ABT #1304: MMF_BOUNDARY is a 2-D image construction and pairs only with the pure 2-D kernel, for every wire
        // type (see MagneticFieldStrengthMmfBoundaryModel). An explicitly chosen field model is left as chosen, and
        // MagneticField refuses an incompatible one.
        modelToUse = OpenMagnetics::MagneticFieldStrengthModels::BINNS_LAWRENSON;
    }
    else {
        modelToUse = automatic_winding_losses_field_model(magnetic);
    }
    
    // Use fringing model: first _models, then Settings, then default ROSHEN
    MagneticFieldStrengthFringingEffectModels fringingModelToUse;
    if (modelSet) {
        fringingModelToUse = modelSet->fringingModel;
    }
    else if (_models.magneticFieldStrengthFringingEffectModel.has_value()) {
        fringingModelToUse = _models.magneticFieldStrengthFringingEffectModel.value();
    }
    else {
        fringingModelToUse = settings.get_magnetic_field_strength_fringing_effect_model();
    }
    MagneticField magneticField(modelToUse, fringingModelToUse);

    // The screened width-cell model (FlatTurnCells): the flat turns MARTINEZ charges are resolved across their width in
    // the neutral window frame (MMF_BOUNDARY with the pure 2-D kernel), the only frame that images cells and walls alike.
    const auto resolveFlatTurnsPerWinding = resolve_flat_cell_windings(magnetic, modelToUse, fringingModelToUse, modelSet, modelSet ? std::nullopt : _models.proximityEffectModel);
    // ARCH-002: RAII guard for the quick mode. ABT #3279: one harmonic tolerance for the whole calculation: the split (and
    // the bands its width cells are cut in), the field step, and in calculate_losses the skin and proximity models all
    // evaluate the harmonics get_winding_loss_harmonic_frequencies keeps at it. Quick mode (> 1000 physical turns) lets the
    // dropped harmonics carry twice the loss share.
    bool useQuickMode = use_quick_harmonic_threshold(magnetic);
    double toleranceToUse = useQuickMode ? settings.get_winding_losses_harmonic_tolerance() * 2 : settings.get_winding_losses_harmonic_tolerance();
    SettingsGuard<double> harmonicGuard(settings,
        &Settings::get_winding_losses_harmonic_tolerance,
        &Settings::set_winding_losses_harmonic_tolerance, toleranceToUse);
    auto parallelCurrentSplit = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, temperature, std::nullopt, resolveFlatTurnsPerWinding);
    // ABT #1304: the Wang mesher puts a flat turn's FULL current on each of its two inducing points; only the WANG field
    // kernel (retired 2026-11-09) halved them, so under every field model the turn's current is counted twice. When every
    // flat winding is charged by MARTINEZ (which reads the field of complete turns), mesh the inducing turns with the CENTER mesher:
    // one exact Binns-Lawrenson rectangle per turn, with the same core images round wire gets. Other proximity models
    // keep the historical mesh (changing their pinned behaviour is a default change, ABT #1304).
    std::optional<CoilMesherModels> inducingMesher;
    {
        bool anyFlatWinding = false;
        bool everyFlatWindingMartinez = true;
        auto& coilForMesher = magnetic.get_mutable_coil();
        for (size_t windingIndex = 0; windingIndex < coilForMesher.get_functional_description().size(); ++windingIndex) {
            auto wireType = coilForMesher.get_wire_type(windingIndex);
            if (wireType != WireType::RECTANGULAR && wireType != WireType::FOIL && wireType != WireType::PLANAR) {
                continue;
            }
            anyFlatWinding = true;
            std::optional<WindingProximityEffectLossesModels> proximityModel;
            if (modelSet) {
                auto found = modelSet->proximityModelPerWireType.find(wireType);
                if (found != modelSet->proximityModelPerWireType.end()) {
                    proximityModel = found->second;
                }
            }
            else {
                proximityModel = _models.proximityEffectModel;
            }
            if (!proximityModel || proximityModel.value() != WindingProximityEffectLossesModels::MARTINEZ) {
                everyFlatWindingMartinez = false;
            }
        }
        if (anyFlatWinding && everyFlatWindingMartinez) {
            inducingMesher = CoilMesherModels::CENTER;
        }
    }
    auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic, inducedField, std::nullopt, inducingMesher, parallelCurrentSplit);

    // Handed over, not copied: the field holds every harmonic's points, the split every cell's currents (ABT #4403).
    return WindingLossesField{operatingPoint, std::move(windingWindowMagneticStrengthFieldOutput), std::move(parallelCurrentSplit), modelSet, temperature};
}

// The mean of the same turns' (or windings') losses computed at several sections of the way round (ABT #3574).
static std::vector<WindingLossesPerElement> average_losses_per_element(const std::vector<std::vector<WindingLossesPerElement>>& elementsPerSection) {
    const double weight = 1.0 / static_cast<double>(elementsPerSection.size());
    auto average = elementsPerSection.front();
    auto average_harmonics = [&](auto get, auto set, size_t elementIndex) {
        auto mean = get(average[elementIndex]);
        for (size_t sectionIndex = 0; sectionIndex < elementsPerSection.size(); ++sectionIndex) {
            const auto losses = get(elementsPerSection[sectionIndex][elementIndex]);
            if (losses.has_value() != mean.has_value() || (losses && losses->get_harmonic_frequencies() != mean->get_harmonic_frequencies())) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Winding losses: the sections of the coil list different harmonics for one element");
            }
            if (!losses) {
                return;
            }
            for (size_t harmonicIndex = 0; harmonicIndex < losses->get_losses_per_harmonic().size(); ++harmonicIndex) {
                auto& loss = mean->get_mutable_losses_per_harmonic().at(harmonicIndex);
                loss = (sectionIndex == 0 ? 0.0 : loss) + weight * losses->get_losses_per_harmonic()[harmonicIndex];
            }
        }
        set(average[elementIndex], mean);
    };
    for (const auto& elements : elementsPerSection) {
        if (elements.size() != average.size()) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Winding losses: the sections of the coil list " + std::to_string(average.size()) +
                                       " and " + std::to_string(elements.size()) + " elements");
        }
    }
    for (size_t elementIndex = 0; elementIndex < average.size(); ++elementIndex) {
        average_harmonics([](const WindingLossesPerElement& element) { return element.get_skin_effect_losses(); },
                          [](WindingLossesPerElement& element, const auto& losses) { element.set_skin_effect_losses(losses); }, elementIndex);
        average_harmonics([](const WindingLossesPerElement& element) { return element.get_proximity_effect_losses(); },
                          [](WindingLossesPerElement& element, const auto& losses) { element.set_proximity_effect_losses(losses); }, elementIndex);
    }
    return average;
}

WindingLossesOutput WindingLosses::calculate_losses(Magnetic magnetic, const WindingLossesField& field, double temperature) {
    auto windingLossesOutput = calculate_losses_per_turn(magnetic, field, temperature);
    if (!field.otherSections.empty()) {
        // The ohmic losses are the drawn coil's in every section; the skin (current split) and proximity losses are averaged.
        double windingLossesSum = windingLossesOutput.get_winding_losses();
        std::vector<std::vector<WindingLossesPerElement>> lossesPerTurn = {windingLossesOutput.get_winding_losses_per_turn().value()};
        std::vector<std::vector<WindingLossesPerElement>> lossesPerWinding = {windingLossesOutput.get_winding_losses_per_winding().value()};
        for (const auto& otherField : field.otherSections) {
            const auto otherOutput = calculate_losses_per_turn(magnetic, otherField, temperature);
            windingLossesSum += otherOutput.get_winding_losses();
            lossesPerTurn.push_back(otherOutput.get_winding_losses_per_turn().value());
            lossesPerWinding.push_back(otherOutput.get_winding_losses_per_winding().value());
        }
        windingLossesOutput.set_winding_losses(windingLossesSum / static_cast<double>(lossesPerTurn.size()));
        windingLossesOutput.set_winding_losses_per_turn(average_losses_per_element(lossesPerTurn));
        windingLossesOutput.set_winding_losses_per_winding(average_losses_per_element(lossesPerWinding));
    }
    return combine_turn_losses(windingLossesOutput, magnetic.get_coil(), &field.connectionLength);
}

WindingLossesOutput WindingLosses::calculate_losses_per_turn(Magnetic magnetic, const WindingLossesField& field, double temperature) {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    const OperatingPoint& operatingPoint = field.operatingPoint;
    const WindingLossesModelSet* modelSet = field.modelSet;
    // The ohmic and skin steps book the copper of the coil as it is drawn: its turns, whose lengths the crossings carry, and
    // the leads and links routed between those crossings. The proximity step reads the field step's section (ABT #3574).
    std::optional<CoilAtAzimuth> section;
    if (field.azimuthFraction) {
        section.emplace(magnetic.get_coil().section_at_azimuth(field.azimuthFraction.value()));
    }
    // Read in place, every cell's currents included; copied only to renumber a section's turns as the drawn coil's.
    const ParallelCurrentSplit* splitOfDrawnCoil = field.parallelCurrentSplit ? &field.parallelCurrentSplit.value() : nullptr;
    std::optional<ParallelCurrentSplit> renumberedSplit;
    if (section && splitOfDrawnCoil) {
        renumberedSplit = *splitOfDrawnCoil;
        auto to_drawn_coil = [&](auto& perTurn) {
            if (perTurn.empty()) {
                return;
            }
            std::remove_reference_t<decltype(perTurn)> perCrossing;
            for (size_t turnIndex : section->turnPerOriginalTurn) {
                perCrossing.push_back(perTurn.at(turnIndex));
            }
            perTurn = std::move(perCrossing);
        };
        to_drawn_coil(renumberedSplit->strandPerTurn);
        to_drawn_coil(renumberedSplit->flatTurnPerTurn);
        to_drawn_coil(renumberedSplit->returnFlatTurnPerTurn);
        for (auto& currentPerTurn : renumberedSplit->currentPerTurnPerFrequency) {
            to_drawn_coil(currentPerTurn);
        }
        splitOfDrawnCoil = &renumberedSplit.value();
    }
    // The harmonic tolerance the field step and the split used (calculate_magnetic_field), for the skin and proximity models
    // alike (ABT #3279).
    bool useQuickMode = use_quick_harmonic_threshold(magnetic);
    double toleranceToUse = useQuickMode ? settings.get_winding_losses_harmonic_tolerance() * 2 : settings.get_winding_losses_harmonic_tolerance();
    SettingsGuard<double> harmonicGuard(settings,
        &Settings::get_winding_losses_harmonic_tolerance,
        &Settings::set_winding_losses_harmonic_tolerance, toleranceToUse);
    auto windingLossesOutput = WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, temperature, &field.connectionLength);
    windingLossesOutput = modelSet ?
        WindingSkinEffectLosses::calculate_skin_effect_losses(magnetic.get_coil(), temperature, windingLossesOutput, settings.get_winding_losses_harmonic_tolerance(), std::nullopt, modelSet->skinModelPerWireType, splitOfDrawnCoil, &field.connectionLength) :
        WindingSkinEffectLosses::calculate_skin_effect_losses(magnetic.get_coil(), temperature, windingLossesOutput, settings.get_winding_losses_harmonic_tolerance(), _models.skinEffectModel, std::nullopt, splitOfDrawnCoil, &field.connectionLength);
    // ABT #1314: the split's redistribution loss over the DC split is AC copper loss: charged to the skin (AC) terms, ohmic stays DC.
    if (splitOfDrawnCoil) {
        windingLossesOutput = WindingOhmicLosses::apply_parallel_current_split(magnetic.get_coil(), windingLossesOutput, *splitOfDrawnCoil, temperature, &field.connectionLength);
    }

    const auto lossesPerDrawnTurn = windingLossesOutput.get_winding_losses_per_turn().value();
    if (section) {
        std::vector<WindingLossesPerElement> lossesPerSectionTurn;
        for (size_t drawnTurnIndex : section->originalTurn) {
            lossesPerSectionTurn.push_back(lossesPerDrawnTurn.at(drawnTurnIndex));
        }
        windingLossesOutput.set_winding_losses_per_turn(lossesPerSectionTurn);
    }
    const Coil& coilOfField = section ? section->coil : magnetic.get_coil();
    const ParallelCurrentSplit* splitOfField = field.parallelCurrentSplit ? &field.parallelCurrentSplit.value() : nullptr;

    windingLossesOutput = modelSet ?
        WindingProximityEffectLosses::calculate_proximity_effect_losses(coilOfField, temperature, windingLossesOutput, field.field, std::nullopt, modelSet->proximityModelPerWireType, splitOfField) :
        WindingProximityEffectLosses::calculate_proximity_effect_losses(coilOfField, temperature, windingLossesOutput, field.field, _models.proximityEffectModel, std::nullopt, splitOfField);
    if (section) {
        const auto lossesPerSectionTurn = windingLossesOutput.get_winding_losses_per_turn().value();
        auto lossesPerTurn = lossesPerDrawnTurn;
        for (size_t drawnTurnIndex = 0; drawnTurnIndex < lossesPerTurn.size(); ++drawnTurnIndex) {
            const size_t turnIndex = section->turnPerOriginalTurn.at(drawnTurnIndex);
            auto proximityEffectLosses = lossesPerSectionTurn.at(turnIndex).get_proximity_effect_losses();
            // An opening crossing is no turn: it has no copper to lose in.
            if (section->originalTurn.at(turnIndex) != drawnTurnIndex && proximityEffectLosses) {
                auto& losses = proximityEffectLosses->get_mutable_losses_per_harmonic();
                std::fill(losses.begin(), losses.end(), 0.0);
            }
            lossesPerTurn[drawnTurnIndex].set_proximity_effect_losses(proximityEffectLosses);
        }
        windingLossesOutput.set_winding_losses_per_turn(lossesPerTurn);
    }

    return windingLossesOutput;
}

ScalarMatrixAtFrequency WindingLosses::calculate_resistance_matrix(Magnetic magnetic, double temperature, double frequency) {
    ScalarMatrixAtFrequency scalarMatrixAtFrequency;
    scalarMatrixAtFrequency.set_frequency(frequency);
    
    auto& functionalDescription = magnetic.get_coil().get_functional_description();
    size_t numWindings = functionalDescription.size();
    auto turnsRatios = magnetic.get_mutable_coil().get_turns_ratios();

    // ABT #1759 (Alf 2026-10-11): every R_ij comes from calculate_losses under the caller's settings, so it resolves its
    // models through the same model-set resolver as the winding losses (resolve_winding_losses_model_set_from_settings):
    // R_ii is the loss the winding-loss model books for 1 A rms in winding i alone. Fringing is no longer forced off
    // here: with it off the default set could never be resolved (MMF_BOUNDARY needs the gap field), so the matrix
    // silently used the legacy models while the winding losses used the default set.
    auto magnetizingInductanceModel = MagnetizingInductance();
    auto magnetizingInductance = resolve_dimensional_values(magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
    
    // Calculate inductance matrix to get sqrt(L_i/L_j) ratios for mutual resistance scaling
    // Per Spreen (1990), mutual resistance R_ij should be scaled using inductance ratio, not turns ratio
    Inductance inductanceModel;
    auto inductanceMatrix = inductanceModel.calculate_inductance_matrix(magnetic, frequency);
    auto& inductanceMagnitude = inductanceMatrix.get_magnitude();
    
    // Store self-inductances for later use in scaling
    std::vector<double> selfInductances(numWindings);
    for (size_t i = 0; i < numWindings; ++i) {
        std::string windingName = functionalDescription[i].get_name();
        selfInductances[i] = inductanceMagnitude.at(windingName).at(windingName).get_nominal().value();
    }
    
    double virtualCurrent = 1;
    std::map<std::string, std::map<std::string, DimensionWithTolerance>> resistanceMagnitude;

    // Diagonal calculation: R_ii from losses with only winding i excited
    // Current mask => {I, 0, 0, ...}, {0, I, 0, ...}, ...
    for (size_t i = 0; i < numWindings; ++i) {
        std::string windingName_i = functionalDescription[i].get_name();
        
        std::vector<double> currentMask(numWindings, 0.0);
        currentMask[i] = virtualCurrent * sqrt(2);
        
        auto operatingPoint = Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, magnetizingInductance, temperature, turnsRatios, currentMask);
        double totalLosses = WindingLosses(_models).calculate_losses(magnetic, operatingPoint, temperature).get_winding_losses();

        // R_ii = P / I^2
        double effectiveResistance = totalLosses / pow(virtualCurrent, 2);

        DimensionWithTolerance resistanceValue;
        resistanceValue.set_nominal(effectiveResistance);
        resistanceMagnitude[windingName_i][windingName_i] = resistanceValue;
    }

    // Off-diagonal calculation: R_ij from losses with windings i and j excited
    // Per Spreen (1990): P_total = R_11*I_1^2 + R_22*I_2^2 + 2*R_12*I_1*I_2
    // Using I_2 = sqrt(L_1/L_2) * I_1 for proper scaling based on inductance ratio
    for (size_t i = 0; i < numWindings; ++i) {
        std::string windingName_i = functionalDescription[i].get_name();
        
        for (size_t j = i + 1; j < numWindings; ++j) {
            std::string windingName_j = functionalDescription[j].get_name();
            
            // Use sqrt(L_i/L_j) as the current ratio, per Spreen (1990)
            // This properly accounts for the inductance-based coupling
            double inductanceRatio = std::sqrt(selfInductances[i] / selfInductances[j]);
            
            double I_i = virtualCurrent;
            double I_j = virtualCurrent * inductanceRatio;
            
            std::vector<double> currentMask(numWindings, 0.0);
            currentMask[i] = I_i * sqrt(2);
            currentMask[j] = I_j * sqrt(2);
            
            auto operatingPoint = Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, magnetizingInductance, temperature, turnsRatios, currentMask);
            double totalLosses = WindingLosses(_models).calculate_losses(magnetic, operatingPoint, temperature).get_winding_losses();

            // P_total = R_ii * I_i^2 + R_jj * I_j^2 + 2 * R_ij * I_i * I_j
            // Solving for R_ij:
            // R_ij = (P_total - R_ii * I_i^2 - R_jj * I_j^2) / (2 * I_i * I_j)
            double R_ii = resistanceMagnitude[windingName_i][windingName_i].get_nominal().value();
            double R_jj = resistanceMagnitude[windingName_j][windingName_j].get_nominal().value();
            
            double mutualResistance = (totalLosses - R_ii * pow(I_i, 2) - R_jj * pow(I_j, 2)) / (2 * I_i * I_j);
            
            DimensionWithTolerance resistanceValue;
            resistanceValue.set_nominal(mutualResistance);
            
            // Symmetric matrix: R_ij = R_ji
            resistanceMagnitude[windingName_i][windingName_j] = resistanceValue;
            resistanceMagnitude[windingName_j][windingName_i] = resistanceValue;
        }
    }

    scalarMatrixAtFrequency.set_magnitude(resistanceMagnitude);
    return scalarMatrixAtFrequency;
}

double WindingLosses::calculate_losses_per_meter(Wire wire, SignalDescriptor current, double temperature)
{
    return WindingSkinEffectLosses::calculate_skin_effect_losses_per_meter(wire, current, temperature).first;
}

double WindingLosses::calculate_effective_resistance_per_meter(const Wire& wire, double effectiveFrequency, double temperature)
{
    return WindingOhmicLosses::calculate_effective_resistance_per_meter(wire, effectiveFrequency, temperature);
}


double WindingLosses::calculate_skin_effect_resistance_per_meter(Wire wire, SignalDescriptor current, double temperature)
{
    if (!current.get_processed()->get_rms()) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Current processed is missing field RMS");
    }
    auto currentRms = current.get_processed()->get_rms().value();
    return WindingSkinEffectLosses::calculate_skin_effect_losses_per_meter(wire, current, temperature).first / pow(currentRms, 2);
}


} // namespace OpenMagnetics
