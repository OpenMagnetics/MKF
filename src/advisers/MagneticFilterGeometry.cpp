#include "advisers/MagneticFilter.h"
#include "advisers/MagneticFilterInternal.h"
#include "physical_models/CoreTemperature.h"
#include "support/Settings.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace OpenMagnetics {

std::pair<bool, double> MagneticFilterDimensions::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    // The box the part takes: the core's, or the wound part's once it has turns. Computed here and not with
    // Magnetic::get_maximum_dimensions, which keeps its first answer while the advisers go on winding the same object.
    auto dimensions = magnetic->get_mutable_core().get_maximum_dimensions();
    if (magnetic->get_coil().get_turns_description()) {
        const auto coilDimensions = magnetic->get_mutable_coil().get_maximum_dimensions();
        for (size_t axis = 0; axis < dimensions.size(); ++axis) {
            dimensions[axis] = std::max(dimensions[axis], coilDimensions[axis]);
        }
    }
    const double volume = dimensions[0] * dimensions[1] * dimensions[2];

    // Hard-reject planar-family cores when wiring is wound wire. PLANAR_E / PLANAR_EL /
    // PLANAR_ER / LP cores assume PCB/planar conductors; a wound coil cannot make
    // efficient use of the wide-shallow window and the resulting design is always
    // dominated by a properly-shaped core. (Note: winding-window width/height are not
    // populated for planar shapes, so we key off the shape family enum.)
    if (inputs && inputs->get_wiring_technology() == WiringTechnology::WOUND) {
        auto family = magnetic->get_mutable_core().get_shape_family();
        if (family == CoreShapeFamily::PLANAR_E ||
            family == CoreShapeFamily::PLANAR_EL ||
            family == CoreShapeFamily::PLANAR_ER ||
            family == CoreShapeFamily::LP) {
            return {false, volume};
        }
    }

    return {true, volume};
}

std::pair<bool, double> MagneticFilterTurnCount::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    const auto& coil = magnetic->get_coil();

    // Sum N across all windings. For a CMC the windings are equal so this
    // is 2 × N; for a single inductor it's just N.
    double totalTurns = 0;
    for (const auto& winding : coil.get_functional_description()) {
        totalTurns += static_cast<double>(winding.get_number_turns());
    }

    if (totalTurns <= 0) {
        // Turns not yet assigned — return a neutral, non-rejecting score.
        // Caller is responsible for ordering (run after add_initial_turns_*).
        return {true, 0.0};
    }

    // Manufacturability proxy = wire length used ≈ N × (core size). We must
    // multiply by a size proxy: scoring N alone is monotonically minimised
    // by the largest core in the catalogue (because for a fixed |Z| target
    // Z = µ_complex · ω · N² · Aₑ / lₑ, N ∝ 1/√(µ·Aₑ/lₑ), so bigger core
    // → fewer turns). That made the CMC adviser pick T 140-class toroids
    // for plain 230 V / 5 A / 1 kΩ@150 kHz wizard defaults — see
    // TestTopologyCmc::Test_Cmc_AdviserMustNotPickOversizedToroid_WizardDefaults.
    //
    // get_width() returns the OD for toroids and the A-dimension for
    // two-piece sets; both scale linearly with overall core size and are
    // a reasonable stand-in for mean turn length without forcing the
    // filter to instantiate a bobbin (which the cheap pre-filter pipeline
    // explicitly avoids). Falls back to raw N if width is unavailable.
    // Avoid get_width() here: it throws CoreNotProcessedException on
    // unprocessed cores, and exception throwing in the hot pre-filter loop
    // (thousands of cores × multiple passes) costs seconds. Read the
    // processed description directly instead.
    auto& core = magnetic->get_mutable_core();
    auto processed = core.get_processed_description();
    if (!processed) {
        return {true, totalTurns};
    }
    double widthProxy = processed->get_width();
    if (!std::isfinite(widthProxy) || widthProxy <= 0.0) {
        return {true, totalTurns};
    }

    return {true, totalTurns * widthProxy};
}

std::pair<bool, double> MagneticFilterTurnsRatios::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    bool valid = true;
    double scoring = 0;
    if (inputs->get_design_requirements().get_turns_ratios().size() > 0) {
        auto magneticTurnsRatios = magnetic->get_turns_ratios();
        if (magneticTurnsRatios.size() != inputs->get_design_requirements().get_turns_ratios().size()) {
            return {false, 0.0};
        }
        for (size_t i = 0; i < inputs->get_design_requirements().get_turns_ratios().size(); ++i) {
            auto turnsRatioRequirement = inputs->get_design_requirements().get_turns_ratios()[i];
            // TODO: Try all combinations of turns ratios, not just the default order
            if (!check_requirement(turnsRatioRequirement, magneticTurnsRatios[i])) {
                return {false, 0.0};
            }
            // std::fabs, not abs: bare abs() resolves to the INTEGER overload
            // here and truncated the distance, so every candidate closer than
            // one whole turns-ratio unit scored exactly 0 — which is every
            // realistic match. The filter then reported one identical value for
            // every accepted candidate and provided no ranking signal at all,
            // while two candidates 15.05 and 15.959 away scored the same
            // (ABT #801). Proven from the outside: the normalized scores were
            // exactly those of integer distances 1, 14, 15, 24.
            scoring += std::fabs(resolve_dimensional_values(turnsRatioRequirement) - resolve_dimensional_values(magneticTurnsRatios[i]));
        }
    }
    return {valid, scoring};
}

namespace {

// The size filters read Magnetic::get_maximum_dimensions, which a datasheet-only part answers
// from its published body size.
bool has_dimensions(Magnetic* magnetic) {
    return (magnetic->has_core() && magnetic->has_coil()) || magnetic->has_datasheet_dimensions();
}

}  // namespace

bool MagneticFilterMaximumDimensions::applies_to(Magnetic* magnetic) const { return has_dimensions(magnetic); }
bool MagneticFilterVolume::applies_to(Magnetic* magnetic) const { return has_dimensions(magnetic); }
bool MagneticFilterArea::applies_to(Magnetic* magnetic) const { return has_dimensions(magnetic); }
bool MagneticFilterHeight::applies_to(Magnetic* magnetic) const { return has_dimensions(magnetic); }

std::pair<bool, double> MagneticFilterMaximumDimensions::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    bool valid = true;
    double scoring = 0;
    if (inputs->get_design_requirements().get_maximum_dimensions()) {
        auto maximumDimensions = inputs->get_design_requirements().get_maximum_dimensions().value();
        auto magneticDimensions = magnetic->get_maximum_dimensions();
        // Only the axes the envelope states: a height-only limit (the common PCB case) left
        // width and depth disengaged, and reading them threw bad_optional_access.
        double squaredDistance = 0;
        if (maximumDimensions.get_width()) {
            squaredDistance += pow(maximumDimensions.get_width().value() - magneticDimensions[0], 2);
        }
        if (maximumDimensions.get_height()) {
            squaredDistance += pow(maximumDimensions.get_height().value() - magneticDimensions[1], 2);
        }
        if (maximumDimensions.get_depth()) {
            squaredDistance += pow(maximumDimensions.get_depth().value() - magneticDimensions[2], 2);
        }
        scoring = sqrt(squaredDistance);
        if (!magnetic->fits(maximumDimensions, true)) {
            valid = false;
        }
    }
    return {valid, scoring};
}

namespace {
// One mounting: the height as stated, and the part turned on the board if needed (width and
// depth may swap).
bool fits_in_orientation(double height, double footprintA, double footprintB, const MaximumDimensions& maximumDimensions) {
    if (maximumDimensions.get_height() && height > maximumDimensions.get_height().value()) {
        return false;
    }
    double maximumWidth = maximumDimensions.get_width().value_or(std::numeric_limits<double>::infinity());
    double maximumDepth = maximumDimensions.get_depth().value_or(std::numeric_limits<double>::infinity());
    return (footprintA <= maximumWidth && footprintB <= maximumDepth) ||
           (footprintA <= maximumDepth && footprintB <= maximumWidth);
}

// Design-mode fit, as the part can actually be mounted. dimensions = {width, height, depth} in
// MKF's frame. A bobbin-wound part keeps its height: laying it down needs a horizontal bobbin
// and pinout the design doesn't have. A toroid mounts either flat or on edge on a vertical
// header without changing the magnetic; MKF builds it on edge (width = height = OD, depth =
// axial length), so flat means height = that axial depth and footprint = OD x OD.
bool fits_as_mounted(const std::vector<double>& dimensions, bool isToroid, const MaximumDimensions& maximumDimensions) {
    bool fitsAsBuilt = fits_in_orientation(dimensions[1], dimensions[0], dimensions[2], maximumDimensions);
    if (!isToroid) {
        return fitsAsBuilt;
    }
    return fitsAsBuilt || fits_in_orientation(dimensions[2], dimensions[0], dimensions[1], maximumDimensions);
}
}

bool MagneticFilterMaximumDimensions::core_fits(Core& core, const Inputs& inputs) {
    auto maximumDimensions = inputs.get_design_requirements().get_maximum_dimensions();
    if (!maximumDimensions) {
        return true;
    }
    return fits_as_mounted(core.get_maximum_dimensions(),
                           core.get_shape_family() == CoreShapeFamily::T, maximumDimensions.value());
}

bool MagneticFilterMaximumDimensions::magnetic_fits(Magnetic& magnetic, const Inputs& inputs) {
    auto maximumDimensions = inputs.get_design_requirements().get_maximum_dimensions();
    if (!maximumDimensions) {
        return true;
    }
    return fits_as_mounted(magnetic.get_maximum_dimensions(),
                           magnetic.get_mutable_core().get_shape_family() == CoreShapeFamily::T, maximumDimensions.value());
}

std::pair<bool, double> MagneticFilterVolume::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    auto maximumDimensions = magnetic->get_maximum_dimensions();
    double volume = maximumDimensions[0] * maximumDimensions[1] * maximumDimensions[2];
    return {true, volume};
}

std::pair<bool, double> MagneticFilterArea::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    auto maximumDimensions = magnetic->get_maximum_dimensions();
    double area = maximumDimensions[0] * maximumDimensions[2];
    return {true, area};
}

std::pair<bool, double> MagneticFilterHeight::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    auto maximumDimensions = magnetic->get_maximum_dimensions();
    double height = maximumDimensions[1];
    return {true, height};
}

std::pair<bool, double> MagneticFilterTemperatureRise::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    double losses = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::LOSSES_NO_PROXIMITY, _magneticFilterLossesNoProximity);

    // The core temperature model is the one selected in the settings (its default is Defaults::coreTemperatureModelDefault).
    auto coreTemperatureModel = CoreTemperatureModel::factory(Settings::GetInstance().get_core_temperature_model());

    // Base the temperature rise on the actual operating-point ambient, not a hardcoded 25 degC
    // default: a design specified at an 85 degC ambient runs hotter than one at 25 degC, and the
    // TemperatureRise score should reflect that. Fall back to the default only if the inputs
    // carry no operating point (abt #121).
    double ambientTemperature = defaults.ambientTemperature;
    if (inputs != nullptr && !inputs->get_operating_points().empty()) {
        ambientTemperature = inputs->get_maximum_temperature();
    }
    auto coreTemperature = coreTemperatureModel->get_core_temperature(magnetic->get_core(), losses, ambientTemperature);
    double calculatedTemperature = coreTemperature.get_maximum_temperature();

    return {true, calculatedTemperature};
}

std::pair<bool, double> MagneticFilterLossesTimesVolume::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    MagneticFilterLosses fallback;
    double losses = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::LOSSES, fallback);
    auto [volumeValid, volumeScoring] = MagneticFilterVolume().evaluate_magnetic(magnetic, inputs, outputs);
    return {true, losses * volumeScoring};
}

std::pair<bool, double> MagneticFilterVolumeTimesTemperatureRise::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    double temperature = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::TEMPERATURE_RISE, _magneticFilterTemperatureRise);
    auto [volumeValid, volumeScoring] = MagneticFilterVolume().evaluate_magnetic(magnetic, inputs, outputs);
    return {true, volumeScoring * temperature};
}

std::pair<bool, double> MagneticFilterLossesTimesVolumeTimesTemperatureRise::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    MagneticFilterLosses lossesFallback;
    double losses = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::LOSSES, lossesFallback);
    double temperature = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::TEMPERATURE_RISE, _magneticFilterTemperatureRise);
    auto [volumeValid, volumeScoring] = MagneticFilterVolume().evaluate_magnetic(magnetic, inputs, outputs);
    return {true, losses * volumeScoring * temperature};
}

std::pair<bool, double> MagneticFilterLossesNoProximityTimesVolume::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    double losses = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::LOSSES_NO_PROXIMITY, _magneticFilterLossesNoProximity);
    auto [volumeValid, volumeScoring] = MagneticFilterVolume().evaluate_magnetic(magnetic, inputs, outputs);
    return {true, losses * volumeScoring};
}

std::pair<bool, double> MagneticFilterLossesNoProximityTimesVolumeTimesTemperatureRise::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    double losses = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::LOSSES_NO_PROXIMITY, _magneticFilterLossesNoProximity);
    double temperature = cached_or_compute_scoring(magnetic, inputs, outputs, MagneticFilters::TEMPERATURE_RISE, _magneticFilterTemperatureRise);
    auto [volumeValid, volumeScoring] = MagneticFilterVolume().evaluate_magnetic(magnetic, inputs, outputs);
    return {true, losses * volumeScoring * temperature};
}

} // namespace OpenMagnetics

namespace OpenMagnetics {

std::optional<size_t> MagneticFilterLayerParity::calculate_number_layers(Winding winding, Section section) {
    auto wire = Coil::resolve_wire(winding);
    if (section.get_dimensions().size() < 2) {
        return std::nullopt;
    }
    // Overlapping (concentric) sections stack layers along x and lay turns along y.
    double sectionLengthAlongTurns = section.get_dimensions()[1];
    double wireDimensionAlongTurns = wire.get_maximum_outer_height();
    if (!(sectionLengthAlongTurns > 0) || !(wireDimensionAlongTurns > 0)) {
        return std::nullopt;
    }
    auto numberTurnsPerLayer = static_cast<size_t>(std::floor(sectionLengthAlongTurns / wireDimensionAlongTurns));
    if (numberTurnsPerLayer == 0) {
        return std::nullopt;
    }
    auto totalTurns = static_cast<double>(winding.get_number_turns()) * static_cast<double>(winding.get_number_parallels());
    return static_cast<size_t>(std::ceil(totalTurns / static_cast<double>(numberTurnsPerLayer)));
}

std::pair<bool, double> MagneticFilterLayerParity::evaluate_magnetic(Winding winding, Section section) {
    auto numberLayers = calculate_number_layers(winding, section);
    if (!numberLayers) {
        // Nothing to say about a candidate whose layer count cannot be worked out; it is not
        // rejected and it is not penalised, and the caller can tell it apart from an even one
        // only through calculate_number_layers. No default layer count is invented here.
        return {true, 0.0};
    }
    if (numberLayers.value() <= 1) {
        return {true, 0.0};
    }
    if ((numberLayers.value() % 2) != 0) {
        return {true, 1.0};
    }
    return {true, 0.0};
}

std::pair<bool, double> MagneticFilterLayerParity::evaluate_magnetic(Magnetic* magnetic, Inputs* inputs, std::vector<Outputs>* outputs) {
    (void)inputs;
    (void)outputs;
    bool valid = true;
    double scoring = 0;
    auto windings = magnetic->get_coil().get_functional_description();
    for (auto& winding : windings) {
        auto sections = magnetic->get_mutable_coil().get_sections_by_winding(winding.get_name());
        if (sections.empty()) {
            continue;
        }
        auto [auxValid, auxScoring] = evaluate_magnetic(winding, sections[0]);
        valid &= auxValid;
        scoring += auxScoring;
    }
    if (!windings.empty()) {
        scoring /= static_cast<double>(windings.size());
    }
    return {valid, scoring};
}

} // namespace OpenMagnetics
