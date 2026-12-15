#pragma once
#include "MAS.hpp"
#include "physical_models/MagneticField.h"
#include "physical_models/WindingOhmicLosses.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "physical_models/WindingProximityEffectLosses.h"

using namespace MAS; // QUAL-001 TODO: qualify types and remove

namespace OpenMagnetics {

// Struct to hold all optional model choices for winding losses calculation
struct WindingLossesModelSet;  // physical_models/WindingLossesModelSets.h (ABT #1304)

struct WindingLossesModels {
    std::optional<MagneticFieldStrengthModels> magneticFieldStrengthModel = std::nullopt;
    std::optional<MagneticFieldStrengthFringingEffectModels> magneticFieldStrengthFringingEffectModel = std::nullopt;
    std::optional<WindingSkinEffectLossesModels> skinEffectModel = std::nullopt;
    std::optional<WindingProximityEffectLossesModels> proximityEffectModel = std::nullopt;
    // ABT #1304: a named set fixes every model above; combining it with an individual model throws. nullopt: the
    // set in Settings (default CUSTOM, the individually selected models).
    std::optional<WindingLossesModelSets> modelSet = std::nullopt;
};

class WindingLosses
{
    private:
        int64_t _quickModeForManyTurnsThreshold = 1000;
        WindingLossesModels _models;
        bool use_quick_harmonic_threshold(const Magnetic& magnetic) const;
        // The model set the losses of `magnetic` are computed with (nullptr = CUSTOM); throws when
        // a named set is combined with individually chosen models or does not model the magnetic.
        const WindingLossesModelSet* resolve_model_set(Magnetic& magnetic) const;

    public:
        // The field step of the winding losses (ABT #838): the operating point the losses are
        // computed for (normalised as calculate_losses normalises it), the magnetic field strength
        // H at every turn, and what the field was solved with: the winding-loss model set
        // (nullptr = CUSTOM, the individually selected models; ABT #1304 / #1759) and the split of
        // the harmonic currents between a winding's parallels (ABT #1314; empty without parallels).
        // Without parallels H follows from the currents and the geometry and does not depend on
        // the temperature. With parallels the split is solved at a conductor temperature
        // (`temperature`) and feeds H. A caller that evaluates the same coil and operating point
        // at several temperatures (the loss <-> temperature solve) computes the field and the
        // split ONCE and runs only the per-turn kernels at each temperature: the conductors'
        // resistance follows each temperature, the field and the split stay those of
        // `temperature` (decided by Alf 2026-10-13, ABT #838; for a winding with parallels the
        // losses then differ from a field step redone at the kernels' temperature by about 1e-5
        // relative).
        struct WindingLossesField {
            OperatingPoint operatingPoint;
            WindingWindowMagneticStrengthFieldPhasorOutput field;
            std::optional<ParallelCurrentSplit> parallelCurrentSplit;
            const WindingLossesModelSet* modelSet;
            double temperature;
            // The connection copper's lengths of the same magnetic, which no temperature changes: measured by the first
            // calculate_losses on this field and read by the next ones (every step of a loss solve).
            mutable std::optional<std::vector<std::vector<double>>> connectionLength = std::nullopt;
            // ABT #3574: for a coil with opening crossings (real winding geometry), the field and the split above are those
            // of its section at this fraction of the way round (Coil::section_at_azimuth), so their turns are that section's; the
            // fields of the other sections follow. The losses are the average over all of them. Empty: the coil as it is.
            std::optional<double> azimuthFraction = std::nullopt;
            std::vector<WindingLossesField> otherSections = {};
        };

        WindingLosses() {}
        
        WindingLosses(WindingLossesModels models) : _models(models) {}

        // Legacy constructor for backwards compatibility
        WindingLosses(std::optional<MagneticFieldStrengthModels> magneticFieldStrengthModel,
                      MagneticFieldStrengthFringingEffectModels magneticFieldStrengthFringingEffectModel = Defaults().magneticFieldStrengthFringingEffectModelDefault) {
            _models.magneticFieldStrengthModel = magneticFieldStrengthModel;
            _models.magneticFieldStrengthFringingEffectModel = magneticFieldStrengthFringingEffectModel;
        }
        
        WindingLossesModels get_models() const { return _models; }
        void set_models(WindingLossesModels models) { _models = models; }

        // Field step, then the per-turn kernels at `temperature`.
        WindingLossesOutput calculate_losses(Magnetic magnetic, OperatingPoint operatingPoint, double temperature);
        // `temperature`: the conductors' temperature the parallel current split is solved at.
        // inducedField: the points to compute the field at instead of the turns' own (a test reads the field step at chosen
        // points this way; the loss step needs the default).
        WindingLossesField calculate_magnetic_field(Magnetic magnetic, OperatingPoint operatingPoint, double temperature, const std::optional<Field>& inducedField = std::nullopt);
        // The per-turn kernels (ohmic, skin effect, proximity from the field step's H) at
        // `temperature`. `field` must come from calculate_magnetic_field of this magnetic; its H
        // and its parallel current split are used as they are, whatever temperature they were
        // solved at.
        WindingLossesOutput calculate_losses(Magnetic magnetic, const WindingLossesField& field, double temperature);
        // The losses per turn, not yet combined per layer, section and winding, of one field step's own section.
        WindingLossesOutput calculate_losses_per_turn(Magnetic magnetic, const WindingLossesField& field, double temperature);
        static WindingLossesOutput combine_turn_losses(WindingLossesOutput windingLossesOutput, Coil coil,
                                                       std::optional<std::vector<std::vector<double>>>* connectionLength = nullptr);
        static double get_total_winding_losses(std::vector<WindingLossesPerElement> windingLossesPerElement);
        static double get_total_winding_losses(WindingLossesPerElement windingLossesThisElement);
        static double calculate_effective_resistance_of_winding(Magnetic magnetic, size_t windingIndex, double frequency, double temperature);
        // The effective resistance of every winding at once: calculate_effective_resistance_of_winding drives all windings
        // with the same unit currents whichever winding it reports, so one loss solve answers for each of them. Entry k is
        // exactly calculate_effective_resistance_of_winding(magnetic, k, frequency, temperature).
        static std::vector<double> calculate_effective_resistance_of_windings(Magnetic magnetic, double frequency, double temperature);
        ScalarMatrixAtFrequency calculate_resistance_matrix(Magnetic magnetic, double temperature, double frequency);
        static double calculate_losses_per_meter(Wire wire, SignalDescriptor current, double temperature);
        static double calculate_effective_resistance_per_meter(const Wire& wire, double effectiveFrequency, double temperature);
        static double calculate_skin_effect_resistance_per_meter(Wire wire, SignalDescriptor current, double temperature);

};

} // namespace OpenMagnetics