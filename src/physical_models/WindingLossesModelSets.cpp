#include "physical_models/WindingLossesModelSets.h"
#include "support/Exceptions.h"
#include "support/Settings.h"
#include "Defaults.h"
#include <magic_enum.hpp>

namespace OpenMagnetics {

namespace {

using Field = MagneticFieldStrengthModels;
using Fringing = MagneticFieldStrengthFringingEffectModels;
using Skin = WindingSkinEffectLossesModels;
using Proximity = WindingProximityEffectLossesModels;
using Scope = WindingLossesModelSetScope;

// MKF's historical per-wire skin choice (WindingSkinEffectLosses::get_model), kept identical by every set that does
// not deliberately change it.
const std::map<WireType, Skin> historicalSkin = {
    {WireType::ROUND, Skin::ALBACH}, {WireType::LITZ, Skin::ALBACH}, {WireType::PLANAR, Skin::ALBACH},
    {WireType::RECTANGULAR, Skin::KUTKUT}, {WireType::FOIL, Skin::KUTKUT}};

std::map<WindingLossesModelSets, WindingLossesModelSet> build_registry() {
    std::map<WindingLossesModelSets, WindingLossesModelSet> registry;
    auto add = [&](WindingLossesModelSet set) { registry.emplace(set.id, std::move(set)); };

    add({WindingLossesModelSets::LEGACY_DEFAULT, "Legacy default",
         "MKF's historical automatic choice: field model by wire type (LAMMERANER round/litz, BINNS_LAWRENSON "
         "rectangular, planar and foil), ROSHEN gap fringing, FERREIRA proximity for round/litz, WANG for flat wire.",
         "Reference behaviour. Known limits: a flat turn's current is counted twice under BINNS_LAWRENSON "
         "with the Wang mesher, residual gaps carry no field, the image lattice holds net current.",
         std::nullopt, Fringing::ROSHEN, historicalSkin,
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}, {WireType::PLANAR, Proximity::WANG},
          {WireType::RECTANGULAR, Proximity::WANG}, {WireType::FOIL, Proximity::WANG}},
         {Scope::ANY}, true});

    add({WindingLossesModelSets::MARTINEZ, "Martinez method",
         "The Martinez method for winding losses. Field: the charge-neutral window (MMF_BOUNDARY on BINNS_LAWRENSON), the "
         "core's gap and ferrite MMF drops on the window boundary with the ferrite corners' bend excess, every conductor "
         "imaged with its own images and reaching into the gap slots it faces; round turns react as induced dipoles. "
         "Loss: MARTINEZ field-exclusion proximity for flat wire, each flat turn resolved into width cells solved together "
         "with the parallel split; FERREIRA (exact Bessel) for round and litz; every turn and cell booked over its own length.",
         "Per-turn / per-winding R_ac/R_dc vs 2D OMFEM on the test fixtures (2026-11-15, 213 values): round wire 5 % mean "
         "error, foil 5 %, planar traces and strips 9 %; 73 % within 10 %, 91 % within 20 %. Known open: PQ 27/17 centre "
         "turns up to 2x high at 0.2-1 MHz, multi-window E 42 primary 0.75x, litz + strips on a round post 0.7x AC excess.",
         Field::BINNS_LAWRENSON, Fringing::MMF_BOUNDARY, historicalSkin,
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}, {WireType::PLANAR, Proximity::MARTINEZ},
          {WireType::RECTANGULAR, Proximity::MARTINEZ}, {WireType::FOIL, Proximity::MARTINEZ}},
         {Scope::SINGLE_RECTANGULAR_WINDOW, Scope::MULTI_WINDOW}, true});

    add({WindingLossesModelSets::NEUTRAL_WINDOW_WANG, "Neutral window with Wang proximity",
         "The Martinez method's field with WANG slab proximity for flat wire, for comparison with the Martinez method (MARTINEZ).",
         "Flat wire vs 2D OMFEM: E 42/21/20 totals 0.78-0.89. Round and litz: not validated per turn.",
         Field::BINNS_LAWRENSON, Fringing::MMF_BOUNDARY, historicalSkin,
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}, {WireType::PLANAR, Proximity::WANG},
          {WireType::RECTANGULAR, Proximity::WANG}, {WireType::FOIL, Proximity::WANG}},
         {Scope::SINGLE_RECTANGULAR_WINDOW}, true});

    add({WindingLossesModelSets::SULLIVAN_GAP, "Sullivan gap",
         "LAMMERANER conductor field with SULLIVAN gap fringing (gap MMF as imaged filaments), FERREIRA proximity.",
         "Not validated per turn. Its gap sources are not neutral against the conductor lattice.",
         Field::LAMMERANER, Fringing::SULLIVAN, {{WireType::ROUND, Skin::ALBACH}, {WireType::LITZ, Skin::ALBACH}},
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}},
         {Scope::SINGLE_RECTANGULAR_WINDOW}, true});

    add({WindingLossesModelSets::AXISYMMETRIC, "Axisymmetric (Albach)",
         "ALBACH axisymmetric conductor field around a round central post with ALBACH gap fringing (gaps outside its "
         "fitted range go through Roshen), FERREIRA proximity.",
         "Not validated per turn. Albach's fitted equivalent current loop diverged on real gaps, so every "
         "gap in its validity range is currently routed to Roshen.",
         Field::ALBACH, Fringing::ALBACH, {{WireType::ROUND, Skin::ALBACH}, {WireType::LITZ, Skin::ALBACH}},
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}},
         {Scope::ROUND_POST_SINGLE_WINDOW}, true});

    add({WindingLossesModelSets::TOROID, "Toroid",
         "BINNS_LAWRENSON conductor field with Kelvin images for the ring, ROSHEN fringing; FERREIRA proximity for "
         "round and litz, MARTINEZ for flat wire.",
         "Per turn vs 2D OMFEM: one round turn 1.00-1.06, ten rectangular bars 0.83-0.90 (LEGACY_DEFAULT 0.65-0.77). A ring "
         "has no gap, so no fringing source acts.",
         Field::BINNS_LAWRENSON, Fringing::ROSHEN, historicalSkin,
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}, {WireType::PLANAR, Proximity::MARTINEZ},
          {WireType::RECTANGULAR, Proximity::MARTINEZ}, {WireType::FOIL, Proximity::MARTINEZ}},
         {Scope::TOROID}, true});

    add({WindingLossesModelSets::MULTI_WINDOW, "Multi-window",
         "BINNS_LAWRENSON conductor field with a mirror lattice per winding window, ROSHEN fringing; FERREIRA proximity "
         "for round and litz, MARTINEZ for flat wire.",
         "Legacy: ROSHEN reads 0.44x 2D OMFEM beside a centre-leg gap on a multi-window E 42 (round), and 30-1800x with flat "
         "wire; MARTINEZ (MMF_BOUNDARY per window) is the default there.",
         Field::BINNS_LAWRENSON, Fringing::ROSHEN, historicalSkin,
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}, {WireType::PLANAR, Proximity::MARTINEZ},
          {WireType::RECTANGULAR, Proximity::MARTINEZ}, {WireType::FOIL, Proximity::MARTINEZ}},
         {Scope::MULTI_WINDOW}, true});

    add({WindingLossesModelSets::DOWELL_1D, "Dowell 1-D (baseline)",
         "Dowell's one-dimensional layer field with Dowell skin and proximity for every wire type.",
         "Legacy baseline only: a 1-D infinite-layer approximation. Never use it as a reference.",
         Field::DOWELL, Fringing::ROSHEN,
         {{WireType::ROUND, Skin::DOWELL}, {WireType::LITZ, Skin::DOWELL}, {WireType::PLANAR, Skin::DOWELL},
          {WireType::RECTANGULAR, Skin::DOWELL}, {WireType::FOIL, Skin::DOWELL}},
         {{WireType::ROUND, Proximity::DOWELL}, {WireType::LITZ, Proximity::DOWELL}, {WireType::PLANAR, Proximity::DOWELL},
          {WireType::RECTANGULAR, Proximity::DOWELL}, {WireType::FOIL, Proximity::DOWELL}},
         {Scope::SINGLE_RECTANGULAR_WINDOW}, false});

    add({WindingLossesModelSets::EWALD_BENCHMARK, "Ewald & Biela benchmark",
         "The neutral-window field with Ewald & Biela's homogeneous-surface-field proximity model for flat wire "
         "(EPE'23), FERREIRA for round and litz. For comparing against the published state of the art.",
         "Benchmark only. Against 2D FEM on single stadium conductors at 2:1 it spans 0.17-1.15 (median 0.44).",
         Field::BINNS_LAWRENSON, Fringing::MMF_BOUNDARY, historicalSkin,
         {{WireType::ROUND, Proximity::FERREIRA}, {WireType::LITZ, Proximity::FERREIRA}, {WireType::PLANAR, Proximity::EWALD},
          {WireType::RECTANGULAR, Proximity::EWALD}, {WireType::FOIL, Proximity::EWALD}},
         {Scope::SINGLE_RECTANGULAR_WINDOW}, false});

    return registry;
}

const std::map<WindingLossesModelSets, WindingLossesModelSet>& registry() {
    static const auto instance = build_registry();
    return instance;
}

Scope scope_of(Magnetic& magnetic) {
    auto core = magnetic.get_core();
    const auto family = core.get_shape_family();
    if (family == CoreShapeFamily::T) {
        return Scope::TOROID;
    }
    // ABT #1783 (Alf 2026-10-12): a drum, a rod, and a drum closed by a ring, a shell or a plate wind in a window that
    // no ferrite frame closes on all four sides (the drum-ring's annular clearance gap lies outside the window's height,
    // so it opens nowhere onto it). The neutral window places the core's MMF on that frame, so it has no frame to place it on.
    // A MOLDED core (Alf 2026-10-12) has its winding embedded in the magnetic material itself: there is no air window
    // bounded by a high-permeability frame either.
    if (family == CoreShapeFamily::DRUM || family == CoreShapeFamily::ROD || family == CoreShapeFamily::DRUM_RING ||
        family == CoreShapeFamily::DRUM_SEMISHIELDED || family == CoreShapeFamily::DRUM_PLATE ||
        family == CoreShapeFamily::MOLDED) {
        return Scope::NO_WINDOW_FRAME;
    }
    if (!core.get_processed_description()) {
        core.process_data();
    }
    if (core.get_winding_windows().size() > 1) {
        return Scope::MULTI_WINDOW;
    }
    auto columns = core.get_columns();
    if (!columns.empty() && columns[core.get_main_column_index()].get_shape() == ColumnShape::ROUND) {
        return Scope::ROUND_POST_SINGLE_WINDOW;
    }
    return Scope::SINGLE_RECTANGULAR_WINDOW;
}

bool scope_covers(Scope allowed, Scope actual) {
    if (allowed == Scope::ANY || allowed == actual) {
        return true;
    }
    // A round central post is still one rectangular window in cross-section.
    return allowed == Scope::SINGLE_RECTANGULAR_WINDOW && actual == Scope::ROUND_POST_SINGLE_WINDOW;
}

} // namespace

WindingLossesModelSetScope get_window_frame_scope(Magnetic& magnetic) {
    return scope_of(magnetic);
}

const WindingLossesModelSet& get_winding_losses_model_set(WindingLossesModelSets id) {
    if (id == WindingLossesModelSets::CUSTOM) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "CUSTOM is not a registered model set: it means the individually selected winding-loss models");
    }
    if (id == WindingLossesModelSets::WANG_PLANAR) {
        throw ModelNotAvailableException("The WANG_PLANAR model set was retired with the WANG field model: its edge formulas gave every other "
                                         "conductor a field that does not fall off with distance. Use NEUTRAL_WINDOW_WANG for Wang proximity "
                                         "on the neutral-window field");
    }
    auto it = registry().find(id);
    if (it == registry().end()) {
        throw ModelNotAvailableException("Unknown winding-loss model set " + std::string(magic_enum::enum_name(id)));
    }
    return it->second;
}

std::vector<WindingLossesModelSets> get_all_winding_losses_model_sets() {
    std::vector<WindingLossesModelSets> all;
    for (auto id : magic_enum::enum_values<WindingLossesModelSets>()) {
        // WANG_PLANAR was retired with the WANG field (2026-11-09); its enum value stays for the ordinals UIs map.
        if (id != WindingLossesModelSets::WANG_PLANAR) {
            all.push_back(id);
        }
    }
    return all;
}

void check_winding_losses_model_set_applies(const WindingLossesModelSet& set, Magnetic magnetic) {
    auto actual = scope_of(magnetic);
    bool covered = false;
    for (auto allowed : set.scopes) {
        covered = covered || scope_covers(allowed, actual);
    }
    if (!covered) {
        throw ModelNotAvailableException("Winding-loss model set " + std::string(magic_enum::enum_name(set.id)) +
                                         " is not available for this core family (" +
                                         std::string(magic_enum::enum_name(magnetic.get_core().get_shape_family())) +
                                         ", scope " + std::string(magic_enum::enum_name(actual)) + ")");
    }
    auto coil = magnetic.get_coil();
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        auto wireType = coil.get_wire_type(windingIndex);
        if (!set.skinModelPerWireType.contains(wireType) || !set.proximityModelPerWireType.contains(wireType)) {
            throw ModelNotAvailableException("Winding-loss model set " + std::string(magic_enum::enum_name(set.id)) +
                                             " has no models for " + std::string(magic_enum::enum_name(wireType)) +
                                             " wire (winding " + coil.get_functional_description()[windingIndex].get_name() + ")");
        }
    }
}

MagneticFieldStrengthModels automatic_winding_losses_field_model(Magnetic& magnetic) {
    bool isPlanar = true;
    bool isRectangular = true;
    bool isFoil = true;
    for (auto wire : magnetic.get_mutable_coil().get_wires()) {
        isPlanar = isPlanar && wire.get_type() == WireType::PLANAR;
        isRectangular = isRectangular && wire.get_type() == WireType::RECTANGULAR;
        isFoil = isFoil && wire.get_type() == WireType::FOIL;
    }
    if (isPlanar || isRectangular) {
        // All-planar windings take BINNS_LAWRENSON too. The WANG field mishandles neighbouring parallel traces: the
        // 16-parallel planar stack of Test_Winding_Losses_Wang_Stacked_Planar_Parallel_Stack_Vs_OMFEM reads 137.7
        // R_ac/R_dc under WANG against 100.1 in 2D OMFEM, 102.2 under BINNS_LAWRENSON (fringing off: WANG 37.7,
        // ALBACH 2.3). Revisit when the WANG field shares the image boundary of the other models.
        return Field::BINNS_LAWRENSON;
    }
    if (isFoil) {
        // All-foil windings too, since the WANG field was retired (2026-11-09).
        return Field::BINNS_LAWRENSON;
    }
    for (auto wire : magnetic.get_mutable_coil().get_wires()) {
        if (wire.get_type() == WireType::FOIL) {
            // Mixed foil + round/litz (e.g. foil primary, litz secondary): the Wang mesher represents a foil inducing
            // turn as 2 end filaments, which only the Wang label-pair formulas can reconstruct into a sheet field.
            // Feeding them to LAMMERANER places the whole foil current at the foil ENDS and inverts the MMF profile
            // across the stack (ABT #182). ALBACH subdivides flat conductors into distributed filaments and handles
            // mixed conductor types.
            return Field::ALBACH;
        }
    }
    return Field::LAMMERANER;
}

MagneticFieldStrengthModels resolve_winding_losses_field_model(const WindingLossesModelSet& set, Magnetic& magnetic) {
    if (set.fieldModel) {
        return set.fieldModel.value();
    }
    return automatic_winding_losses_field_model(magnetic);
}

std::optional<std::vector<bool>> resolve_flat_cell_windings(Magnetic& magnetic, MagneticFieldStrengthModels fieldModel, MagneticFieldStrengthFringingEffectModels fringingModel,
                                                            const WindingLossesModelSet* set, std::optional<WindingProximityEffectLossesModels> customProximityModel) {
    // The frames that image cells: the neutral window (MMF_BOUNDARY on the pure 2-D kernel), and a toroid's ring under its
    // 2-D field (BINNS_LAWRENSON; MagneticField reads ALBACH as BINNS_LAWRENSON on a toroid, see there).
    if (magnetic.get_core().get_shape_family() == CoreShapeFamily::T) {
        if (fieldModel != MagneticFieldStrengthModels::BINNS_LAWRENSON && fieldModel != MagneticFieldStrengthModels::ALBACH) {
            return std::nullopt;
        }
    }
    else if (fringingModel != MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY || fieldModel != MagneticFieldStrengthModels::BINNS_LAWRENSON) {
        return std::nullopt;
    }
    auto& coil = magnetic.get_mutable_coil();
    std::vector<bool> flags(coil.get_functional_description().size(), false);
    for (size_t windingIndex = 0; windingIndex < flags.size(); ++windingIndex) {
        const auto wireType = coil.get_wire_type(windingIndex);
        if (wireType != WireType::RECTANGULAR && wireType != WireType::PLANAR && wireType != WireType::FOIL) {
            continue;
        }
        std::optional<WindingProximityEffectLossesModels> proximityModel = customProximityModel;
        if (set) {
            proximityModel = std::nullopt;
            const auto found = set->proximityModelPerWireType.find(wireType);
            if (found != set->proximityModelPerWireType.end()) {
                proximityModel = found->second;
            }
        }
        flags[windingIndex] = proximityModel && proximityModel.value() == WindingProximityEffectLossesModels::MARTINEZ;
    }
    return flags;
}

WindingLossesModelSets get_default_winding_losses_model_set(Magnetic magnetic) {
    const Defaults defaults;
    switch (scope_of(magnetic)) {
        case Scope::TOROID:
            return defaults.windingLossesModelSetDefaultToroid;
        case Scope::MULTI_WINDOW:
            return defaults.windingLossesModelSetDefaultMultiWindow;
        case Scope::NO_WINDOW_FRAME:
            return defaults.windingLossesModelSetDefaultNoWindowFrame;
        case Scope::SINGLE_RECTANGULAR_WINDOW:
        case Scope::ROUND_POST_SINGLE_WINDOW:
            break;
        case Scope::ANY:
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "A core's scope is never ANY");
    }
    // A turn with a second crossing (a winding on a lateral column) is not one conductor of the single window frame.
    const auto& turnsDescription = magnetic.get_coil().get_turns_description();
    if (turnsDescription) {
        const auto turns = turnsDescription.value();
        for (const auto& turn : turns) {
            if (turn.get_additional_coordinates()) {
                return defaults.windingLossesModelSetDefaultSecondCrossing;
            }
        }
    }
    return defaults.windingLossesModelSetDefaultSingleWindow;
}

WindingLossesModelSets resolve_winding_losses_model_set_from_settings(Magnetic magnetic, bool includeFringing) {
    auto& settings = Settings::GetInstance();
    if (settings.get_winding_losses_model_set() != WindingLossesModelSets::CUSTOM) {
        return settings.get_winding_losses_model_set();
    }
    // ABT #2169: skin and proximity models chosen in Settings are a choice like a field model is; a default set would
    // fix every model and ignore them.
    if (settings.get_coil_enable_user_winding_losses_models()) {
        return WindingLossesModelSets::CUSTOM;
    }
    const Defaults defaults;
    const bool defaultFieldConfiguration = includeFringing &&
        settings.get_magnetic_field_strength_model() == defaults.magneticFieldStrengthModelDefault &&
        settings.get_magnetic_field_strength_fringing_effect_model() == defaults.magneticFieldStrengthFringingEffectModelDefault;
    if (!defaultFieldConfiguration) {
        return WindingLossesModelSets::CUSTOM;
    }
    return get_default_winding_losses_model_set(magnetic);
}

std::vector<WindingLossesModelSets> get_applicable_winding_losses_model_sets(Magnetic magnetic) {
    std::vector<WindingLossesModelSets> applicable = {WindingLossesModelSets::CUSTOM};
    for (const auto& [id, set] : registry()) {
        try {
            check_winding_losses_model_set_applies(set, magnetic);
            applicable.push_back(id);
        }
        catch (const ModelNotAvailableException&) {
            // Not applicable is the answer being computed here, not an error to hide.
        }
    }
    return applicable;
}

} // namespace OpenMagnetics
