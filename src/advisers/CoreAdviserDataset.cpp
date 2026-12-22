// Phase 5 (structural cleanup, dataset construction): extracted from
// CoreAdviser.cpp. This TU owns the helpers that build (and post-process)
// the pool of candidate Magnetics passed to the filter pipeline:
//
//   - get_dummy_coil           (single-winding stand-in for un-wound flows)
//   - scale_core_shape         (used by create_custom_core_shapes)
//   - CoreAdviser::create_custom_core_shapes
//   - CoreAdviser::create_magnetic_dataset (both overloads, from Cores and CoreShapes)
//   - CoreAdviser::expand_magnetic_dataset_with_stacks
//   - add_initial_turns_by_inductance / add_initial_turns_by_impedance
//   - add_alternative_materials
//
// Sibling TU of CoreAdviser.cpp; declarations live in advisers/CoreAdviser.h
// and shared helpers in advisers/CoreAdviserInternal.h.

#include "advisers/CoreAdviser.h"
#include <magic_enum.hpp>
#include "advisers/CoreAdviserInternal.h"
#include "advisers/CoreMaterialCrossReferencer.h"
#include "advisers/MagneticFilter.h"
#include "advisers/MagneticFilterInternal.h"
#include "constructive_models/Bobbin.h"
#include "constructive_models/Insulation.h"
#include "constructive_models/NumberTurns.h"
#include "constructive_models/Wire.h"
#include "physical_models/ComplexPermeability.h"
#include <sstream>
#include "physical_models/MagnetizingInductance.h"
#include "support/CoilMesher.h"
#include "support/Exceptions.h"
#include "support/Logger.h"
#include "support/Settings.h"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <execution>
#include <list>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <magic_enum_utility.hpp>

namespace OpenMagnetics {

// sizeParallelsToCurrent: POWER flows size the dummy strands to the winding RMS
// current (ABT #70); suppression/CMC flows must NOT (ABT #126) — the "current"
// there is the full line current, and current-sized parallels of a skin-depth
// strand fit no toroid window, killing every suppression candidate at
// post-processing (adviser returned ZERO results).
Coil get_dummy_coil(const Inputs& inputs, bool sizeParallelsToCurrent) {
    double temperature = inputs.get_maximum_temperature();
    double frequency = 0;
    // Phase 6 (perf): cache operating-points by const-ref.
    const auto& operatingPoints = inputs.get_operating_points();
    for (size_t operatingPointIndex = 0; operatingPointIndex < operatingPoints.size(); ++operatingPointIndex) {
        frequency = std::max(frequency, Inputs::get_primary_excitation(operatingPoints[operatingPointIndex]).get_frequency());
    }

    // Set round wire with diameter to two times the skin depth 
    auto wire = Wire::get_wire_for_frequency(frequency, temperature, true);

    // Determine the dummy-coil winding count from the operating point.
    //
    // Default = 1 winding (the historical behaviour). Char tests for
    // flyback/forward/push-pull/etc. were recorded against this shape;
    // widening the dummy coil for those topologies pushes new core/
    // material combos through MagnetizingInductance + CoreLosses and
    // exposes NaN-handling bugs (visible as "Too large losses" thrown
    // out of MagneticAdviser).
    //
    // Exception: for CMCs the single-winding dummy is wrong — Magnetizing
    // Inductance routes through the single-winding path, treats the full
    // line current as magnetising current, and rejects every candidate
    // for false saturation. CMCs need an N-winding dummy so the
    // can_be_common_mode_choke path is taken and the differential
    // magnetising current (tiny) is what feeds saturation.
    //
    // Use Inputs::can_be_common_mode_choke as the discriminator — it's
    // the same check MagnetizingInductance uses downstream, so the
    // two stay in sync by construction.
    size_t numberOfWindings = 1;
    bool isCommonModeChoke = !operatingPoints.empty() &&
                             Inputs::can_be_common_mode_choke(operatingPoints[0]);
    if (isCommonModeChoke) {
        numberOfWindings = operatingPoints[0].get_excitations_per_winding().size();
        if (numberOfWindings < 1) numberOfWindings = 1;
    }

    // First winding is the primary; any additional windings are secondaries
    // with distinct names and SECONDARY isolation side. The original draft
    // of this loop made every winding identical ("primary"/PRIMARY), which
    // caused downstream code that looks up windings by name to either
    // collide on the duplicated key or fail to find the "secondary" the
    // CMC path expects — observed as a SEGV inside MagnetizingInductance
    // when called on a Mas built from this dummy coil.
    std::vector<Winding> windings;
    for (size_t w = 0; w < numberOfWindings; ++w) {
        Winding winding;
        if (w == 0) {
            winding.set_isolation_side(IsolationSide::PRIMARY);
            winding.set_name("primary");
        } else {
            winding.set_isolation_side(IsolationSide::SECONDARY);
            winding.set_name(numberOfWindings == 2 ? "secondary"
                                                   : "secondary_" + std::to_string(w));
        }
        winding.set_number_parallels(1);
        winding.set_number_turns(1);
        winding.set_wire(wire);
        // Size the number of PARALLEL strands to carry THIS winding's RMS current
        // at <= maximumEffectiveCurrentDensity. The dummy wire is a skin-depth
        // strand (good for AC loss) but a single strand ignores current-carrying
        // capacity, so the fast path left high-current windings under-coppered —
        // every winding at ~18 A/mm2 regardless of core (ABT #70). Use the same
        // helper the WireAdviser uses on the full path so both paths agree.
        // ABT #126: NOT for interference suppression — sizing every CMC winding's
        // parallels to the full line current with a skin-depth strand produced
        // N x ~dozens of parallel strands that fit no toroid window, so every
        // suppression candidate died at post-processing (fast_wind: no turns)
        // and the adviser returned ZERO results. The suppression dummy keeps 1
        // parallel (the historical suppression behaviour); real copper sizing for
        // CMCs is the wire adviser's job downstream.
        // ABT #1822: the exemption is the caller's (the adviser's application), not
        // the shape of the excitation. A 1:1 transformer with equal currents is
        // CMC-shaped (can_be_common_mode_choke), and exempting it left one skin-depth
        // strand per winding at 24.8 A/mm2 on a power design.
        if (sizeParallelsToCurrent && !operatingPoints.empty()) {
            const auto& excitations = operatingPoints[0].get_excitations_per_winding();
            if (w < excitations.size() && excitations[w].get_current()) {
                auto windingCurrent = excitations[w].get_current().value();
                // Satisfy BOTH MKF density limits — the AC/effective ceiling
                // (maximumEffectiveCurrentDensity, ~12 A/mm2) AND the stricter DC
                // ceiling (maximumCurrentDensity, ~7 A/mm2) — by taking the larger
                // parallel count. Sizing to only the effective limit left the DC
                // density above the DC filter's own threshold, so the design failed
                // its own DcCurrentDensity check.
                int parallelsEffective = Wire::calculate_number_parallels_needed(
                    windingCurrent, temperature, wire, defaults.maximumEffectiveCurrentDensity);
                double dcCurrentDensity = wire.calculate_dc_current_density(windingCurrent);
                int parallelsDc = static_cast<int>(std::ceil(dcCurrentDensity / defaults.maximumCurrentDensity));
                winding.set_number_parallels(std::max({1, parallelsEffective, parallelsDc}));
            }
        }
        windings.push_back(winding);
    }

    Coil coil;
    coil.set_bobbin(DUMMY_SENTINEL_NAME);
    coil.set_functional_description(windings);
    return coil;
}

static CoreShape scale_core_shape(const CoreShape& ref, double scaleFactor) {
    CoreShape scaled = ref;
    if (!ref.get_dimensions()) return scaled;
    auto dims = ref.get_dimensions().value();
    for (auto& [key, dim] : dims) {
        if (std::holds_alternative<DimensionWithTolerance>(dim)) {
            auto& dwt = std::get<DimensionWithTolerance>(dim);
            if (dwt.get_nominal()) dwt.set_nominal(dwt.get_nominal().value() * scaleFactor);
            if (dwt.get_minimum()) dwt.set_minimum(dwt.get_minimum().value() * scaleFactor);
            if (dwt.get_maximum()) dwt.set_maximum(dwt.get_maximum().value() * scaleFactor);
        } else {
            dim = std::get<double>(dim) * scaleFactor;
        }
    }
    scaled.set_dimensions(dims);
    scaled.set_name("Custom " + ref.get_name().value_or("unknown"));
    return scaled;
}

std::vector<CoreShape> CoreAdviser::create_custom_core_shapes(Inputs inputs) {
    MagneticFilterAreaProduct apFilter(inputs);
    double apRequired = apFilter.get_estimated_area_product_required(inputs);

    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }

    std::vector<CoreShapeFamily> gappableFamilies = {
        CoreShapeFamily::E, CoreShapeFamily::ETD, CoreShapeFamily::EQ,
        CoreShapeFamily::RM, CoreShapeFamily::PQ, CoreShapeFamily::EP,
        CoreShapeFamily::EFD, CoreShapeFamily::EL, CoreShapeFamily::ER,
        CoreShapeFamily::EC, CoreShapeFamily::LP, CoreShapeFamily::EPX,
        CoreShapeFamily::U, CoreShapeFamily::T,
        CoreShapeFamily::PLANAR_E, CoreShapeFamily::PLANAR_EL, CoreShapeFamily::PLANAR_ER
    };

    std::vector<CoreShape> customShapes;
    for (auto family : gappableFamilies) {
        try {
            CoreShape refShape = find_core_shape_by_area_product(apRequired, family);
            Core refCore(refShape);
            refCore.process_data();
            auto columns = refCore.get_columns();
            if (columns.empty()) continue;
            double apRef = columns[0].get_area() * refCore.get_winding_window().get_area().value();
            if (apRef <= 0) continue;

            double s = std::pow(apRequired / apRef, 0.25);
            s = std::clamp(s, 0.5, 3.0);
            CoreShape scaled = scale_core_shape(refShape, s);
            customShapes.push_back(scaled);
        } catch (...) { continue; }
    }
    return customShapes;
}


std::vector<std::pair<Magnetic, double>> CoreAdviser::create_magnetic_dataset(Inputs inputs, std::vector<Core>* cores, bool includeStacks) {
    std::vector<std::pair<Magnetic, double>> magnetics;
    // ABT #1785: an upper bound up front (every core, every stack count): a Magnetic has no move
    // operations, so growing by push_back deep-copied the dataset at each reallocation. Unused slots
    // are never touched and cost address space only.
    magnetics.reserve(cores->size() * ((includeStacks && settings.get_core_adviser_include_stacks()) ? defaults.coreAdviserMaximumNumberStacks : 1));
    Coil coil = get_dummy_coil(inputs, get_application() != MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    auto includeToroidalCores = settings.get_use_toroidal_cores();
    auto includeConcentricCores = settings.get_use_concentric_cores();
    auto globalIncludeStacks = settings.get_core_adviser_include_stacks();
    auto globalIncludeDistributedGaps = settings.get_core_adviser_include_distributed_gaps();

    Magnetic magnetic;

    magnetic.set_coil(std::move(coil));
    for (auto& core : *cores){
        const auto& coreMaterial = core.resolve_material_in_place();  // read here only: the core changes below
        if (!core_material_selectable_by_advisers(coreMaterial) || !Core::check_material_application(coreMaterial, get_application())) {
            continue;
        }

        if (get_application() == MAS::MagneticApplication::INTERFERENCE_SUPPRESSION) {
            // Common-mode chokes MUST be wound on a single closed magnetic path so the
            // common-mode flux of both windings adds in the core: only toroidal cores
            // give the tight coupling required. Differential-mode chokes have no such
            // constraint — they're regular inductors and can use any core type
            // (powdered-iron toroids, gapped ferrite E/EE/PQ, etc.). Apply the
            // toroidal-only restriction only to CMC; for DMC and other suppression
            // topologies, honour the user's includeToroidalCores / includeConcentricCores
            // settings.
            // The declared role: the topology or the subApplication.
            auto declaredRole = declared_magnetic_role(inputs);
            bool isCommonModeChoke = declaredRole && declaredRole->role == MagneticRole::COMMON_MODE_CHOKE;
            if (isCommonModeChoke) {
                if (core.get_type() != CoreType::TOROIDAL) {
                    continue;
                }
            }
            else {
                if (!includeToroidalCores && core.get_type() == CoreType::TOROIDAL) {
                    continue;
                }
                if (!includeConcentricCores && (core.get_type() == CoreType::PIECE_AND_PLATE || core.get_type() == CoreType::TWO_PIECE_SET)) {
                    continue;
                }
            }
        }
        else {
            if (!includeToroidalCores && core.get_type() == CoreType::TOROIDAL) {
                continue;
            }

            if (!includeConcentricCores && (core.get_type() == CoreType::PIECE_AND_PLATE || core.get_type() == CoreType::TWO_PIECE_SET)) {
                continue;
            }
        }
        core.process_data();

        if (inputs.get_wiring_technology() == WiringTechnology::PRINTED) {
            if (core.get_type() == CoreType::TOROIDAL) {
                continue;
            }
            if (core.get_columns().size() == 2) {
                continue;
            }
            auto windingWindow = core.get_winding_window();
            if (windingWindow.get_height().value() > windingWindow.get_width().value()) {
                continue;
            }
        }

        if (!core.process_gap()) {
            continue;
        }

        if (!globalIncludeDistributedGaps && core.get_gapping().size() > core.get_processed_description()->get_columns().size()) {
            continue;
        }

        if (includeStacks && globalIncludeStacks && (core.get_shape_family() == CoreShapeFamily::E || core.get_shape_family() == CoreShapeFamily::PLANAR_E || core.get_shape_family() == CoreShapeFamily::T || core.get_shape_family() == CoreShapeFamily::U || core.get_shape_family() == CoreShapeFamily::C)) {
            for (size_t i = 0; i < defaults.coreAdviserMaximumNumberStacks; ++i)
            {
                core.get_mutable_functional_description().set_number_stacks(1 + i);
                // process_data() resets processed description to base values, then calls scale_to_stacks internally
                core.process_data();
                core.process_gap(); // CA-OPT-2 FIX: reprocess gap data after stacking (was commented out)
                // The whole envelope (ABT #1410), after the stack count is set: stacking grows depth.
                if (!MagneticFilterMaximumDimensions::core_fits(core, inputs)) {
                    continue;
                }
                magnetic.set_core(core);
                MagneticManufacturerInfo magneticmanufacturerinfo;
                if (i != 0) {
                    magneticmanufacturerinfo.set_reference(core.get_name().value_or("unnamed") + " " + std::to_string(1 + i) + " stacks" );
                }
                else{
                    magneticmanufacturerinfo.set_reference(core.get_name().value_or("unnamed"));
                }
                magnetic.set_manufacturer_info(magneticmanufacturerinfo);
                magnetics.emplace_back(magnetic, 0.0);  // built in place, not copied into a temporary pair first
            }
        }
        else {
            // The whole envelope (ABT #1410), not just the height.
            if (!MagneticFilterMaximumDimensions::core_fits(core, inputs)) {
                continue;
            }
            magnetic.set_core(core);
            MagneticManufacturerInfo magneticmanufacturerinfo;
            magneticmanufacturerinfo.set_reference(core.get_name().value_or("unnamed"));
            magnetic.set_manufacturer_info(magneticmanufacturerinfo);
            magnetics.emplace_back(magnetic, 0.0);  // built in place, not copied into a temporary pair first
        }
    }

    return magnetics;
}

std::vector<std::pair<Magnetic, double>> CoreAdviser::create_magnetic_dataset(Inputs inputs, std::vector<CoreShape>* shapes, bool includeStacks) {
    std::vector<std::pair<Magnetic, double>> magnetics;
    // ABT #1785: an upper bound up front (every core, every stack count): a Magnetic has no move
    // operations, so growing by push_back deep-copied the dataset at each reallocation. Unused slots
    // are never touched and cost address space only.
    magnetics.reserve(shapes->size() * ((includeStacks && settings.get_core_adviser_include_stacks()) ? defaults.coreAdviserMaximumNumberStacks : 1));
    Coil coil = get_dummy_coil(inputs, get_application() != MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    auto includeToroidalCores = settings.get_use_toroidal_cores();
    auto includeConcentricCores = settings.get_use_concentric_cores();
    auto globalIncludeStacks = settings.get_core_adviser_include_stacks();
    auto globalIncludeDistributedGaps = settings.get_core_adviser_include_distributed_gaps();

    Magnetic magnetic;

    magnetic.set_coil(std::move(coil));
    for (auto& shape : *shapes){
        if (shape.get_family() == CoreShapeFamily::PQI || shape.get_family() == CoreShapeFamily::UI || shape.get_family() == CoreShapeFamily::UT || shape.get_family() == CoreShapeFamily::C) {
            continue;
        }
        Core core(shape);

        if (get_application() == MAS::MagneticApplication::INTERFERENCE_SUPPRESSION) {
            // See comment in create_magnetic_dataset(): only CMC requires toroidal-only;
            // DMC and other suppression topologies should honour user settings.
            // The declared role: the topology or the subApplication.
            auto declaredRole = declared_magnetic_role(inputs);
            bool isCommonModeChoke = declaredRole && declaredRole->role == MagneticRole::COMMON_MODE_CHOKE;
            if (isCommonModeChoke) {
                if (core.get_type() != CoreType::TOROIDAL) {
                    continue;
                }
            }
            else {
                if (!includeToroidalCores && core.get_type() == CoreType::TOROIDAL) {
                    continue;
                }
                if (!includeConcentricCores && (core.get_type() == CoreType::PIECE_AND_PLATE || core.get_type() == CoreType::TWO_PIECE_SET)) {
                    continue;
                }
            }
        }
        else {
            if (!includeToroidalCores && core.get_type() == CoreType::TOROIDAL) {
                continue;
            }

            if (!includeConcentricCores && (core.get_type() == CoreType::PIECE_AND_PLATE || core.get_type() == CoreType::TWO_PIECE_SET)) {
                continue;
            }
        }
        core.process_data();

        if (inputs.get_wiring_technology() == WiringTechnology::PRINTED) {
            if (core.get_type() == CoreType::TOROIDAL) {
                continue;
            }
            if (core.get_columns().size() == 2) {
                continue;
            }
            auto windingWindow = core.get_winding_window();
            if (windingWindow.get_height().value() > windingWindow.get_width().value()) {
                continue;
            }
        }


        if (!core.process_gap()) {
            continue;
        }

        if (!globalIncludeDistributedGaps && core.get_gapping().size() > core.get_processed_description()->get_columns().size()) {
            continue;
        }

        if (includeStacks && globalIncludeStacks && (core.get_shape_family() == CoreShapeFamily::E || core.get_shape_family() == CoreShapeFamily::PLANAR_E || core.get_shape_family() == CoreShapeFamily::T || core.get_shape_family() == CoreShapeFamily::U || core.get_shape_family() == CoreShapeFamily::C)) {
            // Capture the un-stacked base name once so stack variants don't
            // accumulate suffixes across loop iterations.
            std::string baseName = core.get_name().value_or("unnamed");
            for (size_t i = 0; i < defaults.coreAdviserMaximumNumberStacks; ++i) {
                core.get_mutable_functional_description().set_number_stacks(1 + i);
                // process_data() resets processed description to base values, then calls scale_to_stacks internally
                core.process_data();
                core.process_gap(); // CA-OPT-2 FIX: reprocess gap data after stacking (was commented out)
                // Phase 1 fix: previously only manufacturer_info.reference got
                // the " N stacks" suffix; core.name stayed identical across
                // stack variants. add_gapping_standard_cores then produced
                // identical display names (e.g. three copies of
                // "95 PQ 27/15 gapped 0.36 mm") for 1/2/3-stack variants.
                // Put the stack suffix in the core name too so downstream
                // names stay unique.
                std::string variantName = baseName;
                if (i != 0) {
                    variantName += " " + std::to_string(1 + i) + " stacks";
                }
                core.set_name(variantName);
                // The whole envelope (ABT #1410), after the stack count is set: stacking grows depth.
                if (!MagneticFilterMaximumDimensions::core_fits(core, inputs)) {
                    continue;
                }
                magnetic.set_core(core);
                MagneticManufacturerInfo magneticManufacturerInfo;
                magneticManufacturerInfo.set_reference(variantName);
                magnetic.set_manufacturer_info(magneticManufacturerInfo);
                magnetics.emplace_back(magnetic, 0.0);  // built in place, not copied into a temporary pair first
            }
        }
        else {
            // The whole envelope (ABT #1410), not just the height.
            if (!MagneticFilterMaximumDimensions::core_fits(core, inputs)) {
                continue;
            }
            magnetic.set_core(core);
            MagneticManufacturerInfo magneticManufacturerInfo;
            magneticManufacturerInfo.set_reference(core.get_name().value_or("unnamed"));
            magnetic.set_manufacturer_info(magneticManufacturerInfo);
            magnetics.emplace_back(magnetic, 0.0);  // built in place, not copied into a temporary pair first
        }
    }

    return magnetics;
}

// The stacked pool holds tens of thousands of variants of a few thousand cores (60,823 on a 1 kW PFC
// choke), and process_data() leaves each core's material resolved INLINE: every variant then carried a
// deep copy of its catalogue material, complex-permeability and loss tables included, which peaked
// the native adviser at 9 GB and ran the browser engine out of memory (std::bad_alloc). A variant whose
// inline material IS the catalogue record of that name refers to it by name instead: every evaluation
// resolves the name to that same record (Core::resolve_material), so no number changes, and only the
// candidates a filter keeps inline it again. A material that differs from the catalogue record of its
// name (a user's own data) stays inline. The verdict is cached per name for one expansion.
static bool material_is_catalogue_record(const CoreMaterial& material, std::map<std::string, bool>& verdicts) {
    const std::string& name = material.get_name();
    auto known = verdicts.find(name);
    if (known != verdicts.end()) {
        return known->second;
    }
    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }
    bool isCatalogueRecord = false;
    if (coreMaterialDatabase.count(name)) {
        // The record the name resolves to, by the same lookup Core::resolve_material makes.
        json inlineJson, catalogueJson;
        to_json(inlineJson, material);
        to_json(catalogueJson, find_core_material_by_name(name));
        isCatalogueRecord = inlineJson == catalogueJson;
    }
    verdicts[name] = isCatalogueRecord;
    return isCatalogueRecord;
}

void CoreAdviser::expand_magnetic_dataset_with_stacks(Inputs inputs, std::vector<Core>* cores, std::vector<std::pair<Magnetic, double>>* magnetics) {
    std::map<std::string, bool> catalogueMaterialVerdicts;
    Coil coil = get_dummy_coil(inputs, get_application() != MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    auto includeToroidalCores = settings.get_use_toroidal_cores();

    Magnetic magnetic;

    magnetic.set_coil(std::move(coil));

    // ABT #1785: size the dataset for every stacked variant BEFORE appending any. Grown by
    // push_back, the vector reallocated as it went, and a Magnetic has no move operations, so each
    // reallocation deep-copied the whole dataset (inline core material included) and held both
    // buffers at once: 16 000 -> 60 000 candidates passed through a 32 000 + 65 000 slot peak.
    // The bound is exact in the family test and an upper bound in the envelope test below; the
    // slots the envelope rejects are never touched, so they cost address space, not memory.
    auto isStackable = [](const Core& core) {
        auto family = core.get_shape_family();
        return family == CoreShapeFamily::E || family == CoreShapeFamily::PLANAR_E || family == CoreShapeFamily::T ||
               family == CoreShapeFamily::U || family == CoreShapeFamily::C;
    };
    size_t stackedVariantsBound = 0;
    for (auto& core : *cores) {
        if (!includeToroidalCores && core.get_type() == CoreType::TOROIDAL) {
            continue;
        }
        if (isStackable(core)) {
            stackedVariantsBound += defaults.coreAdviserMaximumNumberStacks - 1;
        }
    }
    magnetics->reserve(magnetics->size() + stackedVariantsBound);

    for (const auto& catalogueCore : *cores){
        if (!includeToroidalCores && catalogueCore.get_type() == CoreType::TOROIDAL) {
            continue;
        }


        if (isStackable(catalogueCore)) {
            // ABT #1984: the stacked variants are built on a copy. *cores is the shared core
            // database; stacking it in place left its cores at the last stack count, named
            // "... 4 stacks", for every later search in the process (the magnetic adviser's
            // second core-adviser pass searched them as single cores).
            Core core = catalogueCore;

            core.process_data();
            if (!core.process_gap()) {
                continue;
            }

            for (size_t i = 1; i < defaults.coreAdviserMaximumNumberStacks; ++i)
            {
                core.get_mutable_functional_description().set_number_stacks(1 + i);
                // process_data() resets processed description to base values, then calls scale_to_stacks internally
                core.process_data();
                core.process_gap(); // CA-OPT-2 FIX: reprocess gap data after stacking (was commented out)
                MagneticManufacturerInfo magneticManufacturerInfo;
                if (i!=0) {
                    std::string name = core.get_name().value_or("unnamed");
                    name = std::regex_replace(std::string(name), std::regex(" [0-9] stacks"), "");
                    core.set_name(name + " " + std::to_string(1 + i) + " stacks" );
                    magneticManufacturerInfo.set_reference(core.get_name().value_or("unnamed"));
                }
                magnetic.set_manufacturer_info(magneticManufacturerInfo);
                // The whole envelope (ABT #1410), after the stack count is set: stacking grows depth.
                if (!MagneticFilterMaximumDimensions::core_fits(core, inputs)) {
                    continue;
                }
                magnetic.set_core(core);
                const auto& material = core.get_functional_description().get_material();
                if (std::holds_alternative<CoreMaterial>(material) &&
                    material_is_catalogue_record(std::get<CoreMaterial>(material), catalogueMaterialVerdicts)) {
                    magnetic.get_mutable_core().get_mutable_functional_description().set_material(std::get<CoreMaterial>(material).get_name());
                }
                (*magnetics).emplace_back(magnetic, 0.0);  // built in place, not copied into a temporary pair first
            }
        }

    }
}

void add_initial_turns_by_inductance(std::vector<std::pair<Magnetic, double>> *magneticsWithScoring, const Inputs& inputs) {
    MagnetizingInductance magnetizingInductance;
    
    // Transformer vs Inductor/Energy-Storing Detection
    // =================================================
    // We need to determine if this application stores energy (needs gap) or transfers it (no gap).
    //
    // ENERGY-STORING (inductor/flyback-like):
    //   - Topology: Flyback, Buck, Boost, Buck-Boost, SEPIC, Cuk, Zeta, etc.
    //   - Energy is stored in the magnetic field each switching cycle
    //   - Core typically needs a gap to store the required energy without saturating
    //   - Turns calculated from inductance requirement and gap
    //
    // TRANSFORMER (forward-like):
    //   - Topology: Forward, PushPull, Half-Bridge, Full-Bridge, DAB, LLC, etc.
    //   - Energy is transferred directly, not stored in the magnetic field
    //   - Magnetizing inductance should be HIGH to minimize magnetizing current (parasitic)
    //   - Core should NOT be gapped (high permeability = high inductance)
    //   - Turns calculated from voltage/frequency to avoid saturation (Faraday's Law)
    //
    // Detection priority:
    // 1. Use topology if specified (most reliable)
    // 2. Fall back to inductance field heuristic (minimum-only = transformer)
    //
    // The role (magnetic_role) decides only which branch sizes the candidate — the gap decision:
    // a transformer is seeded from its volt-seconds and gapped only to a specific Lm; an
    // energy-storing magnetic from its inductance with a saturation-aware re-gap. Both branches
    // size against the magnetizing current, as the saturation filter gates.
    bool isTransformer = is_transformer_role(inputs);
    
    // Pre-compute shared transformer values once (not per-core).
    // maxVoltSeconds is the peak V·s excursion over all OPs' primary
    // voltage waveforms — Faraday-integrated, non-sinusoidal-safe.
    double transformerTemperature = 25.0;
    double maxVoltSeconds = 0.0;
    if (isTransformer) {
        const auto& transformerOperatingPoints = inputs.get_operating_points();
        for (const auto& op : transformerOperatingPoints) {
            transformerTemperature = std::max(transformerTemperature, op.get_conditions().get_ambient_temperature());
            maxVoltSeconds = std::max(maxVoltSeconds,
                Inputs::calculate_max_volt_seconds(Inputs::get_primary_excitation(op)));
        }
    }

    // For suppression applications (CMC/DMC), the impedance requirement is the
    // primary constraint. Convert the most stringent |Z|≥Z_min@f into an
    // equivalent inductance L_eq = Z_min / (2πf) and use that to size turns.
    // Without this, a CMC with L=100µH and Z_req=100Ω@100kHz gets N turns
    // for 100µH (Z≈63Ω) and is then rejected by the impedance filter.
    double suppressionEquivalentInductance = 0.0;
    auto minimumImpedanceOpt = inputs.get_design_requirements().get_minimum_impedance();
    if (minimumImpedanceOpt && !minimumImpedanceOpt->empty()) {
        for (const auto& zSpec : minimumImpedanceOpt.value()) {
            double f = zSpec.get_frequency();
            double z = zSpec.get_impedance().get_magnitude();
            if (f > 0) {
                double l_eq = z / (2.0 * std::numbers::pi * f);
                suppressionEquivalentInductance = std::max(suppressionEquivalentInductance, l_eq);
            }
        }
    }
    auto reqAppOpt = inputs.get_design_requirements().get_application();
    // DesignRequirements.application is a plain JSON string in the new PEAS-backed schema.
    bool isSuppression = reqAppOpt.has_value() && reqAppOpt.value() == "interferenceSuppression";
    // Candidates whose turn/gap sizing throws (e.g. an unreachable high-Lm transformer target whose
    // gap solve leaves a degenerate gap -> GAP_INVALID_DIMENSIONS "Gap Area is not set", abt #53) are
    // INFEASIBLE, not fatal: collect them and erase after the loop so the advise still returns the
    // sizable cores instead of aborting the whole call.
    std::vector<size_t> indexesToEraseForSizing;
    // ABT #2244: a candidate already seeded under the same inputs and settings gets the same turns
    // and gap (or is dropped again) from CandidateMemoScope.
    std::unordered_map<std::string, std::optional<Magnetic>>* memo = nullptr;
    if (auto* candidateMemo = active_candidate_memo()) {
        json inputsJson;
        to_json(inputsJson, inputs);
        memo = &candidateMemo->initialTurns[inputsJson.dump() + "\n" + candidate_memo_settings_key()];
    }
    for (size_t i = 0; i < (*magneticsWithScoring).size(); ++i){
      std::string candidateKey;
      if (memo != nullptr) {
          candidateKey = candidate_memo_key((*magneticsWithScoring)[i].first);
          if (auto found = memo->find(candidateKey); found != memo->end()) {
              if (found->second) {
                  (*magneticsWithScoring)[i].first = found->second.value();
              }
              else {
                  indexesToEraseForSizing.push_back(i);
              }
              continue;
          }
      }
      try {
        // ABT #1875: set when the inductor turns solve refused its answer as saturating; the
        // candidate then lives only if the saturation-aware re-gap clears it (see below).
        std::optional<SaturationException> turnsSolveRefusal;
        bool regapAccepted = false;
        std::string regapOutcome;

        Core core = (*magneticsWithScoring)[i].first.get_core();
        if (!core.get_processed_description()) {
            core.process_data();
            core.process_gap();
        }
        double initialNumberTurns = (*magneticsWithScoring)[i].first.get_coil().get_functional_description()[0].get_number_turns();

        if (initialNumberTurns == 1) {
            if (isTransformer) {
                // Feasibility seed: fewest turns that keep B_peak under the
                // material's safe operating flux. Use the shared single-source
                // ceiling maximum_allowed_magnetic_flux_density() — the smaller
                // of Bsat/margin and the maximumProportion cap — so the seed
                // sizes to exactly the same limit the gapping code targets (they
                // must not diverge). The loss filter refines N upward toward the
                // loss optimum later.
                // Evaluate B_sat at the hot junction corner (ABT #13), consistent
                // with the saturation filter and the gapping sizing.
                double bSatRaw = core.get_magnetic_flux_density_saturation(
                    saturation_derating_temperature(transformerTemperature), false);
                double bMax = maximum_allowed_magnetic_flux_density(bSatRaw);
                double nFromSaturation = magnetizingInductance
                    .calculate_turns_from_volt_seconds_and_max_flux_density(core, maxVoltSeconds, bMax);
                // ABT #121.4: no fabricated turn seed. A non-positive result means the
                // inputs are unusable (zero volt-seconds from missing excitation, or a
                // non-positive allowed flux ceiling) — reject the candidate loudly (the
                // per-candidate sizing catch below drops it) instead of designing a
                // fictitious 5-turn transformer.
                if (nFromSaturation <= 0) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA,
                        "Transformer turn seeding: volt-seconds solver returned no turns (maxVoltSeconds=" +
                        std::to_string(maxVoltSeconds) + ", bMax=" + std::to_string(bMax) +
                        ") for core " + core.get_name().value_or("?"));
                }
                initialNumberTurns = nFromSaturation;

                // The magnetizing inductance needs turns too: the fewest that reach it on the
                // ungapped core (the unbiased reluctance, from an Inputs with the design
                // requirements only). N = max(N_flux, N_inductance); a nominal or maximum Lm is then
                // met by the gap solved below at that N.
                {
                    const auto& lmRequirement = inputs.get_design_requirements().get_magnetizing_inductance();
                    bool hasLm = (lmRequirement.get_minimum() && lmRequirement.get_minimum().value() > 0) ||
                                 (lmRequirement.get_nominal() && lmRequirement.get_nominal().value() > 0) ||
                                 (lmRequirement.get_maximum() && lmRequirement.get_maximum().value() > 0);
                    if (hasLm) {
                        Inputs lmOnlyInputs;
                        lmOnlyInputs.set_design_requirements(inputs.get_design_requirements());
                        double nFromInductance = magnetizingInductance.calculate_number_turns_from_gapping_and_inductance(
                            core, (*magneticsWithScoring)[i].first.get_coil(), &lmOnlyInputs, DimensionalValues::MINIMUM);
                        initialNumberTurns = std::max(initialNumberTurns, nFromInductance);
                    }
                }

                // For resonant transformers with a specific Lm target
                // (e.g. CLLLC, CLLC) we must size BOTH N and the gap so
                // that L_actual(N, gap) == target Lm at the saturation-
                // safe N.
                //
                // Plan:
                //   1. Saturation floor for N (volt-seconds) is already
                //      in `initialNumberTurns` above.
                //   2. From that N, ask MagnetizingInductance for the
                //      gap length that produces the target Lm.
                //   3. Apply the gap to the core and persist N on the
                //      magnetic's coil so add_gapping_standard_cores
                //      (run earlier with the ungapped-transformer path)
                //      and filterMagneticInductance agree.
                //
                // Toroidal cores can't take a discrete gap — leave them
                // ungapped (they'll be rejected by the inductance filter
                // if AL_ungapped is too high for the target Lm, which
                // is the correct behaviour).
                auto lmDim = inputs.get_design_requirements().get_magnetizing_inductance();
                // Lm = 0 means "not specified" (same convention as
                // pre_process_inputs in CoreAdviserPipeline.cpp). Solving the
                // gap for a literal 0 H target makes the needed reluctance
                // infinite: the search grows the gap until it no longer fits
                // any column and every candidate dies with "Gap Area is not
                // set" (Test_FastAdviser_LLC_Lm_Zero).
                bool hasNominalLm = lmDim.get_nominal().has_value() && lmDim.get_nominal().value() > 0;
                bool hasMaxLm = lmDim.get_maximum().has_value() && lmDim.get_maximum().value() > 0;
                if ((hasNominalLm || hasMaxLm) && core.get_shape_family() != CoreShapeFamily::T) {
                    // Build a temporary coil with the saturation-safe N for the
                    // gap calculation. The wire is unimportant; only N matters
                    // for the reluctance-based gap solver.
                    Coil tempCoil = (*magneticsWithScoring)[i].first.get_coil();
                    if (!tempCoil.get_functional_description().empty()) {
                        tempCoil.get_mutable_functional_description()[0]
                                .set_number_turns(static_cast<int64_t>(initialNumberTurns));
                    }

                    // Pass an Inputs with only design requirements (no operating points)
                    // — the gap solver's reluctance model otherwise dives into the
                    // magnetizing-current pipeline and throws on resonant inputs
                    // (CLLLC/CLLC) that have voltage but no per-winding
                    // magnetizing_current waveform yet.
                    Inputs lmInputs;
                    lmInputs.set_design_requirements(inputs.get_design_requirements());

                    try {
                        auto gaps = magnetizingInductance
                            .calculate_gapping_from_number_turns_and_inductance(
                                core, tempCoil, &lmInputs, GappingType::GROUND);
                        if (!gaps.empty()) {
                            Core gappedCore = core;
                            gappedCore.set_gapping(gaps);
                            // process_gap() returns false when the solved gap is
                            // too long to fit the core's column: it then leaves the
                            // gap AREA unset. Committing such a degenerate CoreGap
                            // makes the downstream inductance/saturation filters (or
                            // the reluctance model) throw GAP_INVALID_DIMENSIONS
                            // ("Gap Area is not set"), which tunnels out of the fast
                            // advise (ABT #41). Only adopt the gap when it physically
                            // fits; otherwise leave the core ungapped so the
                            // inductance filter culls this candidate cleanly.
                            if (gappedCore.process_gap()) {
                                core = gappedCore;
                                (*magneticsWithScoring)[i].first.set_core(core);
                            }
                            else {
                                logEntry(std::string("Transformer gap of ")
                                         + std::to_string(gaps[0].get_length())
                                         + " m does not fit core "
                                         + core.get_name().value_or("?")
                                         + " — leaving ungapped (inductance filter will cull)",
                                         "CoreAdviser", 2);
                            }
                        }
                    } catch (const std::exception& e) {
                        // Solver failed (e.g. target Lm unreachable with this
                        // core/material combination). Leave the core ungapped;
                        // the inductance filter downstream rejects it cleanly.
                        logEntry(std::string("Transformer gap solver failed for core ")
                                 + core.get_name().value_or("?") + ": " + e.what()
                                 + " — leaving ungapped",
                                 "CoreAdviser", 2);
                    }
                }
            } else if (isSuppression && suppressionEquivalentInductance > 0.0) {
                // Use impedance-derived inductance for suppression apps
                auto reqCopy = inputs.get_design_requirements();
                DimensionWithTolerance lmSpec;
                lmSpec.set_minimum(suppressionEquivalentInductance);
                reqCopy.set_magnetizing_inductance(lmSpec);
                Inputs tempInputs(inputs);
                tempInputs.set_design_requirements(reqCopy);
                initialNumberTurns = magnetizingInductance.calculate_number_turns_from_gapping_and_inductance(core, (*magneticsWithScoring)[i].first.get_coil(), &tempInputs, DimensionalValues::MINIMUM);
            } else {
                // Inductors / flybacks. Turns for the target inductance come from
                // the single source of truth: the canonical inverse of the
                // inductance model (calculate_number_turns_from_gapping_and_inductance),
                // which is consistent with the downstream inductance filter.
                Inputs inputsCopy(inputs);
                // ABT #1875: the turns solve refuses an answer that saturates at the seeded gap
                // (ABT #1855). The saturation-aware re-gap below owns the final (N, gap) and exists to
                // raise N and re-solve the gap until the design clears saturation, so run it from the
                // refused turn count before refusing. The refusal carries that count; one that names
                // none has nothing to re-gap from and drops the candidate as before.
                try {
                    initialNumberTurns = magnetizingInductance.calculate_number_turns_from_gapping_and_inductance(
                        core, (*magneticsWithScoring)[i].first.get_coil(), &inputsCopy, DimensionalValues::MINIMUM);
                }
                catch (const SaturationException& e) {
                    if (!e.number_turns()) {
                        throw;
                    }
                    turnsSolveRefusal.emplace(e);
                    initialNumberTurns = static_cast<double>(e.number_turns().value());
                }

                // Energy-storing topologies (flyback / buck / boost / …): the
                // inductance-determined N minimises turns, which maximises peak flux
                // density and can leave the design saturating (isat < margin·I_pk).
                // The CoreAdviser — not the CoilAdviser, which only lays out turns and
                // never re-gaps — owns the final (N, gap), so size them here against the
                // GAP-AWARE saturation current (Magnetic::calculate_saturation_current,
                // the very identity the inductance filter's isat gate and the realism
                // gate use). Intervene only when the as-seeded design actually saturates
                // (zero perturbation otherwise); then raise N — re-solving the gap to
                // hold the target L, so at fixed L isat rises ∝ N — until it clears the
                // margin, and persist that exact (N, gap). Powder toroids (shape T) take
                // no discrete gap and keep the seed.
                if (core.get_shape_family() != CoreShapeFamily::T && !inputs.get_operating_points().empty()) {
                    auto operatingPoint = inputsCopy.get_operating_point(0);
                    double peakCurrent = 0;
                    // With several windings the current that saturates the core is the magnetizing
                    // current, never one winding's current. The re-gap holds the target inductance, so
                    // it sizes against the magnetizing current at that inductance: the one the inputs
                    // carry (Inputs::process derives it from the volt-seconds and the required
                    // magnetizing inductance). Without it, the one the model stamps at the seeded turns
                    // and gap. Not the model's at a seed the turns solve refused: there the core is
                    // saturated, its inductance has collapsed and the Faraday current it gives is
                    // several times the one at the target inductance. A single winding keeps reading
                    // its own current below.
                    const bool singleWinding = is_single_winding_design(inputs);
                    if (!singleWinding) {
                        Coil seededCoil = (*magneticsWithScoring)[i].first.get_coil();
                        seededCoil.get_mutable_functional_description()[0].set_number_turns(static_cast<int64_t>(std::llround(initialNumberTurns)));
                        for (const auto& op : inputs.get_operating_points()) {
                            const auto& excitations = op.get_excitations_per_winding();
                            bool carriesMagnetizingCurrent = !excitations.empty() && excitations[0].get_magnetizing_current();
                            double operatingPointPeak = carriesMagnetizingCurrent ? stamped_magnetizing_current_peak(op)
                                                                                  : model_magnetizing_current_peak(core, seededCoil, inputs, op);
                            peakCurrent = std::max(peakCurrent, operatingPointPeak);
                        }
                    }
                    for (auto& op : inputs.get_operating_points()) {
                        if (!singleWinding) {
                            break;  // read from the model above
                        }
                        auto exc = Inputs::get_primary_excitation(op);
                        if (!exc.get_current()) {
                            continue;
                        }
                        // ABT #1883: a current given as peak-to-peak + offset (no 'peak') was read as a
                        // peak of 0, so the re-gap never ran. Without a processed peak the peak is the
                        // largest magnitude of the waveform: the given one, else the one the processed
                        // description (label, peak-to-peak, offset, duty cycle) defines. A current with
                        // none of these throws.
                        const auto current = exc.get_current().value();
                        auto largestMagnitude = [](const Waveform& waveform) {
                            const auto& data = waveform.get_data();
                            return std::max(std::abs(*std::max_element(data.begin(), data.end())), std::abs(*std::min_element(data.begin(), data.end())));
                        };
                        double operatingPointPeak;
                        if (current.get_processed() && current.get_processed()->get_peak()) {
                            operatingPointPeak = std::abs(current.get_processed()->get_peak().value());
                        }
                        else if (current.get_waveform() && !current.get_waveform()->get_data().empty()) {
                            operatingPointPeak = largestMagnitude(current.get_waveform().value());
                        }
                        else if (current.get_processed() && current.get_processed()->get_peak_to_peak()) {
                            operatingPointPeak = largestMagnitude(Inputs::create_waveform(current.get_processed().value(), exc.get_frequency()));
                        }
                        else {
                            throw InvalidInputException(ErrorCode::MISSING_DATA,
                                "Inductor seeding: the primary current has neither a peak, a waveform, nor a peak-to-peak to build one from");
                        }
                        peakCurrent = std::max(peakCurrent, operatingPointPeak);
                    }
                    // Derating (ABT #13): size against the gap-aware saturation
                    // current evaluated at the hot junction corner and with RAW
                    // B_sat (proportion=false), matching the saturation filter's
                    // inductor gate exactly — total derating is (hot temp × margin),
                    // with no 0.7 flux-proportion stacked on top.
                    double temperature = saturation_derating_temperature(operatingPoint.get_conditions().get_ambient_temperature());
                    double requiredIsat = settings.get_core_adviser_saturation_margin() * peakCurrent;

                    std::optional<double> seededIsat;
                    if (peakCurrent > 0 && requiredIsat > 0) {
                        Magnetic seeded = (*magneticsWithScoring)[i].first;
                        seeded.get_mutable_coil().get_mutable_functional_description()[0].set_number_turns(static_cast<int64_t>(std::llround(initialNumberTurns)));
                        try { seededIsat = seeded.calculate_saturation_current(temperature, /*proportion=*/false); }
                        catch (const std::exception& e) {
                            // ABT #121.4: was silent — the saturation-aware re-gap is
                            // skipped for this candidate, so say so.
                            logEntry(std::string("Inductor seeding: saturation current failed for core ") +
                                     core.get_name().value_or("?") + ": " + e.what() +
                                     " — saturation-aware re-gap skipped", "CoreAdviser", 2);
                            seededIsat = std::nullopt;
                            regapOutcome = std::string("the saturation current at the refused turns could not be calculated (") + e.what() + ")";
                        }
                    }
                    else {
                        regapOutcome = "the inputs give no peak current, so the re-gap has no saturation current to size against";
                    }
                    if (seededIsat && seededIsat.value() <= 0) {
                        regapOutcome = "the saturation current at the refused turns is " + std::to_string(seededIsat.value()) + " A";
                    }
                    else if (seededIsat && seededIsat.value() >= requiredIsat) {
                        regapOutcome = "the saturation current at the refused turns, " + std::to_string(seededIsat.value()) +
                                       " A, already meets the required " + std::to_string(requiredIsat) + " A, so the re-gap is not entered";
                    }

                    if (seededIsat && seededIsat.value() > 0 && seededIsat.value() < requiredIsat) {
                        Inputs lmInputs;
                        lmInputs.set_design_requirements(inputs.get_design_requirements());
                        auto regapAndIsat = [&](double n, Core& outCore) -> std::optional<double> {
                            Coil tempCoil = (*magneticsWithScoring)[i].first.get_coil();
                            tempCoil.get_mutable_functional_description()[0].set_number_turns(static_cast<int64_t>(std::llround(n)));
                            outCore = core;
                            try {
                                auto gaps = magnetizingInductance.calculate_gapping_from_number_turns_and_inductance(outCore, tempCoil, &lmInputs, GappingType::GROUND);
                                if (gaps.empty()) return std::nullopt;
                                outCore.set_gapping(gaps);
                                outCore.process_gap();
                            } catch (const std::exception&) { return std::nullopt; }
                            Magnetic tm = (*magneticsWithScoring)[i].first;
                            tm.set_core(outCore);
                            tm.get_mutable_coil().get_mutable_functional_description()[0].set_number_turns(static_cast<int64_t>(std::llround(n)));
                            try { return tm.calculate_saturation_current(temperature, /*proportion=*/false); }
                            catch (const std::exception&) { return std::nullopt; }
                        };

                        double n = initialNumberTurns;
                        double isatAtN = seededIsat.value();
                        Core acceptedCore;
                        bool accepted = false;
                        const size_t maxSatSteps = 30;
                        for (size_t step = 0; step < maxSatSteps; ++step) {
                            double nextN = std::ceil(n * (requiredIsat / isatAtN));
                            if (std::llround(nextN) <= std::llround(n)) nextN = n + 1;
                            n = nextN;
                            Core trialCore;
                            auto isat = regapAndIsat(n, trialCore);
                            if (!isat || isat.value() <= 0) break;
                            accepted = true;
                            acceptedCore = trialCore;
                            isatAtN = isat.value();
                            if (isatAtN >= requiredIsat) break;
                        }
                        if (accepted) {
                            initialNumberTurns = n;
                            core = acceptedCore;
                            (*magneticsWithScoring)[i].first.set_core(core);
                            regapAccepted = true;
                            regapOutcome = "re-gapped to " + std::to_string(std::llround(n)) + " turns, saturation current " +
                                           std::to_string(isatAtN) + " A against the required " + std::to_string(requiredIsat) + " A";
                        }
                        else {
                            regapOutcome = "the re-gap search found no gap for more turns than the refused ones";
                            // ABT #121.4: was silent — the candidate proceeds with the
                            // seeded N and an unmet Isat requirement; the saturation
                            // filter downstream is the remaining gate.
                            logEntry(std::string("Inductor seeding: saturation-aware re-gap search failed for core ") +
                                     core.get_name().value_or("?") +
                                     " (required Isat=" + std::to_string(requiredIsat) +
                                     " A) — proceeding with seeded turns, saturation filter must gate", "CoreAdviser", 2);
                        }
                    }
                }
                else {
                    regapOutcome = "a toroid takes no discrete gap, so there is no re-gap";
                }
            }
        }
        if (inputs.get_design_requirements().get_turns_ratios().size() > 0) {
            NumberTurns numberTurns(initialNumberTurns, inputs.get_design_requirements());
            auto numberTurnsCombination = numberTurns.get_next_number_turns_combination();
            double sizedNumberTurns = initialNumberTurns;
            initialNumberTurns = numberTurnsCombination[0];

            // ABT #1542: the snap to a valid turns-ratio combination raises N after the gap was sized
            // for the unsnapped N, so L grew by (N_snapped / N)^2 and the inductance filter rejected
            // the candidate (546 of 557 on an isolated buck-boost). Where the design has an
            // inductance target and a gappable core, re-solve the gap for the snapped N, ground
            // first and then distributed, and adopt it only when it physically fits the column.
            auto lmDim = inputs.get_design_requirements().get_magnetizing_inductance();
            bool hasLmTarget = (lmDim.get_nominal() && lmDim.get_nominal().value() > 0) ||
                               (lmDim.get_maximum() && lmDim.get_maximum().value() > 0);
            bool sizesInductance = !isTransformer || hasLmTarget;
            if (sizesInductance && !isSuppression && core.get_shape_family() != CoreShapeFamily::T &&
                std::llround(initialNumberTurns) != std::llround(sizedNumberTurns)) {
                Coil snappedCoil = (*magneticsWithScoring)[i].first.get_coil();
                snappedCoil.get_mutable_functional_description()[0].set_number_turns(static_cast<int64_t>(std::llround(initialNumberTurns)));
                Inputs lmInputs;
                lmInputs.set_design_requirements(inputs.get_design_requirements());
                bool regapped = false;
                std::string regapFailure;
                for (auto gappingType : {GappingType::GROUND, GappingType::DISTRIBUTED}) {
                    try {
                        auto gaps = magnetizingInductance.calculate_gapping_from_number_turns_and_inductance(core, snappedCoil, &lmInputs, gappingType);
                        if (gaps.empty()) {
                            regapFailure += std::string(magic_enum::enum_name(gappingType)) + ": no gap; ";
                            continue;
                        }
                        Core regappedCore = core;
                        regappedCore.set_gapping(gaps);
                        if (regappedCore.process_gap()) {
                            core = regappedCore;
                            (*magneticsWithScoring)[i].first.set_core(core);
                            regapped = true;
                            break;
                        }
                        regapFailure += std::string(magic_enum::enum_name(gappingType)) + ": gap does not fit the column; ";
                    }
                    catch (const OpenMagneticsException& e) {
                        regapFailure += std::string(magic_enum::enum_name(gappingType)) + ": " + e.what() + "; ";
                    }
                }
                if (!regapped) {
                    logEntry("Turns-ratio snap " + std::to_string(sizedNumberTurns) + " -> " + std::to_string(initialNumberTurns) +
                             " turns on core " + core.get_name().value_or("?") + " could not be re-gapped (" + regapFailure +
                             "); the inductance filter decides it at the snapped turns", "CoreAdviser", 2);
                }
            }
        }

        // ABT #1875: a candidate the turns solve refused lives only if the re-gap was accepted and the
        // final (N, gap) passes the very check the solve refused on. Otherwise the original refusal is
        // thrown again, with what the re-gap did, and the catch below drops the candidate.
        if (turnsSolveRefusal) {
            const std::string refusedAt = turnsSolveRefusal->message() + "; re-gap before refusing: ";
            if (!regapAccepted) {
                throw SaturationException(refusedAt + regapOutcome, turnsSolveRefusal->number_turns().value());
            }
            Inputs checkInputs(inputs);
            auto [saturates, saturationMessage] = magnetizingInductance.check_sizing_saturation(
                core, (*magneticsWithScoring)[i].first.get_coil(), static_cast<int64_t>(std::llround(initialNumberTurns)), &checkInputs);
            if (saturates) {
                throw SaturationException(refusedAt + regapOutcome + ", and that design still saturates: " + saturationMessage,
                                          turnsSolveRefusal->number_turns().value());
            }
            logEntry("Inductor seeding: core " + core.get_name().value_or("?") + " refused by the turns solve at " +
                     std::to_string(turnsSolveRefusal->number_turns().value()) + " turns is kept: " + regapOutcome,
                     "CoreAdviser", 2);
        }

        (*magneticsWithScoring)[i].first.get_mutable_coil().get_mutable_functional_description()[0].set_number_turns(initialNumberTurns);
        if (memo != nullptr) {
            memo->emplace(std::move(candidateKey), (*magneticsWithScoring)[i].first);
        }
      }
      catch (const OpenMagneticsException&) {
        indexesToEraseForSizing.push_back(i);  // abt #53: drop a candidate whose sizing throws
        if (memo != nullptr) {
            memo->emplace(std::move(candidateKey), std::nullopt);
        }
      }
    }
    for (auto it = indexesToEraseForSizing.rbegin(); it != indexesToEraseForSizing.rend(); ++it) {
        (*magneticsWithScoring).erase((*magneticsWithScoring).begin() + *it);
    }
}

// NOTE (July 2026 health pass): the never-called add_initial_turns_by_impedance was
// removed (impedance-driven turn seeding lives in the CMC pipeline now).

void add_alternative_materials(std::vector<std::pair<Magnetic, double>> *magneticsWithScoring, Inputs inputs,
                               std::map<std::string, std::vector<std::string>>* alternativesCache) {
    CoreMaterialCrossReferencer coreMaterialCrossReferencer(std::map<std::string, std::string>{{"coreLosses", "Steinmetz"}});
    double temperature = inputs.get_maximum_temperature();
    for (size_t i = 0; i < (*magneticsWithScoring).size(); ++i){
        Core core = (*magneticsWithScoring)[i].first.get_core();
        auto coreMaterial = core.resolve_material();

        // ABT #1449: the cross-reference depends only on the reference material, the temperature
        // and the material catalogue, and costs ~0.1 s (it ranks every material in the
        // catalogue). post_process_and_cut annotates dozens of candidates that share a handful
        // of materials, so it passes a cache: the key is the whole material, not its name, so a
        // candidate carrying a modified copy of a catalogue material is looked up afresh.
        std::string cacheKey;
        if (alternativesCache != nullptr) {
            json coreMaterialJson;
            to_json(coreMaterialJson, coreMaterial);
            std::ostringstream key;
            key << std::hexfloat << temperature << "|" << coreMaterialJson.dump();
            cacheKey = key.str();
            auto cached = alternativesCache->find(cacheKey);
            if (cached != alternativesCache->end()) {
                coreMaterial.set_alternatives(cached->second);
                core.set_material(coreMaterial);
                (*magneticsWithScoring)[i].first.set_core(core);
                continue;
            }
        }

        // No catch here (ABT #1456): the cross-referencer handles the cases it can decide (a
        // reference whose losses cannot be computed skips the loss dimension; a candidate whose
        // model does not cover a comparison frequency is culled). Anything else is a bug, and
        // a catch-all here once turned every N87-class candidate's alternatives into an empty
        // list without a trace in the results.
        std::vector<std::string> coreMaterialAlternatives;
        auto alternatives = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, temperature);
        for (auto [alternativeCoreMaterial, scoring] : alternatives) {
            coreMaterialAlternatives.push_back(alternativeCoreMaterial.get_name());
        }
        if (alternativesCache != nullptr) {
            (*alternativesCache)[cacheKey] = coreMaterialAlternatives;
        }
        coreMaterial.set_alternatives(coreMaterialAlternatives);
        core.set_material(coreMaterial);

        (*magneticsWithScoring)[i].first.set_core(core);
    }
}




} // namespace OpenMagnetics
