#pragma once

#include "constructive_models/MasMigration.h"
#include <MAS.hpp>
#include "constructive_models/Core.h"
#include "constructive_models/Coil.h"
#include "constructive_models/Wire.h"
#include "constructive_models/Bobbin.h"
#include "support/HeapOptional.h"

using namespace MAS;

namespace OpenMagnetics {

class Magnetic : public MAS::Magnetic {
    private:
        // core/coil are optional because, as of the MAS chip_beads_datasheet_schema
        // change, a Magnetic may describe a component (e.g. a chip bead specified
        // purely by its datasheet impedance/model) that has no physical core or
        // coil construction. The accessors below throw when the value is absent
        // rather than returning a fabricated default — callers that need a core or
        // coil must gate on has_core()/has_coil() first.
        // Both live on the heap: held in place they made every Magnetic and Mas local or argument 25 kB larger, and the
        // advisers' nested calls overflowed the 1 to 2 MB stack of a Windows program (ABT #3606).
        HeapOptional<Core> core;
        std::optional<std::vector<DistributorInfo>> distributors_info;
        std::optional<MagneticManufacturerInfo> manufacturer_info;
        std::optional<std::vector<double>> _maximumDimensions;
        HeapOptional<Coil> coil;

        // ABT #1533: the coil needs the core it is wound on -- its columns for turns around
        // non-main columns (Coil::set_core_columns) and the core outline for the room of the
        // ABT #1487 outside series links (Coil::set_core_geometry). Those are transient coil state,
        // not part of the MAS coil, so a Magnetic built any other way than magnetic_autocomplete
        // (from JSON, from a MAS document, set_core/set_coil) used to hand the loss and simulation
        // models a coil with no core, and real winding threw there. Whenever this Magnetic holds
        // both, the coil gets this core. A core replaced through get_mutable_core() is not seen
        // here: give it back with set_core (magnetic_autocomplete re-gives it after processing).
        void give_coil_its_core() {
            if (!coil || !core) {
                return;
            }
            if (core->get_processed_description()) {
                coil->set_core_columns(core->get_processed_description()->get_columns());
            }
            coil->set_core_geometry(core_outline_for_coil(core.value()));
        }

        // ABT #1785: the coil reads its core for the outline and the legs only (family, shape
        // dimensions, processed width/depth/columns; Coil.cpp outside_link_room_geometry). Copying
        // the whole Core gave every candidate a second inline material (its permeability and loss
        // tables, ~30 kB) and geometrical description, which the CoreAdviser's 60 000-candidate
        // datasets held once per candidate for nothing. The coil's copy carries the functional
        // description with the material reduced to its NAME, the processed description and the
        // name; nothing the coil reads is dropped.
        static Core core_outline_for_coil(const Core& fullCore) {
            MAS::MagneticCore outline;
            auto functionalDescription = fullCore.get_functional_description();
            const auto& material = functionalDescription.get_material();
            if (std::holds_alternative<MAS::CoreMaterial>(material)) {
                functionalDescription.set_material(std::get<MAS::CoreMaterial>(material).get_name());
            }
            outline.set_functional_description(functionalDescription);
            if (fullCore.get_processed_description()) {
                outline.set_processed_description(fullCore.get_processed_description());
            }
            if (fullCore.get_name()) {
                outline.set_name(fullCore.get_name());
            }
            return Core(outline);
        }
    public:
        Magnetic() = default;
        virtual ~Magnetic() = default;
        // Declared because the virtual destructor suppresses the implicit move: a std::move of a Magnetic copied it.
        Magnetic(const Magnetic&) = default;
        Magnetic(Magnetic&&) = default;
        Magnetic& operator=(const Magnetic&) = default;
        Magnetic& operator=(Magnetic&&) = default;

        bool has_coil() const { return coil.has_value(); }
        bool has_core() const { return core.has_value(); }

        /**
         * Data describing the coil
         */
        const Coil & get_coil() const {
            if (!coil) throw std::runtime_error("Magnetic has no coil (e.g. a chip-bead datasheet entry with no winding construction)");
            return coil.value();
        }
        Coil & get_mutable_coil() {
            if (!coil) throw std::runtime_error("Magnetic has no coil (e.g. a chip-bead datasheet entry with no winding construction)");
            return coil.value();
        }
        void set_coil(const Coil & value) {
            this->coil = value;
            give_coil_its_core();
        }

        /**
         * Data describing the magnetic core.
         */
        const Core & get_core() const {
            if (!core) throw std::runtime_error("Magnetic has no core (e.g. a chip-bead datasheet entry with no core construction)");
            return core.value();
        }
        Core & get_mutable_core() {
            if (!core) throw std::runtime_error("Magnetic has no core (e.g. a chip-bead datasheet entry with no core construction)");
            return core.value();
        }
        void set_core(const Core & value) {
            this->core = value;
            give_coil_its_core();
        }

        // Explicit construction from json. Without it Magnetic(json) has three viable candidates (the declared copy and
        // move constructors and Magnetic(MAS::Magnetic)), each through a different implicit conversion of the json:
        // MSVC reports C2440 "ambiguous call", GCC silently picks the copy/move route, i.e. from_json(json, Magnetic&).
        // This constructor is that same route, spelled out, so every Magnetic(json) builds the same on every compiler.
        Magnetic(const json & j);

        Magnetic(const MAS::Magnetic magnetic) {
            if (magnetic.get_core()) {
                set_core(magnetic.get_core().value());
            }
            if (magnetic.get_coil()) {
                // The coil is built unwound, given this core, and only then wound: wound before
                // it knew its core, a former that does not state its column corner could not
                // follow the core column (Bobbin::get_column_corner_radius) and fell to the
                // catalogue interpolation although the core was right here.
                set_coil(Coil(magnetic.get_coil().value(), false));
                coil->wind_as_described();
            }
            if (magnetic.get_distributors_info()) {
                set_distributors_info(magnetic.get_distributors_info());
            }
            if (magnetic.get_manufacturer_info()) {
                set_manufacturer_info(magnetic.get_manufacturer_info());
            }
            // Shunts belong to the assembled magnetic (MAS-RFC 0015); dropping them here silently
            // turned an integrated-leakage transformer into a plain one (ABT #1176).
            set_shunts(magnetic.get_shunts());
            // ABT #1167: the core's electrical reference decides how the winding-to-core
            // capacitances appear at the terminals (floating C0/12 vs bonded C0/3) and whether
            // the primary->core->secondary common-mode path closes through the core. It is a
            // MAS::Magnetic field, so it survives a copy but NOT this field-by-field converting
            // constructor -- without this line every magnetic loaded from a MAS document reached
            // StrayCapacitance as floating, whatever the document said.
            set_core_electrical_reference(magnetic.get_core_electrical_reference());
        }

        // MagneticManufacturerInfo accessors (shadow MAS::Magnetic's field with the same type).
        const std::optional<MagneticManufacturerInfo>& get_manufacturer_info() const { return manufacturer_info; }
        void set_manufacturer_info(std::optional<MagneticManufacturerInfo> v) { manufacturer_info = v; }

        Bobbin get_bobbin();
        std::vector<Wire> get_wires();
        std::vector<double> get_turns_ratios() const;
        static std::vector<double> get_turns_ratios(MAS::Magnetic magnetic);
        Wire get_wire(size_t windingIndex=0);
        std::string get_reference() const;
        std::vector<double> get_maximum_dimensions();

        // A catalogue part may carry only its datasheet (no core, no coil). These read what the
        // datasheet states, so such a part can still be judged on the quantities it publishes.
        //
        // True when the datasheet's mechanical block gives a body size: a height plus either
        // length and width, or a diameter.
        bool has_datasheet_dimensions() const;
        // The single-winding inductor entry of datasheetInfo.electrical, if there is exactly one.
        // Several inductor entries throw: which configuration applies is not the caller's guess.
        std::optional<MagneticDatasheetElectrical> get_datasheet_inductor_electrical() const;
        // Inductance the datasheet gives at `dcBiasCurrent` (A) and `temperature` (degC), from
        // its measured L(I) points: linear in current along each measured temperature, linear
        // between the two measured temperatures bracketing `temperature`, and the nearest
        // measured temperature outside that range (a datasheet quoting L(I) at 20 degC only is
        // used at every temperature -- that is what the datasheet offers). Below the first
        // measured current the first point holds (the small-signal plateau). Returns nullopt when
        // `dcBiasCurrent` lies beyond the measured curve: the datasheet says nothing there, and
        // it is past the deepest saturation the vendor measured. With no L(I) points at all, the
        // stated inductance is returned. Throws when the datasheet gives neither.
        std::optional<double> calculate_datasheet_inductance(double dcBiasCurrent, double temperature) const;
        // A datasheet-only part whose datasheet states it as a coupled inductor (a coupledInductor
        // electrical entry): two windings on one core. With no model to simulate, it is judged by
        // its AMPERE-TURN current (Inputs::calculate_ampere_turn_current: the windings' currents
        // summed in time, with phase and dot direction) -- saturation against its peak, inductance
        // from L(I) at its DC -- because the windings share the core flux and WE's datasheets state
        // Isat and L(I) per winding. Rated currents stay per winding, as stated. Never true for a
        // part with a core and coil (MKF simulates those) nor for a common-mode choke.
        bool is_datasheet_coupled_inductor() const;
        bool fits(MaximumDimensions maximumDimensions, bool allowRotation);

        // I_sat = B_sat(T)·N·A_e/L. By default B_sat is the PROPORTION-derated
        // (0.7·B_sat_raw) usable value the realism gate expects. Pass
        // proportion=false for the RAW saturation current — the CoreAdviser
        // saturation gate uses raw B_sat so its derating is exactly
        // (hot temperature × margin), with no flux-proportion factor stacked on
        // top of the margin (ABT #13).
        double calculate_saturation_current(double temperature = Defaults().ambientTemperature,
                                            bool proportion = true);

        /**
         * @brief Saturation current evaluated at a specific operating point.
         *
         * Same I_sat = B_sat(T)·N·A_e/L identity as the no-arg overload,
         * but L is the *operating* inductance (with DC-bias rolloff of
         * the core's permeability under the operating point's primary
         * current). For heavily-gapped cores the gap dominates and L
         * barely moves with bias; for low-gap / ungapped cores the
         * operating L can be 30–50 % lower than the μ_init L and the
         * I_sat values differ accordingly. Callers comparing I_sat
         * against I_peak (a realism-gate idiom) should use this overload
         * so both numbers are evaluated at the same operating conditions.
         * requiredTurnsRatios: the design requirements' turns ratios, for a coil with fewer windings
         * than the operating point (the core adviser's one-winding stand-in, ABT #2560); see
         * MagnetizingInductance::set_required_turns_ratios.
         */
        double calculate_saturation_current(OperatingPoint& operatingPoint,
                                            double temperature = Defaults().ambientTemperature,
                                            bool proportion = true,
                                            std::optional<std::vector<double>> requiredTurnsRatios = std::nullopt);

        /**
         * @brief Rated (heat-limited) current: the steady DC current that raises the
         * component temperature by @p temperatureRise degrees above @p ambientTemperature.
         *
         * This is the datasheet "Irms" / rated-current figure. By industry convention
         * (Coilcraft, Würth, TDK, ...) it is a *DC* current and the heating is the
         * winding's ohmic loss I²·R_dc(T) only — core loss is excluded because a pure DC
         * bias produces no flux swing. AC operation must be derated against this number.
         * The standard rise is 40 K for power inductors (smaller, e.g. 15-20 K, for chip
         * inductors); the default here is 40 K.
         *
         * The current is taken to flow in the primary winding (index 0). The per-turn R_dc
         * ohmic loss comes from WindingOhmicLosses and the temperature rise from the full
         * Temperature thermal-network model, so the value stays consistent with the rest of
         * MKF. The copper-temperature dependence of R_dc is resolved by an inner fixed-point;
         * the rated current itself is found by bisection on the rise.
         */
        double calculate_rated_current(double temperatureRise = 40,
                                       double ambientTemperature = Defaults().ambientTemperature);

};

bool operator==(Magnetic lhs, Magnetic rhs);

inline bool operator==(Magnetic lhs, Magnetic rhs) {
    // A magnetic without a core/coil (e.g. a chip-bead datasheet entry) can only
    // be equal to another that is missing the same parts; guard before touching
    // the accessors, which throw when the value is absent.
    if (lhs.has_core() != rhs.has_core() || lhs.has_coil() != rhs.has_coil()) {
        return false;
    }

    bool isEqual = lhs.get_reference() == rhs.get_reference();

    if (lhs.has_core()) {
        isEqual &= lhs.get_mutable_core().get_shape_name() == rhs.get_mutable_core().get_shape_name() &&
                   lhs.get_mutable_core().get_material_name() == rhs.get_mutable_core().get_material_name() &&
                   lhs.get_mutable_core().get_number_stacks() == rhs.get_mutable_core().get_number_stacks();
    }

    if (lhs.has_coil()) {
        isEqual &= lhs.get_coil().get_functional_description().size() == rhs.get_coil().get_functional_description().size();
        if (isEqual) {
            for (size_t i = 0; i < lhs.get_coil().get_functional_description().size(); ++i) {
                auto lhsWinding = lhs.get_coil().get_functional_description()[i];
                auto rhsWinding = rhs.get_coil().get_functional_description()[i];
                auto lhsWire = lhsWinding.resolve_wire();
                auto rhsWire = rhsWinding.resolve_wire();
                isEqual &= lhsWinding.get_number_turns() == rhsWinding.get_number_turns() &&
                           lhsWinding.get_number_parallels() == rhsWinding.get_number_parallels() &&
                           lhsWire.get_type() == rhsWire.get_type();
            }
        }
    }

    return isEqual;
}

void from_json(const json & j, Magnetic & x);
void to_json(json & j, const Magnetic & x);
void from_json(const json& j, std::vector<Magnetic>& v);
void to_json(json& j, const std::vector<Magnetic>& v);
void from_file(std::filesystem::path filepath, Magnetic & x);
void to_file(std::filesystem::path filepath, const Magnetic & x);

inline void from_file(std::filesystem::path filepath, Magnetic & x) {
    std::ifstream f(filepath);
    std::string data((std::istreambuf_iterator<char>(f)),
                     std::istreambuf_iterator<char>());
    auto masJson = json::parse(data);
    OpenMagnetics::compat::migrate_pre_1_0(masJson);
    auto magneticJson = masJson["magnetic"];

    x = OpenMagnetics::Magnetic(magneticJson);
}

inline void from_json(const json & j, Magnetic& x) {
    // migrate_pre_1_0 was previously only wired into from_file() below — a
    // filesystem-path loader nothing in the product calls. Every real entry
    // point (every PyOM/WASM binding) constructs a Magnetic straight from an
    // in-memory json via this from_json, so any pre-1.0 MAS export (old
    // Title-Case/spaced enum strings — "Industrial", "Printed", "Phase-Shifted
    // Full-Bridge Converter", ...) threw the generic quicktype
    // "Input JSON does not conform to schema!" here before ever reaching a
    // physics call. Migrate first, exactly like from_file already does, so a
    // bare-magnetic construction is migrated the same as a full-MAS one
    // (Mas.h / Inputs.h already call this) (ABT #606).
    auto migrated = j;
    OpenMagnetics::compat::migrate_pre_1_0(migrated);

    if (migrated.contains("coil") && !migrated.at("coil").is_null()) {
        x.set_coil(migrated.at("coil").get<Coil>());
    }
    if (migrated.contains("core") && !migrated.at("core").is_null()) {
        x.set_core(migrated.at("core").get<Core>());
    }
    x.set_distributors_info(get_stack_optional<std::vector<DistributorInfo>>(migrated, "distributorsInfo"));
    x.set_manufacturer_info(get_stack_optional<MagneticManufacturerInfo>(migrated, "manufacturerInfo"));
    x.set_rotation(get_stack_optional<std::vector<double>>(migrated, "rotation"));
    x.set_shunts(get_stack_optional<std::vector<MagneticShunt>>(migrated, "shunts"));
}

inline Magnetic::Magnetic(const json & j) {
    from_json(j, *this);
}

inline void to_json(json & j, const Magnetic & x) {
    j = json::object();
    if (x.has_coil()) {
        j["coil"] = x.get_coil();
    }
    if (x.has_core()) {
        j["core"] = x.get_core();
    }
    j["distributorsInfo"] = x.get_distributors_info();
    j["manufacturerInfo"] = x.get_manufacturer_info();
    j["rotation"] = x.get_rotation();
    if (x.get_shunts()) {
        j["shunts"] = x.get_shunts();
    }
}

inline void from_json(const json& j, std::vector<Magnetic>& v) {
    for (auto e : j) {
        // Same migration this file's singular from_json(const json&, Magnetic&)
        // does (ABT #606) — this overload is the untouched twin of that fix and
        // would otherwise reject pre-1.0 MAS enum casing for any caller that
        // deserializes a list of magnetics directly.
        OpenMagnetics::compat::migrate_pre_1_0(e);
        Magnetic x;
        if (e.contains("coil") && !e.at("coil").is_null()) {
            x.set_coil(e.at("coil").get<Coil>());
        }
        if (e.contains("core") && !e.at("core").is_null()) {
            x.set_core(e.at("core").get<Core>());
        }
        x.set_distributors_info(get_stack_optional<std::vector<DistributorInfo>>(e, "distributorsInfo"));
        x.set_manufacturer_info(get_stack_optional<MagneticManufacturerInfo>(e, "manufacturerInfo"));
        x.set_rotation(get_stack_optional<std::vector<double>>(e, "rotation"));
        x.set_shunts(get_stack_optional<std::vector<MagneticShunt>>(e, "shunts"));
        v.push_back(x);
    }
}

inline void to_json(json& j, const std::vector<Magnetic>& v) {
    j = json::array();
    for (auto x : v) {
        json e;
        if (x.has_coil()) {
            e["coil"] = x.get_coil();
        }
        if (x.has_core()) {
            e["core"] = x.get_core();
        }
        e["distributorsInfo"] = x.get_distributors_info();
        e["manufacturerInfo"] = x.get_manufacturer_info();
        e["rotation"] = x.get_rotation();
        if (x.get_shunts()) {
            e["shunts"] = x.get_shunts();
        }
        j.push_back(e);
    }
}
// Whether an outline {width, height, depth} (m) fits the maximum dimensions, in any orientation when
// allowRotation: the test Magnetic::fits applies to a magnetic's own outline, for a caller holding an
// outline it built from parts (e.g. a core and its bobbin before any winding).
bool fits_maximum_dimensions(const std::vector<double>& dimensions, MaximumDimensions maximumDimensions, bool allowRotation);

} // namespace OpenMagnetics
