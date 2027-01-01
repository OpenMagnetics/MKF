#pragma once

#include "constructive_models/InsulationMaterial.h"
#include "constructive_models/MasMigration.h"
#include "processors/Inputs.h"
#include "Defaults.h"
#include "json.hpp"
#include "spline.h"

#include <MAS.hpp>
#include <vector>

using namespace MAS;

using json = nlohmann::json;

namespace OpenMagnetics {
    
// ABT #113: per-thread memo caches, lazily rebuilt per thread from the
// (frozen) wire catalog — lock-free and semantically transparent.
inline thread_local std::map<std::string, tk::spline> wireCoatingThicknessProportionInterps;
inline thread_local std::map<std::string, tk::spline> wireFillingFactorInterps;
inline thread_local std::map<std::string, tk::spline> wirePackingFactorInterps;
inline thread_local std::map<std::string, tk::spline> wireConductingAreaProportionInterps;
inline thread_local std::map<std::string, double> minWireConductingDimensions;
inline thread_local std::map<std::string, double> maxWireConductingDimensions;
inline thread_local std::map<std::string, int64_t> minLitzWireNumberConductors;
inline thread_local std::map<std::string, int64_t> maxLitzWireNumberConductors;

class WireSolidInsulationRequirements {
    public:
    WireSolidInsulationRequirements() = default;
    virtual ~WireSolidInsulationRequirements() = default;

    private:
    std::optional<int64_t> _minimumNumberLayers;
    std::optional<int64_t> _maximumNumberLayers;
    std::optional<int64_t> _minimumGrade;
    std::optional<int64_t> _maximumGrade;
    double minimumBreakdownVoltage = 0;

    public:
    std::optional<int64_t> get_minimum_number_layers() const { return _minimumNumberLayers; }
    void set_minimum_number_layers(std::optional<int64_t> value) { this->_minimumNumberLayers = value; }

    std::optional<int64_t> get_minimum_grade() const { return _minimumGrade; }
    void set_minimum_grade(std::optional<int64_t> value) { this->_minimumGrade = value; }

    std::optional<int64_t> get_maximum_number_layers() const { return _maximumNumberLayers; }
    void set_maximum_number_layers(std::optional<int64_t> value) { this->_maximumNumberLayers = value; }

    std::optional<int64_t> get_maximum_grade() const { return _maximumGrade; }
    void set_maximum_grade(std::optional<int64_t> value) { this->_maximumGrade = value; }

    double get_minimum_breakdown_voltage() const { return minimumBreakdownVoltage; }
    void set_minimum_breakdown_voltage(const double & value) { this->minimumBreakdownVoltage = value; }
};


class WireFieldPoint : public FieldPoint {
    public:
    WireFieldPoint() = default;
    virtual ~WireFieldPoint() = default;

    private:
    double length;
    double area;
    double lossDensity;

    public:
    const double & get_length() const { return length; }
    double & get_mutable_length() { return length; }
    void set_length(const double & length) { this->length = length; }

    const double & get_area() const { return area; }
    double & get_mutable_area() { return area; }
    void set_area(const double & area) { this->area = area; }

    const double & get_loss_density() const { return lossDensity; }
    double & get_mutable_loss_density() { return lossDensity; }
    void set_loss_density(const double & lossDensity) { this->lossDensity = lossDensity; }
};

// The winding-window H field of every harmonic as a PHASOR (MAS excitation convention,
// 2026-09-24). In MAS's ComplexField the "real"/"imaginary" pair is the two SPATIAL components
// (Hx, Hy) of one real field, so a time phase cannot ride in it. The field is therefore split
// into two real vector fields on the same points, in the same order:
//   field_per_frequency            : the component IN PHASE with the gauge winding's current
//                                     (inherited; exactly what every existing reader used)
//   quadrature_field_per_frequency : the component 90 degrees AHEAD of it
// so H(t) = Re[(H_inPhase + j H_quadrature) exp(j w t)] per spatial component, and every
// time-averaged quadratic quantity (proximity loss, stored energy) is the in-phase value plus
// the quadrature value: |H|^2 = Hx_i^2 + Hy_i^2 + Hx_q^2 + Hy_q^2. A single winding, or windings
// in exact antiphase, leave the quadrature field zero (to round-off) and the in-phase field
// bit-identical to the amplitude-only model.
class WindingWindowMagneticStrengthFieldPhasorOutput : public WindingWindowMagneticStrengthFieldOutput {
    public:
    WindingWindowMagneticStrengthFieldPhasorOutput() = default;
    virtual ~WindingWindowMagneticStrengthFieldPhasorOutput() = default;
    WindingWindowMagneticStrengthFieldPhasorOutput(const WindingWindowMagneticStrengthFieldPhasorOutput&) = default;
    WindingWindowMagneticStrengthFieldPhasorOutput& operator=(const WindingWindowMagneticStrengthFieldPhasorOutput&) = default;
    // The MAS base declares a destructor, so it has no move of its own and would copy every harmonic's points (ABT #4403):
    // the fields are handed over by swapping the lists.
    WindingWindowMagneticStrengthFieldPhasorOutput(WindingWindowMagneticStrengthFieldPhasorOutput&& other) noexcept : WindingWindowMagneticStrengthFieldOutput() {
        take(other);
    }
    WindingWindowMagneticStrengthFieldPhasorOutput& operator=(WindingWindowMagneticStrengthFieldPhasorOutput&& other) noexcept {
        if (this != &other) {
            get_mutable_field_per_frequency().clear();
            quadratureFieldPerFrequency.clear();
            take(other);
        }
        return *this;
    }

    private:
    std::vector<ComplexField> quadratureFieldPerFrequency;

    // Exchanges this output's (empty) lists with `other`'s and its method; the origin is copied.
    void take(WindingWindowMagneticStrengthFieldPhasorOutput& other) noexcept {
        get_mutable_field_per_frequency().swap(other.get_mutable_field_per_frequency());
        quadratureFieldPerFrequency.swap(other.quadratureFieldPerFrequency);
        get_mutable_method_used().swap(other.get_mutable_method_used());
        get_mutable_origin() = other.get_origin();
    }

    public:
    const std::vector<ComplexField> & get_quadrature_field_per_frequency() const { return quadratureFieldPerFrequency; }
    std::vector<ComplexField> & get_mutable_quadrature_field_per_frequency() { return quadratureFieldPerFrequency; }
    void set_quadrature_field_per_frequency(const std::vector<ComplexField> & value) { this->quadratureFieldPerFrequency = value; }
};

class WireMagneticStrengthFieldOutput : public WindingWindowMagneticStrengthFieldOutput {
    public:
    WireMagneticStrengthFieldOutput() = default;
    virtual ~WireMagneticStrengthFieldOutput() = default;

    private:
    std::vector<WireFieldPoint> data;

    public:
    const std::vector<WireFieldPoint> & get_data() const { return data; }
    std::vector<WireFieldPoint> & get_mutable_data() { return data; }
    void set_data(const std::vector<WireFieldPoint> & value) { this->data = value; }
};


class Wire : public MAS::Wire {
    private:
        static MAS::Wire migrated(json j) {
            OpenMagnetics::compat::migrate_pre_1_0(j);
            MAS::Wire wire;
            MAS::from_json(j, wire);
            return wire;
        }
    public:
        // A wire read straight from json goes through the legacy-form migration first, like every
        // other json entry point (Core, Coil, Magnetic, Mas, Inputs). Without this constructor the
        // json converted implicitly to MAS::Wire through the generated from_json and skipped it, so
        // an old wire (e.g. a bare-number coating.thickness, ABT #1995) lost its data silently.
        Wire(const json& j) : Wire(migrated(j)) {}
        Wire(MAS::Wire wire) {
            set_type(wire.get_type());
            if (wire.get_coating())
                set_coating(wire.get_coating().value());
            if (wire.get_conducting_diameter())
                set_conducting_diameter(wire.get_conducting_diameter().value());
            if (wire.get_conducting_height())
                set_conducting_height(wire.get_conducting_height().value());
            if (wire.get_conducting_width())
                set_conducting_width(wire.get_conducting_width().value());
            if (wire.get_manufacturer_info())
                set_manufacturer_info(wire.get_manufacturer_info().value());
            if (wire.get_material())
                set_material(wire.get_material().value());
            if (wire.get_name())
                set_name(wire.get_name().value());
            if (wire.get_number_conductors())
                set_number_conductors(wire.get_number_conductors().value());
            if (wire.get_outer_diameter())
                set_outer_diameter(wire.get_outer_diameter().value());
            if (wire.get_outer_height())
                set_outer_height(wire.get_outer_height().value());
            if (wire.get_outer_width())
                set_outer_width(wire.get_outer_width().value());
            if (wire.get_standard())
                set_standard(wire.get_standard().value());
            if (wire.get_standard_name())
                set_standard_name(wire.get_standard_name().value());
            if (wire.get_strand())
                set_strand(wire.get_strand().value());
            if (wire.get_conducting_area())
                set_conducting_area(wire.get_conducting_area().value());
            if (wire.get_edge_radius())
                set_edge_radius(wire.get_edge_radius().value());
        }

        Wire(WireRound wire) {
            set_type(wire.get_type());
            if (wire.get_coating())
                set_coating(wire.get_coating().value());
            set_conducting_diameter(wire.get_conducting_diameter());
            if (wire.get_manufacturer_info())
                set_manufacturer_info(wire.get_manufacturer_info().value());
            if (wire.get_material())
                set_material(wire.get_material().value());
            if (wire.get_name())
                set_name(wire.get_name().value());
            if (wire.get_number_conductors())
                set_number_conductors(wire.get_number_conductors().value());
            if (wire.get_outer_diameter())
                set_outer_diameter(wire.get_outer_diameter().value());
            if (wire.get_standard())
                set_standard(wire.get_standard().value());
            if (wire.get_standard_name())
                set_standard_name(wire.get_standard_name().value());
            if (wire.get_conducting_area())
                set_conducting_area(wire.get_conducting_area().value());
        }

        Wire() = default;
        virtual ~Wire() = default;
        // Declared because the virtual destructor suppresses the implicit move: a std::move of a Wire copied it.
        Wire(const Wire&) = default;
        Wire(Wire&&) = default;
        Wire& operator=(const Wire&) = default;
        Wire& operator=(Wire&&) = default;

        static WireRound convert_from_wire_to_strand(Wire wire);
        static std::optional<InsulationWireCoating> resolve_coating(const Wire& wire);
        std::optional<InsulationWireCoating> resolve_coating();
        // ABT #857: the coating that insulates one CONDUCTOR from another -- the STRAND's
        // enamel for litz (whose own coating is the bundle serving), the wire's own coating
        // otherwise. Every consumer of "what insulates this conductor" must go through this
        // one point so litz cannot answer differently to different callers.
        static std::optional<InsulationWireCoating> resolve_insulating_coating(const Wire& wire);
        static WireRound resolve_strand(const Wire& wire);
        WireRound resolve_strand() const;
        // The material's thermal conductivity at `temperature` (deg C), W/(m K), interpolated
        // linearly between the points MAS tabulates. Throws when the material has no table,
        // when two points share a temperature, or when `temperature` lies outside the table:
        // a conductivity is never extrapolated or defaulted.
        static double get_thermal_conductivity(const WireMaterial& material, double temperature);
        static WireMaterial resolve_material(Wire wire);
        static WireMaterial resolve_material(WireRound wire);
        WireMaterial resolve_material() const;
        static InsulationMaterial resolve_coating_insulation_material(Wire wire);
        static InsulationMaterial resolve_coating_insulation_material(WireRound wire);
        static InsulationMaterial resolve_coating_insulation_material(InsulationWireCoating coating);
        InsulationMaterial resolve_coating_insulation_material();

        // Thought for enamelled round wires
        static double get_filling_factor_round(double conductingDiameter, int grade = 1, WireStandard standard = WireStandard::IEC_60317, bool includeAirInCell = false);
        static double get_outer_diameter_round(double conductingDiameter, int grade = 1, WireStandard standard = WireStandard::IEC_60317);
        // Thought for insulated round wires
        static double get_filling_factor_round(double conductingDiameter, int numberLayers, double thicknessLayers, WireStandard standard = WireStandard::IEC_60317, bool includeAirInCell = false);
        static double get_outer_diameter_round(double conductingDiameter, int numberLayers, double thicknessLayers, WireStandard standard = WireStandard::IEC_60317);
        // Thought for enamelled litz wires with or without serving
        static double get_serving_thickness_from_standard(int numberLayers, double outerDiameter);
        static double get_filling_factor_served_litz(double conductingDiameter, int numberConductors, int grade = 1, int numberLayers= 1, WireStandard standard = WireStandard::IEC_60317, bool includeAirInCell = false);
        static double get_outer_diameter_bare_litz(double conductingDiameter, int numberConductors, int grade = 1, WireStandard standard = WireStandard::IEC_60317);
        static double get_outer_diameter_served_litz(double conductingDiameter, int numberConductors, int grade = 1, int numberLayers= 1, WireStandard standard = WireStandard::IEC_60317);
        // Thought for insulated litz wires
        static double get_filling_factor_insulated_litz(double conductingDiameter, int numberConductors, int numberLayers, double thicknessLayers, int grade = 1, WireStandard standard = WireStandard::IEC_60317, bool includeAirInCell = false);
        static double get_outer_diameter_insulated_litz(double conductingDiameter, int numberConductors, int numberLayers, double thicknessLayers, int grade = 1, WireStandard standard = WireStandard::IEC_60317);
        // Thought for enamelled reactangular wires
        static double get_filling_factor_rectangular(double conductingWidth, double conductingHeight, int grade = 1, WireStandard standard = WireStandard::IEC_60317);
        static double get_conducting_area_rectangular(double conductingWidth, double conductingHeight, WireStandard standard = WireStandard::IEC_60317);
        static double get_outer_width_rectangular(double conductingWidth, int grade = 1, WireStandard standard = WireStandard::IEC_60317);
        static double get_outer_height_rectangular(double conductingHeight, int grade = 1, WireStandard standard = WireStandard::IEC_60317);

        static double calculate_outer_height(Wire wire, OpenMagnetics::DimensionalValues preferredValue = OpenMagnetics::DimensionalValues::NOMINAL);
        double calculate_outer_height(OpenMagnetics::DimensionalValues preferredValue = OpenMagnetics::DimensionalValues::NOMINAL);
        static double calculate_outer_width(Wire wire, OpenMagnetics::DimensionalValues preferredValue = OpenMagnetics::DimensionalValues::NOMINAL);
        double calculate_outer_width(OpenMagnetics::DimensionalValues preferredValue = OpenMagnetics::DimensionalValues::NOMINAL);
        static double calculate_outer_diameter(Wire wire, OpenMagnetics::DimensionalValues preferredValue = OpenMagnetics::DimensionalValues::NOMINAL);
        double calculate_outer_diameter(OpenMagnetics::DimensionalValues preferredValue = OpenMagnetics::DimensionalValues::NOMINAL);

        void set_nominal_value_conducting_diameter(double value) {
            DimensionWithTolerance aux;
            aux.set_nominal(value);
            set_conducting_diameter(aux);
        }

        void set_nominal_value_conducting_height(double value) {
            DimensionWithTolerance aux;
            aux.set_nominal(value);
            set_conducting_height(aux);
        }

        void set_nominal_value_conducting_width(double value) {
            DimensionWithTolerance aux;
            aux.set_nominal(value);
            set_conducting_width(aux);
        }

        void set_nominal_value_outer_diameter(double value) {
            DimensionWithTolerance aux;
            aux.set_nominal(value);
            set_outer_diameter(aux);
        }

        void set_nominal_value_outer_height(double value) {
            DimensionWithTolerance aux;
            aux.set_nominal(value);
            set_outer_height(aux);
        }

        void set_nominal_value_outer_width(double value) {
            DimensionWithTolerance aux;
            aux.set_nominal(value);
            set_outer_width(aux);
        }

        void set_nominal_value_conducting_area(double value) {
            DimensionWithTolerance aux;
            aux.set_nominal(value);
            set_conducting_area(aux);
        }
        void set_bare_coating();

        int get_equivalent_insulation_layers(double voltageToInsulate);

        std::vector<std::vector<double>> calculate_current_density_distribution(SignalDescriptor current, double frequency, double temperature, size_t numberPoints=10);
        double calculate_dc_current_density(OperatingPointExcitation excitation);
        double calculate_dc_current_density(SignalDescriptor current);
        double calculate_effective_current_density(OperatingPointExcitation excitation, double temperature);
        double calculate_effective_current_density(SignalDescriptor current, double temperature);
        double calculate_effective_current_density(double rms, double frequency, double temperature);
        double calculate_effective_conducting_area(double frequency, double temperature);
        // The number of conductors of this wire. A non-litz wire (round, rectangular, foil, planar)
        // is one conductor by definition, so a missing numberConductors (optional in MAS basicWire)
        // means 1; a litz wire without it is incomplete data and throws INVALID_WIRE_DATA.
        int64_t resolve_number_conductors() const;
        double calculate_conducting_area();
        double calculate_outer_area();

        static int calculate_number_parallels_needed(Inputs inputs, Wire& wire, double maximumEffectiveCurrentDensity, size_t windingIndex = 0);
        static int calculate_number_parallels_needed(OperatingPointExcitation excitation, double temperature, Wire& wire, double maximumEffectiveCurrentDensity);
        static int calculate_number_parallels_needed(SignalDescriptor current, double temperature, Wire& wire, double maximumEffectiveCurrentDensity);
        static int calculate_number_parallels_needed(double rms, double effectiveFrequency, double temperature, Wire& wire, double maximumEffectiveCurrentDensity);

        // Key of the per-wire skin/proximity factor caches: every property the factors depend on (type,
        // conductors, conducting and outer dimensions, material), plus the name. A name alone is not enough:
        // a named planar trace is re-cut to many widths, and an unnamed key of outer dimensions alone made a
        // 1 mm round wire and a 1 x 1 mm rectangle the same wire (ABT #1498).
        static std::size_t calculate_loss_factor_cache_key(const Wire& wire);

        double get_maximum_outer_width() const;
        double get_maximum_outer_height() const;
        double get_maximum_outer_dimension();
        double get_maximum_conducting_width() const;
        double get_maximum_conducting_height() const;
        double get_minimum_conducting_dimension();
        double get_minimum_outer_dimension();


        double get_coating_thickness();
        double get_coating_dielectric_strength();
        double get_coating_thermal_conductivity();  // NEW: Thermal conductivity for thermal modeling
        static double get_coating_thickness(Wire wire);
        // ABT #1406/#2688: the film that sits between a round litz bundle's copper and its outer diameter. Served or
        // insulated: its layers (thicknessLayers x numberLayers, from the data; throws when absent). Unserved: the
        // strands' own enamel, (strand outer - strand conducting diameter) / 2 from the strand record. Two touching
        // bundles therefore have twice this between their copper, a real gap a mesher can fill.
        static double get_litz_bundle_film_thickness(const Wire& wire);
        // The radius of a round litz bundle's copper: half the outer diameter the winder spaces it with, less its
        // film. A drawn bundle (MVB++) has this radius. Throws for a non-litz wire or a bundle pressed to a
        // non-round wound footprint.
        static double get_conducting_bundle_radius(const Wire& wire);
        // What stands around the copper on each side: (outer - conducting) / 2, of litz with its strands' bare bundle for the copper
        // (no more than the wire's outer diameter), as MVB++ draws it. Needs no serving data.
        static double get_covering_thickness(const Wire& wire);
        static double get_coating_dielectric_strength(Wire wire);
        static double get_coating_thermal_conductivity(Wire wire);  // NEW: Static version
        // NEW: Overloads that work directly with InsulationWireCoating (for thermal modeling)
        static double get_coating_thickness(const InsulationWireCoating& coating);
        // The film a foil is wound with: one per turn interval, so a foil's layer pitch (its
        // wound width, get_maximum_outer_width) is the foil plus this. A declared coating gives its
        // thickness; otherwise the standard polyester (Constants::foilInterlayerInsulationThickness).
        // The wire's own outerWidth does NOT carry the undeclared film (ABT #1151). See Wire.cpp.
        static double get_foil_interlayer_insulation(const Wire& wire);

        static double get_coating_thermal_conductivity(const InsulationWireCoating& coating);
        std::string encode_coating_label();
        static std::string encode_coating_label(Wire wire);
        static std::optional<InsulationWireCoating> decode_coating_label(std::string label);
        double get_coating_relative_permittivity();
        static double get_coating_relative_permittivity(Wire wire);

        // reservedPerEdge: the depth a connection lead crossing this section reserves at EACH
        // edge of the turn axis. A foil sheet may not span a corridor a lead crosses (ABT #1001).
        void cut_foil_wire_to_section(Section section, double reservedPerEdge = 0.0);
        // The height a foil sheet may take in `section` with `reservedPerEdge` kept clear at each edge
        // for crossing leads; throws when nothing is left.
        double foil_cut_height(const Section& section, double reservedPerEdge = 0.0) const;
        void cut_planar_wire_to_section(Section section);
        double get_relative_cost();
        std::string get_reference();

        static Wire get_equivalent_wire(Wire oldWire, WireType newWireType, double effectiveFrequency=200000, double temperature=Defaults().ambientTemperature);
        static Wire get_wire_for_frequency(double effectiveFrequency, double temperature=Defaults().ambientTemperature, bool exact=false);
        static Wire get_wire_for_conducting_area(double conductingArea, double temperature=Defaults().ambientTemperature, bool exact=false);
        static Wire get_wire_for_dc_resistance_per_meter(double dcResistancePerMeter, double temperature=Defaults().ambientTemperature);
        
        static Wire create_quick_litz_wire(double conductingDiameter, int64_t numberStrands);
        static Wire create_quick_rectangular_wire(double conductingWidth, double conductingHeight);

        // WOUND LITZ (ABT #1531). A litz bundle in a wound layer is no rigid circle of its free-air OD:
        // it flattens into an OVAL (a stadium: a rectangle with semicircular ends) of the bundle's
        // area, its short side k x OD. How far: k >= 0.72, served or bare, the flattening Power
        // Integrations' published litz chokes reach (Alf, 2026-10-27; Elektrisola's free-air figures,
        // -10 % served and -15-20 % bare, are less than built windings show). The winder sets the footprint; the outer width/height getters then
        // return it, so every layout read sees the flattened turn. Conducting dimensions (the
        // strands) are unchanged. Not part of MAS: the turns carry it, as crossSectionalShape oval.
        static double minimum_litz_flattening(const Wire& wire);
        // The oval of the bundle's area whose short side is k x OD: {short side, long side}.
        static std::pair<double, double> flattened_litz_sides(double outerDiameter, double k);
        // The serving round a litz bundle, per side: none when bare, the standard's for its number of
        // layers when served. Throws for any other coating (no source says such a bundle deforms) and
        // for a bundle that does not state what it needs (coating, strand, conductors, standard).
        static double litz_serving_thickness(const Wire& wire);
        // COMPRESSED LITZ (Alf, 2026-11-04: "stadium keep area of litz", then "a round radius quarter of
        // the height"). Compressed in a stored layout, the bundle is a rectangle with rounded corners:
        // height h = k x OD, corner radius h / 4 (compressed_litz_corner_radius), and the round bundle's
        // area, w = (pi OD^2 / 4 + (4 - pi) r^2) / h. {width, height}.
        static double compressed_litz_corner_radius(double height);
        // The round bundle's outer diameter, whatever footprint it was wound at (get_maximum_outer_width
        // returns the footprint once one is set). Throws for a wire that is not litz.
        static double round_litz_outer_diameter(const Wire& wire);
        // Alf, 2026-11-04: "calculate the proportion and the radius for the litz to actually fit in the
        // height and width the rest of the winding leaves for it". The corner radius of the rounded
        // rectangle of `width` x `height` that keeps the round bundle's area: r = sqrt((w h - A) / (4 - pi)).
        // Throws when the rectangle is smaller than the area, or when even its stadium is larger.
        static double compressed_litz_corner_radius(double outerDiameter, double width, double height);
        // The bundle filling a cell `cellWidth` wide at `height`, keeping its area: {width, corner radius}.
        // The cell's own width, unless the stadium of that height (the roundest) is narrower: then the
        // stadium. Throws when the cell cannot hold the area.
        static std::pair<double, double> compressed_litz_filling(double outerDiameter, double cellWidth, double height);
        static std::pair<double, double> compressed_litz_sides(double outerDiameter, double k);
        // Whether the bundle's coated strands fit inside the serving of that rounded rectangle (its corners
        // less the serving) at no more than hexagonal close packing, pi / (2 sqrt 3), the densest packing
        // of equal circles.
        static bool litz_strands_fit_compressed(const Wire& wire, double width, double height);
        void set_wound_footprint(double width, double height);
        std::optional<std::pair<double, double>> get_wound_footprint() const { return _woundFootprint; }

    private:
        std::optional<std::pair<double, double>> _woundFootprint;   // {width, height}, litz only
};

bool operator==(Wire lhs, Wire rhs);

inline bool operator==(Wire lhs, Wire rhs) {
    if (lhs.get_type() != rhs.get_type()) {
        return false;
    }
    if (lhs.get_name() && rhs.get_name()) {
        return lhs.get_name().value() == rhs.get_name().value();
    }
    if (lhs.get_conducting_diameter() && rhs.get_conducting_diameter()) {
        if (resolve_dimensional_values(lhs.get_conducting_diameter().value()) != resolve_dimensional_values(rhs.get_conducting_diameter().value())) {
            return false;
        }
    }
    if (lhs.get_conducting_height() && rhs.get_conducting_height()) {
        if (resolve_dimensional_values(lhs.get_conducting_height().value()) != resolve_dimensional_values(rhs.get_conducting_height().value())) {
            return false;
        }
    }
    if (lhs.get_conducting_width() && rhs.get_conducting_width()) {
        if (resolve_dimensional_values(lhs.get_conducting_width().value()) != resolve_dimensional_values(rhs.get_conducting_width().value())) {
            return false;
        }
    }
    if (lhs.get_outer_diameter() && rhs.get_outer_diameter()) {
        if (resolve_dimensional_values(lhs.get_outer_diameter().value()) != resolve_dimensional_values(rhs.get_outer_diameter().value())) {
            return false;
        }
    }
    if (lhs.get_outer_height() && rhs.get_outer_height()) {
        if (resolve_dimensional_values(lhs.get_outer_height().value()) != resolve_dimensional_values(rhs.get_outer_height().value())) {
            return false;
        }
    }
    if (lhs.get_outer_width() && rhs.get_outer_width()) {
        if (resolve_dimensional_values(lhs.get_outer_width().value()) != resolve_dimensional_values(rhs.get_outer_width().value())) {
            return false;
        }
    }
    if (lhs.get_number_conductors() && rhs.get_number_conductors()) {
        if (lhs.get_number_conductors().value() != rhs.get_number_conductors().value()) {
            return false;
        }
    }
    if (lhs.get_standard() && rhs.get_standard()) {
        if (lhs.get_standard().value() != rhs.get_standard().value()) {
            return false;
        }
    }
    if (lhs.get_standard_name() && rhs.get_standard_name()) {
        if (lhs.get_standard_name().value() != rhs.get_standard_name().value()) {
            return false;
        }
    }

    return true;
}
} // namespace OpenMagnetics