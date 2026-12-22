#pragma once

#include "json.hpp"
#include "constructive_models/MasMigration.h"

#include <MAS.hpp>
#include "Defaults.h"
#include "Definitions.h"
#include "CorePiece.h"
#include "constructive_models/InsulationMaterial.h"

#include <vector>

using namespace MAS;

using json = nlohmann::json;

namespace OpenMagnetics {

// Where the terminal leads of a CLOSED core leave it, in the construction the
// manufacturers use (Alf, 2026-09-24). A core whose ferrite closes all the way around the winding
// has no free azimuth for a lead, so the lead exit is part of the core's construction:
//   RING_NOTCH  drum + ring SEATED on a square base plate: the wire ends
//               leave through notches at the ring's foot and run over the plate's corner areas
//               to electrodes on the plate.
//   LEAD_FRAME  molded body: the coil ends are welded to a metal
//               lead frame pressed into the base of the body, which carries the current to the
//               terminal pads on the side and bottom faces.
// Every length is metres. Axial coordinates are in the COIL's frame (turn axis y, the winding
// window centred on y = 0), the frame Coil lays its turns and routes in.
struct CoreLeadExitGeometry {
    enum class Kind { RING_NOTCH, LEAD_FRAME };
    struct RingNotch {
        double plateSide;          // M, the square base plate's side
        double plateChamferLeg;    // N, each corner's chamfer leg (0: sharp corners)
        double plateThickness;     // F, the bottom flange the plate is
        double plateTop;           // axial coordinate of the plate's top face = the window floor
        double ringOuterDiameter;  // J
        double ringInnerDiameter;  // K
    };
    struct LeadFrame {
        double bodyWidth;          // A, along x (the frame's side faces are x = +-A/2)
        double bodyDepth;          // C, along z
        double cavityDiameter;     // E
        double cavityFloor;        // axial coordinate of the cavity floor, -D/2
        double basePlateThickness; // (B - D) / 2, the base pressing below the cavity
    };
    Kind kind;
    std::optional<RingNotch> ringNotch;   // set for RING_NOTCH only
    std::optional<LeadFrame> leadFrame;   // set for LEAD_FRAME only
};

// ABT #2904: the slot in a pot core's wall (family P) through which the terminal leads leave the winding window. Its
// two walls are parallel, `width` apart (dimension G), and it crosses the core's wall from `wallInnerRadius` (E / 2) to
// `wallOuterRadius` (A / 2), measured from the column axis. Metres.
// An RS set (Alf, 2026-12-09: "make sure that the RS has the exit window smaller", no pot core's slot for its round half):
// the slab half is open where its flats cut the window, the round half is a closed pot. The opening is then `width`
// across at the flat (the chord of the window's circle E there, or the slab's stated opening G where that is narrower),
// lies C / 2 from the column axis (both radii: the wall has no thickness along the leads there), and is open only
// between the heights `openFrom` and `openTo` on the turn axis, in the winding window's frame: the slab half's part of
// the window. Both empty for a slot that is open over the whole window height (a pot core).
struct CoreLeadSlot {
    double width;
    double wallInnerRadius;
    double wallOuterRadius;
    std::optional<double> openFrom = std::nullopt;
    std::optional<double> openTo = std::nullopt;
};

// Fill factor of a tape-wound core with the source it was taken from (see Core::get_tape_wound_fill_factor).
struct TapeWoundFillFactor {
    double value;
    std::string source;
};

class Core : public MAS::MagneticCore {
  private:
    bool _includeMaterialData = false;

    // Internal cache used by the const overloads of resolve_material() /
    // resolve_shape(). The non-const overloads continue to memoise into
    // get_mutable_functional_description() (preserving the legacy
    // side-effect that many callers rely on, e.g.
    // `std::get<CoreShape>(get_functional_description().get_shape())`).
    // The const overloads populate this cache only — they do not mutate
    // MAS state — which is what lets read-only adviser code accept a
    // `const Core&` and still resolve material/shape names cheaply.
    // Mutators that change the underlying material/shape must invalidate.
    mutable std::optional<CoreMaterial> _cachedResolvedMaterial;
    mutable std::optional<CoreShape>    _cachedResolvedShape;

    // Set at the exact point process_gap()/distribute_and_process_gap() detect a gap that
    // does not fit its column, right before they return false to the adviser-facing bool
    // API (ABT #680: that bool is intentionally load-bearing for CoreAdviser's candidate
    // sweep, which synthesises and discards non-fitting gap lengths as a matter of course —
    // see the comment on the json constructor). process_gap_or_throw() turns this message
    // into a GapException for every OTHER caller, which is asking about one specific core
    // it expects to already be valid, not sweeping a search space.
    std::optional<std::string> _lastGapProcessingFailure;
    bool fail_gap_processing(const std::string& message);

  public:
    Core(json j, bool includeMaterialData = false, bool includeProcessedDescription = true, bool includeGeometricalDescription = true);
    Core(const MagneticCore core);
    Core(const CoreShape shape, std::optional<CoreMaterial> material = std::nullopt);
    Core() = default;
    virtual ~Core() = default;
    // Declared because the virtual destructor suppresses the implicit move: a std::move of a Core copied it.
    Core(const Core&) = default;
    Core(Core&&) = default;
    Core& operator=(const Core&) = default;
    Core& operator=(Core&&) = default;

    std::optional<std::vector<CoreGeometricalDescriptionElement>> create_geometrical_description();
    // ABT #1170: the spacer elements of the geometrical description, already filtered and
    // typed, so no consumer has to re-scan the list for CoreGeometricalDescriptionElementType
    // ::SPACER. Empty when the core has no additive gap. Throws if there is no geometrical
    // description at all — an un-processed core is a caller bug, not an empty spacer list.
    std::vector<CoreGeometricalDescriptionElement> get_spacers();
    std::vector<ColumnElement> find_columns_by_type(ColumnType columnType);
    ColumnElement find_closest_column_by_coordinates(std::vector<double> coordinates);
    int find_closest_column_index_by_coordinates(const std::vector<double>& coordinates) const;
    // The same search over a column list the caller already holds, so a hot path that has read the
    // processed description once does not copy it again per query (ABT #1200). The member form
    // delegates here: one implementation.
    static int find_closest_column_index_by_coordinates(const std::vector<ColumnElement>& columns,
                                                        const std::vector<double>& coordinates);
    int find_exact_column_index_by_coordinates(std::vector<double> coordinates);
    std::vector<CoreGap> find_gaps_by_type(GapType gappingType);
    std::vector<CoreGap> find_gaps_by_column(ColumnElement column);
    void scale_to_stacks(int64_t numberStacks);
    bool is_gapping_misaligned();
    bool is_gap_processed();
    bool process_gap();
    // The reason the last process_gap()/distribute_and_process_gap() returned false
    // (e.g. "gap ... does not fit the winding column ..."), for adviser-side logging
    // when a candidate is rejected as gap-infeasible (ABT #774).
    std::optional<std::string> get_last_gap_processing_failure() const { return _lastGapProcessingFailure; }
    // Same derivation as process_gap(), but for callers that are handed one specific core
    // and expect its gapping to already be physically valid (a reluctance/field calculation,
    // the public calculate_core_gapping() binding, ...) rather than sweeping candidate gap
    // lengths. Throws GapException naming the gap and the column it does not fit, instead of
    // handing back a schema-invalid gap (all derived fields null) for the caller to trip over
    // later with an unrelated-looking error (ABT #680).
    void process_gap_or_throw();
    bool distribute_and_process_gap();
    void set_gap_length(double gapLength);
    void process_data();
    CoreMaterial resolve_material();
    CoreMaterial resolve_material() const;
    // resolve_material() without the copy: the same record, stored the same way, returned by reference to where it is
    // stored (this Core's functional description, or its multi-grade cache). Valid until this Core is changed.
    const CoreMaterial& resolve_material_in_place();
    // The same record resolve_material() returns, WITHOUT storing anything into this Core (no
    // write-back into the functional description, no cache): a material already held is returned by
    // reference; a name or a multi-grade list is resolved into `storage` and that is returned. For
    // read-only code that takes a `const Core&` and must leave the caller's core (and every JSON
    // written from it) exactly as it was.
    const CoreMaterial& resolve_material_unstored(std::optional<CoreMaterial>& storage) const;
    static CoreMaterial resolve_material(CoreMaterialDataOrNameUnion coreMaterial);

    // ABT #576: multi-grade assemblies list their pieces in the order the magnetic circuit
    // crosses them, primary (wound) piece first. resolve_material() above keeps returning that
    // primary, so every existing caller is unaffected; this returns the whole list, and a
    // single-material core yields a one-element vector so callers never branch on the form.
    std::vector<CoreMaterial> resolve_materials();
    static CoreMaterialDataOrNameUnion material_element_to_union(const MaterialElement& materialElement);

    // ABT #1002: the reserved material name "air" marks a region of a moulded assembly as
    // NON-MAGNETIC -- a coil wound on a plastic bobbin with no composite post inside it, which the
    // WE MXGI list of parts writes as COR = "Bobbin". Only meaningful inside a material list:
    // resolve_material() skips it when picking the primary grade, and resolve_materials() refuses
    // it because the drum families have no non-magnetic piece.
    static bool is_non_magnetic_region(const MaterialElement& materialElement);

    // The grade pressed around each region of a moulded body, in the piece's region order (post,
    // cover, base -- see CorePiece::get_region_shape_constants). A two-entry list is
    // [inner, outer], the outer grade filling both cover and base (the MAPI/MAIA Inner/Outer
    // columns); a three-entry list is [post, cover, base] (the MXGI COR/COV/SUB columns); a bare
    // material or a one-entry list is one grade everywhere and yields ONE entry, so callers can
    // gate the per-region models on size() > 1. nullopt marks a non-magnetic region. Throws on
    // a list longer than the body has regions. Families other than molded get one entry per
    // listed piece, exactly as resolve_materials().
    std::vector<std::optional<CoreMaterial>> resolve_region_materials();

    // ABT #2410/#2413: the magnetic-epoxy shell of a semi-shielded drum (drumSemishielded). Its
    // grade is the SECOND entry of functionalDescription.material ([drum ferrite, shell grade], the
    // list two-grade drumRing uses), and that entry must be a core material of type magneticEpoxy.
    // The deprecated form, a coating {type: magneticEpoxy, material: <core material name>}, is still
    // read. When both are present they must name the same material; when neither is, or the core is
    // not a drumSemishielded, this throws. Read-only: nothing is stored into the core.
    CoreMaterial resolve_semishielded_shell_material() const;
    CoreShape resolve_shape();
    CoreShape resolve_shape() const;
    static CoreShape resolve_shape(CoreShapeDataOrNameUnion coreShape);
    std::vector<ColumnElement> get_columns() const;
    // The lead exit of a CLOSED core (see CoreLeadExitGeometry). nullopt for a core
    // whose winding is not enclosed (open drums, rods, E/U/pot cores whose windows open to the
    // side): their leads leave through the free window. RING_NOTCH for a drumRing whose ring is
    // seated on a base plate (letter M); LEAD_FRAME for a molded body. THROWS for a drumRing with
    // no M: the catalogue ring-around-both-flanges construction has no lead exit.
    std::optional<CoreLeadExitGeometry> get_lead_exit_geometry();
    // ABT #2904: the slot in the wall of a POT core (family P) that the terminal leads leave the winding window through
    // (CoreLeadSlot); the slot is open over the whole window height. nullopt for every other family (an open window, a
    // closed core with its own lead exit) and for a P shape that states no slot through its wall (no G, or a subtype
    // other than 1 and 2: subtype 3's G is the width of the holes in its back plate).
    // For an RS set (a slab on a closed pot round): the slab half's opening, open over that half's part of the window
    // only (CoreLeadSlot::openFrom / openTo); it needs the processed winding window.
    std::optional<CoreLeadSlot> get_lead_slot();
    // Why this core has NO lead exit although its winding is enclosed -- the message
    // get_lead_exit_geometry throws (a drumRing with no base plate M). nullopt otherwise.
    std::optional<std::string> get_lead_exit_refusal();
    std::vector<WindingWindowElement> get_winding_windows() const;
    WindingWindowElement get_winding_window(size_t windingWindowIndex = 0) const;
    // Index of the main column: the first CENTRAL column, or the first column if there
    // is no central one (e.g. U/UT cores). This is the column the historical single
    // winding window wraps.
    size_t get_main_column_index() const;
    // Index of the column the turns placed in the given winding window are wound
    // around: the window's `column` edge when present, else the main column (the
    // schema-documented default). Throws if the window index or a stamped column
    // index is out of range.
    size_t get_winding_window_column_index(size_t windingWindowIndex = 0) const;
    double get_depth() const;
    double get_height() const;
    double get_width() const;
    
    double get_mass();

    double get_effective_length() const;
    double get_effective_area() const;
    double get_minimum_area() const;
    double get_effective_volume() const;
    std::string get_reference() const;

    const std::vector<CoreGap>& get_gapping() const { return get_functional_description().get_gapping(); }
    // Coating thickness per surface, in m. An explicit CoreCoating.thickness is a MAS
    // dimensionWithTolerance (sources bound it: ACME's 0.6 mm is a maximum, the LoPs give
    // minima), collapsed with resolve_dimensional_values(preferred). An explicit 0 means a
    // core checked and found bare; a core that declares no coating is bare too (0). A name-only coating (legacy string form) resolves to the
    // datasheet default thickness for that coating type. Throws on a negative thickness.
    // Fit/envelope checks (does the coated ring fit a base?) pass MAXIMUM; the dielectric
    // and winding-geometry paths use the NOMINAL default.
    double get_coating_thickness(DimensionalValues preferredValue = DimensionalValues::NOMINAL) const;
    // The insulation material of the coating. Explicit CoreCoating.material wins; otherwise the datasheet
    // default material for the coating type. Throws if the core has no coating or the type has no material.
    InsulationMaterial get_coating_material() const;
    // Relative permittivity of the coating dielectric: get_coating_material's. Throws when it states none.
    double get_coating_relative_permittivity() const;
    // Whether this core is pressed from ferrite rather than powder/tape. Decides which
    // vendor's coating specification applies; false when no material can be resolved.
    bool is_ferrite_core() const;
    // Datasheet epoxy thickness per surface for this core's material family, in m.
    double get_default_epoxy_coating_thickness() const;
    // For an uncoated toroid, whether the default coating type is parylene (small cores)
    // rather than epoxy (larger cores), selected by the outer diameter.
    bool get_default_toroid_coating_is_parylene() const;
    // Radius of the ring cross-section's edge, in m -- the thing a turn is pulled over on a
    // toroid, which is a DIFFERENT question from get_coating_thickness(). That one is the
    // dielectric path normal to the flat faces; this is the curvature the jacket forms at the
    // corner, over a ferrite edge that was already tumbled or chamfered. Toroids only.
    double get_toroid_edge_radius() const;
    double get_initial_permeability(double temperature = Defaults().ambientTemperature);
    static double get_initial_permeability(const CoreMaterial& coreMaterial, double temperature = Defaults().ambientTemperature);
    double get_effective_permeability(double temperature);
    double get_reluctance(double temperature);
    double get_density();
    static double get_density(const CoreMaterial& coreMaterial);
    // Fill factor (iron cross-section / gross cross-section) of a tape-wound core of this material and shape family,
    // from the material's laminationThickness (ribbon thickness) and the makers' published values (ABT #2234):
    // the maker's value first, VAC's guide tables by ribbon thickness otherwise, and for a nanocrystalline or amorphous
    // material without laminationThickness an estimate from other manufacturers' values, with a warning. Empty when
    // the core is not tape-wound (ferrite, powder, laminated electrical steel stacks). Throws when a tape-wound core
    // cannot be placed in any of those sources.
    static std::optional<double> get_tape_wound_fill_factor(const CoreMaterial& coreMaterial, CoreShapeFamily shapeFamily);
    // The same fill factor together with where it comes from (the maker's datasheet, the VAC table and ribbon
    // thickness, or the estimate and the values it averages), so a UI can show the user the k_f behind the Ae.
    static std::optional<TapeWoundFillFactor> get_tape_wound_fill_factor_with_source(const CoreMaterial& coreMaterial,
                                                                                      CoreShapeFamily shapeFamily);
    double get_resistivity(double temperature);
    static double get_resistivity(CoreMaterial coreMaterial, double temperature);
    double get_curie_temperature();
    static double get_curie_temperature(const CoreMaterial& coreMaterial);
    double get_remanence(double temperature);
    static double get_remanence(const CoreMaterial& coreMaterial, double temperature, bool returnZeroIfMissing = false);
    // (temperature, value) data of a remanence or coercive force: interp() inside the data, linear to zero at the
    // material's Curie temperature past it (ABT #1736). Throws without a Curie temperature past the data.
    static double get_ferromagnetic_property_to_curie(const CoreMaterial& coreMaterial, const std::vector<std::pair<double, double>>& data,
                                                      double temperature, const std::string& propertyName);
    double get_coercive_force(double temperature);
    static double get_coercive_force(const CoreMaterial& coreMaterial, double temperature, bool returnZeroIfMissing = false);
    double get_magnetic_flux_density_saturation(bool proportion = true);
    static double get_magnetic_flux_density_saturation(const CoreMaterial& coreMaterial, bool proportion = true);
    double get_magnetic_flux_density_saturation(double temperature, bool proportion = true);
    static double get_magnetic_flux_density_saturation(const CoreMaterial& coreMaterial, double temperature, bool proportion = true);
    double get_magnetic_field_strength_saturation(double temperature);
    static double get_magnetic_field_strength_saturation(const CoreMaterial& coreMaterial, double temperature);
    CoreShapeFamily get_shape_family() const;
    std::string get_material_family() const;
    std::string get_shape_name() const;
    std::string get_material_name() const;
    MAS::MagneticApplication resolve_material_application();
    static MAS::MagneticApplication resolve_material_application(CoreMaterial& coreMaterial);
    MAS::MagneticApplication guess_material_application();
    static MAS::MagneticApplication guess_material_application(CoreMaterial coreMaterial);
    static MAS::MagneticApplication guess_material_application(std::string coreMaterialName);
    bool check_material_application(MAS::MagneticApplication application);
    static bool check_material_application(const CoreMaterial& coreMaterial, MAS::MagneticApplication application);
    int64_t get_number_stacks() const;
    std::vector<VolumetricCoreLossesMethodType> get_available_core_losses_methods() const;
    static std::vector<VolumetricCoreLossesMethodType> get_available_core_losses_methods(CoreMaterial coreMaterial);
    CoreType get_type() const;
    bool fits(MaximumDimensions maximumDimensions, bool allowRotation=false);
    std::vector<double> get_maximum_dimensions();
    void set_type(CoreType coreType);
    void set_number_stacks(int64_t numberStacks);
    void set_material(CoreMaterial coreMaterial);
    void set_shape(CoreShape coreShape);
    void set_gapping(std::vector<CoreGap> coreGapping);
    void set_material_initial_permeability(double value);

    void set_ground_gapping(double gapLength);
    void set_distributed_gapping(double gapLength, size_t numberGaps);
    void set_spacer_gapping(double gapLength);
    void set_residual_gapping();

    std::vector<CoreGap> create_ground_gapping(double gapLength);
    static std::vector<CoreGap> create_ground_gapping(double gapLength, size_t numberColumns);
    std::vector<CoreGap> create_distributed_gapping(double gapLength, size_t numberGaps);
    static std::vector<CoreGap> create_distributed_gapping(double gapLength, size_t numberGaps, size_t numberColumns);
    std::vector<CoreGap> create_spacer_gapping(double gapLength);
    static std::vector<CoreGap> create_spacer_gapping(double gapLength, size_t numberColumns);
    std::vector<CoreGap> create_residual_gapping();
    static std::vector<CoreGap> create_residual_gapping(size_t numberColumns);

    static Core create_quick_core(std::string coreShapeName, std::string coreMaterialName, std::vector<CoreGap> gapping = {}, int64_t numberStacks = 1);

};


// ABT #267/#407: parsing a Core straight out of json — `json::parse(s).get<std::vector<Core>>()`,
// or any nlohmann conversion — used to resolve, through the base class, to MAS's GENERATED
// from_json(json, MagneticCore&). That path skips the legacy-form migration that the Core(json)
// constructor applies, so the same document produced different objects depending on which entry
// point you happened to use. It bit on a shape whose family was written "planar e", the pre-1.0
// spelling of "planarE": unmigrated, that string matches no enum value, and the generated
// converter leaves the enum default-constructed — which is CoreShapeFamily::BLOCK, because block
// sorts first. A planar E core silently became a "block" core, and the failure surfaced as
// "Unknown shape family: block" from a factory that had never been asked for a block.
//
// Declaring the conversion for OpenMagnetics::Core here makes it win overload resolution over the
// base-class one, so every json -> Core path migrates first. It also rejects a family string that
// survives migration without matching the enum, rather than letting it become value 0.
void from_json(const json& j, Core& x);

// ABT #2372: throws InvalidInputException when `type` is not the type `shape`'s family is built as
// (core_type_for_shape_family). Never corrects it: a contradictory type is a defect in the input.
void check_core_type_follows_shape_family(CoreType type, const CoreShape& shape, const std::optional<std::string>& coreName);

// ABT #1218: the generated MAS serialiser cannot write a schema-valid core. quicktype merges the
// geometricalDescription oneOf(core/piece.json, core/spacer.json) into ONE struct,
// CoreGeometricalDescriptionElement, and its to_json writes every member of the union, an unset
// optional as `null`. Both variant schemas are `additionalProperties: false` and type their
// optional members without `null`, so every element failed its own schema: a spacer on the piece
// keys (machining, material, rotation, shape), a piece on the spacer keys (dimensions,
// insulationMaterial). The same `null`s sink the rest of the core (shape aliases, gap area, ...).
//
// MAS.hpp is generated and is not edited, so the variant-aware step lives here: every json <- Core
// conversion (`json j = core`, a Magnetic's "core", std::vector<Core>) goes through this overload,
// which wins over the base-class one for the same reason from_json above does. It writes what the
// generated serialiser writes, keeps on each geometricalDescription element only the keys of the
// variant its `type` names, and drops every key whose value is unset (`null`) anywhere in the core.
void to_json(json& j, const Core& x);

// One geometricalDescription element, written as the variant its `type` names (core/spacer.json
// for "spacer", core/piece.json otherwise), with its unset keys dropped. For callers that write an
// element on its own (e.g. Core::get_spacers()).
json geometrical_description_element_to_json(const CoreGeometricalDescriptionElement& element);

void from_json(const json& j, std::vector<BhCycleElement>& v);
void to_json(json& j, const std::vector<BhCycleElement>& v);
void from_json(const json& j, std::vector<VolumetricLossesPoint>& v);
void to_json(json& j, const std::vector<VolumetricLossesPoint>& v);
void from_json(const json& j, std::vector<Permeability>& v);
void to_json(json& j, const std::vector<Permeability>& v);
void from_json(const json& j, std::vector<SteinmetzCoreLossesMethodRangeDatum>& v);
void to_json(json& j, const std::vector<SteinmetzCoreLossesMethodRangeDatum>& v);

inline void from_json(const json& j, std::vector<BhCycleElement>& v) {
    for (auto e : j) {
        BhCycleElement x(e);
        v.push_back(x);
    }
}

inline void to_json(json& j, const std::vector<BhCycleElement>& v) {
    j = json::array();
    for (auto x : v) {
        json e;
        to_json(e, x);
        j.push_back(e);
    }
}

inline void from_json(const json& j, std::vector<VolumetricLossesPoint>& v) {
    for (auto e : j) {
        VolumetricLossesPoint x(e);
        v.push_back(x);
    }
}

inline void to_json(json& j, const std::vector<VolumetricLossesPoint>& v) {
    j = json::array();
    for (auto x : v) {
        json e;
        to_json(e, x);
        j.push_back(e);
    }
}

inline void from_json(const json& j, std::vector<SteinmetzCoreLossesMethodRangeDatum>& v) {
    for (auto e : j) {
        SteinmetzCoreLossesMethodRangeDatum x(e);
        v.push_back(x);
    }
}

inline void to_json(json& j, const std::vector<SteinmetzCoreLossesMethodRangeDatum>& v) {
    j = json::array();
    for (auto x : v) {
        json e;
        to_json(e, x);
        j.push_back(e);
    }
}


} // namespace OpenMagnetics
