#pragma once
#include "constructive_models/Wire.h"
#include "constructive_models/Core.h"
#include "constructive_models/Bobbin.h"
#include "constructive_models/Mas.h"
#include "constructive_models/Magnetic.h"
#include "constructive_models/InsulationMaterial.h"

#include <MAS.hpp>
#include <atomic>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <cmath>
#include <complex>
#include "spline.h"
#include <exception>

#include "Defaults.h"
#include "Constants.h"
#include "support/Settings.h"
#include "Definitions.h"
#include "Cache.h"
#include "support/Logger.h"

using namespace MAS; // QUAL-001 TODO: qualify types and remove

namespace OpenMagnetics {

inline std::vector<double> linspace(double start, double end, size_t num) {
    std::vector<double> result;
    if (num == 0) return result;
    if (num == 1) {
        result.push_back(start);
        return result;
    }
    double step = (end - start) / (num - 1);
    for (size_t i = 0; i < num; ++i) {
        result.push_back(start + i * step);
    }
    return result;
}

inline const OpenMagnetics::Defaults defaults = OpenMagnetics::Defaults();
inline const OpenMagnetics::Constants constants = OpenMagnetics::Constants();
// ABT #113: Settings::GetInstance() is a thread_local singleton, so this
// convenience alias must be thread_local too — otherwise it would be
// initialized once (on whichever thread first touches it) and every other
// thread reading `settings` would alias THAT thread's instance instead of
// its own. Each thread's `settings` binds to its own Settings.
// Declared here, defined once in Utils.cpp: Apple's linker rejects an inline thread_local
// used from several translation units (duplicate thread-local initialization routine).
extern thread_local OpenMagnetics::Settings& settings;

// ABT #113: the mutable memo caches below (_scorings, _inductanceFluxCache,
// magneticsCache — and the interp memos in ComplexPermeability.h,
// InitialPermeability.h, CoreLosses.h, Wire.h, Bobbin.h) are thread_local:
// each thread builds its own memo lazily and lock-free. They are pure
// derived-data caches keyed by immutable inputs, so per-thread copies are
// semantically transparent (a cold cache recomputes the same values a warm
// one would return). NOTE: they are NOT shared across threads — pre-warming
// a cache on one thread does not benefit another, and anything loaded into
// magneticsCache is only visible to the loading thread.
// Declared here, defined once in Utils.cpp: Apple's linker rejects an inline thread_local
// used from several translation units (duplicate thread-local initialization routine).
extern thread_local std::map<OpenMagnetics::MagneticFilters, std::map<std::string, double>> _scorings;

// Per-adviser-invocation cache for the iterative
// MagnetizingInductance::calculate_inductance_and_magnetic_flux_density
// result. Keyed by (magnetic_ref, operating_point_index). Multiple
// filters (SATURATION, TEMPERATURE, ...) call this routine on the same
// (magnetic, OP) with the same default reluctance model; the call
// iterates to convergence and is expensive. The first caller writes
// (L, B); later callers using the same model can read instead of
// recompute. Cleared by clear_scoring() at the head of each adviser
// invocation, so cross-run pollution can't happen.
//
// Stores the full SignalDescriptor for B (waveform + harmonics +
// processed) because downstream consumers (CoreLosses' Steinmetz,
// IGSE, etc.) need more than just peak — they query peak_to_peak,
// harmonics, and sometimes the waveform itself.
//
// Limitations:
//   * Cache is only valid for the default reluctance model. Filters
//     that use a different model (e.g. MAGNETIZING_INDUCTANCE forces
//     ZHANG) MUST NOT participate.
//   * Cache is only valid as long as the magnetic's coil geometry
//     (specifically number_turns) doesn't change mid-flow. The MKF
//     filter pipeline does not mutate N after add_initial_turns_by_
//     inductance, so this holds.
struct InductanceFluxCacheEntry {
    double inductance;
    MAS::SignalDescriptor magneticFluxDensity;
};
inline thread_local std::map<std::string, std::map<size_t, InductanceFluxCacheEntry>> _inductanceFluxCache;

// THREAD-SAFETY CONTRACT (ABT #113): these process-global catalogs are
// populated with a lazy "if (db.empty()) load_db();" check-then-load pattern
// (see find_*_by_name in Utils.cpp), which is NOT synchronized. They are
// SHARED between threads (deliberately not thread_local — the core catalog
// alone is thousands of objects, and the multithreaded adviser needs one
// read-only copy, not one per worker). The rule that makes this safe:
//
//   1. BEFORE any parallel region, force-load every catalog with
//      load_all_databases() on the orchestrating thread.
//   2. Freeze them with set_databases_frozen(true) for the duration of the
//      parallel region. While frozen, EVERY mutating entry point (load_*,
//      clear_*, load_databases, LibraryContext::Scope) THROWS
//      — a lazy load that would have raced is a loud failure, not a lock.
//   3. Unfreeze after joining the workers.
//
// Single-threaded callers are unaffected (the flag defaults to false and
// lazy loading keeps working exactly as before).
inline std::vector<OpenMagnetics::Core> coreDatabase;
inline std::map<std::string, MAS::CoreMaterial> coreMaterialDatabase;
inline std::map<std::string, MAS::CoreShape> coreShapeDatabase;
inline std::vector<MAS::CoreShapeFamily> coreShapeFamiliesInDatabase;
inline std::map<std::string, OpenMagnetics::Wire> wireDatabase;
inline std::map<std::string, OpenMagnetics::Bobbin> bobbinDatabase;
inline std::map<std::string, OpenMagnetics::InsulationMaterial> insulationMaterialDatabase;
inline std::map<std::string, MAS::WireMaterial> wireMaterialDatabase;
// ABT #1626: bumped whenever the catalogues above are cleared, (re)loaded or swapped by a
// LibraryContext scope. A memo derived from a catalogue keys itself on it: the wire memo of
// get_wires() used to key on the database SIZE, so a swap or reload to a different catalogue of the
// same size returned the old wires.
inline std::atomic<uint64_t> catalogueGeneration{0};
inline void bump_catalogue_generation() { catalogueGeneration.fetch_add(1, std::memory_order_relaxed); }

// The loaded part catalogue. SHARED between threads, under the same contract
// as the catalogues above: load it before the parallel region (or freeze it
// with set_databases_frozen(true)), then read from as many threads as you
// like. It used to be thread_local, which meant every thread that wanted to
// search had to load its own copy — for the 5130-part Midcom catalogue that is
// ~1.9 GB and ~20 s each, so a service could only scale by processes, and a
// request served by the "wrong" threadpool thread saw an empty cache and
// reported "No magnetics found in cache" (ABT #817). Its per-operating-point
// energy memo stays thread_local; see MagneticsCache in Cache.h.
//
// Advising is still a serialised operation: MagneticAdviser mutates the global
// `settings` singleton and clears the shared core databases mid-run, so two
// concurrent advises corrupt each other regardless of this cache. Concurrent
// SIMULATION and catalogue reads are what this makes safe.
inline OpenMagnetics::MagneticsCache magneticsCache;

void add_scoring(std::string name, OpenMagnetics::MagneticFilters filter, double scoring);
void clear_scoring();
std::optional<double> get_scoring(std::string name, OpenMagnetics::MagneticFilters filter);

void cache_inductance_flux(const std::string& magneticRef, size_t operatingPointIndex,
                           double inductance, const MAS::SignalDescriptor& magneticFluxDensity);
std::optional<InductanceFluxCacheEntry> get_cached_inductance_flux(
    const std::string& magneticRef, size_t operatingPointIndex);

// Legacy logging interface - prefer using Logger directly
// Verbosity levels: 0=ERROR, 1=WARNING, 2=INFO, 3+=DEBUG
// `module` is required and must be listed in user_facing_log_module (Logger.h); an empty or unlisted one throws.
void logEntry(std::string entry, std::string module, uint8_t entryVerbosity = 1);
std::string read_log();

// Settings::allowMaterialDataExtrapolation (on by default since Alf, 2026-10-25; always off under an adviser). Every site that uses a core material outside the data
// it carries asks this before throwing: when the flag is off it returns false and logs nothing, and the caller
// throws exactly as before; when it is on it logs a WARNING from module kMaterialDataExtrapolationModule and
// returns true, and the caller evaluates the same model outside its range.
// The warning is `summary`, which names the material, the quantity and the range its data covers and is the same
// for every value asked of that material (so repeats merge into one Engine log row), with `detail` naming the
// value asked this time (LogRecord::detail). Both are written for the person reading the log: no setting names.
// ABT #2410: inside a LogOnceScope (every web call and every top-level MKF call opens one) a notice is logged ONCE per
// summary when the scope closes, however many lookups asked for it, and its detail gives the extremes asked
// ("asked from 1.2 MHz to 6.4 MHz, above that range"); one simulation used to log the same loss-factor notice once per
// harmonic per thermal iteration (x4128). Distinct summaries stay distinct notices. With no scope open each lookup is
// logged, as before.
inline constexpr const char* kMaterialDataExtrapolationModule = "Material data extrapolation";
enum class MaterialDataAskedQuantity { FREQUENCY, TEMPERATURE, MAGNETIC_FLUX_DENSITY_AMPLITUDE };
// The value a lookup asked of a material's data. `where` says where it lies against the data the summary names
// ("below that range", "in a gap"); empty when the summary already says it.
struct MaterialDataAsked {
    MaterialDataAskedQuantity quantity;
    double value;
    std::string where;
};
bool material_data_extrapolation_allowed(const std::string& summary, const MaterialDataAsked& asked);
// The same, gated on Settings::allowCorePastMagnetisationCurve: true (after logging the summary as a WARNING) when a
// core driven past the end of its magnetisation curve may be taken as fully saturated; false when that point must throw.
bool core_past_magnetisation_curve_allowed(const std::string& summary, const MaterialDataAsked& asked);
// ABT #2235: material properties tabulated in temperature (saturation flux density; remanence, coercive
// force and saturation field below their data; resistivity) and the initial permeability tabulated in
// frequency are extrapolated outside their data exactly as they always were, whatever
// Settings::allowMaterialDataExtrapolation says (and under every adviser): these never throw for being outside
// their data. Outside [tableMinimum, tableMaximum] the helpers below only log a WARNING from module
// kMaterialDataExtrapolationModule naming the material, the property, the range its data covers and (as detail)
// the value asked; inside it they log nothing. A table of one temperature covers that temperature only.
// Unphysical results are refused by the callers, not here. Alf, 2026-11-03: warn only, never throw.
// While an adviser runs (a MaterialDataExtrapolationBarrier exists) these records are DEBUG, not WARNING: they are
// about candidates the adviser tried, not the user's design (Alf, 2026-11-03).
void warn_if_material_temperature_outside_data(const std::string& materialName, const std::string& propertyName,
                                               double tableMinimum, double tableMaximum, double temperature);
void warn_if_material_frequency_outside_data(const std::string& materialName, const std::string& propertyName,
                                             double tableMinimum, double tableMaximum, double frequency);

bool check_requirement(DimensionWithTolerance requirement, double value);
Core find_core_by_name(std::string name);
CoreMaterial find_core_material_by_name(std::string name);
CoreShape find_core_shape_by_name(std::string name);
// Non-throwing lookup / existence check (ABT #631). Use these instead of
// find_core_shape_by_name-in-a-try when a miss is an expected outcome of a catalogue
// scan: a try/catch is compiled away wherever exception catching is disabled (the
// Emscripten default), and the throw then escapes the scan instead of skipping a row.
std::optional<CoreShape> try_find_core_shape_by_name(std::string name);
bool core_shape_exists(std::string name);
Wire find_wire_by_name(std::string name);
// coatingType: only wires whose coating is of that type are candidates (ABT #1473: a litz strand is an
// enamelled round wire; an insulated TIW of the same copper diameter has no grade and cannot be a strand).
// Throws WireNotFoundException when no catalogue wire passes the filters.
Wire find_wire_by_dimension(double dimension, std::optional<WireType> wireType=std::nullopt, std::optional<WireStandard> wireStandard=std::nullopt, bool obfuscate=true, std::optional<InsulationWireCoatingType> coatingType=std::nullopt);
Bobbin find_bobbin_by_name(std::string name);
InsulationMaterial find_insulation_material_by_name(std::string name);
WireMaterial find_wire_material_by_name(std::string name);
CoreShape find_core_shape_by_winding_window_perimeter(double desiredPerimeter, std::optional<CoreShapeFamily> family=std::nullopt);
CoreShape find_core_shape_by_area_product(double desiredAreaProduct, std::optional<CoreShapeFamily> family=std::nullopt);
CoreShape find_core_shape_by_winding_window_area(double desiredWindingWindowArea, std::optional<CoreShapeFamily> family=std::nullopt);
CoreShape find_core_shape_by_winding_window_dimensions(double desiredWidthOrRadius, double desiredHeight, std::optional<CoreShapeFamily> family=std::nullopt);
CoreShape find_core_shape_by_effective_parameters(double desiredEffectiveLength, double desiredEffectiveArea, double desiredEffectiveVolume, std::optional<CoreShapeFamily> family=std::nullopt);
std::pair<MAS::CoreShape, double> find_closest_core_shape(std::vector<std::string> coreShapeCandidates, MagneticCoreSearchElement magneticCoreSearchElement);
double get_error_by_winding_window_perimeter(CoreShape shape, double perimeter);
double get_error_by_area_product(CoreShape shape, double areaProduct);
double get_error_by_winding_window_area(CoreShape shape, double windingWindowArea);
double get_error_by_winding_window_dimensions(CoreShape shape, double widthOrRadius, double height);
double get_error_by_effective_parameters(CoreShape shape, double effectiveLength, double effectiveArea, double effectiveVolume);


// ABT #113 parallel-region support (see the THREAD-SAFETY CONTRACT above).
// databases_frozen() is cheap (relaxed atomic read); set_databases_frozen
// toggles the freeze; load_all_databases() force-loads every catalog that is
// still empty so nothing lazy-loads inside the parallel region.
bool databases_frozen();
void set_databases_frozen(bool frozen);
void load_all_databases();

void clear_loaded_cores();
void clear_loaded_core_shapes();
void clear_databases();
void load_cores(std::optional<std::string> fileToLoad=std::nullopt);
// ABT #1328: the embedded catalogue load_cores() reads. Throws when useOnlyCoresInStock is set and
// the stock catalogue is not embedded, instead of falling back to the full one.
std::string select_embedded_cores_catalogue(bool useOnlyCoresInStock, bool stockCatalogueEmbedded);
void load_core_materials(std::optional<std::string> fileToLoad=std::nullopt);
void load_advanced_core_materials(std::string fileToLoad, bool onlyDataFromManufacturer = true);
void load_core_shapes(bool withAliases=true, std::optional<std::string> fileToLoad=std::nullopt);
void load_wires(std::optional<std::string> fileToLoad=std::nullopt);
void load_bobbins();
void load_insulation_materials();
void load_wire_materials();
void load_databases(json data, bool withAliases=true, bool addInternalData=true);

std::vector<std::string> get_core_shape_names(std::string manufacturer);
std::vector<std::string> get_core_material_names(std::optional<std::string> manufacturer=std::nullopt);
// A proprietary core material (its manufacturer is in Defaults::proprietaryCoreMaterialManufacturers) is for hand
// use only; an adviser or cross-referencer may pick it only with Settings::get_use_proprietary_materials() on.
bool is_proprietary_core_material(const CoreMaterial& coreMaterial);
bool core_material_selectable_by_advisers(const CoreMaterial& coreMaterial);
std::vector<std::string> get_core_shape_names(CoreShapeFamily family);
std::vector<std::string> get_core_shape_names();
std::vector<std::string> get_shape_family_dimensions(CoreShapeFamily family, std::optional<std::string> familySubtype=std::nullopt);
std::vector<std::string> get_shape_family_subtypes(CoreShapeFamily family);
std::vector<CoreShapeFamily> get_core_shape_families();
std::vector<std::string> get_core_material_families(std::optional<MaterialType> materialType = std::nullopt);
std::vector<std::string> get_wire_names();
std::vector<std::string> get_bobbin_names();
std::vector<std::string> get_insulation_material_names();
std::vector<std::string> get_wire_material_names();

std::vector<CoreMaterial> get_materials(std::optional<std::string> manufacturer=std::nullopt);
std::vector<CoreShape> get_shapes(bool includeToroidal = true);
std::vector<Wire> get_wires(std::optional<WireType> wireType=std::nullopt, std::optional<WireStandard> wireStandard=std::nullopt);
std::vector<Bobbin> get_bobbins();
/**
 * @brief Catalogue toroid bases (family t bobbins with a `base`, MAS-RFC 0014 part B) that hold this
 *        toroidal core (ABT #1173, WP4).
 *
 * The ring a base holds is the COATED ring: outer diameter A + 2 t and height C x stacks + 2 t, with
 * t = Core::get_coating_thickness(). A base is returned when
 *   - its mounting equals `mounting` (when given),
 *   - the ring's outer diameter is within `maximumCoreOuterDiameter`, or, for a horizontal base that
 *     states no such limit, within the minimum of `pocketInnerDiameter`; a base stating neither says
 *     nothing about which ring fits and is NOT returned,
 *   - the ring's height is within `maximumCoreHeight` when stated, and, on a vertical base, within the
 *     minimum `boatWidth` when stated.
 * @throws InvalidInputException when the core is not toroidal or its shape lacks A or C.
 */
std::vector<Bobbin> find_toroid_bases_for_core(Core core, std::optional<OrientationEnum> mounting = std::nullopt);
// Same filter over the given candidates instead of the catalogue (records that are not toroid bases are skipped).
std::vector<Bobbin> find_toroid_bases_for_core(Core core, const std::vector<Bobbin>& candidates, std::optional<OrientationEnum> mounting = std::nullopt);
std::vector<InsulationMaterial> get_insulation_materials();
std::vector<WireMaterial> get_wire_materials();


bool is_size_power_of_2(const std::vector<double>& data);
size_t round_up_size_to_power_of_2(const std::vector<double>& data);
size_t round_up_size_to_power_of_2(size_t size);

std::vector<size_t> get_main_harmonic_indexes(OperatingPointExcitation excitation, double windingLossesHarmonicAmplitudeThreshold, std::string signal="current", std::optional<size_t> mainHarmonicIndex=std::nullopt);
std::vector<size_t> get_main_harmonic_indexes(OperatingPoint operatingPoint, double windingLossesHarmonicAmplitudeThreshold, std::string signal="current", std::optional<size_t> mainHarmonicIndex=std::nullopt);
std::vector<size_t> get_main_harmonic_indexes(Harmonics harmonics, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex=std::nullopt);
// ABT #3279: harmonics are matched across windings, and between the steps of a winding-loss calculation, BY FREQUENCY,
// never by their position in a list (windings list different harmonics). Two frequencies are the same harmonic when they
// agree to this relative tolerance (rounding noise of k x f).
constexpr double harmonicFrequencyMatchRelativeTolerance = 1e-9;
bool is_same_harmonic_frequency(double frequency, double otherFrequency);
// The position of `frequency` in the list, or nullopt when the signal has no harmonic there (it carries none of it).
std::optional<size_t> find_harmonic_index(const Harmonics& harmonics, double frequency);
// ABT #3279: THE harmonic frequencies (> 0, ascending) a winding-loss calculation evaluates. Each winding's harmonics are
// weighted by the AC loss they cause, w_h = I_h^2 x F_R(f_h), with F_R Dowell's M' + (m^2 - 1) / 3 D' for that winding's
// conductor (MKF's Dowell skin and proximity models; m its conduction layers, times sqrt(strands) for litz), and kept in
// descending weight until the dropped ones weigh at most `tolerance` x the winding's total. The union over the windings is
// the selection. Every step of one calculation takes its harmonics from here: the parallel-current split and its bands,
// the field step's inducing and induced meshes, the skin model's pruning and so the proximity model.
std::vector<double> get_winding_loss_harmonic_frequencies(const Coil& coil, const OperatingPoint& operatingPoint, double tolerance);
// The weight factor F_R(f) above, and its m (exposed for the tests).
double calculate_winding_loss_harmonic_weight_factor(const Wire& wire, double effectiveNumberLayers, double frequency);
double calculate_winding_loss_harmonic_effective_number_layers(const Coil& coil, size_t windingIndex, const Wire& wire);
std::vector<size_t> get_operating_point_harmonic_indexes(OperatingPoint operatingPoint, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex=std::nullopt);
std::vector<size_t> get_excitation_harmonic_indexes(OperatingPointExcitation excitation, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex=std::nullopt);

double roundFloat(double value, int64_t decimals = 9);
double ceilFloat(double value, size_t decimals);
double floorFloat(double value, size_t decimals);

CoreShape flatten_dimensions(CoreShape shape);
std::map<std::string, double> flatten_dimensions(std::map<std::string, Dimension> dimensions);
// Round-post E-type cores (ETD, ER, planar ER, EQ, EER; CorePieceEtd): the outer legs' inner face is
// the bore of diameter E, cut flat at |x| = this aperture -- G / 2 when the shape states a positive G,
// else where the bore meets the core's depth faces, E / 2 cos(asin(C / E)). Throws when E or C is missing.
double round_post_lateral_leg_aperture(const std::map<std::string, double>& dimensions);

double try_get_duty_cycle(Waveform waveform, double frequency);
std::complex<double> modified_bessel_first_kind(double order, std::complex<double> x);
// I1(z)/I0(z) with an asymptotic branch for |z| >= 20, where the series above
// silently diverges (negative skin factors). Use this for skin/proximity ratios.
std::complex<double> modified_bessel_ratio_I1_I0(std::complex<double> z);
std::complex<double> modified_bessel_second_kind(double order, std::complex<double> x);
std::complex<double> bessel_first_kind(double order, std::complex<double> z);
std::complex<double> bessel_second_kind(double order, std::complex<double> z);

// Fast real-valued Bessel functions with asymptotic approximations for large arguments
double bessel_j0_fast(double x);
double bessel_j1_fast(double x);
double bessel_y0_fast(double x);
double bessel_y1_fast(double x);

double kelvin_function_real(double order, double x);
double kelvin_function_imaginary(double order, double x);
double derivative_kelvin_function_real(double order, double x);
double derivative_kelvin_function_imaginary(double order, double x);
double comp_ellint_1(double x);
double comp_ellint_2(double x);

std::string to_title_case(std::string text);

double wound_distance_to_angle(double distance, double radius);
double angle_to_wound_distance(double angle, double radius);


bool check_collisions(std::map<std::string, std::vector<double>> dimensionsByName, std::map<std::string, std::vector<double>> coordinatesByName, bool roundTurn = false);
std::vector<IsolationSide> get_ordered_isolation_sides();
IsolationSide get_isolation_side_from_index(size_t index);
std::string get_isolation_side_name_from_index(size_t index);

std::vector<std::string> split(std::string s, std::string delimiter);
std::vector<double> linear_spaced_array(double a, double b, size_t N);
std::vector<double> logarithmic_spaced_array(double a, double b, size_t N);

double decibels_to_amplitude(double decibels);
double amplitude_to_decibels(double amplitude);

std::string fix_filename(std::string filename);
// ABT #1623: free text (a part reference) written into a generated netlist or script. A line
// break in it ends a SPICE/PLECS comment and turns the rest into netlist or script that runs on
// open; a quote or backslash ends a PLECS quoted string. These throw, naming `where`, instead of
// silently rewriting the user's reference.
std::string require_single_line_text(const std::string& text, const std::string& where);
std::string require_plecs_quoted_text(const std::string& text, const std::string& where);
// & < > " ' escaped for XML text and attribute values.
std::string escape_xml(const std::string& text);
Inputs inputs_autocomplete(Inputs inputs, std::optional<Magnetic> magnetic = std::nullopt, json configuration = {});
// Whether the magnetic's coil must be (re-)wound before its turns can be trusted: it has no
// turns yet, or real winding geometry is on (a stored layout never reserved the lead
// corridors, and the blocking state is not serialized). Planar coils are never re-wound for
// real winding. The single gate magnetic_autocomplete and every in-process re-winder share.
bool magnetic_coil_needs_winding(Magnetic& magnetic);
// (Re-)wind the magnetic's coil honouring what the design already says about it: the
// interleaving pattern carried by its stored sectionsDescription (ABT #610), the
// configuration's interleavingLevel / layersOrientation / turnsAlignment / interleavingPattern,
// and the design's inputs (ABT #620). Returns wind()'s result: false means the winding does
// not fit (Coil::get_last_fit_failure() names why when it can). Callers that paint or export
// the result must not ignore a false.
bool wind_magnetic_coil_as_described(Magnetic& magnetic, json configuration = {}, std::optional<Inputs> inputs = std::nullopt);
// ABT #1699: rebuilds a wound magnetic the way a stored design is rebuilt with real winding
// geometry (its JSON without layersDescription, Coil(json, false), then
// wind_magnetic_coil_as_described with coil_use_real_winding_geometry on) and returns why the
// real winder refuses it, or nullopt when it winds: turns present, connection blocking applied,
// every turn inside its window. The verdict is the real winder's own; a COIL_WINDING_ERROR it
// throws is its refusal and is returned as the reason, any other exception propagates.
std::optional<std::string> real_winding_refusal(const Magnetic& woundMagnetic, std::optional<Inputs> inputs = std::nullopt);
// inputs, when provided, carries the design's declared insulation/environmental
// requirements into the coil BEFORE it winds (ABT #620): without it, wind() has no
// way to know an insulation standard applies and falls back to
// calculate_mechanical_insulation() — a bare single mechanical layer, zero margin —
// even for a design that declares reinforced insulation. Every caller that has an
// Inputs available (mas_autocomplete, any consumer re-winding a functionalDescription-
// only file for painter/3D/simulation) should pass it through.
Magnetic magnetic_autocomplete(Magnetic magnetic, json configuration = {}, std::optional<Inputs> inputs = std::nullopt);
Mas mas_autocomplete(Mas mas, bool simulate = true, json configuration = {});

std::map<std::string, double> normalize_scoring(std::map<std::string, double> scoring, double weight, std::map<std::string, bool> filterConfiguration);
std::map<std::string, double> normalize_scoring(std::map<std::string, double> scoring, double weight, bool invert, bool log);
std::vector<double> normalize_scoring(std::vector<double> scoring, double weight, std::map<std::string, bool> filterConfiguration);
std::vector<double> normalize_scoring(std::vector<double> scoring, double weight, bool invert, bool log);
std::map<std::string, double> normalize_scoring(std::map<std::string, double> scoring, OpenMagnetics::MagneticFilterOperation filterConfiguration);
std::vector<double> normalize_scoring(std::vector<double> scoring, OpenMagnetics::MagneticFilterOperation filterConfiguration);
void normalize_scoring(std::vector<std::pair<Mas, double>>* masesWithScoring, std::vector<double> scoring, double weight, std::map<std::string, bool> filterConfiguration);
void normalize_scoring(std::vector<std::pair<Mas, double>>* masesWithScoring, std::vector<double> scoring, MagneticFilterOperation filterConfiguration);

std::string generate_random_string(size_t length = 8);

size_t find_closest_index(std::vector<double> vector, double value);
double get_closest(double val1, double val2, double value);

template <typename Type>
std::string to_string(const Type & model) {
    json modelJson;
    to_json(modelJson, model);
    return modelJson;
}

std::vector<std::string> try_extract_core_shape_names(std::string coreShapeText);
std::optional<MAS::CoreShape> try_extract_core_shape(std::string coreShapeText);
std::vector<std::string> try_extract_core_material_names(std::string coreMaterialText);
std::optional<MAS::CoreMaterial> try_extract_core_material(std::string coreMaterialText);
std::vector<MAS::CoreGap> extract_core_gapping(OpenMagnetics::Core ungappedCore, int64_t numberTurns, double inductance);

Inputs get_defaults_inputs(OpenMagnetics::Magnetic magnetic);


// A turn of the coil named as the web shows the coil, for messages a person reads: "turn 3 of winding
// 'Primary'", or "turn 3 of parallel 2 of winding 'Primary'" when the winding has parallels (both counted
// from 1, in the order of turnsDescription). Throws when the coil has no such turn.
std::string describe_turn_for_people(const Coil& coil, size_t turnIndex);
std::string describe_turn_for_people(const Coil& coil, const std::string& turnName);
// A lead as people read it, from the name the real-winding judgements give it ("entrance lead of '<turn>'"
// or "exit lead of '<turn>'"): "entrance lead of turn 1 of winding 'Primary'", no article. Any other name throws.
std::string describe_lead_for_people(const Coil& coil, const std::string& leadName);
// An operating point named as the web shows it, for error messages a person reads: "operating point 'Full load'"
// when it has a name, otherwise "operating point 2" (counted from 1). Not for findings: their "At operating point
// N ('name'): " prefix is a contract with the web (ResultsAnalyzer::describe_operating_point).
std::string describe_operating_point_for_people(const OperatingPoint& operatingPoint, size_t operatingPointIndex);
// A winding named as the web shows it, for messages a person reads: "winding 'Primary'", or "winding 2"
// (counted from 1) when it has no name.
std::string describe_winding_for_people(const std::string& windingName, size_t windingIndex);

} // namespace OpenMagnetics

