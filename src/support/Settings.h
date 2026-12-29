#pragma once
#include "MAS.hpp"
#include "Definitions.h"
#include "Models.h"



// ============================================================================
// IEC Standard Selection for Effective Parameter Calculation
// ============================================================================
enum class EffectiveParameterStandard {
    IEC_60205,   // Default -- integral / shape-constant method (c1/c2)
    IEC_63182    // Simplified geometric method (powder-core convention)
};

// The flux density the core losses are priced from (CoreLosses::calculate_core_losses, and so simulate, its thermal
// loop and the advisers' loss filters).
enum class CoreLossesFluxDensityDistribution {
    EFFECTIVE_PARAMETERS,  // Default -- one B(t) over the core's effective area, priced over its effective volume
    DISTRIBUTED            // The core's flux density map (CoreMagneticFluxDensity): every cell's own B(t) over its own volume
};

// How a turn on a round column is lifted over the returns laid across its connection face (ABT #4076).
enum class RideShape {
    LOCAL_BUMP,  // Default -- the wire is pulled taut over the returns and lies on its layer everywhere else (RideOutline)
    HALF_TURN    // the whole half turn on the connection face is moved out by the ride
};

enum class GappingOptimizationStrategy {
    SIMPLE,         // Pick gap closest to min that avoids saturation
    GOLDEN_SECTION  // Optimize for minimum core losses using golden-section search
};


using namespace MAS;

namespace OpenMagnetics {

class Settings
{
    private:
        Settings();

        bool _useToroidalCores = true;
        bool _useConcentricCores = true;

        bool _inputsTrimHarmonics = true;
        size_t _inputsNumberPointsSampledWaveforms;
        size_t _inputsMaximumNumberPointsSampledImportedWaveforms;

        bool _magnetizingInductanceIncludeAirInductance = false;

        bool _coilAllowMarginTape = true;
        bool _coilAllowInsulatedWire = true;
        bool _coilFillSectionsWithMarginTape = false;
        bool _coilWindEvenIfNotFit = false;
        bool _coilDelimitAndCompact = true;
        bool _coilTryRewind = true;
        bool _coilIncludeAdditionalCoordinates = true;
        bool _coilEqualizeMargins = true;
        bool _coilOnlyOneTurnPerLayerInContiguousRectangular = false;
        // When false (default) turns/layers use their ideal positions and connection wires are
        // ignored. When true, the winder accounts for the space reserved by connection/lead wires
        // (affecting filling factors) and their length is included in the winding losses.
        bool _coilUseRealWindingGeometry = false;
        RideShape _coilRideShape = RideShape::LOCAL_BUMP;
        // ABT #1531: a wind that does not fit may flatten its litz turns into ovals (Wire::set_wound_footprint).
        bool _coilLitzDeformation = false;
        // ABT #685 (Alf, 2026-08-16): COATING SQUISH. When true, the sections/layers fit check
        // tolerates a filling factor up to 1 + 1e-3: the helical stacking pitch (turns tangent
        // in 3D, ABT #780) is a second-order correction ((K*od/L)^2/2, always well under 0.1%),
        // so a layer that was EXACTLY full under flat-stack arithmetic now overflows by a few
        // tens of um — physically absorbed by the wire coating squishing, which every real
        // winder relies on. Default OFF: fit stays exact unless the caller opts in.
        bool _coilAllowCoatingSquish = false;
        // ABT #685 (Alf, 2026-08-16): HORIZONTAL OVERFLOW. When true, the fit check ignores
        // overflow on the LAYER axis (x for overlapping windings): the winding may bulge
        // radially past the window edge (real windings do, past the bobbin flange), while the
        // turn axis (y) stays strict. Lets over-full example designs wind with real-winding
        // blocking applied instead of silently skipping it. Default OFF.
        bool _coilAllowHorizontalOverflow = false;
        // ABT #1220: when magnetic_autocomplete builds a quick bobbin from the core, also give it
        // a synthesised two-row THT pinout (Bobbin::synthesise_quick_bobbin_pinout) mounted in
        // _coilQuickBobbinPinsOrientation, so Coil::assign_pins has pins to assign. Default OFF:
        // quick bobbins stay pinless. A core family with no catalogue evidence throws when ON.
        bool _coilQuickBobbinGeneratePins = false;
        // ABT #1237 (Alf, 2026-09-13): connecting winding leads to the bobbin's pins. When false
        // (default) magnetic_autocomplete assigns no pins, so connections[] get no pinName/end from
        // it and every terminal lead ends at the window border (its pre-WP3 length). When true it runs
        // Coil::assign_pins and writes each winding end's pin into connections[] (pinName/end).
        // An explicit Coil::assign_pins call, or pins the design names itself, work regardless.
        // ABT #2268 (Alf, 2026-11-04): the 3D runs of the leads to their pins are parked; with this
        // on or off every terminal lead ends at the window border.
        bool _coilConnectLeadsToPins = false;
        OrientationEnum _coilQuickBobbinPinsOrientation = OrientationEnum::VERTICAL;  // Keep in sync with reset()
        // ABT #1248 (Alf, 2026-09-13): how a wound TOROID is mounted in the 3D assembly frame
        // (MVB++ reads it where the toroid geometry is built). VERTICAL (default, what most
        // toroidal inductors and 2-winding CMCs look like, e.g. WE-CMB/WE-TI): the ring stands on
        // its rim, hole axis horizontal (Z), ring plane XY with Y up; it is turned about the hole
        // axis so every winding's start and finish sit at the bottom, and each terminal lead leaves
        // its crossing straight down (-Y) to one common XZ plane below the ring. HORIZONTAL: the
        // ring lies flat, hole axis along Y; each lead runs out past the rim and drops -Y to the
        // same kind of common XZ plane. Both mountings put every toroid terminal cap in an XZ plane
        // with normal -Y. A toroid base record's own base.mounting overrides this setting.
        // The MKF-side terminal-lead route/length (ABT #1217) must follow this geometry.
        OrientationEnum _toroidMounting = OrientationEnum::VERTICAL;  // Keep in sync with reset()
        size_t _coilMaximumLayersPlanar = 32;  // Keep in sync with reset()

        bool _useOnlyCoresInStock = true;
        bool _usePowderCores = true;
        // When true, Core::process_data emits one winding-window entry per wound-column
        // candidate: window[0] keeps its historical geometry and gains the explicit `column`
        // edge, and every other window-adjacent column gets an entry with the geometry of
        // its adjacent window region and its own `column`. Default off: the processed
        // description stays byte-identical to the historical single-window output (no
        // `column` stamped), so existing consumers and persisted data are unaffected.
        bool _corePerColumnWindingWindows = false;
        // Opt-in: CoilAdviser additionally proposes two-winding candidates with the
        // secondary wound on a lateral leg (integrated-leakage designs). Off by
        // default so the adviser surface is unchanged unless explicitly requested.
        bool _coilAdviserAllowLateralPlacement = false;
        // Opt-in (ABT #1176): CoilAdviser sizes a betweenSections magnetic shunt on every wound
        // candidate whose design requirements carry a leakage inductance, with
        // MagneticShuntModel::size_shunt_for_leakage. The sheet material and its gaps to the columns
        // have no defaults: switching this on without setting them throws.
        bool _coilAdviserSizeMagneticShunts = false;
        std::string _coilAdviserMagneticShuntMaterial = "";
        std::optional<double> _coilAdviserMagneticShuntGapToInnerColumn;
        std::optional<double> _coilAdviserMagneticShuntGapToOuterColumn;
        // ABT #1177 (WP8, DFM rule R1): when true, WireAdviser penalises a wire candidate
        // whose winding would land on an ODD number of layers in its section. An odd layer
        // count forces a drag-back (bump, window loss, extra leakage, a 45-90 degree wire
        // crossing some safety standards forbid, manual tape work) - see
        // src/data/dfm_rules.json rule R1. Default OFF: the adviser ranking is unchanged
        // unless the caller explicitly opts in, because whether DFM should outrank losses is
        // a product decision, not this work package's.
        bool _wireAdviserPenalizeOddLayerCount = false;
        EffectiveParameterStandard _effectiveParameterStandard = EffectiveParameterStandard::IEC_60205;

        size_t _painterNumberPointsX = 25;
        size_t _painterNumberPointsY = 50;
        int _painterMirroringDimension;
        PainterModes _painterMode = PainterModes::CONTOUR;
        bool _painterLogarithmicScale = false;
        bool _painterIncludeFringing = true;
        bool _painterDrawSpacer = true;
        // ABT #2747: draw the whole cross-section (the -x half too) with ideal winding as well. Keep in sync with reset().
        bool _painterWholeSection = false;
        // ABT #2713: the field, wire loss and electric field drawings carry their colour scale, with units. Keep in sync with reset().
        bool _painterShowColorBar = false;
        bool _painterSimpleLitz = true;
        bool _painterAdvancedLitz = false;
        std::optional<double> _painterMaximumValueColorbar = std::nullopt;
        std::optional<double> _painterMinimumValueColorbar = std::nullopt;
        std::string _painterColorFerrite = "0x7b7c7d";
        std::string _painterColorBobbin = "0x539796";
        std::string _painterColorCopper = "0xb87333";
        std::string _painterColorInsulation = "0xfff05b";
        std::string _painterColorFr4 = "0x008000";
        std::string _painterColorEnamel = "0xc63032";
        std::string _painterColorFEP = "0x252525";
        std::string _painterColorETFE = "0xb42811";
        std::string _painterColorTCA = "0x696969";
        std::string _painterColorPFA = "0xedbe1c";
        std::string _painterColorSilk = "0xe7e7e8";
        std::string _painterColorMargin = "0xfff05b";
        std::string _painterColorSpacer = "0x3b3b3b";
        std::string _painterColorShunt = "0x6a5acd";
        // Alf, 2026-10-25: copper of the drawn design that overlaps other copper (Coil::judge_copper_overlaps).
        std::string _painterColorCopperOverlap = "0xff0000";
        std::string _painterColorLines = "0x010000";
        std::string _painterColorText = "0x000000";
        std::string _painterColorCurrentDensity = "0x0892D0";
        // CCI strand-coordinate directory for the painter. Resolved AT USE
        // TIME by get_painter_cci_coordinates_path() (explicit set > env
        // MKF_CCI_COORDINATES_PATH > dev-checkout source location > cwd);
        // nullopt = "not explicitly set". The previous initializer baked
        // std::source_location::current().file_name() — the BUILD machine's
        // absolute path — into the value, which broke relocated wheels/WASM.
        std::optional<std::string> _painterCciCoordinatesPath = std::nullopt;

        // ABT #1172: the bend a CONSUMER will draw at the corners of a pin run. MKF plans the run
        // as straight legs meeting at right angles, but MVB++ (and any other 3D consumer) sweeps
        // each corner with a finite centreline radius, and a rounded corner cuts the INSIDE of the
        // bend — which is the obstacle edge the run turns around. Planning the legs exactly one
        // wire radius off both faces therefore puts copper inside the pin rail. These two carry
        // the consumer's own bend so MKF can plan for the corner that will actually be drawn:
        // effectiveBend = max(factor * coated radius, minimum). Both unset = sharp corners, which
        // is the historical geometry, and the route then records r so the mismatch surfaces at the
        // consumer instead of hiding.
        std::optional<double> _coilLeadBendRadiusFactor = std::nullopt;   // multiplies the coated radius
        std::optional<double> _coilLeadMinimumBendRadius = std::nullopt;  // metres, absolute floor
        std::string _painterColorMagneticFieldMinimum = "0x2b35f5";
        std::string _painterColorMagneticFieldMaximum = "0xe84922";
        std::optional<MagneticFieldStrengthModels> _painterMagneticFieldStrengthModel = std::nullopt;

        size_t _magneticFieldNumberPointsX = 25;
        size_t _magneticFieldNumberPointsY = 50;
        int _magneticFieldMirroringDimension;
        // Threads one calculation may use, the calling one included (the width-cell split's operator builds and bands,
        // HierarchicalMatrix). 1: no thread is started. It never changes a result, only how fast it comes, so it is
        // not part of the fingerprint. A caller that already spreads its work over the cores sets 1.
        size_t _maximumThreads = 8;
        // Image lattice of the rectangular-window field models (CoilMesherCenterModel). false: images
        // m, n in [-M, M] (M = mirroring dimension), the historical lattice used by the loss models.
        // true: M complete 2A x 2B mirror cells on each side, m, n in [-2M-1, 2M] (ABT #1240).
        bool _magneticFieldMirroringCompleteCells = false;
        // Complete cells sized M x M (true) instead of M ceil(B/A) x M ceil(A/B). The B/A scaling exists to damp the dipole
        // remainder of a lattice holding net current (ABT #1240); a charge-neutral lattice (MMF_BOUNDARY, ABT #1304) has no
        // dipole and converges on square cells: 0.14 % at M = 1, 0.02 % at M = 2 on a 40-turn E 42 inductor. Set by
        // MagneticField for that model only; not a user setting.
        bool _magneticFieldMirroringNeutralCells = false;
        // ABT #1304: the named winding-loss model set. CUSTOM (default) uses the individually selected models.
        WindingLossesModelSets _windingLossesModelSet = WindingLossesModelSets::CUSTOM;
        bool _magneticFieldIncludeFringing = true;

        double _coilMesherInsideTurnsFactor = 1.05;

        bool _leakageInductanceGridAutoScaling = true;
        double _leakageInductanceGridPrecisionLevelPlanar = 1;
        double _leakageInductanceGridPrecisionLevelWound = 1;

        size_t _coilAdviserMaximumNumberWires = 30;  // Keep in sync with reset() (reduced from 100 for web frontend performance)
        bool _coreAdviserIncludeStacks = true;
        bool _coreAdviserIncludeDistributedGaps = true;
        bool _coreAdviserIncludeMargin = false;
        bool _coreAdviserEnableIntermediatePruning = true;
        size_t _coreAdviserMaximumMagneticsAfterFiltering;
        // Threads the core-loss network fit of a circuit export may use (ABT #2522). The fit's starts run on up to this many
        // threads, the calling one included; 1 runs them on the calling thread. Default 1: a worker thread starts with
        // default Settings, so a caller that already runs exports in parallel is never oversubscribed, and builds without
        // threads (WASM) never start one. The result does not depend on it (the starts are reduced in their fixed order).
        size_t _circuitSimulatorCoreNetworkFitThreads;
        // Design mode gates on temperature by default: an advised design that runs hotter than
        // the limit is not viable, and returning it as if it were was ABT #1412. The limit is the
        // design requirements' operatingTemperature (its maximum) when the inputs give one, else
        // this configured value (see resolve_maximum_design_temperature in CoreAdviser.h).
        bool   _coreAdviserEnableTemperatureFilter = true;
        double _coreAdviserMaximumTemperature = 130.0;
        // Multiplicative derating applied to the operating peak flux density
        // before comparing against B_sat in MagneticFilterSaturation. 1.0 (the
        // Production default 1.2 (Maniktala Ch.5 ferrite-design recommendation):
        // a candidate is rejected when Bpeak·1.2 > Bsat — leaves headroom for
        // tolerance, temperature, and DC-bias swing. Set to 1.0 to reproduce
        // the historical "reject only if Bpeak > Bsat" no-derate behaviour
        // (the snapshot-anchor for tests written before this default landed).
        double _coreAdviserSaturationMargin = 1.2;
        // Hot-junction temperature (deg C) at which saturation is EVALUATED in the
        // CoreAdviser/MagneticAdviser saturation sites. Ferrite B_sat falls with
        // temperature, so the hot corner — not the 25 C ambient — is the real
        // operating point and the one every downstream derating check uses
        // (Heaviside's isat sweep evaluates at 100 C). This is a TEMPERATURE
        // derating, ORTHOGONAL to the multiplicative _coreAdviserSaturationMargin:
        // the gate is B_sat_raw(Tderate)*N*Ae/L >= margin*Ipeak — temperature +
        // margin only, with NO hidden flux-proportion factor stacked on top
        // (ABT #13). The evaluation temperature is max(operating, this), so an
        // already-hotter spec is never made cooler. Default 100 C (Maniktala Ch.5).
        double _coreAdviserSaturationDeratingTemperature = 100.0;

        // ABT #1454: what the thermal network does with a wound turn whose drawn geometry
        // overlaps its enclosure (bobbin column/flange, core window edge) — a coil that does not
        // fit its window. TRUE (default): throw, because the contact path has no real geometry.
        // FALSE: skip that turn's conduction path to the enclosure, log an ERROR naming the turn
        // and the overlap, and solve the rest of the network.
        bool   _thermalNetworkStrictGeometry = true;
        // Using a core material outside its data: a core-loss frequency outside the material's
        // fitted Steinmetz span (or in a gap between its ranges), or a core-loss temperature at or
        // above its Curie point. TRUE (default since Alf, 2026-10-25: "when the data comes from the
        // MAS/user, we just extrapolate and throw a warning, not an error"): a design the user or a
        // MAS file supplies is evaluated there anyway (the nearest fitted range's coefficients carried
        // past its edge) and every such use logs a WARNING naming the material, the quantity, the
        // value and the range the data covers (module "MaterialDataExtrapolation"; enable the Logger
        // collector to read them back). FALSE: the same use throws (MaterialFrequencyOutOfSpanException).
        // ABT #1652 (Alf, 2026-10-03): advisers NEVER extrapolate. While any adviser object exists the
        // getter reads false whatever this holds (see MaterialDataExtrapolationBarrier below), so every
        // adviser path still throws. Keep in sync with reset().
        bool   _allowMaterialDataExtrapolation = true;
        // A core driven past the end of its material's magnetisation curve (B beyond the curve's last point, at
        // 1000 times its saturation field strength). TRUE (default, Alf 2026-11-20: a design the user or a MAS
        // file supplies, the web, is calculated there with a WARNING): the core is taken as fully saturated, its
        // flux density growing past that point as in vacuum (mu0), so its inductance, losses and temperature
        // are still given. FALSE: the same point throws (SaturationException /
        // MagnetisationCurveExhaustedException). Advisers and automatic design never do it: while any
        // MaterialDataExtrapolationBarrier exists the getter reads false, and Henry turns it off. Separate from
        // _allowMaterialDataExtrapolation so a design may use the one without the other. Keep in sync with
        // reset().
        bool   _allowCorePastMagnetisationCurve = true;
        // What MagneticSimulator does with the loss <-> temperature coupling. TRUE (default): the losses
        // are evaluated at the temperatures their own dissipation produces, by the fixed-point loop of
        // MagneticSimulator::solve_losses_at_operating_temperature. FALSE (a user choice for simulate and
        // the builder): ONE pass -- core losses, winding losses and every material parameter at the
        // operating point's temperature (conditions.ambientTemperature), then the hottest point estimated
        // once from those losses on the same thermal network and published as the temperature output,
        // with no feedback into the losses (Alf, 2026-10-22). Advisers run the loop: while any adviser
        // object exists the getter reads true whatever this holds (the adviser barrier below). The one
        // exception (Alf, 2026-10-28, ABT #2124): the catalogue search (MagneticAdviser on a catalogue,
        // calculate_advised_magnetics_from_cache) runs ONE pass in its filters, inside a CatalogueSearchOnePassScope
        // on the searching thread; the hits it returns are simulated with the loop (ABT #3528). Keep in sync
        // with reset().
        bool   _simulatorLossTemperatureLoop = true;
        // MagneticSimulator::simulate leaves out the leakage inductance of a magnetic with more than one winding
        // (Alf, 2026-11-05: a caller that reads no leakage pays for none). FALSE (default): simulate computes it as
        // always. TRUE: the inductance output of every point has NO leakage inductance (absent, never zero), and
        // every other output is the one simulate gives with it FALSE. Only simulate reads it: the leakage
        // functions, filters and Painter compute leakage whatever it holds. Keep in sync with reset().
        bool   _simulatorSkipLeakageInductance = false;
        GappingOptimizationStrategy _gappingStrategy = GappingOptimizationStrategy::SIMPLE;


        bool _wireAdviserIncludePlanar = false;
        bool _wireAdviserIncludeFoil = false;
        bool _wireAdviserIncludeRectangular = true;
        bool _wireAdviserIncludeLitz = true;
        bool _wireAdviserIncludeRound = true;
        bool _wireAdviserAllowRectangularInToroidalCores = false;
        // Wire standard the advisers restrict themselves to (ABT #1110: the web follows the
        // profile unit system, IEC 60317 under SI and NEMA MW 1000 C under imperial). Empty
        // means no preference: the wire adviser takes any standard and the coil adviser
        // keeps its built-in preference (Defaults::commonWireStandard).
        std::optional<WireStandard> _preferredWireStandard = std::nullopt;

        bool _harmonicAmplitudeThresholdQuickMode = true;
        double _harmonicAmplitudeThreshold;
        double _windingLossesHarmonicTolerance;

        // Memory the magnetic field may keep for the turn-field sums of recently evaluated
        // meshes, so re-evaluating a part (a catalogue search, an operating-point sweep) skips
        // its turn-to-turn kernel sum. Least recently used first out; 0 keeps nothing.
        size_t _magneticFieldTurnSumsCacheBytes = 64 * 1024 * 1024;


        std::vector<CoreLossesModels> _coreLossesModelNames;
        // A core-loss model the caller EXPLICITLY asked for (ABT #1497). When set, CoreLosses runs
        // exactly this model and throws RequestedCoreLossesModelNotAvailableException for a material
        // it cannot evaluate, instead of walking _coreLossesModelNames to another model. Unset (the
        // default) keeps that cascade.
        std::optional<CoreLossesModels> _coreLossesRequestedModel;
        // Whether the core losses of a DC-biased excitation carry the DC-bias loss factor F = mu(0)/mu(H_dc)
        // (CoreLosses::calculate_dc_bias_factor, Alf 2026-11-21). TRUE (default): F from the material's MAS
        // reversible, else incremental, permeability curve; for a MnZn ferrite without either, a flagged estimate
        // from its B_dc/B_sat(T); 1 for other ferrites without a curve and for non-ferrites. FALSE: F = 1 for
        // every material (the DC bias does not change the core losses). Keep in sync with reset().
        bool _coreLossesDcBiasEnabled = true;
        // How the core losses read the core's flux density (see CoreLossesFluxDensityDistribution). Keep in sync with reset().
        CoreLossesFluxDensityDistribution _coreLossesFluxDensityDistribution = CoreLossesFluxDensityDistribution::EFFECTIVE_PARAMETERS;

        // Centralized model configuration
        MagneticFieldStrengthModels _magneticFieldStrengthModel;
        MagneticFieldStrengthFringingEffectModels _magneticFieldStrengthFringingEffectModel;
        MagneticFieldStrengthModels _leakageInductanceMagneticFieldStrengthModel;
        ReluctanceModels _reluctanceModel;
        CoreTemperatureModels _coreTemperatureModel;
        CoreThermalResistanceModels _coreThermalResistanceModel;
        WindingSkinEffectLossesModels _windingSkinEffectLossesModel;
        WindingProximityEffectLossesModels _windingProximityEffectLossesModel;
        StrayCapacitanceModels _strayCapacitanceModel;
        ElectricFieldOutputUnit _electricFieldOutputUnit;

        bool _coilEnableUserWindingLossesModels = false;

        // Circuit simulator curve-fitting mode, a CircuitSimulatorExporterCurveFittingModes value read when an export asks for AUTO:
        // ANALYTICAL=0 (the default), LADDER=1, ROSANO=3, ROSANO_RLC=4. A stored 2 (was FRACPOLE, removed with ABT #2522), 5 (AUTO
        // cannot resolve to itself) or any other value throws UNSUPPORTED_CURVE_FITTING_MODE.
        int _circuitSimulatorCurveFittingMode = 0;
        
        // Circuit simulator saturation modeling (false = linear inductor, true = saturating inductor)
        bool _circuitSimulatorIncludeSaturation = false;  // Default to linear (no saturation)
        
        // Circuit simulator mutual resistance modeling (false = no mutual resistance, true = include mutual resistance)
        // Based on Hesterman (2020) "Mutual Resistance" - models cross-coupling AC losses between windings
        bool _circuitSimulatorIncludeMutualResistance = false;  // Default to disabled

        // Circuit simulator stray/parasitic capacitance (false = no capacitance, true = include the
        // per-winding self and inter-winding lumped capacitances from StrayCapacitance). Adds terminal
        // capacitors that set self-resonance and inter-winding (CM) coupling. Default to ENABLED — must
        // match reset() (Settings.cpp), since the singleton is constructed without calling reset(): a
        // stale `false` here silently disables stray-cap emission in the SPICE export at runtime.
        bool _circuitSimulatorIncludeStrayCapacitance = true;

        // Circuit simulator large-signal core loss (false = small-signal mu(f) resistance ladder,
        // true = a behavioural GSE/Steinmetz core-loss element that tracks the instantaneous dB/dt and
        // flux). Only the behavioural-capable exporters (ngspice/LTspice/NL5) emit the nonlinear element;
        // Simba/Plecs keep the linear ladder. Default to disabled.
        bool _circuitSimulatorIncludeSteinmetzCoreLoss = false;

        // ABT #2522: emit the behavioural (large-signal) core-loss element where the material has no linear core-loss
        // network, or a network that carries only the eddy-current part of its loss (BehaviouralCoreLossStatus), in all
        // five exporters. The netlist states the element's status either way.
        bool _circuitSimulatorAutomaticBehaviouralCoreLoss = true;

        // Circuit simulator core loss topology (0=RIDLEY RL stages, 1=ROSANO R/RL/RLC branches)
        int _circuitSimulatorCoreLossTopology = 1;  // Default to ROSANO

        bool _verbose = false;

        std::string _preferredCoreMaterialFerriteManufacturer = "Fair-Rite";
        std::string _preferredCoreMaterialPowderManufacturer = "Micrometals";

        bool _coreCrossReferencerAllowDifferentCoreMaterialType = false;
        bool _useProprietaryMaterials = false;

    public:
        bool _debug = false;
        // ABT #113: Settings is COPYABLE so worker threads can inherit the
        // spawning thread's configuration (GetInstance() is a thread_local
        // singleton — new threads start default-constructed):
        //     const Settings parentSnapshot = Settings::GetInstance(); // parent
        //     Settings::GetInstance() = parentSnapshot;                // worker
        // Direct construction stays private: instances other than snapshots
        // of GetInstance() are not meant to exist.
        Settings(const Settings& other) = default;
        Settings& operator=(const Settings& other) = default;
        Settings(Settings&& other) = delete;
        void operator=(Settings&&) = delete;

        // Returns the CALLING THREAD's Settings instance (thread_local
        // Meyers singleton, see Settings.cpp for the worker-thread
        // inheritance recipe).
        static Settings& GetInstance();

        void reset();
        // Every setting's value, written out (ABT #838): two Settings with the same fingerprint
        // configure every computation alike. A setting added to this class must be added to
        // Settings::fingerprint (Settings.cpp) as well.
        std::string fingerprint() const;

        bool get_verbose() const;
        void set_verbose(bool value);

        bool get_use_toroidal_cores() const;
        void set_use_toroidal_cores(bool value);

        bool get_use_concentric_cores() const;
        void set_use_concentric_cores(bool value);

        bool get_inputs_trim_harmonics() const;
        void set_inputs_trim_harmonics(bool value);

        size_t get_inputs_number_points_sampled_waveforms() const;
        void set_inputs_number_points_sampled_waveforms(size_t value);

        size_t get_inputs_maximum_number_points_sampled_imported_waveforms() const;
        void set_inputs_maximum_number_points_sampled_imported_waveforms(size_t value);

        bool get_magnetizing_inductance_include_air_inductance() const;
        void set_magnetizing_inductance_include_air_inductance(bool value);

        bool get_coil_allow_margin_tape() const;
        void set_coil_allow_margin_tape(bool value);

        bool get_coil_allow_insulated_wire() const;
        void set_coil_allow_insulated_wire(bool value);

        bool get_coil_fill_sections_with_margin_tape() const;
        void set_coil_fill_sections_with_margin_tape(bool value);

        bool get_coil_wind_even_if_not_fit() const;
        void set_coil_wind_even_if_not_fit(bool value);

        bool get_coil_delimit_and_compact() const;
        void set_coil_delimit_and_compact(bool value);

        bool get_coil_try_rewind() const;
        void set_coil_try_rewind(bool value);

        bool get_coil_include_additional_coordinates() const;
        void set_coil_include_additional_coordinates(bool value);

        bool get_coil_equalize_margins() const;
        void set_coil_equalize_margins(bool value);

        bool get_coil_only_one_turn_per_layer_in_contiguous_rectangular() const;
        void set_coil_only_one_turn_per_layer_in_contiguous_rectangular(bool value);

        bool get_coil_use_real_winding_geometry() const;
        void set_coil_use_real_winding_geometry(bool value);
        RideShape get_coil_ride_shape() const;
        void set_coil_ride_shape(RideShape value);
        bool get_coil_litz_deformation() const;
        void set_coil_litz_deformation(bool value);

        bool get_coil_allow_coating_squish() const;
        void set_coil_allow_coating_squish(bool value);

        bool get_coil_allow_horizontal_overflow() const;
        void set_coil_allow_horizontal_overflow(bool value);

        bool get_coil_connect_leads_to_pins() const;
        void set_coil_connect_leads_to_pins(bool value);

        bool get_coil_quick_bobbin_generate_pins() const;
        void set_coil_quick_bobbin_generate_pins(bool value);
        OrientationEnum get_coil_quick_bobbin_pins_orientation() const;
        void set_coil_quick_bobbin_pins_orientation(OrientationEnum value);
        OrientationEnum get_toroid_mounting() const;
        void set_toroid_mounting(OrientationEnum value);

        size_t get_coil_maximum_layers_planar() const;
        void set_coil_maximum_layers_planar(size_t value);

        bool get_use_only_cores_in_stock() const;
        void set_use_only_cores_in_stock(bool value);

        bool get_use_powder_cores() const;
        void set_use_powder_cores(bool value);

        bool get_core_per_column_winding_windows() const;
        void set_core_per_column_winding_windows(bool value);

        bool get_coil_adviser_allow_lateral_placement() const;
        void set_coil_adviser_allow_lateral_placement(bool value);

        bool get_coil_adviser_size_magnetic_shunts() const;
        void set_coil_adviser_size_magnetic_shunts(bool value);
        std::string get_coil_adviser_magnetic_shunt_material() const;
        void set_coil_adviser_magnetic_shunt_material(std::string value);
        std::optional<double> get_coil_adviser_magnetic_shunt_gap_to_inner_column() const;
        void set_coil_adviser_magnetic_shunt_gap_to_inner_column(std::optional<double> value);
        std::optional<double> get_coil_adviser_magnetic_shunt_gap_to_outer_column() const;
        void set_coil_adviser_magnetic_shunt_gap_to_outer_column(std::optional<double> value);

        bool get_wire_adviser_penalize_odd_layer_count() const;
        void set_wire_adviser_penalize_odd_layer_count(bool value);

    EffectiveParameterStandard get_effective_parameter_standard() const;
    void set_effective_parameter_standard(EffectiveParameterStandard value);

        size_t get_painter_number_points_x() const;
        void set_painter_number_points_x(size_t value);

        size_t get_painter_number_points_y() const;
        void set_painter_number_points_y(size_t value);

        PainterModes get_painter_mode() const;
        void set_painter_mode(PainterModes value);

        bool get_painter_logarithmic_scale() const;
        void set_painter_logarithmic_scale(bool value);

        bool get_painter_include_fringing() const;
        void set_painter_include_fringing(bool value);

        bool get_painter_draw_spacer() const;
        void set_painter_draw_spacer(bool value);

        // ABT #2747: the Painter draws the WHOLE cross-section (the -x half too), also with ideal winding.
        // Off by default: the ideal-winding drawing is the +x half, as before.
        bool get_painter_whole_section() const;
        void set_painter_whole_section(bool value);

        // ABT #2713: a colour bar with its quantity and units beside the magnetic field, electric field and wire loss drawings.
        bool get_painter_show_color_bar() const;
        void set_painter_show_color_bar(bool value);

        bool get_painter_simple_litz() const;
        void set_painter_simple_litz(bool value);

        bool get_painter_advanced_litz() const;
        void set_painter_advanced_litz(bool value);

        std::optional<double> get_painter_maximum_value_colorbar() const;
        void set_painter_maximum_value_colorbar(std::optional<double> value);

        std::optional<double> get_painter_minimum_value_colorbar() const;
        void set_painter_minimum_value_colorbar(std::optional<double> value);

        std::string get_painter_color_ferrite() const;
        void set_painter_color_ferrite(std::string value);

        std::string get_painter_color_bobbin() const;
        void set_painter_color_bobbin(std::string value);

        std::string get_painter_color_copper() const;
        void set_painter_color_copper(std::string value);

        std::string get_painter_color_insulation() const;
        void set_painter_color_insulation(std::string value);

        std::string get_painter_color_fr4() const;
        void set_painter_color_fr4(std::string value);

        std::string get_painter_color_margin() const;
        void set_painter_color_margin(std::string value);

        std::string get_painter_color_spacer() const;
        void set_painter_color_spacer(std::string value);

        std::string get_painter_color_shunt() const;
        void set_painter_color_shunt(std::string value);

        std::string get_painter_color_copper_overlap() const;
        void set_painter_color_copper_overlap(std::string value);

        std::string get_painter_color_lines() const;
        void set_painter_color_lines(std::string value);

        std::string get_painter_color_text() const;
        void set_painter_color_text(std::string value);

        // ABT #647: the non-throwing half of get_painter_cci_coordinates_path().
        // The CCI coordinate directory is OPTIONAL — strand counts up to 1000 use
        // the build-time embedded coordinates and never need it — so a caller that
        // merely REPORTS the settings (a get_settings() dump, a UI, a serializer)
        // must be able to ask "is one resolvable?" without an exception. Returns
        // nullopt when nothing resolves. Same rule as try_find_core_shape_by_name
        // (ABT #631): ask, don't throw-and-catch. Consumers that genuinely require
        // the catalog keep calling get_painter_cci_coordinates_path(), which throws.
        std::optional<std::string> try_get_painter_cci_coordinates_path() const;
        std::string get_painter_cci_coordinates_path() const;

        std::optional<double> get_coil_lead_bend_radius_factor() const;
        void set_coil_lead_bend_radius_factor(std::optional<double> value);
        std::optional<double> get_coil_lead_minimum_bend_radius() const;
        void set_coil_lead_minimum_bend_radius(std::optional<double> value);
        // The bend radius a lead of this coated radius will be drawn with, and the leg offset that
        // keeps a bend of that radius clear of the edge it turns around. See ABT #1172.
        static double resolve_lead_bend_radius(double coatedRadius);
        static double lead_leg_clearance(double sweptRadius, double bendRadius, double turnAngle);
        void set_painter_cci_coordinates_path(std::string value);

        std::string get_painter_color_enamel() const;
        void set_painter_color_enamel(std::string value);

        std::string get_painter_color_fep() const;
        void set_painter_color_fep(std::string value);

        std::string get_painter_color_etfe() const;
        void set_painter_color_etfe(std::string value);

        std::string get_painter_color_tca() const;
        void set_painter_color_tca(std::string value);

        std::string get_painter_color_pfa() const;
        void set_painter_color_pfa(std::string value);

        std::string get_painter_color_silk() const;
        void set_painter_color_silk(std::string value);

        std::string get_painter_color_current_density() const;
        void set_painter_color_current_density(std::string value);

        std::string get_painter_color_magnetic_field_minimum() const;
        void set_painter_color_magnetic_field_minimum(std::string value);

        std::string get_painter_color_magnetic_field_maximum() const;
        void set_painter_color_magnetic_field_maximum(std::string value);

        std::optional<MagneticFieldStrengthModels> get_painter_magnetic_field_strength_model() const;
        void set_painter_magnetic_field_strength_model(std::optional<MagneticFieldStrengthModels> value);

        int get_painter_mirroring_dimension() const;
        void set_painter_mirroring_dimension(int value);

        size_t get_magnetic_field_number_points_x() const;
        void set_magnetic_field_number_points_x(size_t value);

        size_t get_magnetic_field_number_points_y() const;
        void set_magnetic_field_number_points_y(size_t value);

        bool get_magnetic_field_include_fringing() const;
        void set_magnetic_field_include_fringing(bool value);

        double get_coil_mesher_inside_turns_factor() const;
        void set_coil_mesher_inside_turns_factor(double value);

        bool get_leakage_inductance_grid_auto_scaling() const;
        void set_leakage_inductance_grid_auto_scaling(bool value);

        double get_leakage_inductance_grid_precision_level_planar() const;
        void set_leakage_inductance_grid_precision_level_planar(double value);

        double get_leakage_inductance_grid_precision_level_wound() const;
        void set_leakage_inductance_grid_precision_level_wound(double value);

        int get_magnetic_field_mirroring_dimension() const;
        void set_magnetic_field_mirroring_dimension(int value);
        size_t get_maximum_threads() const;
        // Throws for 0: a calculation runs on at least the calling thread.
        void set_maximum_threads(size_t value);

        bool get_magnetic_field_mirroring_complete_cells() const;
        void set_magnetic_field_mirroring_complete_cells(bool value);

        bool get_magnetic_field_mirroring_neutral_cells() const;
        void set_magnetic_field_mirroring_neutral_cells(bool value);

        WindingLossesModelSets get_winding_losses_model_set() const;
        void set_winding_losses_model_set(WindingLossesModelSets value);

        size_t get_coil_adviser_maximum_number_wires() const;
        void set_coil_adviser_maximum_number_wires(size_t value);

        bool get_core_adviser_include_stacks() const;
        void set_core_adviser_include_stacks(bool value);

        bool get_core_adviser_include_distributed_gaps() const;
        void set_core_adviser_include_distributed_gaps(bool value);

        bool get_core_adviser_include_margin() const;
        void set_core_adviser_include_margin(bool value);

        bool get_core_adviser_enable_intermediate_pruning() const;
        void set_core_adviser_enable_intermediate_pruning(bool value);

        size_t get_core_adviser_maximum_magnetics_after_filtering() const;
        void set_core_adviser_maximum_magnetics_after_filtering(size_t value);
        size_t get_circuit_simulator_core_network_fit_threads() const;
        void set_circuit_simulator_core_network_fit_threads(size_t value);

        bool   get_core_adviser_enable_temperature_filter() const;
        void   set_core_adviser_enable_temperature_filter(bool value);
        double get_core_adviser_maximum_temperature() const;
        void   set_core_adviser_maximum_temperature(double value);
        double get_core_adviser_saturation_margin() const;
        void   set_core_adviser_saturation_margin(double value);
        double get_core_adviser_saturation_derating_temperature() const;
        void   set_core_adviser_saturation_derating_temperature(double value);

        bool   get_thermal_network_strict_geometry() const;
        void   set_thermal_network_strict_geometry(bool value);

        // The EFFECTIVE value: what the caller set, AND no adviser alive anywhere in the process
        // (ABT #1652, MaterialDataExtrapolationBarrier). Every extrapolating site reads this getter,
        // so none of them can extrapolate under an adviser. The setter stores the caller's choice
        // untouched: it reads back again once the advisers are gone.
        bool   get_allow_material_data_extrapolation() const;
        // What the caller set, also while an adviser runs: for the data an adviser may extrapolate when the caller
        // allows it (the loss factor above its table, ABT #3633).
        bool   get_allow_material_data_extrapolation_as_set() const;
        void   set_allow_material_data_extrapolation(bool value);

        // The EFFECTIVE value: what the caller set, AND no adviser alive anywhere in the process
        // (MaterialDataExtrapolationBarrier), as for get_allow_material_data_extrapolation().
        bool   get_allow_core_past_magnetisation_curve() const;
        void   set_allow_core_past_magnetisation_curve(bool value);

        // The EFFECTIVE value: false on a thread inside a CatalogueSearchOnePassScope (the catalogue
        // search, Alf 2026-10-28); otherwise what the caller set, OR an adviser alive anywhere in
        // the process (MaterialDataExtrapolationBarrier: advisers keep the loop). The setter stores the
        // caller's choice untouched; it reads back once the advisers and scopes are gone.
        bool   get_simulator_loss_temperature_loop() const;
        void   set_simulator_loss_temperature_loop(bool value);

        // See _simulatorSkipLeakageInductance.
        bool   get_simulator_skip_leakage_inductance() const;
        void   set_simulator_skip_leakage_inductance(bool value);

        // See _coreLossesDcBiasEnabled.
        bool   get_core_losses_dc_bias_enabled() const;
        void   set_core_losses_dc_bias_enabled(bool value);

        // See _coreLossesFluxDensityDistribution.
        CoreLossesFluxDensityDistribution get_core_losses_flux_density_distribution() const;
        void set_core_losses_flux_density_distribution(CoreLossesFluxDensityDistribution value);

        GappingOptimizationStrategy get_gapping_strategy() const;
        void set_gapping_strategy(GappingOptimizationStrategy value);

        bool get_wire_adviser_include_planar() const;
        void set_wire_adviser_include_planar(bool value);

        bool get_wire_adviser_include_foil() const;
        void set_wire_adviser_include_foil(bool value);

        bool get_wire_adviser_include_rectangular() const;
        void set_wire_adviser_include_rectangular(bool value);

        bool get_wire_adviser_include_litz() const;
        void set_wire_adviser_include_litz(bool value);

        bool get_wire_adviser_include_round() const;
        void set_wire_adviser_include_round(bool value);

        bool get_wire_adviser_allow_rectangular_in_toroidal_cores() const;
        std::optional<WireStandard> get_preferred_wire_standard() const;
        void set_preferred_wire_standard(std::optional<WireStandard> value);
        void set_wire_adviser_allow_rectangular_in_toroidal_cores(bool value);

        bool get_harmonic_amplitude_threshold_quick_mode() const;
        void set_harmonic_amplitude_threshold_quick_mode(bool value);

        size_t get_magnetic_field_turn_sums_cache_bytes() const;
        void set_magnetic_field_turn_sums_cache_bytes(size_t value);

        // ABT #3279: the "main harmonics" share for spectrum readers outside the winding losses (a harmonic is main when
        // amplitude x sqrt(f) reaches this share of the largest), e.g. ripple detection by MKF's consumers. No winding-loss
        // step reads it any more: those use the winding-loss harmonic tolerance below.
        double get_harmonic_amplitude_threshold() const;
        void set_harmonic_amplitude_threshold(double value);
        // ABT #3279: the loss share the harmonics a winding-loss calculation drops may carry, per winding (see
        // Defaults::windingLossesHarmonicTolerance). Every winding-loss step (the parallel-current split, the field step,
        // the skin and proximity models, the adviser filters) selects its harmonics with it; the input waveform trimming
        // drops at most a tenth of it. Doubled in the quick mode (more than 1000 physical turns).
        double get_winding_losses_harmonic_tolerance() const;
        void set_winding_losses_harmonic_tolerance(double value);

        std::vector<CoreLossesModels> get_core_losses_model_names() const;
        // The default preference: `value` heads the PROPRIETARY/LOSS_FACTOR/LOSS_FACTOR_HYSTERESIS/STEINMETZ/ROSHEN cascade,
        // and a material without it is evaluated with the next model it supports. Setting a
        // preference withdraws any explicit request.
        void set_core_losses_preferred_model_name(CoreLossesModels value);
        // The explicit request (ABT #1497): only `value` is used, and a material that cannot run it
        // throws. Cleared by clear_core_losses_requested_model(), by setting a preference, and by reset().
        std::optional<CoreLossesModels> get_core_losses_requested_model() const;
        void set_core_losses_requested_model(CoreLossesModels value);
        void clear_core_losses_requested_model();

        std::string get_preferred_core_material_ferrite_manufacturer() const;
        void set_preferred_core_material_ferrite_manufacturer(std::string value);

        std::string get_preferred_core_material_powder_manufacturer() const;
        void set_preferred_core_material_powder_manufacturer(std::string value);

        bool get_core_cross_referencer_allow_different_core_material_type() const;
        void set_core_cross_referencer_allow_different_core_material_type(bool value);

        // Proprietary core materials (Defaults::proprietaryCoreMaterialManufacturers) are for hand use only: off,
        // advisers and cross-referencers never pick them; on, they compete like any other material.
        bool get_use_proprietary_materials() const;
        void set_use_proprietary_materials(bool value);

        // Centralized model configuration getters/setters
        MagneticFieldStrengthModels get_magnetic_field_strength_model() const;
        void set_magnetic_field_strength_model(MagneticFieldStrengthModels value);

        MagneticFieldStrengthFringingEffectModels get_magnetic_field_strength_fringing_effect_model() const;
        void set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels value);

        MagneticFieldStrengthModels get_leakage_inductance_magnetic_field_strength_model() const;
        void set_leakage_inductance_magnetic_field_strength_model(MagneticFieldStrengthModels value);

        ReluctanceModels get_reluctance_model() const;
        void set_reluctance_model(ReluctanceModels value);

        CoreTemperatureModels get_core_temperature_model() const;
        void set_core_temperature_model(CoreTemperatureModels value);

        CoreThermalResistanceModels get_core_thermal_resistance_model() const;
        void set_core_thermal_resistance_model(CoreThermalResistanceModels value);

        WindingSkinEffectLossesModels get_winding_skin_effect_losses_model() const;
        void set_winding_skin_effect_losses_model(WindingSkinEffectLossesModels value);

        WindingProximityEffectLossesModels get_winding_proximity_effect_losses_model() const;
        void set_winding_proximity_effect_losses_model(WindingProximityEffectLossesModels value);

        StrayCapacitanceModels get_stray_capacitance_model() const;
        void set_stray_capacitance_model(StrayCapacitanceModels value);

        ElectricFieldOutputUnit get_electric_field_output_unit() const;
        void set_electric_field_output_unit(ElectricFieldOutputUnit value);

        bool get_coil_enable_user_winding_losses_models() const;
        void set_coil_enable_user_winding_losses_models(bool value);

        // Circuit simulator export settings
        int get_circuit_simulator_curve_fitting_mode() const;
        void set_circuit_simulator_curve_fitting_mode(int value);
        bool get_circuit_simulator_include_saturation() const;
        void set_circuit_simulator_include_saturation(bool value);
        
        bool get_circuit_simulator_include_mutual_resistance() const;
        void set_circuit_simulator_include_mutual_resistance(bool value);

        bool get_circuit_simulator_include_stray_capacitance() const;
        void set_circuit_simulator_include_stray_capacitance(bool value);

        bool get_circuit_simulator_include_steinmetz_core_loss() const;
        void set_circuit_simulator_include_steinmetz_core_loss(bool value);

        bool get_circuit_simulator_automatic_behavioural_core_loss() const;
        void set_circuit_simulator_automatic_behavioural_core_loss(bool value);

        int get_circuit_simulator_core_loss_topology() const;
        void set_circuit_simulator_core_loss_topology(int value);


    };


// ABT #1652 (Alf, 2026-10-03): ADVISERS NEVER EXTRAPOLATE material data, whatever
// Settings::allowMaterialDataExtrapolation says; only work the user does by hand, or a MAS the user
// supplies, may (the flag defaults on since Alf, 2026-10-25, and the web keeps it on). Every adviser class (CoreAdviser, WireAdviser and so CoilAdviser, MagneticAdviser,
// CoreCrossReferencer, CoreMaterialCrossReferencer) holds one of these as its FIRST member, and while at
// least one exists anywhere in the process Settings::get_allow_material_data_extrapolation() reads false.
//
// Why the object's lifetime and not a guard in each public method: every entry point an adviser has now
// or gains later runs while its object exists, so none can forget the guard; a new adviser CLASS must
// add the member (TestMaterialDataExtrapolation checks each class). Why a process-wide count and not a
// SettingsGuard that sets the flag off and restores it: Settings is thread_local and advisers fan work
// out to worker threads that run on snapshots, nested advisers (MagneticAdviser -> CoreAdviser ->
// CoilAdviser) would restore out of order, and a restore would overwrite a value the caller set
// meanwhile. The cost: a hand simulation running on another thread while an adviser is alive does not
// extrapolate either -- it throws MaterialFrequencyOutOfSpanException as it would with the flag off.
//
// The same count keeps advisers on the loss <-> temperature loop: while a barrier exists,
// Settings::get_simulator_loss_temperature_loop() reads true whatever the caller set (a hand simulation on
// another thread then also runs the loop).
class MaterialDataExtrapolationBarrier {
public:
    MaterialDataExtrapolationBarrier();
    MaterialDataExtrapolationBarrier(const MaterialDataExtrapolationBarrier&);
    MaterialDataExtrapolationBarrier& operator=(const MaterialDataExtrapolationBarrier&) { return *this; }
    ~MaterialDataExtrapolationBarrier();
    // Number of barriers alive in the process (diagnostics and tests).
    static int active_count();
};

// ABT #2124 (Alf, 2026-10-28): the catalogue search evaluates its losses in ONE pass (the
// simulatorLossTemperatureLoop = false semantics: losses at the operating point's ambient temperature, the hottest
// point estimated once, no feedback) while it filters. The final simulation of the few hits it returns runs the loop,
// outside this scope (ABT #3528, Alf, 2026-12-13): their losses and winding temperature are judged. Its LOSSES_NO_PROXIMITY filter
// builds no thermal network at all (MagneticSimulator's LossSolveWithoutThermalNetworkScope). Every other adviser
// path (CoreAdviser, CoilAdviser, MagneticAdviser designing from scratch) keeps the forced loop, and material data
// stays non-extrapolated in all of them (MaterialDataExtrapolationBarrier is untouched).
// While one of these exists on a thread, Settings::get_simulator_loss_temperature_loop() reads false ON THAT
// THREAD only. Why a thread-local depth and not the barrier's process-wide count or a SettingsGuard: the scope
// must not reach a hand simulation or another adviser running on another thread (the barrier's count is
// process-wide on purpose), and nested scopes and exceptions unwind it exactly; the catalogue search runs on
// the searching thread.
class CatalogueSearchOnePassScope {
public:
    CatalogueSearchOnePassScope();
    ~CatalogueSearchOnePassScope();
    CatalogueSearchOnePassScope(const CatalogueSearchOnePassScope&) = delete;
    CatalogueSearchOnePassScope& operator=(const CatalogueSearchOnePassScope&) = delete;
    // Whether the calling thread is inside one (diagnostics and tests).
    static bool active();
};

// ARCH-002: RAII guard for exception-safe Settings mutations
template<typename T>
class SettingsGuard {
public:
    using GetterFn = T (Settings::*)() const;
    using SetterFn = void (Settings::*)(T);
    
    SettingsGuard(Settings& settings, GetterFn getter, SetterFn setter, T newValue)
        : _settings(settings), _setter(setter) {
        _previousValue = (settings.*getter)();
        (settings.*setter)(newValue);
    }
    
    ~SettingsGuard() {
        (_settings.*_setter)(_previousValue);
    }
    
    SettingsGuard(const SettingsGuard&) = delete;
    SettingsGuard& operator=(const SettingsGuard&) = delete;

private:
    Settings& _settings;
    SetterFn _setter;
    T _previousValue;
};

} // namespace OpenMagnetics
