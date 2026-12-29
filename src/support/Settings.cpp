#include "support/Utils.h"
#include "support/Settings.h"
#include "processors/CircuitSimulatorInterface.h"
#include <magic_enum.hpp>
#include <atomic>
#include <cstdio>
#include <map>
#include <type_traits>
#include <cstdlib>
#include <filesystem>
#include <source_location>

namespace OpenMagnetics {

    Settings& Settings::GetInstance()
    {
        // ABT #113: one Settings instance PER THREAD. Every thread that calls
        // into MKF sees its own configuration, so concurrent adviser runs can
        // not observe each other's mid-computation Settings mutations (the
        // SettingsGuard/RAII patterns all become thread-confined).
        //
        // WRINKLE: a freshly spawned worker thread starts with a
        // DEFAULT-CONSTRUCTED Settings, NOT a copy of the spawning thread's.
        // Workers that must inherit the parent configuration copy it
        // explicitly at thread start:
        //
        //     const Settings parentSnapshot = Settings::GetInstance(); // parent
        //     std::thread worker([parentSnapshot] {
        //         Settings::GetInstance() = parentSnapshot;            // worker
        //         ...
        //     });
        static thread_local Settings instance;
        return instance;
    }

    Settings::Settings() {
        _inputsNumberPointsSampledWaveforms = constants.numberPointsSampledWaveforms;
        _inputsMaximumNumberPointsSampledImportedWaveforms = constants.maximumNumberPointsSampledImportedWaveforms;
        _painterMirroringDimension = defaults.magneticFieldMirroringDimension;
        _magneticFieldMirroringDimension = defaults.magneticFieldMirroringDimension;
        _harmonicAmplitudeThreshold = defaults.harmonicAmplitudeThreshold;
        _windingLossesHarmonicTolerance = defaults.windingLossesHarmonicTolerance;
        _coreLossesModelNames = {defaults.coreLossesModelDefault, CoreLossesModels::PROPRIETARY, CoreLossesModels::LOSS_FACTOR, CoreLossesModels::LOSS_FACTOR_HYSTERESIS, CoreLossesModels::STEINMETZ, CoreLossesModels::ROSHEN};

        // Initialize centralized model configuration from defaults
        _magneticFieldStrengthModel = defaults.magneticFieldStrengthModelDefault;
        _magneticFieldStrengthFringingEffectModel = defaults.magneticFieldStrengthFringingEffectModelDefault;
        // Same ctor/reset asymmetry class as the stray-capacitance flag fixed in 0929c972:
        // reset() sets this but the constructor didn't, leaving it indeterminate until the
        // first reset() while LeakageInductance reads it on every calculation.
        _leakageInductanceMagneticFieldStrengthModel = MagneticFieldStrengthModels::BINNS_LAWRENSON;  // BINNS works best for leakage (no fringing)
        _reluctanceModel = defaults.reluctanceModelDefault;
        _coreTemperatureModel = defaults.coreTemperatureModelDefault;
        _coreThermalResistanceModel = defaults.coreThermalResistanceModelDefault;
        _windingSkinEffectLossesModel = WindingSkinEffectLossesModels::DOWELL;
        _windingProximityEffectLossesModel = WindingProximityEffectLossesModels::FERREIRA;
        _strayCapacitanceModel = StrayCapacitanceModels::ALBACH;
        _electricFieldOutputUnit = ElectricFieldOutputUnit::JOULES_PER_CUBIC_METER;
        _coilEnableUserWindingLossesModels = false;
        _coreAdviserMaximumMagneticsAfterFiltering = defaults.coreAdviserMaximumMagneticsAfterFiltering;
        _circuitSimulatorCoreNetworkFitThreads = 1;
    _effectiveParameterStandard = EffectiveParameterStandard::IEC_60205;
        
        // Circuit simulator curve-fitting mode read by AUTO (CircuitSimulatorExporterCurveFittingModes: 0 is ANALYTICAL)
        _circuitSimulatorCurveFittingMode = 0;
        _circuitSimulatorIncludeSaturation = false;  // Default to linear (no saturation)
        _circuitSimulatorCoreLossTopology = 1;  // Default to ROSANO
    }


namespace {
    void add_to_fingerprint(std::string& text, bool value) { text += value ? "1|" : "0|"; }
    void add_to_fingerprint(std::string& text, int value) { text += std::to_string(value) + "|"; }
    void add_to_fingerprint(std::string& text, size_t value) { text += std::to_string(value) + "|"; }
    void add_to_fingerprint(std::string& text, double value) {
        char buffer[40];
        std::snprintf(buffer, sizeof(buffer), "%.17g|", value);
        text += buffer;
    }
    void add_to_fingerprint(std::string& text, const std::string& value) { text += std::to_string(value.size()) + ":" + value + "|"; }
    void add_to_fingerprint(std::string& text, const std::map<std::string, double>& value) {
        text += std::to_string(value.size()) + "{";
        for (const auto& [key, number] : value) {
            add_to_fingerprint(text, key);
            add_to_fingerprint(text, number);
        }
    }
    template <typename T> requires std::is_enum_v<T>
    void add_to_fingerprint(std::string& text, T value) { text += std::to_string(static_cast<long long>(value)) + "|"; }
    template <typename T>
    void add_to_fingerprint(std::string& text, const std::vector<T>& value) {
        text += std::to_string(value.size()) + "[";
        for (const auto& element : value) {
            add_to_fingerprint(text, element);
        }
    }
    template <typename T>
    void add_to_fingerprint(std::string& text, const std::optional<T>& value) {
        if (!value) {
            text += "-|";
            return;
        }
        text += "+";
        add_to_fingerprint(text, value.value());
    }
}

    std::string Settings::fingerprint() const {
        std::string text;
        add_to_fingerprint(text, _useToroidalCores);
        add_to_fingerprint(text, _useConcentricCores);
        add_to_fingerprint(text, _inputsTrimHarmonics);
        add_to_fingerprint(text, _inputsNumberPointsSampledWaveforms);
        add_to_fingerprint(text, _inputsMaximumNumberPointsSampledImportedWaveforms);
        add_to_fingerprint(text, _magnetizingInductanceIncludeAirInductance);
        add_to_fingerprint(text, _coilAllowMarginTape);
        add_to_fingerprint(text, _coilAllowInsulatedWire);
        add_to_fingerprint(text, _coilFillSectionsWithMarginTape);
        add_to_fingerprint(text, _coilWindEvenIfNotFit);
        add_to_fingerprint(text, _coilDelimitAndCompact);
        add_to_fingerprint(text, _coilTryRewind);
        add_to_fingerprint(text, _coilIncludeAdditionalCoordinates);
        add_to_fingerprint(text, _coilEqualizeMargins);
        add_to_fingerprint(text, _coilOnlyOneTurnPerLayerInContiguousRectangular);
        add_to_fingerprint(text, _coilUseRealWindingGeometry);
        add_to_fingerprint(text, _coilRideShape);
        add_to_fingerprint(text, _coilLitzDeformation);
        add_to_fingerprint(text, _coilAllowCoatingSquish);
        add_to_fingerprint(text, _coilAllowHorizontalOverflow);
        add_to_fingerprint(text, _coilQuickBobbinGeneratePins);
        add_to_fingerprint(text, _coilConnectLeadsToPins);
        add_to_fingerprint(text, _coilQuickBobbinPinsOrientation);
        add_to_fingerprint(text, _toroidMounting);
        add_to_fingerprint(text, _coilMaximumLayersPlanar);
        add_to_fingerprint(text, _useOnlyCoresInStock);
        add_to_fingerprint(text, _usePowderCores);
        add_to_fingerprint(text, _corePerColumnWindingWindows);
        add_to_fingerprint(text, _coilAdviserAllowLateralPlacement);
        add_to_fingerprint(text, _coilAdviserSizeMagneticShunts);
        add_to_fingerprint(text, _coilAdviserMagneticShuntMaterial);
        add_to_fingerprint(text, _coilAdviserMagneticShuntGapToInnerColumn);
        add_to_fingerprint(text, _coilAdviserMagneticShuntGapToOuterColumn);
        add_to_fingerprint(text, _wireAdviserPenalizeOddLayerCount);
        add_to_fingerprint(text, _effectiveParameterStandard);
        add_to_fingerprint(text, _painterNumberPointsX);
        add_to_fingerprint(text, _painterNumberPointsY);
        add_to_fingerprint(text, _painterMirroringDimension);
        add_to_fingerprint(text, _painterMode);
        add_to_fingerprint(text, _painterLogarithmicScale);
        add_to_fingerprint(text, _painterIncludeFringing);
        add_to_fingerprint(text, _painterDrawSpacer);
        add_to_fingerprint(text, _painterWholeSection);
        add_to_fingerprint(text, _painterShowColorBar);
        add_to_fingerprint(text, _painterSimpleLitz);
        add_to_fingerprint(text, _painterAdvancedLitz);
        add_to_fingerprint(text, _painterMaximumValueColorbar);
        add_to_fingerprint(text, _painterMinimumValueColorbar);
        add_to_fingerprint(text, _painterColorFerrite);
        add_to_fingerprint(text, _painterColorBobbin);
        add_to_fingerprint(text, _painterColorCopper);
        add_to_fingerprint(text, _painterColorInsulation);
        add_to_fingerprint(text, _painterColorFr4);
        add_to_fingerprint(text, _painterColorEnamel);
        add_to_fingerprint(text, _painterColorFEP);
        add_to_fingerprint(text, _painterColorETFE);
        add_to_fingerprint(text, _painterColorTCA);
        add_to_fingerprint(text, _painterColorPFA);
        add_to_fingerprint(text, _painterColorSilk);
        add_to_fingerprint(text, _painterColorMargin);
        add_to_fingerprint(text, _painterColorSpacer);
        add_to_fingerprint(text, _painterColorShunt);
        add_to_fingerprint(text, _painterColorCopperOverlap);
        add_to_fingerprint(text, _painterColorLines);
        add_to_fingerprint(text, _painterColorText);
        add_to_fingerprint(text, _painterColorCurrentDensity);
        add_to_fingerprint(text, _painterCciCoordinatesPath);
        add_to_fingerprint(text, _coilLeadBendRadiusFactor);
        add_to_fingerprint(text, _coilLeadMinimumBendRadius);
        add_to_fingerprint(text, _painterColorMagneticFieldMinimum);
        add_to_fingerprint(text, _painterColorMagneticFieldMaximum);
        add_to_fingerprint(text, _painterMagneticFieldStrengthModel);
        add_to_fingerprint(text, _magneticFieldNumberPointsX);
        add_to_fingerprint(text, _magneticFieldNumberPointsY);
        add_to_fingerprint(text, _magneticFieldMirroringDimension);
        add_to_fingerprint(text, _magneticFieldMirroringCompleteCells);
        add_to_fingerprint(text, _magneticFieldMirroringNeutralCells);
        add_to_fingerprint(text, _windingLossesModelSet);
        add_to_fingerprint(text, _magneticFieldIncludeFringing);
        add_to_fingerprint(text, _coilMesherInsideTurnsFactor);
        add_to_fingerprint(text, _leakageInductanceGridAutoScaling);
        add_to_fingerprint(text, _leakageInductanceGridPrecisionLevelPlanar);
        add_to_fingerprint(text, _leakageInductanceGridPrecisionLevelWound);
        add_to_fingerprint(text, _coilAdviserMaximumNumberWires);
        add_to_fingerprint(text, _coreAdviserIncludeStacks);
        add_to_fingerprint(text, _coreAdviserIncludeDistributedGaps);
        add_to_fingerprint(text, _coreAdviserIncludeMargin);
        add_to_fingerprint(text, _coreAdviserEnableIntermediatePruning);
        add_to_fingerprint(text, _coreAdviserMaximumMagneticsAfterFiltering);
        add_to_fingerprint(text, _coreAdviserEnableTemperatureFilter);
        add_to_fingerprint(text, _coreAdviserMaximumTemperature);
        add_to_fingerprint(text, _coreAdviserSaturationMargin);
        add_to_fingerprint(text, _coreAdviserSaturationDeratingTemperature);
        add_to_fingerprint(text, _thermalNetworkStrictGeometry);
        add_to_fingerprint(text, _allowMaterialDataExtrapolation);
        add_to_fingerprint(text, _allowCorePastMagnetisationCurve);
        add_to_fingerprint(text, _simulatorLossTemperatureLoop);
        add_to_fingerprint(text, _simulatorSkipLeakageInductance);
        add_to_fingerprint(text, _gappingStrategy);
        add_to_fingerprint(text, _wireAdviserIncludePlanar);
        add_to_fingerprint(text, _wireAdviserIncludeFoil);
        add_to_fingerprint(text, _wireAdviserIncludeRectangular);
        add_to_fingerprint(text, _wireAdviserIncludeLitz);
        add_to_fingerprint(text, _wireAdviserIncludeRound);
        add_to_fingerprint(text, _wireAdviserAllowRectangularInToroidalCores);
        add_to_fingerprint(text, _preferredWireStandard);
        add_to_fingerprint(text, _harmonicAmplitudeThresholdQuickMode);
        add_to_fingerprint(text, _harmonicAmplitudeThreshold);
        add_to_fingerprint(text, _windingLossesHarmonicTolerance);
        add_to_fingerprint(text, _magneticFieldTurnSumsCacheBytes);
        add_to_fingerprint(text, _coreLossesModelNames);
        add_to_fingerprint(text, _coreLossesRequestedModel);
        add_to_fingerprint(text, _coreLossesDcBiasEnabled);
        add_to_fingerprint(text, _coreLossesFluxDensityDistribution);
        add_to_fingerprint(text, _magneticFieldStrengthModel);
        add_to_fingerprint(text, _magneticFieldStrengthFringingEffectModel);
        add_to_fingerprint(text, _leakageInductanceMagneticFieldStrengthModel);
        add_to_fingerprint(text, _reluctanceModel);
        add_to_fingerprint(text, _coreTemperatureModel);
        add_to_fingerprint(text, _coreThermalResistanceModel);
        add_to_fingerprint(text, _windingSkinEffectLossesModel);
        add_to_fingerprint(text, _windingProximityEffectLossesModel);
        add_to_fingerprint(text, _strayCapacitanceModel);
        add_to_fingerprint(text, _electricFieldOutputUnit);
        add_to_fingerprint(text, _coilEnableUserWindingLossesModels);
        add_to_fingerprint(text, _circuitSimulatorCurveFittingMode);
        add_to_fingerprint(text, _circuitSimulatorIncludeSaturation);
        add_to_fingerprint(text, _circuitSimulatorIncludeMutualResistance);
        add_to_fingerprint(text, _circuitSimulatorIncludeStrayCapacitance);
        add_to_fingerprint(text, _circuitSimulatorIncludeSteinmetzCoreLoss);
        add_to_fingerprint(text, _circuitSimulatorAutomaticBehaviouralCoreLoss);
        add_to_fingerprint(text, _circuitSimulatorCoreLossTopology);
        add_to_fingerprint(text, _verbose);
        add_to_fingerprint(text, _preferredCoreMaterialFerriteManufacturer);
        add_to_fingerprint(text, _preferredCoreMaterialPowderManufacturer);
        add_to_fingerprint(text, _coreCrossReferencerAllowDifferentCoreMaterialType);
        add_to_fingerprint(text, _useProprietaryMaterials);
        add_to_fingerprint(text, _debug);
        return text;
    }

    void Settings::reset() {
        // Capture the core-catalog filter settings before restoring defaults: the
        // core/shape databases are lazily loaded under whatever these settings were
        // at first access, so if any of them changes here the cached catalog is
        // stale and must be invalidated (see set_use_toroidal_cores). reset()
        // assigns the members directly rather than through the setters, so it has
        // to do the invalidation itself.
        bool previousToroidalCores = _useToroidalCores;
        bool previousConcentricCores = _useConcentricCores;
        bool previousOnlyCoresInStock = _useOnlyCoresInStock;

        _useToroidalCores = true;
        _useConcentricCores = true;

        _inputsTrimHarmonics = true;

        _inputsNumberPointsSampledWaveforms = Constants().numberPointsSampledWaveforms;
        _inputsMaximumNumberPointsSampledImportedWaveforms = Constants().maximumNumberPointsSampledImportedWaveforms;

        _magnetizingInductanceIncludeAirInductance = false;

        _coilAllowMarginTape = true;
        _coilAllowInsulatedWire = true;
        _coilFillSectionsWithMarginTape = false;
        _coilWindEvenIfNotFit = false;
        _coilDelimitAndCompact = true;
        _coilTryRewind = true;
        _coilIncludeAdditionalCoordinates = true;
        _coilEqualizeMargins = true;
        _coilOnlyOneTurnPerLayerInContiguousRectangular = false;
        _coilUseRealWindingGeometry = false;
        _coilRideShape = RideShape::LOCAL_BUMP;
        _coilLitzDeformation = false;
        _coilAllowCoatingSquish = false;
        _coilAllowHorizontalOverflow = false;
        _coilQuickBobbinGeneratePins = false;
        _coilConnectLeadsToPins = false;
        _coilQuickBobbinPinsOrientation = OrientationEnum::VERTICAL;
        _toroidMounting = OrientationEnum::VERTICAL;
        _coilMaximumLayersPlanar = 32;

        _useOnlyCoresInStock = true;
        _usePowderCores = true;
        _corePerColumnWindingWindows = false;
        _coilAdviserAllowLateralPlacement = false;
        _coilAdviserSizeMagneticShunts = false;
        _coilAdviserMagneticShuntMaterial = "";
        _coilAdviserMagneticShuntGapToInnerColumn = std::nullopt;
        _coilAdviserMagneticShuntGapToOuterColumn = std::nullopt;
        _wireAdviserPenalizeOddLayerCount = false;
        _gappingStrategy = GappingOptimizationStrategy::SIMPLE;
    _effectiveParameterStandard = EffectiveParameterStandard::IEC_60205;

        _painterNumberPointsX = 25;
        _painterNumberPointsY = 50;
        _painterMirroringDimension = Defaults().magneticFieldMirroringDimension;
        _painterMode = PainterModes::CONTOUR;
        _painterLogarithmicScale = false;
        _painterIncludeFringing = true;
        _painterDrawSpacer = true;
        _painterWholeSection = false;
        _painterShowColorBar = false;
        _painterSimpleLitz = true;
        _painterAdvancedLitz = false;
        _painterMaximumValueColorbar = std::nullopt;
        _painterMinimumValueColorbar = std::nullopt;
        _painterColorFerrite = "0x7b7c7d";
        _painterColorBobbin = "0x539796";
        _painterColorCopper = "0xb87333";
        _painterColorInsulation = "0xfff05b";
        _painterColorFr4 = "0x008000";
        _painterColorMargin = "0xfff05b";
        _painterColorEnamel = "0xc63032";
        _painterColorFEP = "0x252525";
        _painterColorETFE = "0xb42811";
        _painterColorTCA = "0x696969";
        _painterColorPFA = "0xedbe1c";
        _painterColorSilk = "0xe7e7e8";
        _painterColorSpacer = "0x3b3b3b";
        _painterColorShunt = "0x6a5acd";
        _painterColorCopperOverlap = "0xff0000";
        _painterColorLines = "0x010000";
        _painterColorText = "0x000000";
        _painterColorCurrentDensity = "0x0892D0";
        _painterCciCoordinatesPath = std::nullopt;  // resolved at use time, see get_painter_cci_coordinates_path
        // ABT #1172: these MUST be reset. They are consumer-declared geometry, and leaking one
        // test's bend radius into the next silently moves every pin run that follows — the same
        // leak this reset() was extended for before (adviser settings, ABT #842).
        _coilLeadBendRadiusFactor = std::nullopt;
        _coilLeadMinimumBendRadius = std::nullopt;
        _painterColorMagneticFieldMinimum = "0x2b35f5";
        _painterColorMagneticFieldMaximum = "0xe84922";
        _painterMagneticFieldStrengthModel = std::nullopt;

        _magneticFieldNumberPointsX = 25;
        _magneticFieldNumberPointsY = 50;
        _magneticFieldMirroringDimension = Defaults().magneticFieldMirroringDimension;
        _maximumThreads = 8;
        _magneticFieldMirroringCompleteCells = false;
        _magneticFieldMirroringNeutralCells = false;
        _windingLossesModelSet = WindingLossesModelSets::CUSTOM;
        _magneticFieldIncludeFringing = true;

        _coilMesherInsideTurnsFactor = 1.05;

        _leakageInductanceGridAutoScaling = true;
        _leakageInductanceGridPrecisionLevelPlanar = 1;
        _leakageInductanceGridPrecisionLevelWound = 1;
        
        _coilAdviserMaximumNumberWires = 30;  // OPTIMIZATION: Reduced from 100 to 30 for web frontend performance
        _coreAdviserIncludeStacks = true;
        _coreAdviserIncludeDistributedGaps = true;
        _coreAdviserIncludeMargin = false;
        _coreAdviserEnableIntermediatePruning = true;
        _coreAdviserMaximumMagneticsAfterFiltering = Defaults().coreAdviserMaximumMagneticsAfterFiltering;
        _circuitSimulatorCoreNetworkFitThreads = 1;
        // These must be reset too: a test that enables the temperature filter with
        // a low limit (e.g. Test_CoreAdviser_Temperature_Filter sets a thermally
        // impossible 24 °C) otherwise leaks "reject every core" into every later
        // adviser run, which returns 0 candidates. Restore to header defaults.
        _coreAdviserEnableTemperatureFilter = true;
        _coreAdviserMaximumTemperature = 130.0;
        _coreAdviserSaturationMargin = 1.2;
        _coreAdviserSaturationDeratingTemperature = 100.0;

        _thermalNetworkStrictGeometry = true;
        // Alf, 2026-10-25: user/MAS data extrapolates with a WARNING; advisers never (barrier).
        _allowMaterialDataExtrapolation = true;
        // Alf, 2026-11-20: a user/MAS design driven past its magnetisation curve is calculated with a WARNING.
        _allowCorePastMagnetisationCurve = true;
        _simulatorLossTemperatureLoop = true;
        _simulatorSkipLeakageInductance = false;

        _wireAdviserIncludePlanar = false;
        _wireAdviserIncludeFoil = false;
        _wireAdviserIncludeRectangular = true;
        _wireAdviserIncludeLitz = true;
        _wireAdviserIncludeRound = true;
        _wireAdviserAllowRectangularInToroidalCores = false;
        _preferredWireStandard = std::nullopt;

        _harmonicAmplitudeThresholdQuickMode = true;
        _harmonicAmplitudeThreshold = Defaults().harmonicAmplitudeThreshold;
        _windingLossesHarmonicTolerance = Defaults().windingLossesHarmonicTolerance;
        _magneticFieldTurnSumsCacheBytes = 64 * 1024 * 1024;

        _verbose = false;

        _preferredCoreMaterialFerriteManufacturer = "Fair-Rite";
        _preferredCoreMaterialPowderManufacturer = "Micrometals";

        _coreCrossReferencerAllowDifferentCoreMaterialType = false;
        _useProprietaryMaterials = false;

        // Reset centralized model configuration to defaults
        _magneticFieldStrengthModel = Defaults().magneticFieldStrengthModelDefault;
        _magneticFieldStrengthFringingEffectModel = Defaults().magneticFieldStrengthFringingEffectModelDefault;
        _leakageInductanceMagneticFieldStrengthModel = MagneticFieldStrengthModels::BINNS_LAWRENSON;  // BINNS works best for leakage (no fringing)
        _reluctanceModel = Defaults().reluctanceModelDefault;
        _coreTemperatureModel = Defaults().coreTemperatureModelDefault;
        _coreThermalResistanceModel = Defaults().coreThermalResistanceModelDefault;
        _windingSkinEffectLossesModel = WindingSkinEffectLossesModels::DOWELL;
        _windingProximityEffectLossesModel = WindingProximityEffectLossesModels::FERREIRA;
        _strayCapacitanceModel = StrayCapacitanceModels::ALBACH;
        _electricFieldOutputUnit = ElectricFieldOutputUnit::JOULES_PER_CUBIC_METER;

        _coilEnableUserWindingLossesModels = false;

        // Previously these survived reset(), leaking setter state across
        // tests/sessions (one cause of order-dependent adviser test results)
        _coreLossesModelNames = {Defaults().coreLossesModelDefault, CoreLossesModels::PROPRIETARY, CoreLossesModels::LOSS_FACTOR, CoreLossesModels::LOSS_FACTOR_HYSTERESIS, CoreLossesModels::STEINMETZ, CoreLossesModels::ROSHEN};
        _coreLossesRequestedModel = std::nullopt;
        _coreLossesDcBiasEnabled = true;
        _coreLossesFluxDensityDistribution = CoreLossesFluxDensityDistribution::EFFECTIVE_PARAMETERS;
        _circuitSimulatorCurveFittingMode = 0;
        _circuitSimulatorIncludeSaturation = false;
        _circuitSimulatorIncludeMutualResistance = false;
        _circuitSimulatorIncludeStrayCapacitance = true;
        _circuitSimulatorIncludeSteinmetzCoreLoss = false;
        _circuitSimulatorAutomaticBehaviouralCoreLoss = true;
        _circuitSimulatorCoreLossTopology = 1;

        if (previousToroidalCores != _useToroidalCores
                || previousConcentricCores != _useConcentricCores
                || previousOnlyCoresInStock != _useOnlyCoresInStock) {
            clear_loaded_cores();
            clear_loaded_core_shapes();
        }
    }

    bool Settings::get_verbose() const {
        return _verbose;
    }
    void Settings::set_verbose(bool value) {
        _verbose = value;
    }

    bool Settings::get_use_toroidal_cores() const {
        return _useToroidalCores;
    }
    void Settings::set_use_toroidal_cores(bool value) {
        // NOTE: deliberately does NOT invalidate the cached core/shape catalogs.
        // Many callers (and tests) load the catalog, flip this flag, then read the
        // already-loaded global database; clearing here would empty it under them.
        // Cache invalidation happens at safe boundaries instead — Settings::reset()
        // and the adviser's controlled clear points (MagneticAdviser's
        // CoreFilterSettingsRestorer). Code needing a re-filtered catalog after a
        // toggle must clear the relevant database explicitly.
        _useToroidalCores = value;
    }

    bool Settings::get_use_concentric_cores() const {
        return _useConcentricCores;
    }
    void Settings::set_use_concentric_cores(bool value) {
        // See set_use_toroidal_cores: no implicit cache invalidation (would empty
        // the catalog under callers that load-then-toggle-then-read).
        _useConcentricCores = value;
    }

    bool Settings::get_inputs_trim_harmonics() const {
        return _inputsTrimHarmonics;
    }
    void Settings::set_inputs_trim_harmonics(bool value) {
        _inputsTrimHarmonics = value;
    }

    size_t Settings::get_inputs_number_points_sampled_waveforms() const {
        return _inputsNumberPointsSampledWaveforms;
    }
    void Settings::set_inputs_number_points_sampled_waveforms(size_t value) {
        _inputsNumberPointsSampledWaveforms = value;
    }

    size_t Settings::get_inputs_maximum_number_points_sampled_imported_waveforms() const {
        return _inputsMaximumNumberPointsSampledImportedWaveforms;
    }
    void Settings::set_inputs_maximum_number_points_sampled_imported_waveforms(size_t value) {
        if (value < 2 || (value & (value - 1)) != 0) {
            throw std::invalid_argument("The maximum number of samples per period of an imported waveform must be a power of 2 (the FFT needs one), got " + std::to_string(value));
        }
        _inputsMaximumNumberPointsSampledImportedWaveforms = value;
    }

    bool Settings::get_magnetizing_inductance_include_air_inductance() const {
        return _magnetizingInductanceIncludeAirInductance;
    }
    void Settings::set_magnetizing_inductance_include_air_inductance(bool value) {
        _magnetizingInductanceIncludeAirInductance = value;
    }

    bool Settings::get_coil_allow_margin_tape() const {
        return _coilAllowMarginTape;
    }
    void Settings::set_coil_allow_margin_tape(bool value) {
        _coilAllowMarginTape = value;
    }

    bool Settings::get_coil_allow_insulated_wire() const {
        return _coilAllowInsulatedWire;
    }
    void Settings::set_coil_allow_insulated_wire(bool value) {
        _coilAllowInsulatedWire = value;
    }

    bool Settings::get_coil_fill_sections_with_margin_tape() const {
        return _coilFillSectionsWithMarginTape;
    }
    void Settings::set_coil_fill_sections_with_margin_tape(bool value) {
        _coilFillSectionsWithMarginTape = value;
    }

    bool Settings::get_coil_wind_even_if_not_fit() const {
        return _coilWindEvenIfNotFit;
    }
    void Settings::set_coil_wind_even_if_not_fit(bool value) {
        _coilWindEvenIfNotFit = value;
    }

    bool Settings::get_coil_delimit_and_compact() const {
        return _coilDelimitAndCompact;
    }
    void Settings::set_coil_delimit_and_compact(bool value) {
        _coilDelimitAndCompact = value;
    }

    bool Settings::get_coil_try_rewind() const {
        return _coilTryRewind;
    }
    void Settings::set_coil_try_rewind(bool value) {
        _coilTryRewind = value;
    }

    bool Settings::get_coil_include_additional_coordinates() const {
        return _coilIncludeAdditionalCoordinates;
    }
    void Settings::set_coil_include_additional_coordinates(bool value) {
        _coilIncludeAdditionalCoordinates = value;
    }

    bool Settings::get_coil_equalize_margins() const {
        return _coilEqualizeMargins;
    }
    void Settings::set_coil_equalize_margins(bool value) {
        _coilEqualizeMargins = value;
    }

    bool Settings::get_coil_only_one_turn_per_layer_in_contiguous_rectangular() const {
        return _coilOnlyOneTurnPerLayerInContiguousRectangular;
    }
    void Settings::set_coil_only_one_turn_per_layer_in_contiguous_rectangular(bool value) {
        _coilOnlyOneTurnPerLayerInContiguousRectangular = value;
    }

    bool Settings::get_coil_use_real_winding_geometry() const {
        return _coilUseRealWindingGeometry;
    }
    void Settings::set_coil_use_real_winding_geometry(bool value) {
        _coilUseRealWindingGeometry = value;
    }
    RideShape Settings::get_coil_ride_shape() const {
        return _coilRideShape;
    }
    void Settings::set_coil_ride_shape(RideShape value) {
        _coilRideShape = value;
    }
    bool Settings::get_coil_litz_deformation() const {
        return _coilLitzDeformation;
    }
    void Settings::set_coil_litz_deformation(bool value) {
        _coilLitzDeformation = value;
    }

    bool Settings::get_coil_allow_coating_squish() const {
        return _coilAllowCoatingSquish;
    }
    void Settings::set_coil_allow_coating_squish(bool value) {
        _coilAllowCoatingSquish = value;
    }

    bool Settings::get_coil_allow_horizontal_overflow() const {
        return _coilAllowHorizontalOverflow;
    }
    void Settings::set_coil_allow_horizontal_overflow(bool value) {
        _coilAllowHorizontalOverflow = value;
    }

    bool Settings::get_coil_connect_leads_to_pins() const {
        return _coilConnectLeadsToPins;
    }
    void Settings::set_coil_connect_leads_to_pins(bool value) {
        _coilConnectLeadsToPins = value;
    }

    bool Settings::get_coil_quick_bobbin_generate_pins() const {
        return _coilQuickBobbinGeneratePins;
    }
    void Settings::set_coil_quick_bobbin_generate_pins(bool value) {
        _coilQuickBobbinGeneratePins = value;
    }
    OrientationEnum Settings::get_coil_quick_bobbin_pins_orientation() const {
        return _coilQuickBobbinPinsOrientation;
    }
    void Settings::set_coil_quick_bobbin_pins_orientation(OrientationEnum value) {
        _coilQuickBobbinPinsOrientation = value;
    }
    OrientationEnum Settings::get_toroid_mounting() const {
        return _toroidMounting;
    }
    void Settings::set_toroid_mounting(OrientationEnum value) {
        _toroidMounting = value;
    }

    size_t Settings::get_coil_maximum_layers_planar() const {
        return _coilMaximumLayersPlanar;
    }
    void Settings::set_coil_maximum_layers_planar(size_t value) {
        _coilMaximumLayersPlanar = value;
    }

    bool Settings::get_use_only_cores_in_stock() const {
        return _useOnlyCoresInStock;
    }
    void Settings::set_use_only_cores_in_stock(bool value) {
        _useOnlyCoresInStock = value;
    }

    bool Settings::get_use_powder_cores() const {
        return _usePowderCores;
    }
    void Settings::set_use_powder_cores(bool value) {
        _usePowderCores = value;
    }

    bool Settings::get_core_per_column_winding_windows() const {
        return _corePerColumnWindingWindows;
    }
    void Settings::set_core_per_column_winding_windows(bool value) {
        _corePerColumnWindingWindows = value;
    }

    bool Settings::get_coil_adviser_allow_lateral_placement() const {
        return _coilAdviserAllowLateralPlacement;
    }
    void Settings::set_coil_adviser_allow_lateral_placement(bool value) {
        _coilAdviserAllowLateralPlacement = value;
    }

    bool Settings::get_coil_adviser_size_magnetic_shunts() const {
        return _coilAdviserSizeMagneticShunts;
    }
    void Settings::set_coil_adviser_size_magnetic_shunts(bool value) {
        _coilAdviserSizeMagneticShunts = value;
    }
    std::string Settings::get_coil_adviser_magnetic_shunt_material() const {
        return _coilAdviserMagneticShuntMaterial;
    }
    void Settings::set_coil_adviser_magnetic_shunt_material(std::string value) {
        _coilAdviserMagneticShuntMaterial = value;
    }
    std::optional<double> Settings::get_coil_adviser_magnetic_shunt_gap_to_inner_column() const {
        return _coilAdviserMagneticShuntGapToInnerColumn;
    }
    void Settings::set_coil_adviser_magnetic_shunt_gap_to_inner_column(std::optional<double> value) {
        _coilAdviserMagneticShuntGapToInnerColumn = value;
    }
    std::optional<double> Settings::get_coil_adviser_magnetic_shunt_gap_to_outer_column() const {
        return _coilAdviserMagneticShuntGapToOuterColumn;
    }
    void Settings::set_coil_adviser_magnetic_shunt_gap_to_outer_column(std::optional<double> value) {
        _coilAdviserMagneticShuntGapToOuterColumn = value;
    }

    bool Settings::get_wire_adviser_penalize_odd_layer_count() const {
        return _wireAdviserPenalizeOddLayerCount;
    }
    void Settings::set_wire_adviser_penalize_odd_layer_count(bool value) {
        _wireAdviserPenalizeOddLayerCount = value;
    }

    EffectiveParameterStandard Settings::get_effective_parameter_standard() const {
        return _effectiveParameterStandard;
    }
    void Settings::set_effective_parameter_standard(EffectiveParameterStandard value) {
        _effectiveParameterStandard = value;
    }

    size_t Settings::get_painter_number_points_x() const {
        return _painterNumberPointsX;
    }
    void Settings::set_painter_number_points_x(size_t value) {
        _painterNumberPointsX = value;
    }

    size_t Settings::get_painter_number_points_y() const {
        return _painterNumberPointsY;
    }
    void Settings::set_painter_number_points_y(size_t value) {
        _painterNumberPointsY = value;
    }

    PainterModes Settings::get_painter_mode() const {
        return _painterMode;
    }
    void Settings::set_painter_mode(PainterModes value) {
        _painterMode = value;
    }

    bool Settings::get_painter_logarithmic_scale() const {
        return _painterLogarithmicScale;
    }
    void Settings::set_painter_logarithmic_scale(bool value) {
        _painterLogarithmicScale = value;
    }

    bool Settings::get_painter_include_fringing() const {
        return _painterIncludeFringing;
    }
    void Settings::set_painter_include_fringing(bool value) {
        _painterIncludeFringing = value;
    }

    bool Settings::get_painter_draw_spacer() const {
        return _painterDrawSpacer;
    }
    void Settings::set_painter_draw_spacer(bool value) {
        _painterDrawSpacer = value;
    }

    bool Settings::get_painter_show_color_bar() const {
        return _painterShowColorBar;
    }
    void Settings::set_painter_show_color_bar(bool value) {
        _painterShowColorBar = value;
    }
    bool Settings::get_painter_whole_section() const {
        return _painterWholeSection;
    }
    void Settings::set_painter_whole_section(bool value) {
        _painterWholeSection = value;
    }

    bool Settings::get_painter_simple_litz() const {
        return _painterSimpleLitz;
    }
    void Settings::set_painter_simple_litz(bool value) {
        _painterSimpleLitz = value;
    }

    bool Settings::get_painter_advanced_litz() const {
        return _painterAdvancedLitz;
    }
    void Settings::set_painter_advanced_litz(bool value) {
        _painterAdvancedLitz = value;
    }

    std::optional<double> Settings::get_painter_maximum_value_colorbar() const {
        return _painterMaximumValueColorbar;
    }
    void Settings::set_painter_maximum_value_colorbar(std::optional<double> value) {
        _painterMaximumValueColorbar = value;
    }

    std::optional<double> Settings::get_painter_minimum_value_colorbar() const {
        return _painterMinimumValueColorbar;
    }
    void Settings::set_painter_minimum_value_colorbar(std::optional<double> value) {
        _painterMinimumValueColorbar = value;
    }

    std::string Settings::get_painter_color_ferrite() const {
        return _painterColorFerrite;
    }
    void Settings::set_painter_color_ferrite(std::string value) {
        _painterColorFerrite = value;
    }

    std::string Settings::get_painter_color_bobbin() const {
        return _painterColorBobbin;
    }
    void Settings::set_painter_color_bobbin(std::string value) {
        _painterColorBobbin = value;
    }

    std::string Settings::get_painter_color_copper() const {
        return _painterColorCopper;
    }
    void Settings::set_painter_color_copper(std::string value) {
        _painterColorCopper = value;
    }

    std::string Settings::get_painter_color_insulation() const {
        return _painterColorInsulation;
    }
    void Settings::set_painter_color_insulation(std::string value) {
        _painterColorInsulation = value;
    }

    std::string Settings::get_painter_color_fr4() const {
        return _painterColorFr4;
    }
    void Settings::set_painter_color_fr4(std::string value) {
        _painterColorFr4 = value;
    }

    std::string Settings::get_painter_color_margin() const {
        return _painterColorMargin;
    }
    void Settings::set_painter_color_margin(std::string value) {
        _painterColorMargin = value;
    }

    std::string Settings::get_painter_color_spacer() const {
        return _painterColorSpacer;
    }
    void Settings::set_painter_color_spacer(std::string value) {
        _painterColorSpacer = value;
    }

    std::string Settings::get_painter_color_shunt() const {
        return _painterColorShunt;
    }
    void Settings::set_painter_color_shunt(std::string value) {
        _painterColorShunt = value;
    }

    std::string Settings::get_painter_color_copper_overlap() const {
        return _painterColorCopperOverlap;
    }
    void Settings::set_painter_color_copper_overlap(std::string value) {
        _painterColorCopperOverlap = value;
    }

    std::string Settings::get_painter_color_lines() const {
        return _painterColorLines;
    }
    void Settings::set_painter_color_lines(std::string value) {
        _painterColorLines = value;
    }

    std::string Settings::get_painter_color_text() const {
        return _painterColorText;
    }
    void Settings::set_painter_color_text(std::string value) {
        _painterColorText = value;
    }

    std::optional<std::string> Settings::try_get_painter_cci_coordinates_path() const {
        // Resolution order (first hit wins). Note the painter itself no longer
        // reads coordinate FILES for N <= 1000 strands — those are embedded at
        // build time (CciCoordinatesData) — so this path only matters to
        // consumers that explicitly ask for the on-disk coordinate catalog.
        //
        // 1) Explicit set_painter_cci_coordinates_path() — caller's word is law.
        if (_painterCciCoordinatesPath) {
            return _painterCciCoordinatesPath.value();
        }
        auto withTrailingSeparator = [](std::string path) {
            if (!path.empty() && path.back() != '/' && path.back() != '\\') {
                path.push_back('/');
            }
            return path;
        };
        // 2) Environment override for relocated installs (wheels, prod hosts).
        //    Pointing it at a missing directory is a hard error, not a fallthrough.
        if (const char* environmentPath = std::getenv("MKF_CCI_COORDINATES_PATH")) {
            if (!std::filesystem::is_directory(environmentPath)) {
                throw std::runtime_error(
                    "MKF_CCI_COORDINATES_PATH is set to '" + std::string(environmentPath) +
                    "' but that is not an existing directory.");
            }
            return withTrailingSeparator(environmentPath);
        }
        // 3) Dev checkout: <this file's dir>/../../cci_coords/coordinates/ —
        //    the historical default, but now only if it actually exists on THIS
        //    machine (the old code baked the BUILD machine's absolute path into
        //    the value, breaking relocated wheels/WASM).
        const std::string selfFilePath = std::source_location::current().file_name();
        auto lastSeparator = selfFilePath.find_last_of("/\\");
        if (lastSeparator != std::string::npos) {
            std::string sourceCandidate =
                selfFilePath.substr(0, lastSeparator) + "/../../cci_coords/coordinates/";
            if (std::filesystem::is_directory(sourceCandidate)) {
                return sourceCandidate;
            }
        }
        // 4) Current working directory.
        std::string cwdCandidate = "cci_coords/coordinates/";
        if (std::filesystem::is_directory(cwdCandidate)) {
            return withTrailingSeparator(std::filesystem::absolute(cwdCandidate).string());
        }
        // 5) Nothing resolved. The caller decides whether that is fatal:
        //    get_painter_cci_coordinates_path() throws, this one reports absence.
        return std::nullopt;
    }

    std::string Settings::get_painter_cci_coordinates_path() const {
        auto path = try_get_painter_cci_coordinates_path();
        if (!path) {
            // Loudly refuse to guess — for consumers that genuinely need the catalog.
            throw std::runtime_error(
                "CCI coordinates directory not found. Set it explicitly with "
                "set_painter_cci_coordinates_path(), export MKF_CCI_COORDINATES_PATH, or run "
                "from a directory containing cci_coords/coordinates/. (Strand counts up to "
                "1000 use build-time embedded coordinates and do not need this path.)");
        }
        return path.value();
    }
    std::optional<double> Settings::get_coil_lead_bend_radius_factor() const {
        return _coilLeadBendRadiusFactor;
    }
    void Settings::set_coil_lead_bend_radius_factor(std::optional<double> value) {
        if (value && !(value.value() >= 1.0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "The lead bend radius factor multiplies the wire's own coated radius, so it cannot be "
                "below 1: a centreline bend tighter than the wire radius is not a bend a wire can take "
                "(and OCC cannot sweep it -- it degenerates to a horn torus). Got " +
                std::to_string(value.value()));
        }
        _coilLeadBendRadiusFactor = value;
    }

    std::optional<double> Settings::get_coil_lead_minimum_bend_radius() const {
        return _coilLeadMinimumBendRadius;
    }
    void Settings::set_coil_lead_minimum_bend_radius(std::optional<double> value) {
        if (value && !(value.value() > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "The minimum lead bend radius is a length in metres and must be positive, got " +
                std::to_string(value.value()));
        }
        _coilLeadMinimumBendRadius = value;
    }

    double Settings::resolve_lead_bend_radius(double coatedRadius) {
        if (!(coatedRadius > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                "A lead needs a positive coated radius to plan its bends, got " + std::to_string(coatedRadius));
        }
        auto& settings = Settings::GetInstance();
        const auto factor = settings.get_coil_lead_bend_radius_factor();
        const auto minimum = settings.get_coil_lead_minimum_bend_radius();
        if (!factor && !minimum) {
            // Nothing declared: plan SHARP corners, which is what MKF has always done. No invented
            // default -- the route records this radius, so a consumer drawing a rounded corner sees
            // that MKF did not plan for one and can refuse (ABT #1172).
            return coatedRadius;
        }
        double radius = factor ? factor.value() * coatedRadius : coatedRadius;
        if (minimum) {
            radius = std::max(radius, minimum.value());
        }
        return radius;
    }

    double Settings::lead_leg_clearance(double sweptRadius, double bendRadius, double turnAngle) {
        // ABT #1172. Two legs meet at an obstacle edge with the edge on the bisector. For a
        // centreline bend of radius R with each leg a distance d from its face, the arc centre
        // sits (R - d) / sin(theta/2) beyond the edge and the arc's closest approach to it is
        //     R - (R - d) / sin(theta/2)
        // so keeping the copper clear by its own radius requires
        //     d >= R - (R - r) sin(theta/2)
        // At theta = 90 degrees this is d >= R - (R - r)/sqrt(2), and at R = r it collapses to
        // d >= r, the sharp-corner geometry. theta is the angle BETWEEN the legs. r is the radius
        // the corner SWEEPS (the sleeve's when sleeved), R the lead's planned bend (ABT #1296,
        // Coil::lead_bend_radius).
        if (!(turnAngle > 0) || !(turnAngle < std::numbers::pi)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "A lead corner turns through an angle strictly between 0 and pi, got " + std::to_string(turnAngle));
        }
        if (!(sweptRadius > 0) || !(bendRadius >= sweptRadius)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "A lead corner's centreline bend radius cannot be below the radius it sweeps: bend " +
                std::to_string(bendRadius) + " m, swept " + std::to_string(sweptRadius) + " m");
        }
        return bendRadius - (bendRadius - sweptRadius) * sin(turnAngle / 2);
    }

    void Settings::set_painter_cci_coordinates_path(std::string value) {
        _painterCciCoordinatesPath = value;
    }

    std::string Settings::get_painter_color_enamel() const {
        return _painterColorEnamel;
    }

    void Settings::set_painter_color_enamel(std::string value) {
        _painterColorEnamel = value;
    }

    std::string Settings::get_painter_color_fep() const {
        return _painterColorFEP;
    }

    void Settings::set_painter_color_fep(std::string value) {
        _painterColorFEP = value;
    }

    std::string Settings::get_painter_color_etfe() const {
        return _painterColorETFE;
    }

    void Settings::set_painter_color_etfe(std::string value) {
        _painterColorETFE = value;
    }

    std::string Settings::get_painter_color_tca() const {
        return _painterColorTCA;
    }

    void Settings::set_painter_color_tca(std::string value) {
        _painterColorTCA = value;
    }

    std::string Settings::get_painter_color_pfa() const {
        return _painterColorPFA;
    }

    void Settings::set_painter_color_pfa(std::string value) {
        _painterColorPFA = value;
    }

    std::string Settings::get_painter_color_silk() const {
        return _painterColorSilk;
    }

    void Settings::set_painter_color_silk(std::string value) {
        _painterColorSilk = value;
    }

    std::string Settings::get_painter_color_current_density() const {
        return _painterColorCurrentDensity;
    }

    void Settings::set_painter_color_current_density(std::string value) {
        _painterColorCurrentDensity = value;
    }

    std::string Settings::get_painter_color_magnetic_field_minimum() const {
        return _painterColorMagneticFieldMinimum;
    }

    void Settings::set_painter_color_magnetic_field_minimum(std::string value) {
        _painterColorMagneticFieldMinimum = value;
    }

    std::string Settings::get_painter_color_magnetic_field_maximum() const {
        return _painterColorMagneticFieldMaximum;
    }

    void Settings::set_painter_color_magnetic_field_maximum(std::string value) {
        _painterColorMagneticFieldMaximum = value;
    }

    std::optional<MagneticFieldStrengthModels> Settings::get_painter_magnetic_field_strength_model() const {
        return _painterMagneticFieldStrengthModel;
    }
    void Settings::set_painter_magnetic_field_strength_model(std::optional<MagneticFieldStrengthModels> value) {
        _painterMagneticFieldStrengthModel = value;
    }

    int Settings::get_painter_mirroring_dimension() const {
        return _painterMirroringDimension;
    }
    void Settings::set_painter_mirroring_dimension(int value) {
        _painterMirroringDimension = value;
    }

    size_t Settings::get_magnetic_field_number_points_x() const {
        return _magneticFieldNumberPointsX;
    }
    void Settings::set_magnetic_field_number_points_x(size_t value) {
        _magneticFieldNumberPointsX = value;
    }

    size_t Settings::get_magnetic_field_number_points_y() const {
        return _magneticFieldNumberPointsY;
    }
    void Settings::set_magnetic_field_number_points_y(size_t value) {
        _magneticFieldNumberPointsY = value;
    }

    int Settings::get_magnetic_field_mirroring_dimension() const {
        return _magneticFieldMirroringDimension;
    }
    void Settings::set_magnetic_field_mirroring_dimension(int value) {
        _magneticFieldMirroringDimension = value;
    }

    size_t Settings::get_maximum_threads() const {
        return _maximumThreads;
    }
    void Settings::set_maximum_threads(size_t value) {
        if (value < 1) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Settings: maximum threads must be at least 1 (the calling thread), got " + std::to_string(value));
        }
        _maximumThreads = value;
    }

    bool Settings::get_magnetic_field_mirroring_complete_cells() const {
        return _magneticFieldMirroringCompleteCells;
    }
    void Settings::set_magnetic_field_mirroring_complete_cells(bool value) {
        _magneticFieldMirroringCompleteCells = value;
    }

    bool Settings::get_magnetic_field_mirroring_neutral_cells() const {
        return _magneticFieldMirroringNeutralCells;
    }
    void Settings::set_magnetic_field_mirroring_neutral_cells(bool value) {
        _magneticFieldMirroringNeutralCells = value;
    }

    WindingLossesModelSets Settings::get_winding_losses_model_set() const {
        return _windingLossesModelSet;
    }
    void Settings::set_winding_losses_model_set(WindingLossesModelSets value) {
        _windingLossesModelSet = value;
    }

    bool Settings::get_magnetic_field_include_fringing() const {
        return _magneticFieldIncludeFringing;
    }
    void Settings::set_magnetic_field_include_fringing(bool value) {
        _magneticFieldIncludeFringing = value;
    }

    double Settings::get_coil_mesher_inside_turns_factor() const {
        return _coilMesherInsideTurnsFactor;
    }
    void Settings::set_coil_mesher_inside_turns_factor(double value) {
        _coilMesherInsideTurnsFactor = value;
    }

    bool Settings::get_leakage_inductance_grid_auto_scaling() const {
        return _leakageInductanceGridAutoScaling;
    }
    void Settings::set_leakage_inductance_grid_auto_scaling(bool value) {
        _leakageInductanceGridAutoScaling = value;
    }

    double Settings::get_leakage_inductance_grid_precision_level_planar() const {
        return _leakageInductanceGridPrecisionLevelPlanar;
    }
    void Settings::set_leakage_inductance_grid_precision_level_planar(double value) {
        _leakageInductanceGridPrecisionLevelPlanar = value;
    }

    double Settings::get_leakage_inductance_grid_precision_level_wound() const {
        return _leakageInductanceGridPrecisionLevelWound;
    }
    void Settings::set_leakage_inductance_grid_precision_level_wound(double value) {
        _leakageInductanceGridPrecisionLevelWound = value;
    }

    size_t Settings::get_coil_adviser_maximum_number_wires() const {
        return _coilAdviserMaximumNumberWires;
    }
    void Settings::set_coil_adviser_maximum_number_wires(size_t value) {
        _coilAdviserMaximumNumberWires = value;
    }

    bool Settings::get_core_adviser_include_stacks() const {
        return _coreAdviserIncludeStacks;
    }
    void Settings::set_core_adviser_include_stacks(bool value) {
        _coreAdviserIncludeStacks = value;
    }

    bool Settings::get_core_adviser_include_distributed_gaps() const {
        return _coreAdviserIncludeDistributedGaps;
    }
    void Settings::set_core_adviser_include_distributed_gaps(bool value) {
        _coreAdviserIncludeDistributedGaps = value;
    }

    bool Settings::get_core_adviser_include_margin() const {
        return _coreAdviserIncludeMargin;
    }
    void Settings::set_core_adviser_include_margin(bool value) {
        _coreAdviserIncludeMargin = value;
    }

    bool Settings::get_core_adviser_enable_intermediate_pruning() const {
        return _coreAdviserEnableIntermediatePruning;
    }
    void Settings::set_core_adviser_enable_intermediate_pruning(bool value) {
        _coreAdviserEnableIntermediatePruning = value;
    }

    size_t Settings::get_core_adviser_maximum_magnetics_after_filtering() const {
        return _coreAdviserMaximumMagneticsAfterFiltering;
    }
    void Settings::set_core_adviser_maximum_magnetics_after_filtering(size_t value) {
        _coreAdviserMaximumMagneticsAfterFiltering = value;
    }

    size_t Settings::get_circuit_simulator_core_network_fit_threads() const {
        return _circuitSimulatorCoreNetworkFitThreads;
    }
    void Settings::set_circuit_simulator_core_network_fit_threads(size_t value) {
        if (value == 0) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network fit threads must be at least 1 (the calling thread)");
        }
        _circuitSimulatorCoreNetworkFitThreads = value;
    }

    bool Settings::get_core_adviser_enable_temperature_filter() const {
        return _coreAdviserEnableTemperatureFilter;
    }
    void Settings::set_core_adviser_enable_temperature_filter(bool value) {
        _coreAdviserEnableTemperatureFilter = value;
    }
    double Settings::get_core_adviser_maximum_temperature() const {
        return _coreAdviserMaximumTemperature;
    }
    void Settings::set_core_adviser_maximum_temperature(double value) {
        _coreAdviserMaximumTemperature = value;
    }
    double Settings::get_core_adviser_saturation_margin() const {
        return _coreAdviserSaturationMargin;
    }
    void Settings::set_core_adviser_saturation_margin(double value) {
        if (value < 1.0) {
            throw std::invalid_argument(
                "core_adviser_saturation_margin must be >= 1.0 (got " +
                std::to_string(value) +
                "). A margin < 1 would *accept* cores already past Bsat — "
                "use 1.0 to disable, 1.2-1.5 for engineering headroom.");
        }
        _coreAdviserSaturationMargin = value;
    }
    double Settings::get_core_adviser_saturation_derating_temperature() const {
        return _coreAdviserSaturationDeratingTemperature;
    }
    void Settings::set_core_adviser_saturation_derating_temperature(double value) {
        if (value < -273.15) {
            throw std::invalid_argument(
                "core_adviser_saturation_derating_temperature must be a physical "
                "temperature in C (got " + std::to_string(value) + ").");
        }
        _coreAdviserSaturationDeratingTemperature = value;
    }

    bool Settings::get_thermal_network_strict_geometry() const {
        return _thermalNetworkStrictGeometry;
    }
    void Settings::set_thermal_network_strict_geometry(bool value) {
        _thermalNetworkStrictGeometry = value;
    }

    // ABT #1652: process-wide, not part of the thread_local Settings, so adviser worker threads and
    // their Settings snapshots see it as well.
    static std::atomic<int> materialDataExtrapolationBarriers{0};

    MaterialDataExtrapolationBarrier::MaterialDataExtrapolationBarrier() {
        materialDataExtrapolationBarriers.fetch_add(1);
    }
    MaterialDataExtrapolationBarrier::MaterialDataExtrapolationBarrier(const MaterialDataExtrapolationBarrier&) {
        materialDataExtrapolationBarriers.fetch_add(1);
    }
    MaterialDataExtrapolationBarrier::~MaterialDataExtrapolationBarrier() {
        materialDataExtrapolationBarriers.fetch_sub(1);
    }
    int MaterialDataExtrapolationBarrier::active_count() {
        return materialDataExtrapolationBarriers.load();
    }

    bool Settings::get_allow_material_data_extrapolation() const {
        return _allowMaterialDataExtrapolation && materialDataExtrapolationBarriers.load() == 0;
    }
    bool Settings::get_allow_material_data_extrapolation_as_set() const {
        return _allowMaterialDataExtrapolation;
    }
    void Settings::set_allow_material_data_extrapolation(bool value) {
        _allowMaterialDataExtrapolation = value;
    }

    bool Settings::get_allow_core_past_magnetisation_curve() const {
        return _allowCorePastMagnetisationCurve && materialDataExtrapolationBarriers.load() == 0;
    }
    void Settings::set_allow_core_past_magnetisation_curve(bool value) {
        _allowCorePastMagnetisationCurve = value;
    }

    // Depth of CatalogueSearchOnePassScope on this thread (ABT #2124, Alf 2026-10-28).
    static thread_local int catalogueFilterOnePassScopes = 0;

    CatalogueSearchOnePassScope::CatalogueSearchOnePassScope() {
        ++catalogueFilterOnePassScopes;
    }
    CatalogueSearchOnePassScope::~CatalogueSearchOnePassScope() {
        --catalogueFilterOnePassScopes;
    }
    bool CatalogueSearchOnePassScope::active() {
        return catalogueFilterOnePassScopes > 0;
    }

    // Advisers keep the loss <-> temperature loop, whatever the caller chose for simulate: every adviser
    // class holds a MaterialDataExtrapolationBarrier for its whole life, and the same count tells this
    // getter an adviser is alive. The exception is the catalogue search, on its own thread
    // (CatalogueSearchOnePassScope): one pass there (Alf, 2026-10-28).
    bool Settings::get_simulator_loss_temperature_loop() const {
        if (catalogueFilterOnePassScopes > 0) {
            return false;
        }
        return _simulatorLossTemperatureLoop || materialDataExtrapolationBarriers.load() > 0;
    }
    void Settings::set_simulator_loss_temperature_loop(bool value) {
        _simulatorLossTemperatureLoop = value;
    }

    bool Settings::get_simulator_skip_leakage_inductance() const {
        return _simulatorSkipLeakageInductance;
    }
    void Settings::set_simulator_skip_leakage_inductance(bool value) {
        _simulatorSkipLeakageInductance = value;
    }

    bool Settings::get_core_losses_dc_bias_enabled() const {
        return _coreLossesDcBiasEnabled;
    }
    void Settings::set_core_losses_dc_bias_enabled(bool value) {
        _coreLossesDcBiasEnabled = value;
    }

    CoreLossesFluxDensityDistribution Settings::get_core_losses_flux_density_distribution() const {
        return _coreLossesFluxDensityDistribution;
    }
    void Settings::set_core_losses_flux_density_distribution(CoreLossesFluxDensityDistribution value) {
        _coreLossesFluxDensityDistribution = value;
    }

    GappingOptimizationStrategy Settings::get_gapping_strategy() const {
        return _gappingStrategy;
    }
    void Settings::set_gapping_strategy(GappingOptimizationStrategy value) {
        _gappingStrategy = value;
    }

    bool Settings::get_wire_adviser_include_planar() const {
        return _wireAdviserIncludePlanar;
    }
    void Settings::set_wire_adviser_include_planar(bool value) {
        _wireAdviserIncludePlanar = value;
    }

    bool Settings::get_wire_adviser_include_foil() const {
        return _wireAdviserIncludeFoil;
    }
    void Settings::set_wire_adviser_include_foil(bool value) {
        _wireAdviserIncludeFoil = value;
    }

    bool Settings::get_wire_adviser_include_rectangular() const {
        return _wireAdviserIncludeRectangular;
    }
    void Settings::set_wire_adviser_include_rectangular(bool value) {
        _wireAdviserIncludeRectangular = value;
    }

    bool Settings::get_wire_adviser_include_litz() const {
        return _wireAdviserIncludeLitz;
    }
    void Settings::set_wire_adviser_include_litz(bool value) {
        _wireAdviserIncludeLitz = value;
    }

    bool Settings::get_wire_adviser_include_round() const {
        return _wireAdviserIncludeRound;
    }
    void Settings::set_wire_adviser_include_round(bool value) {
        _wireAdviserIncludeRound = value;
    }

    bool Settings::get_wire_adviser_allow_rectangular_in_toroidal_cores() const {
        return _wireAdviserAllowRectangularInToroidalCores;
    }
    void Settings::set_wire_adviser_allow_rectangular_in_toroidal_cores(bool value) {
        _wireAdviserAllowRectangularInToroidalCores = value;
    }

    std::optional<WireStandard> Settings::get_preferred_wire_standard() const {
        return _preferredWireStandard;
    }
    void Settings::set_preferred_wire_standard(std::optional<WireStandard> value) {
        _preferredWireStandard = value;
    }

    bool Settings::get_harmonic_amplitude_threshold_quick_mode() const {
        return _harmonicAmplitudeThresholdQuickMode;
    }
    void Settings::set_harmonic_amplitude_threshold_quick_mode(bool value) {
        _harmonicAmplitudeThresholdQuickMode = value;
    }

    size_t Settings::get_magnetic_field_turn_sums_cache_bytes() const {
        return _magneticFieldTurnSumsCacheBytes;
    }
    void Settings::set_magnetic_field_turn_sums_cache_bytes(size_t value) {
        _magneticFieldTurnSumsCacheBytes = value;
    }

    double Settings::get_harmonic_amplitude_threshold() const {
        return _harmonicAmplitudeThreshold;
    }
    void Settings::set_harmonic_amplitude_threshold(double value) {
        _harmonicAmplitudeThreshold = value;
    }
    double Settings::get_winding_losses_harmonic_tolerance() const {
        return _windingLossesHarmonicTolerance;
    }
    void Settings::set_winding_losses_harmonic_tolerance(double value) {
        if (!std::isfinite(value) || value < 0 || value >= 1) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "The winding-loss harmonic tolerance is a loss share in [0, 1), got " + std::to_string(value));
        }
        _windingLossesHarmonicTolerance = value;
    }

    std::vector<CoreLossesModels> Settings::get_core_losses_model_names() const {
        return _coreLossesModelNames;
    }
    void Settings::set_core_losses_preferred_model_name(CoreLossesModels value) {
        _coreLossesModelNames = {value, CoreLossesModels::PROPRIETARY, CoreLossesModels::LOSS_FACTOR, CoreLossesModels::LOSS_FACTOR_HYSTERESIS, CoreLossesModels::STEINMETZ, CoreLossesModels::ROSHEN};
        _coreLossesRequestedModel = std::nullopt;
    }
    std::optional<CoreLossesModels> Settings::get_core_losses_requested_model() const {
        return _coreLossesRequestedModel;
    }
    void Settings::set_core_losses_requested_model(CoreLossesModels value) {
        _coreLossesRequestedModel = value;
    }
    void Settings::clear_core_losses_requested_model() {
        _coreLossesRequestedModel = std::nullopt;
    }

    std::string Settings::get_preferred_core_material_ferrite_manufacturer() const {
        return _preferredCoreMaterialFerriteManufacturer;
    }
    void Settings::set_preferred_core_material_ferrite_manufacturer(std::string value) {
        _preferredCoreMaterialFerriteManufacturer = value;
    }

    std::string Settings::get_preferred_core_material_powder_manufacturer() const {
        return _preferredCoreMaterialPowderManufacturer;
    }
    void Settings::set_preferred_core_material_powder_manufacturer(std::string value) {
        _preferredCoreMaterialPowderManufacturer = value;
    }

    bool Settings::get_core_cross_referencer_allow_different_core_material_type() const {
        return _coreCrossReferencerAllowDifferentCoreMaterialType;
    }
    void Settings::set_core_cross_referencer_allow_different_core_material_type(bool value) {
        _coreCrossReferencerAllowDifferentCoreMaterialType = value;
    }

    bool Settings::get_use_proprietary_materials() const {
        return _useProprietaryMaterials;
    }
    void Settings::set_use_proprietary_materials(bool value) {
        _useProprietaryMaterials = value;
    }

    // Centralized model configuration getters/setters
    MagneticFieldStrengthModels Settings::get_magnetic_field_strength_model() const {
        return _magneticFieldStrengthModel;
    }
    void Settings::set_magnetic_field_strength_model(MagneticFieldStrengthModels value) {
        _magneticFieldStrengthModel = value;
    }

    MagneticFieldStrengthFringingEffectModels Settings::get_magnetic_field_strength_fringing_effect_model() const {
        return _magneticFieldStrengthFringingEffectModel;
    }
    void Settings::set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels value) {
        _magneticFieldStrengthFringingEffectModel = value;
    }

    MagneticFieldStrengthModels Settings::get_leakage_inductance_magnetic_field_strength_model() const {
        return _leakageInductanceMagneticFieldStrengthModel;
    }
    void Settings::set_leakage_inductance_magnetic_field_strength_model(MagneticFieldStrengthModels value) {
        _leakageInductanceMagneticFieldStrengthModel = value;
    }

    ReluctanceModels Settings::get_reluctance_model() const {
        return _reluctanceModel;
    }
    void Settings::set_reluctance_model(ReluctanceModels value) {
        _reluctanceModel = value;
    }

    CoreTemperatureModels Settings::get_core_temperature_model() const {
        return _coreTemperatureModel;
    }
    void Settings::set_core_temperature_model(CoreTemperatureModels value) {
        _coreTemperatureModel = value;
    }

    CoreThermalResistanceModels Settings::get_core_thermal_resistance_model() const {
        return _coreThermalResistanceModel;
    }
    void Settings::set_core_thermal_resistance_model(CoreThermalResistanceModels value) {
        _coreThermalResistanceModel = value;
    }

    WindingSkinEffectLossesModels Settings::get_winding_skin_effect_losses_model() const {
        return _windingSkinEffectLossesModel;
    }
    void Settings::set_winding_skin_effect_losses_model(WindingSkinEffectLossesModels value) {
        _windingSkinEffectLossesModel = value;
    }

    WindingProximityEffectLossesModels Settings::get_winding_proximity_effect_losses_model() const {
        return _windingProximityEffectLossesModel;
    }
    void Settings::set_winding_proximity_effect_losses_model(WindingProximityEffectLossesModels value) {
        _windingProximityEffectLossesModel = value;
    }

    StrayCapacitanceModels Settings::get_stray_capacitance_model() const {
        return _strayCapacitanceModel;
    }
    void Settings::set_stray_capacitance_model(StrayCapacitanceModels value) {
        _strayCapacitanceModel = value;
    }

    ElectricFieldOutputUnit Settings::get_electric_field_output_unit() const {
        return _electricFieldOutputUnit;
    }
    void Settings::set_electric_field_output_unit(ElectricFieldOutputUnit value) {
        _electricFieldOutputUnit = value;
    }

    bool Settings::get_coil_enable_user_winding_losses_models() const {
        return _coilEnableUserWindingLossesModels;
    }
    void Settings::set_coil_enable_user_winding_losses_models(bool value) {
        _coilEnableUserWindingLossesModels = value;
    }


    int Settings::get_circuit_simulator_curve_fitting_mode() const {
        return _circuitSimulatorCurveFittingMode;
    }
    void Settings::set_circuit_simulator_curve_fitting_mode(int value) {
        _circuitSimulatorCurveFittingMode = value;
    }


    bool Settings::get_circuit_simulator_include_saturation() const {
        return _circuitSimulatorIncludeSaturation;
    }
    void Settings::set_circuit_simulator_include_saturation(bool value) {
        _circuitSimulatorIncludeSaturation = value;
    }

    bool Settings::get_circuit_simulator_include_mutual_resistance() const {
        return _circuitSimulatorIncludeMutualResistance;
    }
    void Settings::set_circuit_simulator_include_mutual_resistance(bool value) {
        _circuitSimulatorIncludeMutualResistance = value;
    }

    bool Settings::get_circuit_simulator_include_stray_capacitance() const {
        return _circuitSimulatorIncludeStrayCapacitance;
    }
    void Settings::set_circuit_simulator_include_stray_capacitance(bool value) {
        _circuitSimulatorIncludeStrayCapacitance = value;
    }

    bool Settings::get_circuit_simulator_include_steinmetz_core_loss() const {
        return _circuitSimulatorIncludeSteinmetzCoreLoss;
    }
    void Settings::set_circuit_simulator_include_steinmetz_core_loss(bool value) {
        _circuitSimulatorIncludeSteinmetzCoreLoss = value;
    }

    bool Settings::get_circuit_simulator_automatic_behavioural_core_loss() const {
        return _circuitSimulatorAutomaticBehaviouralCoreLoss;
    }
    void Settings::set_circuit_simulator_automatic_behavioural_core_loss(bool value) {
        _circuitSimulatorAutomaticBehaviouralCoreLoss = value;
    }

    int Settings::get_circuit_simulator_core_loss_topology() const {
        return _circuitSimulatorCoreLossTopology;
    }
    void Settings::set_circuit_simulator_core_loss_topology(int value) {
        _circuitSimulatorCoreLossTopology = value;
    }

} // namespace OpenMagnetics
