#include "physical_models/Temperature.h"
#include "physical_models/TemperatureRing.h"
#include "constructive_models/CorePiece.h"
#include "physical_models/ThermalResistance.h"
#include "physical_models/ReluctanceNetwork.h"
#include "StrayCapacitance.h"
#include "support/Painter.h"
#include "support/Utils.h"
#include "support/NumberFormat.h"
#include "Constants.h"
#include <filesystem>
#include <fstream>
#include <cmath>
#include <algorithm>
#include <set>
#include <numbers>
#include <stdexcept>
#include "support/Exceptions.h"

namespace OpenMagnetics {
using namespace ThermalDefaults; // IMP-2


// Debug flag for thermal model - set to true for verbose output
constexpr bool THERMAL_DEBUG = false;

// Contact threshold: surfaces must be within this distance to conduct
constexpr double CONTACT_THRESHOLD_FACTOR = 0.25;  // wireDiameter / 4

// ============================================================================
// Wire Property Helper Functions (extract properties from Wire object locally)
// ============================================================================

// Dense matrix solver for the thermal circuit. File-local — not part of the
// public Temperature API. For networks >100 nodes, consider a sparse solver.
namespace {
class SimpleMatrix {
private:
    std::vector<std::vector<double>> data;
    size_t rows_, cols_;
public:
    SimpleMatrix() : rows_(0), cols_(0) {}
    SimpleMatrix(size_t rows, size_t cols, double val = 0.0)
        : data(rows, std::vector<double>(cols, val)), rows_(rows), cols_(cols) {}
    size_t rows() const { return rows_; }
    size_t cols() const { return cols_; }
    double& operator()(size_t i, size_t j) { return data[i][j]; }
    const double& operator()(size_t i, size_t j) const { return data[i][j]; }
    void setZero() { for (auto& row : data) std::fill(row.begin(), row.end(), 0.0); }
    void setRowZero(size_t row) { std::fill(data[row].begin(), data[row].end(), 0.0); }
    void setColZero(size_t col) { for (size_t i = 0; i < rows_; ++i) data[i][col] = 0.0; }

    // Non-throwing solve with success flag. `system` is the augmented matrix [A | b]: n rows of n + 1
    // columns, eliminated in place (its rows are left permuted and reduced).
    static std::vector<double> solve_augmented_in_place(SimpleMatrix& system, bool& success) {
        success = true;
        size_t n = system.rows();
        if (n == 0 || system.cols() != n + 1) { success = false; return std::vector<double>(n, 0.0); }
        auto& aug = system.data;
        // The thermal network is sparse: most rows below the pivot have a zero in the pivot column, and their
        // elimination update subtracts (+-0) * pivot-row entries, which leaves every entry bit for bit as it is
        // (x - (+-0) == x for any x that is not -0, and a finite pivot row keeps the products at +-0, never NaN).
        // So such a row is skipped when the pivot row is finite and the system holds no -0 entry (none appears
        // during the elimination either: in round-to-nearest a difference is -0 only when its minuend is -0).
        // Any -0 in the input, or a non-finite pivot row, takes the full update, as before.
        bool holdsNegativeZero = false;
        for (size_t i = 0; i < n && !holdsNegativeZero; ++i) {
            for (size_t j = 0; j <= n; ++j) {
                if (aug[i][j] == 0 && std::signbit(aug[i][j])) { holdsNegativeZero = true; break; }
            }
        }
        for (size_t col = 0; col < n; ++col) {
            size_t maxRow = col;
            double maxVal = std::abs(aug[col][col]);
            for (size_t row = col + 1; row < n; ++row) {
                if (std::abs(aug[row][col]) > maxVal) { maxVal = std::abs(aug[row][col]); maxRow = row; }
            }
            if (maxRow != col) std::swap(aug[col], aug[maxRow]);
            if (std::abs(aug[col][col]) < 1e-15) { success = false; return std::vector<double>(n, 0.0); }
            bool skipZeroRows = !holdsNegativeZero;
            for (size_t j = col; j <= n && skipZeroRows; ++j) {
                if (!std::isfinite(aug[col][j])) skipZeroRows = false;
            }
            for (size_t row = col + 1; row < n; ++row) {
                if (skipZeroRows && aug[row][col] == 0) continue;
                double factor = aug[row][col] / aug[col][col];
                for (size_t j = col; j <= n; ++j) aug[row][j] -= factor * aug[col][j];
            }
        }
        std::vector<double> x(n);
        for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
            x[i] = aug[i][n];
            for (size_t j = i + 1; j < n; ++j) x[i] -= aug[i][j] * x[j];
            x[i] /= aug[i][i];
        }
        return x;
    }
};
} // anonymous namespace

// ============================================================================
// CoolingUtils Implementation
// ============================================================================

CoolingType CoolingUtils::detectCoolingType(const MAS::Cooling& cooling) {
    // Cold plate: has maximum_temperature
    if (cooling.get_maximum_temperature().has_value()) {
        return CoolingType::COLD_PLATE;
    }
    
    // Forced convection: has velocity
    if (cooling.get_velocity().has_value() && 
        !cooling.get_velocity().value().empty()) {
        return CoolingType::FORCED_CONVECTION;
    }
    
    // Heatsink: has thermal_resistance (and no maximum_temperature)
    if (cooling.get_thermal_resistance().has_value()) {
        return CoolingType::HEATSINK;
    }
    
    // Natural convection: has temperature but no velocity/thermal_resistance/max_temp
    if (cooling.get_temperature().has_value()) {
        return CoolingType::NATURAL_CONVECTION;
    }
    
    return CoolingType::UNKNOWN;
}

bool CoolingUtils::isNaturalConvection(const MAS::Cooling& cooling) {
    return detectCoolingType(cooling) == CoolingType::NATURAL_CONVECTION;
}

bool CoolingUtils::isForcedConvection(const MAS::Cooling& cooling) {
    return detectCoolingType(cooling) == CoolingType::FORCED_CONVECTION;
}

bool CoolingUtils::isHeatsink(const MAS::Cooling& cooling) {
    return detectCoolingType(cooling) == CoolingType::HEATSINK;
}

bool CoolingUtils::isColdPlate(const MAS::Cooling& cooling) {
    return detectCoolingType(cooling) == CoolingType::COLD_PLATE;
}

double CoolingUtils::calculateForcedConvectionCoefficient(
    double surfaceTemp,
    double ambientTemp,
    double velocity,
    double characteristicLength,
    double fluidConductivity,
    double kinematicViscosity,
    double prandtlNumber) {
    
    // Calculate Reynolds number: Re = V * L / nu
    double reynolds = velocity * characteristicLength / kinematicViscosity;
    
    // For flat plate laminar flow (Re < 5e5): Nu = 0.664 * Re^0.5 * Pr^(1/3)
    // For turbulent flow (Re >= 5e5): Nu = 0.037 * Re^0.8 * Pr^(1/3)
    double nusselt;
    if (reynolds < 5e5) {
        nusselt = 0.664 * std::sqrt(reynolds) * std::cbrt(prandtlNumber);
    } else {
        nusselt = 0.037 * std::pow(reynolds, 0.8) * std::cbrt(prandtlNumber);
    }
    
    // h = Nu * k / L
    return nusselt * fluidConductivity / characteristicLength;
}

double CoolingUtils::calculateMixedConvectionCoefficient(
    double h_natural,
    double h_forced) {
    
    // Mixed convection: h_total = (h_natural^3 + h_forced^3)^(1/3)
    return std::cbrt(std::pow(h_natural, 3) + std::pow(h_forced, 3));
}

TemperatureConfig TemperatureConfig::fromMasOperatingConditions(
    const MAS::OperatingConditions& conditions) {

    // NOTE: this only populates the OPERATING-CONDITION inputs (ambient temperature and
    // cooling) that live on MAS::OperatingConditions. It intentionally does NOT set the
    // loss inputs (coreLosses / windingLosses / windingLossesOutput): those come from a
    // separate loss simulation and must be assigned by the caller. A config built here
    // and solved without setting losses will (correctly) report an unpowered component
    // at ambient temperature.
    TemperatureConfig config;
    config.ambientTemperature = conditions.get_ambient_temperature();

    if (conditions.get_cooling().has_value()) {
        config.masCooling = conditions.get_cooling().value();
    }

    return config;
}

TemperatureConfig TemperatureConfig::fromSimulatedOutput(const MAS::OperatingPoint& operatingPoint,
                                                         const MAS::Outputs& output) {
    TemperatureConfig config = fromMasOperatingConditions(operatingPoint.get_conditions());
    config.plotSchematic = false;
    // ABT #2052: an operating point whose flux density lies past the end of its material's magnetisation curve has no
    // core losses in simulate's output (ResultsAnalyzer reports CORE_SATURATES for it). Its temperature cannot be
    // computed: a network run without the core's heat would give a number for a part that does not exist.
    if (!output.get_core_losses()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "No temperature for this operating point: its simulated output has no core losses (simulate leaves them unset "
            "where the core saturates past the end of its material's magnetisation curve)");
    }
    config.coreLosses = output.get_core_losses()->get_core_losses();
    if (output.get_winding_losses()) {
        config.windingLosses = output.get_winding_losses()->get_winding_losses();
        config.windingLossesOutput = output.get_winding_losses();
    }
    return config;
}

// ============================================================================
// Material Properties
// ============================================================================

double Temperature::getCoreThermalConductivity() const {
    // ABT #1753: the one core-material resolver — the MAS value, or a WARNING-flagged estimate from
    // the sourced materials of the same class, family, or all of MAS. No per-composition constants
    // and no configured default: those were numbers nobody could trace to a datasheet.
    if (!_coreThermalConductivity) {
        auto coreMaterial = Core(_magnetic.get_core()).resolve_material();
        _coreThermalConductivity = resolve_core_material_heat_conductivity(coreMaterial).value;
    }
    return _coreThermalConductivity.value();
}

double Temperature::getBobbinThermalConductivity() const {
    // ABT #1643 (Alf, 2026-10-18): no built-in bobbin conductivity. The bobbin material's own MAS
    // value, or the WARNING-flagged estimate from its polymer class
    // (resolve_bobbin_material_thermal_conductivity); a class that cannot be determined throws.
    std::optional<OpenMagnetics::InsulationMaterial> material;
    auto bobbinOpt = _magnetic.get_coil().get_bobbin();
    if (std::holds_alternative<Bobbin>(bobbinOpt)) {
        auto bobbin = std::get<Bobbin>(bobbinOpt);
        auto funcDesc = bobbin.get_functional_description();
        if (funcDesc && funcDesc->get_material()) {
            const auto materialVariant = funcDesc->get_material().value();
            if (std::holds_alternative<MAS::InsulationMaterial>(materialVariant)) {
                material = OpenMagnetics::InsulationMaterial(std::get<MAS::InsulationMaterial>(materialVariant));
            }
            else {
                const auto& name = std::get<std::string>(materialVariant);
                try {
                    material = find_insulation_material_by_name(name);
                }
                catch (const InvalidInputException&) {
                    // A name MAS has no record of is not estimated: nothing says what it is made of
                    // (ABT #1980 lists the catalogue bobbins naming such materials).
                    throw MaterialException(ErrorCode::MATERIAL_NOT_FOUND,
                        "Bobbin material '" + name + "' has no record in the MAS insulation materials: its thermal "
                        "conductivity can be neither read nor estimated from its polymer class. Add the material to "
                        "MAS or name one it has.");
                }
            }
        }
    }
    if (!material) {
        // A bobbin that states no material is Defaults().defaultBobbinMaterial (PET), the same
        // project-wide answer StrayCapacitance gives for its wall permittivity (Alf's ruling,
        // 2026-09-12). PET's MAS conductivity is itself unsourced, which the resolver flags.
        material = find_insulation_material_by_name(Defaults().defaultBobbinMaterial);
    }
    return resolve_bobbin_material_thermal_conductivity(material.value()).value;
}

// ============================================================================
// Main Analysis Entry Point
// ============================================================================

ThermalResult Temperature::calculateTemperatures() {
    if (THERMAL_DEBUG) {
    }
    
    // Step 1: Extract wire properties from coil (not needed for core-only analysis)
    if (!_config.coreOnly) {
        extractWireProperties();
    }

    // Step 2: Create thermal nodes (core, turns, bobbin)
    createThermalNodes();

    // Step 3: Create thermal resistances between nodes
    createThermalResistances();

    // Step 4: Calculate schematic scaling
    calculateSchematicScaling();
    
    // Step 5: Plot schematic if requested (before solving, so it's available even if solver fails)
    if (_config.plotSchematic) {
        plotSchematic();
    }
    
    // Step 6: Create and solve thermal equivalent circuit
    ThermalResult result = solveThermalCircuit();
    
    if (THERMAL_DEBUG) {
    }
    
    return result;
}

// ============================================================================
// Wire Property Extraction
// ============================================================================

// Transverse (radial) effective thermal conductivity of a litz bundle.
// Radial heat spreading across a litz turn is governed by the TRANSVERSE conductivity,
// which is far below solid copper (~0.5-1.5 vs ~385 W/m.K) because heat must cross the
// strand enamel between conductors. Uses the composite-cylinder-assemblage /
// Maxwell-Garnett model for aligned cylindrical fibres:
//     k_t = k_m * [g(1+F) + (1-F)] / [g(1-F) + (1+F)],   g = k_copper / k_matrix
// with F the copper fill factor (conducting area / bundle area) and k_m the inter-strand
// (strand-enamel) matrix conductivity. Refs: Simpson, Wrobel & Mellor, "Estimation of
// equivalent thermal parameters of impregnated electrical windings", IEEE Trans. Ind.
// Appl. 2013; composite-cylinder-assemblage transverse-conductivity model.
static double litzTransverseThermalConductivity(Wire litzWire, double copperThermalCond) {
    double outerDiameter = litzWire.calculate_outer_diameter();
    double bundleArea = M_PI / 4.0 * outerDiameter * outerDiameter;
    double conductingArea = litzWire.calculate_conducting_area();
    if (bundleArea <= 0.0 || conductingArea <= 0.0) {
        throw std::runtime_error("Temperature: litz wire has non-positive bundle or conducting area; "
                                 "cannot compute effective thermal conductivity.");
    }
    double fillFactor = conductingArea / bundleArea;
    if (fillFactor <= 0.0 || fillFactor >= 1.0) {
        throw std::runtime_error("Temperature: litz copper fill factor out of range (0,1): " +
                                 std::to_string(fillFactor));
    }
    // Inter-strand matrix conductivity: the strand enamel/insulation that heat must cross
    // between conductors (resolved from the litz wire's coating grade).
    double matrixThermalCond = litzWire.get_coating_thermal_conductivity();
    if (matrixThermalCond <= 0.0) {
        throw std::runtime_error("Temperature: litz coating thermal conductivity is non-positive.");
    }
    double g = copperThermalCond / matrixThermalCond;
    return matrixThermalCond * (g * (1.0 + fillFactor) + (1.0 - fillFactor)) /
                               (g * (1.0 - fillFactor) + (1.0 + fillFactor));
}

void Temperature::extractWireProperties() {
    auto coil = _magnetic.get_coil();
    auto windings = coil.get_functional_description();
    
    if (windings.empty()) {
        throw std::runtime_error("Temperature::extractWireProperties: No windings found in coil. "
                                 "Cannot extract wire properties for thermal analysis.");
    }
    
    auto wireVariant = windings[0].get_wire();
    if (!std::holds_alternative<Wire>(wireVariant)) {
        throw std::runtime_error("Temperature::extractWireProperties: Wire in winding[0] is not a resolved Wire object. "
                                 "Wire must be resolved before thermal analysis.");
    }
    
    auto wire = std::get<Wire>(wireVariant);
    _isRoundWire = (wire.get_type() == WireType::ROUND || wire.get_type() == WireType::LITZ);
    // ABT #1735: "planar" is the PCB-trace topology (turns stacked on FR4 layers, the core's
    // plates closing the stack), which createPlanarConvectionConnections models. A FOIL winding
    // is wound around a column like any other concentric winding; classifying it as planar sent
    // a foil-wound E 40/11 through the PCB path, whose core convects from its quarter-model
    // section quadrants (~8 cm2) instead of the core's real exterior (~32 cm2, ABT #1459), and
    // ran its core at 3x the core-only resistance.
    _isPlanar = (wire.get_type() == WireType::PLANAR);
    
    // Get wire dimensions
    if (wire.get_type() == WireType::LITZ) {
        // Litz has no wire-level conducting_diameter; compute bundle outer diameter from strand data
        double outerDiam = wire.calculate_outer_diameter();
        _wireWidth = outerDiam;
        _wireHeight = outerDiam;
    } else if (wire.get_type() == WireType::ROUND) {
        if (!wire.get_conducting_diameter()) {
            throw std::runtime_error("Temperature::extractWireProperties: Round wire in winding[0] is missing conducting_diameter.");
        }
        auto condDiam = wire.get_conducting_diameter().value();
        if (!condDiam.get_nominal()) {
            throw std::runtime_error("Temperature::extractWireProperties: Round wire in winding[0] conducting_diameter has no nominal value.");
        }
        _wireWidth = condDiam.get_nominal().value();
        _wireHeight = _wireWidth;
    } else if (wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL || wire.get_type() == WireType::PLANAR) {
        if (wire.get_conducting_width() && wire.get_conducting_height()) {
            _wireWidth = resolve_dimensional_values(wire.get_conducting_width().value());
            _wireHeight = resolve_dimensional_values(wire.get_conducting_height().value());
        } else if (wire.get_outer_width() && wire.get_outer_height()) {
            _wireWidth = resolve_dimensional_values(wire.get_outer_width().value());
            _wireHeight = resolve_dimensional_values(wire.get_outer_height().value());
        } else {
            throw std::runtime_error("Temperature::extractWireProperties: Rectangular/foil/planar wire in winding[0] is missing conducting_width/height and outer_width/height.");
        }
    }
    
    // Get wire material thermal conductivity
    if (wire.get_material()) {
        auto materialVariant = wire.get_material().value();
        if (std::holds_alternative<std::string>(materialVariant)) {
            std::string materialName = std::get<std::string>(materialVariant);
            try {
                auto wireMaterial = find_wire_material_by_name(materialName);
                // Use the temperature-interpolating helper instead of blindly taking the
                // first conductivity-table entry (which ignored temperature dependence).
                _wireThermalCond = ThermalResistance::getWireMaterialThermalConductivity(
                    wireMaterial, _config.ambientTemperature);
            } catch (const std::exception& e) {
                throw std::runtime_error("Temperature::extractWireProperties: Failed to lookup wire material '" +
                                         materialName + "' for thermal conductivity: " + e.what());
            }
        }
    }

    // Litz: the value above is the strand (copper) conductivity, but radial heat spreading
    // across the bundle is governed by the much lower transverse effective conductivity.
    if (wire.get_type() == WireType::LITZ) {
        _wireThermalCond = litzTransverseThermalConductivity(wire, _wireThermalCond);
    }

    // Get wire coating for thermal calculations
    _wireCoating = wire.resolve_coating();
    
    // =========================================================================
    // IMP-NEW-06: Populate per-winding wire properties from EACH winding's wire
    // =========================================================================
    for (size_t wIdx = 0; wIdx < windings.size(); ++wIdx) {
        WindingWireProperties wProps;
        auto wv = windings[wIdx].get_wire();
        if (std::holds_alternative<Wire>(wv)) {
            auto w = std::get<Wire>(wv);
            wProps.isRoundWire = (w.get_type() == WireType::ROUND || w.get_type() == WireType::LITZ);
            wProps.isPlanar = (w.get_type() == WireType::PLANAR);  // ABT #1735: foil is wound, not PCB
            
            // Extract dimensions from THIS winding's wire (not winding[0])
            wProps.wireWidth = kWire_DefaultWidth;
            wProps.wireHeight = kWire_DefaultHeight;
            bool dimensionsExtracted = false;

            if (w.get_type() == WireType::LITZ) {
                double outerDiam = w.calculate_outer_diameter();
                wProps.wireWidth = outerDiam;
                wProps.wireHeight = outerDiam;
                dimensionsExtracted = true;
            } else if (w.get_type() == WireType::ROUND) {
                if (w.get_conducting_diameter()) {
                    auto condDiam = w.get_conducting_diameter().value();
                    if (condDiam.get_nominal()) {
                        wProps.wireWidth = condDiam.get_nominal().value();
                        wProps.wireHeight = wProps.wireWidth;
                        dimensionsExtracted = true;
                    }
                }
            } else if (w.get_type() == WireType::RECTANGULAR || w.get_type() == WireType::FOIL || w.get_type() == WireType::PLANAR) {
                if (w.get_conducting_width() && w.get_conducting_height()) {
                    wProps.wireWidth = resolve_dimensional_values(w.get_conducting_width().value());
                    wProps.wireHeight = resolve_dimensional_values(w.get_conducting_height().value());
                    dimensionsExtracted = true;
                } else if (w.get_outer_width() && w.get_outer_height()) {
                    wProps.wireWidth = resolve_dimensional_values(w.get_outer_width().value());
                    wProps.wireHeight = resolve_dimensional_values(w.get_outer_height().value());
                    dimensionsExtracted = true;
                }
            }

            // Validate that wire dimensions were actually extracted
            if (!dimensionsExtracted) {
                throw std::runtime_error("Temperature::extractWireProperties: Could not extract wire dimensions for winding " +
                                         std::to_string(wIdx) + ". Wire must have conducting_diameter (round/litz) or " +
                                         "conducting_width/height (rectangular/foil/planar) defined.");
            }
            
            // Extract thermal conductivity from THIS winding's wire material
            wProps.wireThermalCond = kWire_CopperThermalConductivity;
            if (w.get_material()) {
                auto materialVariant = w.get_material().value();
                if (std::holds_alternative<std::string>(materialVariant)) {
                    try {
                        auto wireMaterial = find_wire_material_by_name(std::get<std::string>(materialVariant));
                        wProps.wireThermalCond = ThermalResistance::getWireMaterialThermalConductivity(
                            wireMaterial, _config.ambientTemperature);
                    } catch (const std::exception& e) {
                        throw std::runtime_error("Temperature::extractWireProperties: Failed to lookup wire material for winding " +
                                                 std::to_string(wIdx) + ": " + e.what());
                    }
                }
            }

            // Litz: use the transverse effective conductivity for radial heat spreading.
            if (w.get_type() == WireType::LITZ) {
                wProps.wireThermalCond = litzTransverseThermalConductivity(w, wProps.wireThermalCond);
            }

            wProps.wireCoating = w.resolve_coating();
            wProps.wire = w;
            _perWindingWireProps[wIdx] = wProps;
        }
    }
    
    if (THERMAL_DEBUG) {
        std::cout << "Wire properties: width=" << _wireWidth * 1000 << "mm, height=" << _wireHeight * 1000 
                  << "mm, k=" << _wireThermalCond << " W/(m·K), round=" << _isRoundWire 
                  << ", minCondDist=" << getMinimumDistanceForConduction() * 1000 << "mm"
                  << ", maxConvDist=" << getMaximumDistanceForConvection() * 1000 << "mm" << std::endl;
    }
}

std::optional<Wire> Temperature::extractWire() const {
    auto coil = _magnetic.get_coil();
    auto windings = coil.get_functional_description();
    
    if (windings.empty()) {
        return std::nullopt;
    }
    
    auto wireVariant = windings[0].get_wire();
    if (!std::holds_alternative<Wire>(wireVariant)) {
        return std::nullopt;
    }
    
    return std::get<Wire>(wireVariant);
}

// ============================================================================
// Node Creation
// ============================================================================

void Temperature::createThermalNodes() {
    _nodes.clear();
    
    auto core = _magnetic.get_core();
    _isToroidal = (core.get_shape_family() == CoreShapeFamily::T);
    
    if (!_config.coreOnly) {
        // Ensure coil is wound for proper turn coordinates
        if (!_magnetic.get_coil().get_turns_description()) {
            try {
                _magnetic.get_mutable_coil().wind();
                if (THERMAL_DEBUG) {
                }
            } catch (const std::exception& e) {
                throw std::runtime_error("Temperature::createThermalNodes: Failed to wind coil: " + std::string(e.what()));
            }
        }
    }

    // ABT #1735: a winding wound on a lateral leg gets its own window in the concentric network.
    _lateralPlacement.reset();
    _ringTopology.reset();
    if (!_isToroidal && isTwoLegRingFamily(core.get_shape_family()) && (_config.coreOnly || !_isPlanar)) {
        resolveRing();   // TemperatureRing.cpp: a two-leg core (U, UI, UR, UT, C) gets its own network
    } else if (!_config.coreOnly && !_isToroidal && ReluctanceNetwork::has_non_main_placement(_magnetic)) {
        resolveLateralPlacement();
    }

    if (_isToroidal) {
        createToroidalCoreNodes();
    } else if (_ringTopology) {
        createRingCoreNodes();
    } else {
        createConcentricCoreNodes();
    }

    if (!_config.coreOnly) {
        if (!_ringTopology) {
            createBobbinNodes();   // a ring's formers are part of its coil-to-leg links
        }
        createInsulationLayerNodes();
        createTurnNodes();
    }
    
    // Add ambient node (always last)
    ThermalNetworkNode ambientNode;
    ambientNode.part = ThermalNodePartType::AMBIENT;
    ambientNode.name = "Ambient";
    ambientNode.temperature = _config.ambientTemperature;
    ambientNode.powerDissipation = 0.0;
    ambientNode.physicalCoordinates = {0, 0, 0};
    _nodes.push_back(ambientNode);
}

void Temperature::resolveLateralPlacement() {
    // ABT #1735 (Alf 2026-10-11: model it, do not refuse it). On a core mirrored about the main
    // column the concentric network is the main column's window with its mirror image: every
    // main-wound turn stands for both of its crossings, every core node for both symmetric halves
    // (a U or C core has one window and no such image: ABT #3062). A winding on a lateral leg breaks
    // the left/right symmetry, so the two legs become separate nodes and the lateral winding
    // gets its own enclosure. Supported: a three-column shell whose two outer legs are mirror
    // images, wound on either outer leg or on both. Cores without outer legs never get here.
    const std::string who = "Temperature::resolveLateralPlacement (magnetic '" + _magnetic.get_reference() + "'): ";
    if (_isPlanar) {
        throw NotImplementedException(who + "a PCB-planar winding placed on a lateral column");
    }
    auto core = _magnetic.get_core();
    if (!core.get_processed_description()) {
        throw std::runtime_error(who + "core is not processed.");
    }
    auto columns = core.get_processed_description()->get_columns();
    const size_t mainColumnIndex = core.get_main_column_index();
    if (columns.size() != 3) {
        throw NotImplementedException(who + "a winding on a lateral column of a core with " +
                                      std::to_string(columns.size()) + " columns (only three-column shells are modelled)");
    }
    std::vector<size_t> lateralIndexes;
    for (size_t i = 0; i < columns.size(); ++i) {
        if (i != mainColumnIndex) lateralIndexes.push_back(i);
    }
    const double xA = columns[lateralIndexes[0]].get_coordinates()[0];
    const double xB = columns[lateralIndexes[1]].get_coordinates()[0];
    if (std::abs(xA + xB) > 1e-6 || std::abs(columns[mainColumnIndex].get_coordinates()[0]) > 1e-9 ||
        std::abs(columns[lateralIndexes[0]].get_width() - columns[lateralIndexes[1]].get_width()) > 1e-9 ||
        std::abs(columns[lateralIndexes[0]].get_depth() - columns[lateralIndexes[1]].get_depth()) > 1e-9) {
        throw NotImplementedException(who + "a winding on a lateral column of a shell whose outer legs are not "
                                      "mirror images about a centred main column");
    }

    auto& coil = _magnetic.get_mutable_coil();
    auto bobbinVariant = coil.get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description()) {
        throw std::runtime_error(who + "bobbin is not resolved or not processed.");
    }
    auto bobbinWindows = std::get<Bobbin>(bobbinVariant).get_processed_description()->get_winding_windows();
    auto sectionsOptional = coil.get_sections_description();
    if (!sectionsOptional || sectionsOptional->empty()) {
        throw std::runtime_error(who + "coil has no sections; the column each turn is wound on is unknown.");
    }
    const auto sections = sectionsOptional.value();
    LateralPlacement placement;
    placement.mainColumnIndex = mainColumnIndex;
    placement.plusLegIndex = xA > 0 ? lateralIndexes[0] : lateralIndexes[1];
    placement.minusLegIndex = xA > 0 ? lateralIndexes[1] : lateralIndexes[0];
    for (const auto& section : sections) {
        size_t windowIndex = coil.resolve_section_winding_window_index(section);
        if (windowIndex >= bobbinWindows.size()) {
            throw std::runtime_error("Section '" + section.get_name() + "' of the coil is placed in winding window " +
                                     std::to_string(windowIndex + 1) + ", but the bobbin has " +
                                     std::to_string(bobbinWindows.size()) + (bobbinWindows.size() == 1 ? " window" : " windows") +
                                     ", so the temperature cannot be calculated. Choose a bobbin with that window, or wind the "
                                     "coil again on this bobbin.");
        }
        auto columnEdge = bobbinWindows[windowIndex].get_column();
        // Schema default: a window without a column edge wraps the main column (Coil does the same).
        size_t column = columnEdge ? static_cast<size_t>(columnEdge.value()) : mainColumnIndex;
        if (column >= columns.size()) {
            throw std::runtime_error(who + "winding window " + std::to_string(windowIndex) + " references column " +
                                     std::to_string(column) + " but the core has " + std::to_string(columns.size()) + ".");
        }
        placement.columnOfSection[section.get_name()] = column;
        if (section.get_type() != ElectricalType::CONDUCTION) continue;
        double sectionX = section.get_coordinates()[0];
        if (column == mainColumnIndex) {
            // The main winding is drawn once, at +x, and stands for both of its crossings.
            if (sectionX < 0) {
                throw NotImplementedException(who + "main-column section " + section.get_name() +
                                              " drawn in the -x window together with a lateral winding");
            }
            continue;
        }
        double legX = columns[column].get_coordinates()[0];
        if (sectionX * legX <= 0) {
            throw std::runtime_error(who + "section " + section.get_name() + " is wound on the leg at x = " +
                                     std::to_string(legX) + " but drawn at x = " + std::to_string(sectionX) + ".");
        }
        auto known = placement.bobbinWindowOfWoundLeg.find(column);
        if (known != placement.bobbinWindowOfWoundLeg.end() && known->second != windowIndex) {
            throw NotImplementedException(who + "a lateral leg wound from two different winding windows");
        }
        if (!bobbinWindows[windowIndex].get_coordinates() || !bobbinWindows[windowIndex].get_height() ||
            !bobbinWindows[windowIndex].get_width()) {
            throw std::runtime_error(who + "lateral bobbin window " + std::to_string(windowIndex) +
                                     " has no coordinates, width or height.");
        }
        placement.bobbinWindowOfWoundLeg[column] = windowIndex;
    }
    if (placement.bobbinWindowOfWoundLeg.empty()) {
        throw std::runtime_error(who + "a winding resolves to a lateral column but no conduction section is placed there.");
    }
    _lateralPlacement = placement;
}

size_t Temperature::woundColumnOfSection(const std::optional<std::string>& sectionName, const std::string& what) const {
    if (!_lateralPlacement) {
        throw std::logic_error("Temperature::woundColumnOfSection called without a lateral placement.");
    }
    if (!sectionName && _ringTopology && _ringTopology->sectionlessColumn) {
        return _ringTopology->sectionlessColumn.value();   // a ring bobbin's one window (C32)
    }
    if (!sectionName) {
        throw std::runtime_error("Temperature: " + what + " has no section; the column it is wound on is unknown.");
    }
    auto it = _lateralPlacement->columnOfSection.find(sectionName.value());
    if (it == _lateralPlacement->columnOfSection.end()) {
        throw std::runtime_error("Temperature: " + what + " names section " + sectionName.value() +
                                 ", which the coil does not describe.");
    }
    return it->second;
}

bool Temperature::isLateralWound(const ThermalNetworkNode& node) const {
    return _lateralPlacement && node.woundColumnIndex &&
           node.woundColumnIndex.value() != _lateralPlacement->mainColumnIndex;
}

double Temperature::lateralSide(const ThermalNetworkNode& node) const {
    if (!isLateralWound(node)) {
        throw std::logic_error("Temperature::lateralSide: " + node.name + " is not wound on a lateral leg.");
    }
    return node.woundColumnIndex.value() == _lateralPlacement->plusLegIndex ? 1.0 : -1.0;
}

bool Temperature::isLegWound(size_t columnIndex) const {
    return _lateralPlacement && _lateralPlacement->bobbinWindowOfWoundLeg.count(columnIndex) > 0;
}

Temperature::LateralWrap Temperature::lateralWrapGeometry(size_t columnIndex) const {
    if (_ringTopology) {
        // A ring leg is wrapped by its own former (TemperatureRing.cpp), not by the leg plus the merged bobbin's wall.
        for (const auto& leg : _ringTopology->legs) {
            if (leg.columnIndex != columnIndex || !leg.former) continue;
            const auto& former = leg.former.value();
            return LateralWrap{leg.axisX, former.halfWidth, former.halfDepth, leg.axisX + leg.sign * leg.width / 2.0,
                               former.wallThickness, former.shape};
        }
        throw std::logic_error("Temperature::lateralWrapGeometry: column " + std::to_string(columnIndex) + " is not a wound leg of the ring.");
    }
    auto core = _magnetic.get_core();
    auto columns = core.get_processed_description()->get_columns();
    if (columnIndex >= columns.size()) {
        throw std::runtime_error("Temperature::lateralWrapGeometry: column " + std::to_string(columnIndex) + " out of range.");
    }
    auto bobbinVariant = _magnetic.get_coil().get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description()) {
        throw std::runtime_error("Temperature::lateralWrapGeometry: bobbin is not resolved or not processed.");
    }
    const double wall = std::get<Bobbin>(bobbinVariant).get_processed_description()->get_column_thickness();
    if (wall < 0) {
        throw std::runtime_error("Temperature::lateralWrapGeometry: negative bobbin column thickness.");
    }
    const auto& leg = columns[columnIndex];
    LateralWrap wrap;
    wrap.axisX = leg.get_coordinates()[0];
    wrap.halfWidth = leg.get_width() / 2.0 + wall;
    wrap.halfDepth = leg.get_depth() / 2.0 + wall;
    // The leg's face toward the main column (the window side).
    wrap.legFaceX = wrap.axisX > 0 ? wrap.axisX - leg.get_width() / 2.0 : wrap.axisX + leg.get_width() / 2.0;
    wrap.wallThickness = wall;
    wrap.shape = leg.get_shape();
    return wrap;
}

size_t Temperature::legNodeIndex(size_t columnIndex) const {
    const std::string name = "Core_Column_" + std::to_string(columnIndex);
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_LATERAL_COLUMN && _nodes[i].name == name) return i;
    }
    throw std::runtime_error("Temperature::legNodeIndex: no node for outer leg column " + std::to_string(columnIndex) + ".");
}

void Temperature::createToroidalCoreNodes() {
    auto core = _magnetic.get_core();
    auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    
    if (dimensions.find("A") == dimensions.end() || 
        dimensions.find("B") == dimensions.end() || 
        dimensions.find("C") == dimensions.end()) {
        throw std::runtime_error("Toroidal core dimensions must include keys A (outer diameter), "
                                 "B (inner diameter), and C (height)");
    }
    double outerDiameter = dimensions["A"];
    double innerDiameter = dimensions["B"];
    double height = dimensions["C"];
    
    double windingWindowInnerRadius = innerDiameter / 2.0;
    double windingWindowOuterRadius = outerDiameter / 2.0;
    double meanRadius = (windingWindowInnerRadius + windingWindowOuterRadius) / 2.0;
    
    size_t numSegments = _config.toroidalSegments;
    double angularStep = 2.0 * M_PI / numSegments;
    
    double coreK = getCoreThermalConductivity();
    
    // A segment's radial faces start fully exposed. Which share of them a winding covers is decided
    // ONCE, by createToroidalConvectionConnections, from the TURN nodes resting on each face (ABT
    // #1735). This used to be computed here from the coil's turn description even in core-only
    // mode -- where no turn exists in the network -- so the "bare core" of the first-pass solve
    // was wrapped in invisible copper (a T 20/10/7 wound with 60 turns lost its whole bore).

    // Pre-calculate loss weighting proportional to 1/r^2 (B ~ 1/r, losses ~ B^2)
    // Each segment's mean radius determines its share of total core losses
    double lossWeightSum = 0.0;
    std::vector<double> segmentLossWeights(numSegments);
    for (size_t i = 0; i < numSegments; ++i) {
        // All segments have same mean radius in toroidal azimuthal segmentation,
        // so losses are equal per segment (radial variation is within each segment)
        // For azimuthal segmentation: the loss distribution is uniform around the ring
        segmentLossWeights[i] = 1.0;
        lossWeightSum += segmentLossWeights[i];
    }
    
    for (size_t i = 0; i < numSegments; ++i) {
        double angle = i * angularStep;
        double midAngle = angle + angularStep / 2.0;
        
        ThermalNetworkNode node;
        node.part = ThermalNodePartType::CORE_TOROIDAL_SEGMENT;
        node.name = "Core_Segment_" + std::to_string(i);
        node.temperature = _config.ambientTemperature;
        // Distribute losses proportionally (currently uniform for azimuthal segments,
        // but framework supports non-uniform distribution if segments are radially split)
        node.powerDissipation = _config.coreLosses * (segmentLossWeights[i] / lossWeightSum);
        
        node.physicalCoordinates = {
            meanRadius * std::cos(midAngle),
            meanRadius * std::sin(midAngle),
            0
        };
        
        // Initialize quadrants for core segment
        double segmentArcLength = meanRadius * angularStep;
        double radialDepth = windingWindowOuterRadius - windingWindowInnerRadius;
        double radialLength = radialDepth / 2.0;
        
        double innerCircumference = 2.0 * M_PI * windingWindowInnerRadius;
        double radialInnerArea = (innerCircumference / numSegments) * height;
        
        double outerCircumference = 2.0 * M_PI * windingWindowOuterRadius;
        double radialOuterArea = (outerCircumference / numSegments) * height;
        
        double tangentialArea = radialDepth * height;
        
        node.quadrants[0].face = ThermalNodeFace::RADIAL_INNER;
        node.quadrants[0].surfaceArea = radialInnerArea;
        node.quadrants[0].length = radialLength;
        node.quadrants[0].thermalConductivity = coreK;
        node.quadrants[0].surfaceCoverage = 1.0;
        
        node.quadrants[1].face = ThermalNodeFace::RADIAL_OUTER;
        node.quadrants[1].surfaceArea = radialOuterArea;
        node.quadrants[1].length = radialLength;
        node.quadrants[1].thermalConductivity = coreK;
        node.quadrants[1].surfaceCoverage = 1.0;
        
        node.quadrants[2].face = ThermalNodeFace::TANGENTIAL_LEFT;
        node.quadrants[2].surfaceArea = tangentialArea;
        node.quadrants[2].length = segmentArcLength / 2.0;
        node.quadrants[2].thermalConductivity = coreK;
        node.quadrants[2].surfaceCoverage = 1.0;  // Tangential faces fully exposed
        
        node.quadrants[3].face = ThermalNodeFace::TANGENTIAL_RIGHT;
        node.quadrants[3].surfaceArea = tangentialArea;
        node.quadrants[3].length = segmentArcLength / 2.0;
        node.quadrants[3].thermalConductivity = coreK;
        node.quadrants[3].surfaceCoverage = 1.0;  // Tangential faces fully exposed
        
        // Set limit coordinates for core segment quadrants (surface positions for conduction detection)
        // RADIAL_INNER: at inner radius facing toward winding window
        node.quadrants[0].limitCoordinates = {
            windingWindowInnerRadius * std::cos(midAngle),
            windingWindowInnerRadius * std::sin(midAngle),
            0.0
        };
        // RADIAL_OUTER: at outer radius facing away from center
        node.quadrants[1].limitCoordinates = {
            windingWindowOuterRadius * std::cos(midAngle),
            windingWindowOuterRadius * std::sin(midAngle),
            0.0
        };
        // TANGENTIAL_LEFT: at segment start angle
        node.quadrants[2].limitCoordinates = {
            meanRadius * std::cos(angle),
            meanRadius * std::sin(angle),
            0.0
        };
        // TANGENTIAL_RIGHT: at segment end angle
        node.quadrants[3].limitCoordinates = {
            meanRadius * std::cos(angle + angularStep),
            meanRadius * std::sin(angle + angularStep),
            0.0
        };
        
        _nodes.push_back(node);
    }
}

void Temperature::createConcentricCoreNodes() {
    auto core = _magnetic.get_core();
    auto columns = core.get_columns();
    auto processedDesc = core.get_processed_description();
    
    if (columns.empty()) {
        throw std::runtime_error("Temperature::createConcentricCoreNodes: Core has no columns. "
                                 "Cannot build thermal model without core column geometry.");
    }
    if (!processedDesc) {
        throw std::runtime_error("Temperature::createConcentricCoreNodes: Core is missing processed description. "
                                 "Cannot build thermal model without core dimensions.");
    }
    
    double coreK = getCoreThermalConductivity();
    double coreWidth = processedDesc->get_width();
    double coreHeight = processedDesc->get_height();
    double coreDepth = processedDesc->get_depth();
    
    // Get gaps for each column
    auto gaps = core.get_functional_description().get_gapping();
    
    // Find main (central) column and right lateral column
    auto mainColumn = core.find_closest_column_by_coordinates({0, 0, 0});
    auto rightColumn = core.find_closest_column_by_coordinates(
        std::vector<double>({coreWidth / 2, 0, -coreDepth / 2}));
    
    // Helper to count gaps in a column
    

    // =========================================================================
    // Volume-proportional loss distribution (replaces hardcoded 40/20/10/10)
    // =========================================================================
    auto corePiece = CorePiece::factory(core.resolve_shape());
    auto lossFractions = corePiece->calculate_core_loss_fractions();

    double centralColumnLosses = _config.coreLosses * lossFractions.centralColumn;
    double lateralColumnLosses = _config.coreLosses * lossFractions.lateralColumn;
    double topYokeLosses       = _config.coreLosses * lossFractions.topYoke;
    double bottomYokeLosses    = _config.coreLosses * lossFractions.bottomYoke;

    // Core loss distribution calculated
    // =========================================================================

    // =========================================================================
    // IMP-NEW-12: HALF-CORE SYMMETRY MODEL
    // =========================================================================
    // This model uses HALF the core depth for concentric cores (front-back symmetry about z = 0).
    // - Node volumes are halved -> power dissipation per node is correct (same W/m3)
    // - Surface areas are halved -> convection area represents one half only
    // - The symmetry correction is applied by doubling all convection surface areas
    //   to account for the other symmetric half
    // In x, the nodes model the section concentricCoreSection() gives (ABT #3062): the +x half of a core mirrored
    // about the wound column (E, ETD, PQ, ...), standing for both halves; the whole of a U or C core, whose second
    // leg lies on one side only.
    // =========================================================================
    // Create central column node(s) - using HALF depth for symmetry (left half only)
    double halfDepth = mainColumn.get_depth() / 2.0;  // Model half the core
    // Always create a single central column node with standard name for painter compatibility
    // (Chunked nodes would require painter support for matching)
    ThermalNetworkNode node;
    node.part = ThermalNodePartType::CORE_CENTRAL_COLUMN;
    node.name = "Core_Column_0";
    node.temperature = _config.ambientTemperature;
    node.powerDissipation = centralColumnLosses; // Volume-proportional
    node.physicalCoordinates = {0, 0, 0};
    node.initializeConcentricCoreQuadrants(mainColumn.get_width(), 
                                            mainColumn.get_height(), halfDepth, coreK);
    _nodes.push_back(node);
    
    // ABT #3062: the yokes span the modelled section: from the wound column (x = 0) to the outer edge (coreWidth / 2)
    // on a mirrored core, as thick as half the wound column (its flux splits between two legs); the whole width of a
    // U or C core, centred between its legs, as thick as the wound column (one return leg carries all the flux).
    const auto section = concentricCoreSection();

    // Create top yoke node - using HALF depth for symmetry
    ThermalNetworkNode topYoke;
    topYoke.part = ThermalNodePartType::CORE_TOP_YOKE;
    topYoke.name = "Core_Top_Yoke";
    topYoke.temperature = _config.ambientTemperature;
    topYoke.powerDissipation = topYokeLosses; // Volume-proportional
    topYoke.physicalCoordinates = {section.yokeCenterX, coreHeight / 2 - section.yokeThickness / 2, 0};
    topYoke.initializeConcentricCoreQuadrants(section.yokeWidth, section.yokeThickness, coreDepth / 2, coreK);
    _nodes.push_back(topYoke);
    
    // Create bottom yoke node - using HALF depth for symmetry
    ThermalNetworkNode bottomYoke;
    bottomYoke.part = ThermalNodePartType::CORE_BOTTOM_YOKE;
    bottomYoke.name = "Core_Bottom_Yoke";
    bottomYoke.temperature = _config.ambientTemperature;
    bottomYoke.powerDissipation = bottomYokeLosses; // Volume-proportional
    bottomYoke.physicalCoordinates = {section.yokeCenterX, -coreHeight / 2 + section.yokeThickness / 2, 0};
    bottomYoke.initializeConcentricCoreQuadrants(section.yokeWidth, section.yokeThickness, coreDepth / 2, coreK);
    _nodes.push_back(bottomYoke);
    
    // ABT #1735: a winding on an outer leg breaks the left/right symmetry: each outer leg is its
    // own node, carrying half of the two-leg loss and (below) half of the yoke links and of the
    // legs' exterior. Unwound, the two halves are the old two-leg node exactly.
    if (_lateralPlacement) {
        for (size_t legIndex : {_lateralPlacement->plusLegIndex, _lateralPlacement->minusLegIndex}) {
            const auto& leg = columns[legIndex];
            double legX = leg.get_coordinates()[0];
            double sign = legX > 0 ? 1.0 : -1.0;
            ThermalNetworkNode legNode;
            legNode.part = ThermalNodePartType::CORE_LATERAL_COLUMN;
            legNode.name = "Core_Column_" + std::to_string(legIndex);  // painter matches by column index
            legNode.temperature = _config.ambientTemperature;
            legNode.powerDissipation = lateralColumnLosses / 2.0;
            legNode.physicalCoordinates = {sign * (coreWidth / 2 - leg.get_width() / 2), 0, 0};
            legNode.initializeConcentricCoreQuadrants(leg.get_width(), leg.get_height(), leg.get_depth() / 2.0, coreK);
            _nodes.push_back(legNode);
        }
        return;
    }

    // Create lateral column node: on a mirrored core the RIGHT leg, standing for both; on a U or C core its one
    // outer leg, at its real position (ABT #3062: U 41/12/12 32.3 mm from the wound leg, not 16.1 mm). It sets the
    // leg-yoke conduction distance and is the turns' radiation target.
    if (columns.size() > 1) {
        double latHalfDepth = rightColumn.get_depth() / 2.0; // Model half the core
        
        double offset = section.outerEdgeX - rightColumn.get_width() / 2;
        
        // Always create a single lateral column node with standard name for painter compatibility
        ThermalNetworkNode rightNode;
        rightNode.part = ThermalNodePartType::CORE_LATERAL_COLUMN;
        rightNode.name = "Core_Column_1";
        rightNode.temperature = _config.ambientTemperature;
        rightNode.powerDissipation = lateralColumnLosses; // Volume-proportional
        rightNode.physicalCoordinates = {offset, 0, 0};
        rightNode.initializeConcentricCoreQuadrants(rightColumn.get_width(), rightColumn.get_height(), latHalfDepth, coreK);
        _nodes.push_back(rightNode);
    }
}

void Temperature::createBobbinNodes() {
    auto bobbinOpt = _magnetic.get_mutable_coil().get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinOpt)) {
        throw std::runtime_error("Temperature::createBobbinNodes: Bobbin is not resolved to a Bobbin object. "
                                 "Bobbin reference must be resolved before thermal analysis.");
    }
    
    if (_isToroidal) {
        return;
    }
    
    auto bobbin = std::get<Bobbin>(bobbinOpt);
    auto processedDesc = bobbin.get_processed_description();
    if (!processedDesc) {
        throw std::runtime_error("Temperature::createBobbinNodes: Bobbin is missing processed description. "
                                 "Cannot build thermal model without bobbin geometry.");
    }
    
    double bobbinK = getBobbinThermalConductivity();
    double wallThickness = processedDesc->get_wall_thickness();
    
    // Only create bobbin nodes if there's actual wall thickness
    if (wallThickness <= 0) {
        return;
    }
    
    auto core = _magnetic.get_core();
    auto processedCore = core.get_processed_description();
    if (!processedCore) {
        throw std::runtime_error("Temperature::createBobbinNodes: Core is missing processed description. "
                                 "Cannot build thermal model without core dimensions.");
    }
    
    double coreDepth = processedCore->get_depth();
    
    // Get winding window for proper bobbin positioning
    auto windingWindows = core.get_winding_windows();
    if (windingWindows.empty()) {
        throw std::runtime_error("Temperature::createBobbinNodes: Core has no winding windows. "
                                 "Cannot create bobbin nodes without winding window geometry.");
    }
    if (!windingWindows[0].get_width().has_value() || !windingWindows[0].get_height().has_value()) {
        throw std::runtime_error("Temperature::createBobbinNodes: Winding window is missing width or height. "
                                 "Both dimensions must be specified for thermal analysis.");
    }
    double windingWindowWidth = windingWindows[0].get_width().value();
    double windingWindowHeight = windingWindows[0].get_height().value();
    if (windingWindowWidth <= 0 || windingWindowHeight <= 0) {
        throw std::runtime_error("Temperature::createBobbinNodes: Winding window has zero or negative dimensions. "
                                 "Width=" + std::to_string(windingWindowWidth) + ", Height=" + std::to_string(windingWindowHeight));
    }
    
    // Calculate bobbin positions
    // ABT #1454: the column wall is the bobbin's COLUMN thickness, lying between the core column
    // surface and the bobbin's column outer surface (processed columnWidth, a half-width) -- the
    // surface the first layer is wound on. It used to be placed with the FLANGE thickness, which
    // on PQ 26/25 left a 0.25 mm phantom gap between the wall and the turns resting on it.
    double columnThickness = processedDesc->get_column_thickness();
    if (columnThickness <= 0) {
        throw std::runtime_error("The bobbin has " + format_significant(wallThickness * 1e3) + " mm thick flanges but no "
                                 "column thickness, so the wall the winding rests on is unknown and the temperature cannot be "
                                 "calculated. Give the bobbin a column thickness, or choose a bobbin from the catalogue.");
    }
    if (!processedDesc->get_column_width()) {
        throw std::runtime_error("Temperature::createBobbinNodes: bobbin processed description has no "
                                 "columnWidth; the surface the winding rests on is undefined.");
    }
    double bobbinColumnOuterX = processedDesc->get_column_width().value();
    double bobbinColumnX = bobbinColumnOuterX - columnThickness / 2;
    
    // Bobbin yokes are aligned with core yokes (same X coordinate): coreWidth / 4 on a mirrored core, the window's
    // centre on a U or C core (ABT #3062: its yoke is centred between its legs, U 41/12/12 16.7 mm, not 10.2 mm).
    double bobbinYokeX = concentricCoreSection().yokeCenterX;
    
    // 1. Bobbin Central Column Wall
    // Positioned at the inner surface of the central column winding window
    ThermalNetworkNode columnWall;
    columnWall.part = ThermalNodePartType::BOBBIN_CENTRAL_COLUMN;
    columnWall.name = "Bobbin_CentralColumn_Wall";
    columnWall.temperature = _config.ambientTemperature;
    columnWall.powerDissipation = 0.0;
    // Position at the winding window inner edge (closer to center)
    columnWall.physicalCoordinates = {bobbinColumnX, 0, 0};
    columnWall.initializeConcentricCoreQuadrants(columnThickness, windingWindowHeight, coreDepth / 2, bobbinK);
    
    // Calculate surface coverage for the RIGHT face (facing turns)
    // Find turns that are adjacent to the bobbin central column
    std::vector<double> turnHeights;
    auto coil = _magnetic.get_mutable_coil();
    if (coil.get_turns_description()) {
        auto turns = coil.get_turns_description().value();
        for (const auto& turn : turns) {
            auto coords = turn.get_coordinates();
            if (coords.size() >= 2) {
                double turnX = coords[0];
                double turnY = coords[1];
                double turnWidth = 0;
                double turnHeight = 0;
                if (turn.get_dimensions().has_value() && turn.get_dimensions().value().size() >= 2) {
                    turnWidth = turn.get_dimensions().value()[0];   // X dimension
                    turnHeight = turn.get_dimensions().value()[1];  // Y dimension
                }
                // Check if turn is close to bobbin (within turn width + bobbin thickness)
                // ABT #1454: only the turns resting on the column (the first layer) cover it. With the
                // column now at its real surface, the old reach of a whole turn width plus the wall
                // thickness also took in the second layer and summed both layers' heights.
                double turnLeftEdge = turnX - turnWidth / 2;
                double bobbinRightEdge = bobbinColumnOuterX;
                if (std::abs(turnLeftEdge - bobbinRightEdge) < turnWidth / 2 && 
                    turnY >= -windingWindowHeight/2 && turnY <= windingWindowHeight/2) {
                    turnHeights.push_back(turnHeight);
                }
            }
        }
    }
    double rightFaceCoverage = ThermalNetworkNode::calculateConcentricSurfaceCoverage(
        windingWindowHeight, turnHeights);
    columnWall.quadrants[0].surfaceCoverage = rightFaceCoverage;  // RIGHT face
    
    _nodes.push_back(columnWall);
    
    // 2. Bobbin Top Yoke Wall
    // Positioned at the top of the winding window
    ThermalNetworkNode topYokeWall;
    topYokeWall.part = ThermalNodePartType::BOBBIN_TOP_YOKE;
    topYokeWall.name = "Bobbin_TopYoke_Wall";
    topYokeWall.temperature = _config.ambientTemperature;
    topYokeWall.powerDissipation = 0.0;
    // X: outer edge of winding window, Y: top of winding window
    double windingWindowTop = windingWindowHeight / 2;
    topYokeWall.physicalCoordinates = {bobbinYokeX, windingWindowTop - wallThickness / 2, 0};
    topYokeWall.initializeConcentricCoreQuadrants(windingWindowWidth / 2, wallThickness, coreDepth / 2, bobbinK);
    
    // Calculate surface coverage for the RIGHT face (facing turns)
    std::vector<double> topYokeTurnWidths;
    if (coil.get_turns_description()) {
        auto turns = coil.get_turns_description().value();
        for (const auto& turn : turns) {
            auto coords = turn.get_coordinates();
            if (coords.size() >= 2) {
                double turnX = coords[0];
                double turnY = coords[1];
                double turnWidth = 0;
                double turnHeight = 0;
                if (turn.get_dimensions().has_value() && turn.get_dimensions().value().size() >= 2) {
                    turnWidth = turn.get_dimensions().value()[0];   // X dimension
                    turnHeight = turn.get_dimensions().value()[1];  // Y dimension
                }
                // Check if turn is near the top yoke's right face
                double turnBottom = turnY - turnHeight / 2;
                double yokeTop = windingWindowTop;
                if (std::abs(turnBottom - yokeTop) < (turnHeight + wallThickness) &&
                    turnX >= bobbinYokeX - windingWindowWidth/4 && turnX <= bobbinYokeX + windingWindowWidth/2) {
                    topYokeTurnWidths.push_back(turnWidth);
                }
            }
        }
    }
    double topYokeRightCoverage = ThermalNetworkNode::calculateConcentricSurfaceCoverage(
        windingWindowWidth / 2, topYokeTurnWidths);
    topYokeWall.quadrants[0].surfaceCoverage = topYokeRightCoverage;  // RIGHT face
    
    _nodes.push_back(topYokeWall);
    
    // 3. Bobbin Bottom Yoke Wall
    // Positioned at the bottom of the winding window
    ThermalNetworkNode bottomYokeWall;
    bottomYokeWall.part = ThermalNodePartType::BOBBIN_BOTTOM_YOKE;
    bottomYokeWall.name = "Bobbin_BottomYoke_Wall";
    bottomYokeWall.temperature = _config.ambientTemperature;
    bottomYokeWall.powerDissipation = 0.0;
    double windingWindowBottom = -windingWindowHeight / 2;
    bottomYokeWall.physicalCoordinates = {bobbinYokeX, windingWindowBottom + wallThickness / 2, 0};
    bottomYokeWall.initializeConcentricCoreQuadrants(windingWindowWidth / 2, wallThickness, coreDepth / 2, bobbinK);
    
    // Calculate surface coverage for the RIGHT face (facing turns)
    std::vector<double> bottomYokeTurnWidths;
    if (coil.get_turns_description()) {
        auto turns = coil.get_turns_description().value();
        for (const auto& turn : turns) {
            auto coords = turn.get_coordinates();
            if (coords.size() >= 2) {
                double turnX = coords[0];
                double turnY = coords[1];
                double turnWidth = 0;
                double turnHeight = 0;
                if (turn.get_dimensions().has_value() && turn.get_dimensions().value().size() >= 2) {
                    turnWidth = turn.get_dimensions().value()[0];   // X dimension
                    turnHeight = turn.get_dimensions().value()[1];  // Y dimension
                }
                // Check if turn is near the bottom yoke's right face
                double turnTop = turnY + turnHeight / 2;
                double yokeBottom = windingWindowBottom;
                if (std::abs(turnTop - yokeBottom) < (turnHeight + wallThickness) &&
                    turnX >= bobbinYokeX - windingWindowWidth/4 && turnX <= bobbinYokeX + windingWindowWidth/2) {
                    bottomYokeTurnWidths.push_back(turnWidth);
                }
            }
        }
    }
    double bottomYokeRightCoverage = ThermalNetworkNode::calculateConcentricSurfaceCoverage(
        windingWindowWidth / 2, bottomYokeTurnWidths);
    bottomYokeWall.quadrants[0].surfaceCoverage = bottomYokeRightCoverage;  // RIGHT face
    
    _nodes.push_back(bottomYokeWall);
}

namespace {
// ABT #1540: an insulation layer drawn in Cartesian coordinates with orientation CONTIGUOUS is a
// tape lying across the winding window between axially stacked sections or layers: its dimensions
// are [radial span, thickness]. Every other concentric layer is wrapped around the column and is
// [thickness, axial span]. Same rule as Coil::get_insulation_layer_thickness.
bool isCartesianLayerAcrossWindow(const Layer& layer) {
    auto coordinateSystem = layer.get_coordinate_system();
    if (coordinateSystem && coordinateSystem.value() != MAS::CoordinateSystem::CARTESIAN) {
        return false;
    }
    return layer.get_orientation() == WindingOrientation::CONTIGUOUS;
}
} // namespace

void Temperature::createInsulationLayerNodes() {
    auto coil = _magnetic.get_mutable_coil();
    
    // Check if we have layers description
    if (!coil.get_layers_description()) {
        if (THERMAL_DEBUG) {
        }
        return;
    }
    
    // Get all insulation layers
    auto insulationLayers = coil.get_layers_description_insulation();
    if (insulationLayers.empty()) {
        if (THERMAL_DEBUG) {
        }
        return;
    }
    
    if (THERMAL_DEBUG) {
    }
    
    // Get core depth for insulation layer depth
    auto core = _magnetic.get_core();
    auto processedCore = core.get_processed_description();
    if (!processedCore) {
        throw std::runtime_error("Temperature::createInsulationLayerNodes: Core is missing processed description. "
                                 "Cannot determine core depth for insulation layer geometry.");
    }
    double coreDepth = processedCore->get_depth();
    
    size_t layerIdx = 0;
    size_t createdCount = 0;
    
    if (THERMAL_DEBUG) {
    }
    
    for (const auto& layer : insulationLayers) {
        if (THERMAL_DEBUG) {
        }
        // Skip layers without proper dimensions or coordinates
        if (layer.get_dimensions().size() < 2) {
            continue;
        }
        if (layer.get_coordinates().size() < 2) {
            continue;
        }
        
        // Note: dimensions[1] is angular span, which can be in degrees or millidegrees depending on source
        double angularSpan = layer.get_dimensions()[1];
        // If it's > 1000, it's probably millidegrees (360000 = 360°), otherwise it's degrees (360 = 360°)
        double angularSpanDegrees = (angularSpan > 1000.0) ? (angularSpan / 1000.0) : angularSpan;
        bool isFullCircle = (angularSpanDegrees >= 359.0);
        
        // Get layer center coordinates
        double layerX = layer.get_coordinates()[0];
        double layerY = layer.get_coordinates()[1];
        
        // Get layer geometry
        double layerWidth = layer.get_dimensions()[0];   // X dimension (thickness)
        double layerHeight = layer.get_dimensions()[1];  // Y dimension (span)
        double layerDepth = coreDepth / 2.0;  // Half depth for single side modeling
        
        // A zero-thickness concentric layer with no specified thickness is the coil winder's
        // geometric boundary marker between touching layers, not physical insulation — the same
        // convention the toroidal branch above already honours by skipping. Fabricating a 0.1 mm
        // wall here (the old behaviour, firing 71x across the suite) invented insulation that
        // does not exist and, worse, phantom convecting/radiating surfaces INSIDE the winding.
        // Real specified thickness is honoured; true zero is skipped, and the turns connect
        // directly across the boundary exactly as they physically touch.
        //
        // ABT #1540: the thickness is dimensions[0] only for a layer wrapped around the column. A
        // tape lying ACROSS the window between axially stacked sections (Cartesian, orientation
        // CONTIGUOUS) is drawn [radial span, thickness], so its thickness is dimensions[1] --
        // the same rule Coil::get_insulation_layer_thickness applies. Testing dimensions[0] alone
        // let a zero-thickness inter-section marker through as a node with no height: nothing
        // could bear on it, and it then stood "between" the turns resting on it.
        const bool liesAcrossWindow = !_isToroidal && isCartesianLayerAcrossWindow(layer);
        double& drawnThickness = liesAcrossWindow ? layerHeight : layerWidth;
        if (!_isToroidal && drawnThickness < 1e-9) {
            double specifiedThickness = coil.get_insulation_layer_thickness(layer);
            if (specifiedThickness > 1e-9) {
                drawnThickness = specifiedThickness;
            } else {
                layerIdx++;
                continue;
            }
        }
        
        // The layer's thermal conductivity is its material's MAS value. Resolution failures
        // propagate, and a material without the property throws: the polyimide-class 0.2 W/(m K)
        // that used to stand in for it was nobody's datasheet (ABT #1462).
        auto insulationMaterial = coil.resolve_insulation_layer_insulation_material(layer);
        if (!insulationMaterial.get_thermal_conductivity()) {
            throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING,
                "Temperature::createInsulationLayerNodes: insulation layer '" + layer.get_name() + "' is made of '" +
                insulationMaterial.get_name() + "', which has no thermalConductivity in MAS; the layer's conduction "
                "cannot be modelled. Add a sourced value to the material in MAS.");
        }
        double layerK = insulationMaterial.get_thermal_conductivity().value();
        if (!std::isfinite(layerK) || layerK <= 0) {
            throw MaterialException(ErrorCode::MATERIAL_INVALID_PROPERTY,
                "Temperature::createInsulationLayerNodes: insulation material '" + insulationMaterial.get_name() +
                "' has a non-positive or non-finite thermalConductivity (" + std::to_string(layerK) + " W/(m K)) in MAS.");
        }
        
        // Check coordinate system
        auto coordSystem = layer.get_coordinate_system();
        bool isPolar = coordSystem.has_value() && 
                       coordSystem.value() == MAS::CoordinateSystem::POLAR;
        
        if (_isToroidal && isPolar) {
            // For toroidal cores with polar coordinates, chunk the insulation layer
            // into segments matching the core's angular segmentation
            // Each segment gets INNER and OUTER nodes (like turns)
            
            // layerX = radial height (distance from winding window inner surface to layer center)
            // layerY = angle in degrees (center angle of the layer)
            // layerWidth = radial thickness  
            // layerHeight = angular span in millidegrees
            
            double radialHeight = layerX;  // Distance from winding window inner surface to layer center
            double centerAngleDeg = layerY;
            double radialThickness = layerWidth;
            double angularSpanDeg = layerHeight / 1000.0;  // Convert from millidegrees

            if (radialThickness < 1e-9) {
                // Zero-thickness = geometric boundary marker from coil winder, not physical insulation.
                // Skip node creation; turns will connect directly across this boundary.
                layerIdx++;
                continue;
            }

            // ABT #526: the inner/outer RING model below represents a WRAP — insulation wound
            // around the full toroid, whose segments form closed conduction rings hugging the
            // turns. A PARTIAL-ARC toroidal layer is not a wrap: it is a sector SEPARATOR (the
            // spacer between a CMC's winding sectors), a radial wall in the bore. Forcing it
            // through the ring model places its "inner ring" node at B/2 - radialHeight — the
            // middle of the bore, millimetres from every turn (measured 3.5 mm from the nearest
            // turn on 07_cmc_t2515) — where no proximity check can legitimately connect it, and
            // the solver then rightly refuses the orphan. Until sector separators get their own
            // radial-wall topology (tracked in #526), they are not represented: their only
            // thermal role is sector-to-sector conduction through thin tape, a minor path next
            // to the shared core both sectors sit on.
            if (!isFullCircle) {
                layerIdx++;
                continue;
            }

            // Get core dimensions
            auto coreDims = flatten_dimensions(core.resolve_shape().get_dimensions().value());
            double innerDiameter = coreDims["B"];  // Inner hole diameter
            double outerDiameter = coreDims["A"];  // Outer core diameter
            
            // For insulation layers wrapping around the core:
            // - Inner nodes: inside the hole, toward center (B/2 - radialHeight)
            // - Outer nodes: outside the core, away from center (A/2 + radialHeight)
            double innerSurfaceRadius = innerDiameter / 2.0 - radialHeight;
            double outerSurfaceRadius = outerDiameter / 2.0 + radialHeight;

            // For toroidal coils with CONTIGUOUS section orientation, the winding fans out
            // around the OD with much wider angular spacing than the section-boundary IL nodes
            // can represent. Outer-side IL nodes ended up spuriously blocking turn-to-turn
            // connections on the outer face (insulationNodeBetween over-trigger) AND failed
            // the strict turn-to-IL proximity check, leaving outer turns disconnected.
            // Skip outer-side IL nodes for contiguous toroidals: outer turns will connect
            // directly to each other and to ambient where exposed.
            // A bobbin whose sections orientation cannot be read throws: taking it as "not
            // contiguous" built the outer ring nodes the comment above says must not exist (ABT #1462).
            bool skipOuterIlNodes = false;
            {
                auto bobbinOpt = coil.get_bobbin();
                if (std::holds_alternative<Bobbin>(bobbinOpt)) {
                    auto bobbin = std::get<Bobbin>(bobbinOpt);
                    auto secOrient = bobbin.get_winding_window_sections_orientation(0);
                    skipOuterIlNodes = (secOrient == WindingOrientation::CONTIGUOUS);
                }
            }
            
            // Use same number of segments as toroidal core
            size_t numSegments = _config.toroidalSegments;
            double angularStep = 2.0 * M_PI / numSegments;
            
            // Calculate which segments this insulation layer covers
            double layerStartAngle = (centerAngleDeg - angularSpanDeg / 2.0) * M_PI / 180.0;
            double layerEndAngle = (centerAngleDeg + angularSpanDeg / 2.0) * M_PI / 180.0;
            
            // Normalize angles to [0, 2π)
            auto normalizeAngle = [](double a) {
                while (a < 0) a += 2.0 * M_PI;
                while (a >= 2.0 * M_PI) a -= 2.0 * M_PI;
                return a;
            };
            layerStartAngle = normalizeAngle(layerStartAngle);
            layerEndAngle = normalizeAngle(layerEndAngle);
            
            // Create INNER and OUTER nodes for each overlapping segment
            for (size_t segIdx = 0; segIdx < numSegments; ++segIdx) {
                double segAngle = segIdx * angularStep;
                double segMidAngle = segAngle + angularStep / 2.0;
                double segEnd = segAngle + angularStep;
                
                // Check overlap (full-circle layers overlap with all segments)
                bool overlaps = isFullCircle;
                if (!overlaps) {
                    if (layerStartAngle <= layerEndAngle) {
                        overlaps = (segAngle < layerEndAngle && segEnd > layerStartAngle);
                    } else {
                        overlaps = (segAngle < layerEndAngle || segEnd > layerStartAngle);
                    }
                }
                
                if (!overlaps) continue;
                
                // Calculate segment arc length (at average radius)
                double avgRadius = (innerSurfaceRadius + outerSurfaceRadius) / 2.0;
                double segmentArcLength = avgRadius * angularStep;
                
                // Create INNER node (at inner surface of insulation layer)
                ThermalNetworkNode innerNode;
                innerNode.part = ThermalNodePartType::INSULATION_LAYER;
                innerNode.name = "IL_" + std::to_string(layerIdx) + "_" + std::to_string(segIdx) + "_i";
                innerNode.insulationLayerIndex = layerIdx;
                innerNode.temperature = _config.ambientTemperature;
                innerNode.powerDissipation = 0.0;
                innerNode.isInnerTurn = true;  // Mark as inner surface
                
                double innerX = innerSurfaceRadius * std::cos(segMidAngle);
                double innerY = innerSurfaceRadius * std::sin(segMidAngle);
                innerNode.physicalCoordinates = {innerX, innerY, 0};
                innerNode.initializeInsulationLayerQuadrants(radialThickness, segmentArcLength, layerDepth, layerK);
                
                // Override tangential limit coordinates to match segment boundaries
                // (generic ±90° perpendicular from initializeInsulationLayerQuadrants doesn't
                //  align with angular segment edges for toroidal layout)
                innerNode.quadrants[2].limitCoordinates = {
                    innerSurfaceRadius * std::cos(segAngle),
                    innerSurfaceRadius * std::sin(segAngle),
                    0.0
                };
                innerNode.quadrants[3].limitCoordinates = {
                    innerSurfaceRadius * std::cos(segEnd),
                    innerSurfaceRadius * std::sin(segEnd),
                    0.0
                };
                
                _nodes.push_back(innerNode);
                createdCount++;
                
                if (skipOuterIlNodes) {
                    if (THERMAL_DEBUG) {
                        std::cout << "Created insulation node (contiguous toroidal, outer skipped): "
                                  << innerNode.name << " at radius=" << innerSurfaceRadius * 1000 << "mm" << std::endl;
                    }
                    continue;
                }

                // Create OUTER node (at outer surface of insulation layer)
                ThermalNetworkNode outerNode;
                outerNode.part = ThermalNodePartType::INSULATION_LAYER;
                outerNode.name = "IL_" + std::to_string(layerIdx) + "_" + std::to_string(segIdx) + "_o";
                outerNode.insulationLayerIndex = layerIdx;
                outerNode.temperature = _config.ambientTemperature;
                outerNode.powerDissipation = 0.0;
                outerNode.isInnerTurn = false;  // Mark as outer surface
                
                double outerX = outerSurfaceRadius * std::cos(segMidAngle);
                double outerY = outerSurfaceRadius * std::sin(segMidAngle);
                outerNode.physicalCoordinates = {outerX, outerY, 0};
                outerNode.initializeInsulationLayerQuadrants(radialThickness, segmentArcLength, layerDepth, layerK);
                
                // Override tangential limit coordinates to match segment boundaries
                outerNode.quadrants[2].limitCoordinates = {
                    outerSurfaceRadius * std::cos(segAngle),
                    outerSurfaceRadius * std::sin(segAngle),
                    0.0
                };
                outerNode.quadrants[3].limitCoordinates = {
                    outerSurfaceRadius * std::cos(segEnd),
                    outerSurfaceRadius * std::sin(segEnd),
                    0.0
                };
                
                _nodes.push_back(outerNode);
                createdCount++;
                
                if (THERMAL_DEBUG) {
                    std::cout << "Created insulation nodes: " << innerNode.name << " at radius=" 
                              << innerSurfaceRadius * 1000 << "mm, " << outerNode.name << " at radius=" 
                              << outerSurfaceRadius * 1000 << "mm" << std::endl;
                }
            }
            layerIdx++;
        } else {
            // For concentric cores or Cartesian coordinates: single node
            if (isPolar) {
                // Convert polar to Cartesian
                double radius = layerX;
                double angleDeg = layerY;
                double angleRad = angleDeg * M_PI / 180.0;
                
                layerX = radius * std::cos(angleRad);
                layerY = radius * std::sin(angleRad);
                
                double radialThickness = layerWidth;
                double angularSpanDeg = layerHeight / 1000.0;
                double angularSpanRad = angularSpanDeg * M_PI / 180.0;
                double arcLength = radius * angularSpanRad;
                
                layerWidth = radialThickness;
                layerHeight = arcLength;
            }
            
            // Create single insulation layer node
            ThermalNetworkNode insulationNode;
            insulationNode.part = ThermalNodePartType::INSULATION_LAYER;
            insulationNode.name = "L_" + std::to_string(layerIdx);
            insulationNode.insulationLayerIndex = layerIdx;
            insulationNode.temperature = _config.ambientTemperature;
            insulationNode.powerDissipation = 0.0;
            insulationNode.physicalCoordinates = {layerX, layerY, 0};
            
            insulationNode.initializeInsulationLayerQuadrants(layerWidth, layerHeight, layerDepth, layerK);

            // ABT #461 (winding bottleneck): a concentric insulation layer WRAPS the winding — its
            // radial faces are wrap surfaces of length computeTurnLengthAtRadius(r), exactly like
            // the turns it encloses, NOT section-plane rectangles of depth coreDepth/2. The
            // initializer above set section-plane areas (axial span x half core depth), which
            // under-counted the outermost layer's exposed skin ~8x on the studied flyback
            // (1.17 cm2 vs the ~9 cm2 wrap) and forced the solver to shed the winding's heat
            // through a postage stamp. Override the four quadrant areas with wrap-length areas;
            // limit coordinates and node dimensions stay as initialized (conduction contact logic
            // is unchanged — only the exposed-surface accounting was wrong). These are FULL-wrap
            // areas like the turns', so the half-core symmetry doubling in the convection builder
            // must skip INSULATION_LAYER sources (it does, alongside TURN).
            if (!_isToroidal) {
                ColumnShape wrapColumnShape = ColumnShape::ROUND;
                double wrapColumnWidth = 0.0;
                double wrapColumnDepth = 0.0;
                auto bobbinVariant = coil.get_bobbin();
                if (std::holds_alternative<Bobbin>(bobbinVariant)) {
                    auto bobbinDesc = std::get<Bobbin>(bobbinVariant).get_processed_description();
                    if (bobbinDesc) {
                        wrapColumnShape = bobbinDesc->get_column_shape();
                        wrapColumnWidth = bobbinDesc->get_column_width().value_or(0.0);
                        wrapColumnDepth = bobbinDesc->get_column_depth();
                    }
                }
                double wrapRadius = layerX;
                bool onPlusLeg = false;
                if (_lateralPlacement) {
                    insulationNode.woundColumnIndex = woundColumnOfSection(layer.get_section(), "insulation layer " + layer.get_name());
                    if (isLateralWound(insulationNode)) {
                        auto wrap = lateralWrapGeometry(insulationNode.woundColumnIndex.value());
                        wrapRadius = std::abs(layerX - wrap.axisX);
                        wrapColumnShape = wrap.shape;
                        wrapColumnWidth = wrap.halfWidth;
                        wrapColumnDepth = wrap.halfDepth;
                        onPlusLeg = lateralSide(insulationNode) > 0;
                    }
                }
                double innerRadius = std::max(wrapRadius - layerWidth / 2.0, 1e-6);
                double outerRadius = wrapRadius + layerWidth / 2.0;
                double wrapInner = ThermalNetworkNode::computeTurnLengthAtRadius(
                    innerRadius, wrapColumnShape, wrapColumnWidth, wrapColumnDepth);
                double wrapOuter = ThermalNetworkNode::computeTurnLengthAtRadius(
                    outerRadius, wrapColumnShape, wrapColumnWidth, wrapColumnDepth);
                double wrapCenter = ThermalNetworkNode::computeTurnLengthAtRadius(
                    wrapRadius, wrapColumnShape, wrapColumnWidth, wrapColumnDepth);
                if (onPlusLeg) std::swap(wrapInner, wrapOuter);  // ABT #1735: +x leg, -x face is the far one
                insulationNode.quadrants[0].surfaceArea = layerHeight * wrapOuter;   // RADIAL_OUTER
                insulationNode.quadrants[1].surfaceArea = layerHeight * wrapInner;   // RADIAL_INNER
                insulationNode.quadrants[2].surfaceArea = layerWidth * wrapCenter;   // TOP
                insulationNode.quadrants[3].surfaceArea = layerWidth * wrapCenter;   // BOTTOM
            }

            _nodes.push_back(insulationNode);
            layerIdx++;
            createdCount++;
            
            if (THERMAL_DEBUG) {
                std::cout << "Created insulation layer node: " << insulationNode.name 
                          << " at (" << layerX * 1000 << "mm, " << layerY * 1000 << "mm)"
                          << " size (" << layerWidth * 1000 << "mm x " << layerHeight * 1000 << "mm)"
                          << std::endl;
            }
        }
    }
    
    if (THERMAL_DEBUG) {
    }
}

void Temperature::createTurnNodes() {
    auto coil = _magnetic.get_coil();
    auto turns = coil.get_turns_description();
    
    if (!turns) {
        throw std::runtime_error("Temperature::createTurnNodes: Coil has no turns description. "
                                 "Cannot build thermal model without turn geometry.");
    }
    if (turns->empty()) {
        throw std::runtime_error("Temperature::createTurnNodes: Coil has zero turns. "
                                 "Cannot build thermal model without turns to assign losses to.");
    }
    
    // Extract wire properties locally from the coil
    auto wireOpt = extractWire();
    if (!wireOpt) {
        throw std::runtime_error("Temperature::createTurnNodes: Cannot extract wire from coil. "
                                 "Wire properties are required for thermal analysis.");
    }
    
    // IMP-3: Use cached member variables
    double defaultWireWidth = _wireWidth;
    double defaultWireHeight = _wireHeight;
    double defaultWireThermalCond = _wireThermalCond;
    bool defaultIsRoundWire = _isRoundWire;
    std::optional<InsulationWireCoating> defaultWireCoating = wireOpt.value().resolve_coating();
    
    // Pre-compute turn counts per winding and per-turn index within winding
    // Uses incrementing counter per winding to handle interleaved windings correctly
    std::map<size_t, size_t> turnsPerWinding;
    std::map<size_t, size_t> windingTurnCounter;  // Incrementing counter per winding
    std::vector<size_t> turnIdxInWindingVec(turns->size(), 0);  // Per-turn index within its winding
    for (size_t i = 0; i < turns->size(); ++i) {
        size_t wIdx = coil.get_winding_index_by_name((*turns)[i].get_winding());
        turnIdxInWindingVec[i] = windingTurnCounter[wIdx];
        windingTurnCounter[wIdx]++;
        turnsPerWinding[wIdx]++;
    }
    
    // Get per-turn losses from simulation output if available
    // Per-turn losses are REQUIRED for accurate thermal analysis
    std::vector<double> turnLosses;
    bool hasPerTurnLosses = false;
    
    if (_config.windingLossesOutput) {
        auto lossesPerTurn = _config.windingLossesOutput->get_winding_losses_per_turn();
        if (lossesPerTurn && !lossesPerTurn->empty()) {
            hasPerTurnLosses = true;
            for (const auto& elem : *lossesPerTurn) {
                double loss = 0.0;
                if (elem.get_ohmic_losses()) {
                    loss += elem.get_ohmic_losses()->get_losses();
                }
                if (elem.get_skin_effect_losses()) {
                    auto harmonics = elem.get_skin_effect_losses()->get_losses_per_harmonic();
                    for (double h : harmonics) {
                        loss += h;
                    }
                }
                if (elem.get_proximity_effect_losses()) {
                    auto harmonics = elem.get_proximity_effect_losses()->get_losses_per_harmonic();
                    for (double h : harmonics) {
                        loss += h;
                    }
                }
                turnLosses.push_back(loss);
            }
        }
    } else if (_config.windingLosses <= 0.0) {
        // When total winding losses are zero, all turns have zero losses
        // No windingLossesOutput needed - this is an explicit zero, not a fallback
        hasPerTurnLosses = true;
        turnLosses.assign(turns->size(), 0.0);
    }
    
    if (_isToroidal) {
        
        
        // Per-turn losses are already calculated above in turnLosses vector
        // For toroidal cores, per-turn losses are strictly required
        if (!hasPerTurnLosses) {
            throw std::runtime_error("WindingLossesOutput with per-turn losses is required for thermal analysis. "
                                     "Use MagneticSimulator to calculate real losses per turn.");
        }
        
        // Validate that per-turn losses count matches turn count
        if (turnLosses.size() != turns->size()) {
            throw std::runtime_error("Per-turn losses count (" + std::to_string(turnLosses.size()) + 
                                     ") does not match turn count (" + std::to_string(turns->size()) + 
                                     "). The winding losses simulation and coil description are inconsistent.");
        }
        
        for (size_t t = 0; t < turns->size(); ++t) {
            const auto& turn = (*turns)[t];
            double turnLoss = turnLosses[t];
            
            // Calculate winding index and turn index within winding
            size_t windingIdx = coil.get_winding_index_by_name(turn.get_winding());
            size_t turnIdxInWinding = turnIdxInWindingVec[t];
            
            auto coords = turn.get_coordinates();
            if (coords.size() < 2) {
                throw std::runtime_error("Temperature::createToroidalTurnNodes: Turn " + turn.get_name() + 
                                         " has fewer than 2 coordinates. Valid coordinates are required for thermal analysis.");
            }
            double turnCenterRadius = std::sqrt(coords[0]*coords[0] + coords[1]*coords[1]);
            
            // Get wire dimensions from turn (use turn-specific if available, otherwise use defaults)
            double wireWidth = defaultWireWidth;
            double wireHeight = defaultWireHeight;
            if (turn.get_dimensions() && turn.get_dimensions()->size() >= 2) {
                wireWidth = (*turn.get_dimensions())[0];   // radial dimension
                wireHeight = (*turn.get_dimensions())[1];  // axial dimension
            }
            
            double totalTurnLength = turn.get_length();
            double halfLength = totalTurnLength / 2.0;
            
            // Check if we have proper additionalCoordinates for this turn
            bool hasAdditionalCoords = turn.get_additional_coordinates().has_value() && 
                                       !turn.get_additional_coordinates().value().empty() &&
                                       turn.get_additional_coordinates().value()[0].size() >= 2;
            
            // INNER NODE - at turn.get_coordinates() (inner surface, facing toward center/winding window)
            ThermalNetworkNode innerNode;
            innerNode.part = ThermalNodePartType::TURN;
            innerNode.name = turn.get_name() + "_Inner";
            
            if (THERMAL_DEBUG && t < 3) {
                std::cout << "Turn " << t << " coordinates: [" << coords[0] << ", " << coords[1] 
                          << "], radius=" << turnCenterRadius*1000 << "mm" << std::endl;
            }
            innerNode.temperature = _config.ambientTemperature;
            innerNode.windingIndex = static_cast<int>(windingIdx);
            innerNode.turnIndex = static_cast<int>(turnIdxInWinding);
            innerNode.turnDescriptionIndex = t;
            innerNode.isInnerTurn = true;
            
            // Use actual turn coordinates for inner surface
            double innerSurfaceX = coords[0];
            double innerSurfaceY = coords[1];
            double innerSurfaceRadius = turnCenterRadius;
            
            innerNode.physicalCoordinates = {innerSurfaceX, innerSurfaceY, 0};
            
            // If no additionalCoordinates, inner node gets ALL the loss and full length
            // If additionalCoordinates exist, split loss and length between inner and outer nodes
            if (hasAdditionalCoords) {
                innerNode.powerDissipation = turnLoss / 2.0;
                innerNode.initializeToroidalQuadrants(wireWidth, wireHeight, halfLength, 
                                                       defaultWireThermalCond, true, innerSurfaceRadius,
                                                       defaultWireCoating,
                                                       defaultIsRoundWire ? TurnCrossSectionalShape::ROUND : TurnCrossSectionalShape::RECTANGULAR);
            } else {
                innerNode.powerDissipation = turnLoss;  // All loss to inner node
                innerNode.initializeToroidalQuadrants(wireWidth, wireHeight, totalTurnLength, 
                                                       defaultWireThermalCond, true, innerSurfaceRadius,
                                                       defaultWireCoating,
                                                       defaultIsRoundWire ? TurnCrossSectionalShape::ROUND : TurnCrossSectionalShape::RECTANGULAR);
            }
            _nodes.push_back(innerNode);
            
            // OUTER NODE - only created if additionalCoordinates exist (proper turn geometry)
            if (hasAdditionalCoords) {
                ThermalNetworkNode outerNode;
                outerNode.part = ThermalNodePartType::TURN;
                outerNode.name = turn.get_name() + "_Outer";
                outerNode.temperature = _config.ambientTemperature;
                outerNode.powerDissipation = turnLoss / 2.0;
                outerNode.windingIndex = static_cast<int>(windingIdx);
                outerNode.turnIndex = static_cast<int>(turnIdxInWinding);
                outerNode.turnDescriptionIndex = t;
                outerNode.isInnerTurn = false;
                
                auto addCoords = turn.get_additional_coordinates().value()[0];
                double outerSurfaceX = addCoords[0];
                double outerSurfaceY = addCoords[1];
                double outerSurfaceRadius = std::sqrt(outerSurfaceX*outerSurfaceX + outerSurfaceY*outerSurfaceY);
                
                if (THERMAL_DEBUG && t < 3) {
                    std::cout << "Turn " << t << " additionalCoords: [" << outerSurfaceX << ", " << outerSurfaceY 
                              << "], radius=" << outerSurfaceRadius*1000 << "mm" << std::endl;
                }
                
                outerNode.physicalCoordinates = {outerSurfaceX, outerSurfaceY, 0};
                
                outerNode.initializeToroidalQuadrants(wireWidth, wireHeight, halfLength,
                                                       defaultWireThermalCond, false, outerSurfaceRadius,
                                                       defaultWireCoating,
                                                       defaultIsRoundWire ? TurnCrossSectionalShape::ROUND : TurnCrossSectionalShape::RECTANGULAR);
                _nodes.push_back(outerNode);
            }
        }
    } else {
        // Concentric cores - single node per turn
        // Get column geometry for turn length calculations at each face's radial position
        auto bobbinOpt = _magnetic.get_mutable_coil().get_bobbin();
        ColumnShape colShape = ColumnShape::ROUND;  // default
        double colWidth = 0.0;
        double colDepth = 0.0;
        if (std::holds_alternative<Bobbin>(bobbinOpt)) {
            auto bobbin = std::get<Bobbin>(bobbinOpt);
            auto bobbinDesc = bobbin.get_processed_description();
            if (bobbinDesc) {
                colShape = bobbinDesc->get_column_shape();
                colWidth = bobbinDesc->get_column_width().value_or(0.0);
                colDepth = bobbinDesc->get_column_depth();
            }
        }
        
        for (size_t t = 0; t < turns->size(); ++t) {
            const auto& turn = (*turns)[t];
            
            // Calculate winding index and turn index within winding
            size_t windingIdx = coil.get_winding_index_by_name(turn.get_winding());
            size_t turnIdxInWinding = turnIdxInWindingVec[t];
            
            ThermalNetworkNode node;
            node.part = ThermalNodePartType::TURN;
            node.name = turn.get_name();
            node.temperature = _config.ambientTemperature;
            // Per-turn losses are REQUIRED - no fallback allowed
            if (!hasPerTurnLosses || t >= turnLosses.size()) {
                throw std::runtime_error("Per-turn winding losses are required for thermal analysis. "
                                         "Use MagneticSimulator to calculate real losses per turn.");
            }
            node.powerDissipation = turnLosses[t];
            node.windingIndex = static_cast<int>(windingIdx);
            node.turnIndex = static_cast<int>(turnIdxInWinding);
            node.turnDescriptionIndex = t;
            
            auto coords = turn.get_coordinates();
            if (coords.size() >= 3) {
                node.physicalCoordinates = {coords[0], coords[1], coords[2]};
            } else if (coords.size() >= 2) {
                node.physicalCoordinates = {coords[0], coords[1], 0};
            } else {
                throw std::runtime_error("Temperature::createConcentricTurnNodes: Turn " + turn.get_name() + 
                                         " has fewer than 2 coordinates. Valid coordinates are required for thermal analysis.");
            }
            
            // Get wire dimensions from turn (each turn may have different wire size)
            double wireWidth = defaultWireWidth;
            double wireHeight = defaultWireHeight;
            bool isRoundWire = defaultIsRoundWire;
            if (turn.get_dimensions() && turn.get_dimensions()->size() >= 2) {
                wireWidth = (*turn.get_dimensions())[0];
                wireHeight = (*turn.get_dimensions())[1];
            }
            // Check turn's cross-sectional shape
            if (turn.get_cross_sectional_shape().has_value()) {
                isRoundWire = (turn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND);
            }
            
            // Use turn's x-coordinate (radial position) as centerRadius
            double centerRadius = coords[0];
            ColumnShape turnColShape = colShape;
            double turnColWidth = colWidth;
            double turnColDepth = colDepth;
            if (_lateralPlacement) {
                node.woundColumnIndex = woundColumnOfSection(turn.get_section(), "turn " + turn.get_name());
                if (isLateralWound(node)) {
                    auto wrap = lateralWrapGeometry(node.woundColumnIndex.value());
                    centerRadius = std::abs(coords[0] - wrap.axisX);
                    turnColShape = wrap.shape;
                    turnColWidth = wrap.halfWidth;
                    turnColDepth = wrap.halfDepth;
                }
            }
            node.initializeConcentricTurnQuadrants(wireWidth, wireHeight, centerRadius,
                                                   turnColShape, turnColWidth, turnColDepth,
                                                   defaultWireThermalCond,
                                                   defaultWireCoating,
                                                   isRoundWire ? TurnCrossSectionalShape::ROUND : TurnCrossSectionalShape::RECTANGULAR);
            if (isLateralWound(node) && lateralSide(node) > 0) {
                // On the +x leg the -x face (RADIAL_INNER) is the one AWAY from the leg's axis:
                // swap the wrap lengths the initializer assigned by radius.
                std::swap(node.quadrants[0].surfaceArea, node.quadrants[1].surfaceArea);
                std::swap(node.quadrants[0].length, node.quadrants[1].length);
            }
            _nodes.push_back(node);
        }
    }
}

// ============================================================================
// Thermal Resistance Creation
// ============================================================================

void Temperature::createThermalResistances() {
    _resistances.clear();
    _nonFittingFaces.clear();
    
    if (_isToroidal) {
        createToroidalCoreConnections();
    } else if (_ringTopology) {
        createRingCoreConnections();
    } else {
        createConcentricCoreConnections();
    }
    
    if (!_config.coreOnly) {
        createBobbinConnections();
        createTurnToTurnConnections();
        if (_isPlanar) {
            createTurnToBobbinConnections();
        }
        createTurnToInsulationConnections();
        createInsulationLayerConnections();
        // ABT #1454: wound concentric windings reach bobbin/core through the real gap; runs after
        // the winding-internal paths so it only takes faces that have no conduction path yet.
        if (_ringTopology) {
            createRingCoilToLegConnections();
        } else if (!_isToroidal && !_isPlanar) {
            createWindingToEnclosureConnections();
        }
        createTurnToSolidConnections();
    }
    createConvectionConnections();
    logNonFittingFaces();

    if (_config.masCooling.has_value()) {
        applyMasCooling(_config.masCooling.value());
    }
    
    if (THERMAL_DEBUG) {
    }
}

void Temperature::createToroidalCoreConnections() {
    size_t numSegments = _config.toroidalSegments;
    
    for (size_t i = 0; i < numSegments; ++i) {
        size_t nextIdx = (i + 1) % numSegments;
        
        ThermalResistanceElement r;
        r.nodeFromId = i;
        r.quadrantFrom = ThermalNodeFace::TANGENTIAL_RIGHT;
        r.nodeToId = nextIdx;
        r.quadrantTo = ThermalNodeFace::TANGENTIAL_LEFT;
        r.type = HeatTransferType::CONDUCTION;
        
        auto* q1 = _nodes[i].getQuadrant(ThermalNodeFace::TANGENTIAL_RIGHT);
        auto* q2 = _nodes[nextIdx].getQuadrant(ThermalNodeFace::TANGENTIAL_LEFT);
        
        if (q1 && q2) {
            double contactArea = std::min(q1->surfaceArea, q2->surfaceArea);
            r.resistance = q1->calculateConductionResistance(*q2, contactArea);
            
            // Add coating resistances if coatings exist
            if (q1->coating.has_value()) {
                r.resistance += WireCoatingUtils::calculateCoatingResistance(q1->coating.value(), contactArea);
            }
            if (q2->coating.has_value()) {
                r.resistance += WireCoatingUtils::calculateCoatingResistance(q2->coating.value(), contactArea);
            }
            
            _resistances.push_back(r);
        }
    }
}

void Temperature::createConcentricCoreConnections() {
    // Collect all core node indices by type
    std::vector<size_t> centralColumnIndices;
    std::vector<size_t> lateralColumnIndices;
    std::vector<size_t> topYokeIndices;
    std::vector<size_t> bottomYokeIndices;
    
    for (size_t i = 0; i < _nodes.size(); ++i) {
        switch (_nodes[i].part) {
            case ThermalNodePartType::CORE_CENTRAL_COLUMN:
                centralColumnIndices.push_back(i);
                break;
            case ThermalNodePartType::CORE_LATERAL_COLUMN:
                lateralColumnIndices.push_back(i);
                break;
            case ThermalNodePartType::CORE_TOP_YOKE:
                topYokeIndices.push_back(i);
                break;
            case ThermalNodePartType::CORE_BOTTOM_YOKE:
                bottomYokeIndices.push_back(i);
                break;
            default:
                break;
        }
    }
    
    auto core = _magnetic.get_core();
    auto processedDesc = core.get_processed_description();
    double coreK = getCoreThermalConductivity();
    
    // Helper to create conduction connection between core nodes with specific quadrants
    auto createCoreConnection = [&](size_t fromIdx, ThermalNodeFace fromFace,
                                    size_t toIdx, ThermalNodeFace toFace,
                                    double contactArea) {
        ThermalResistanceElement r;
        r.nodeFromId = fromIdx;
        r.quadrantFrom = fromFace;
        r.nodeToId = toIdx;
        r.quadrantTo = toFace;
        r.type = HeatTransferType::CONDUCTION;
        
        // Distance is the distance between node centers
        double dx = _nodes[fromIdx].physicalCoordinates[0] - _nodes[toIdx].physicalCoordinates[0];
        double dy = _nodes[fromIdx].physicalCoordinates[1] - _nodes[toIdx].physicalCoordinates[1];
        double dist = std::sqrt(dx*dx + dy*dy);
        
        r.resistance = ThermalResistance::calculateConductionResistance(dist, coreK, contactArea);
        _resistances.push_back(r);
    };
    
    // Helper to get the column footprint: the cross-section perpendicular to the column
    // axis (vertical/Y), through which heat conducts between a column and the yokes it
    // joins. dimensions.height is the column's vertical extent (the flow direction itself),
    // so the area is width * depth, NOT height * depth (which is a side face).
    auto getColumnCrossSection = [&](size_t idx) -> double {
        // Full-core conduction footprint (width * full depth). Core nodes carry HALF the
        // core depth (half-core symmetry model), so the node footprint (width * halfDepth)
        // is doubled here to represent the full-core cross-section — mirroring the
        // symmetry doubling applied to convection. Without this, half-depth conduction
        // area must carry the FULL core loss, which inflates the internal core gradient.
        return _nodes[idx].dimensions.width * _nodes[idx].dimensions.depth * 2.0;
    };
    
    // Helper to find closest node in a list
    auto findClosestNode = [&](size_t fromIdx, const std::vector<size_t>& candidates) -> size_t {
        size_t closestIdx = candidates[0];
        double minDist = std::numeric_limits<double>::max();
        for (size_t candidateIdx : candidates) {
            if (candidateIdx == fromIdx) continue;
            double dx = _nodes[fromIdx].physicalCoordinates[0] - _nodes[candidateIdx].physicalCoordinates[0];
            double dy = _nodes[fromIdx].physicalCoordinates[1] - _nodes[candidateIdx].physicalCoordinates[1];
            double dist = std::sqrt(dx*dx + dy*dy);
            if (dist < minDist) {
                minDist = dist;
                closestIdx = candidateIdx;
            }
        }
        return closestIdx;
    };
    
    // 1. Connect central column chunks to closest neighbors only (vertical chain)
    if (centralColumnIndices.size() > 1) {
        // Sort by Y position
        std::sort(centralColumnIndices.begin(), centralColumnIndices.end(), 
                  [&](size_t a, size_t b) {
                      return _nodes[a].physicalCoordinates[1] < _nodes[b].physicalCoordinates[1];
                  });
        // Connect each chunk to its vertical neighbor
        // Lower chunk uses TANGENTIAL_LEFT (up), higher chunk uses TANGENTIAL_RIGHT (down)
        for (size_t i = 0; i < centralColumnIndices.size() - 1; ++i) {
            double area = getColumnCrossSection(centralColumnIndices[i]) * 0.5;
            createCoreConnection(centralColumnIndices[i], ThermalNodeFace::TANGENTIAL_LEFT,
                                centralColumnIndices[i+1], ThermalNodeFace::TANGENTIAL_RIGHT,
                                area);
        }
    }
    
    // ABT #1735: split outer legs (one node per leg, same height): each joins both yokes with half
    // the old two-leg link, over the distance its mirror image has on the modelled +x half.
    if (_lateralPlacement) {
        for (size_t legIdx : lateralColumnIndices) {
            for (const auto& [yokes, legFace, yokeFace] :
                 {std::tuple{&topYokeIndices, ThermalNodeFace::TANGENTIAL_LEFT, ThermalNodeFace::TANGENTIAL_RIGHT},
                  std::tuple{&bottomYokeIndices, ThermalNodeFace::TANGENTIAL_RIGHT, ThermalNodeFace::TANGENTIAL_LEFT}}) {
                if (yokes->size() != 1) {
                    throw std::runtime_error("Temperature::createConcentricCoreConnections: split outer legs need exactly "
                                             "one top and one bottom yoke node.");
                }
                size_t yokeIdx = yokes->front();
                double dx = std::abs(_nodes[legIdx].physicalCoordinates[0]) - _nodes[yokeIdx].physicalCoordinates[0];
                double dy = _nodes[legIdx].physicalCoordinates[1] - _nodes[yokeIdx].physicalCoordinates[1];
                ThermalResistanceElement r;
                r.nodeFromId = legIdx;
                r.quadrantFrom = legFace;
                r.nodeToId = yokeIdx;
                r.quadrantTo = yokeFace;
                r.type = HeatTransferType::CONDUCTION;
                r.resistance = ThermalResistance::calculateConductionResistance(
                    std::sqrt(dx * dx + dy * dy), coreK, getColumnCrossSection(legIdx) / 2.0);
                _resistances.push_back(r);
            }
        }
        lateralColumnIndices.clear();  // the chain and single-leg links below do not apply
    }

    // 2. Connect lateral column chunks to closest neighbors (vertical chain)
    if (lateralColumnIndices.size() > 1) {
        std::sort(lateralColumnIndices.begin(), lateralColumnIndices.end(),
                  [&](size_t a, size_t b) {
                      return _nodes[a].physicalCoordinates[1] < _nodes[b].physicalCoordinates[1];
                  });
        // Connect each chunk to its vertical neighbor
        // Lower chunk uses TANGENTIAL_LEFT (up), higher chunk uses TANGENTIAL_RIGHT (down)
        for (size_t i = 0; i < lateralColumnIndices.size() - 1; ++i) {
            double area = getColumnCrossSection(lateralColumnIndices[i]) * 0.5;
            createCoreConnection(lateralColumnIndices[i], ThermalNodeFace::TANGENTIAL_LEFT,
                                lateralColumnIndices[i+1], ThermalNodeFace::TANGENTIAL_RIGHT,
                                area);
        }
    }
    
    // 3. Connect TOP central column chunk to closest top yoke only
    if (!centralColumnIndices.empty() && !topYokeIndices.empty()) {
        // Find top-most central column chunk (highest Y)
        size_t topColIdx = centralColumnIndices[0];
        double maxY = _nodes[topColIdx].physicalCoordinates[1];
        for (size_t colIdx : centralColumnIndices) {
            double y = _nodes[colIdx].physicalCoordinates[1];
            if (y > maxY) {
                maxY = y;
                topColIdx = colIdx;
            }
        }
        size_t closestYoke = findClosestNode(topColIdx, topYokeIndices);
        double area = getColumnCrossSection(topColIdx);
        // With cardinal mapping: Column TOP ↔ Yoke BOTTOM
        createCoreConnection(topColIdx, ThermalNodeFace::TANGENTIAL_LEFT,  // Column TOP
                            closestYoke, ThermalNodeFace::TANGENTIAL_RIGHT, // Yoke BOTTOM
                            area);
    }
    
    // 4. Connect BOTTOM central column chunk to closest bottom yoke only
    if (!centralColumnIndices.empty() && !bottomYokeIndices.empty()) {
        // Find bottom-most central column chunk (lowest Y)
        size_t botColIdx = centralColumnIndices[0];
        double minY = _nodes[botColIdx].physicalCoordinates[1];
        for (size_t colIdx : centralColumnIndices) {
            double y = _nodes[colIdx].physicalCoordinates[1];
            if (y < minY) {
                minY = y;
                botColIdx = colIdx;
            }
        }
        size_t closestYoke = findClosestNode(botColIdx, bottomYokeIndices);
        double area = getColumnCrossSection(botColIdx);
        // With cardinal mapping: Column BOTTOM ↔ Yoke TOP
        createCoreConnection(botColIdx, ThermalNodeFace::TANGENTIAL_RIGHT, // Column BOTTOM
                            closestYoke, ThermalNodeFace::TANGENTIAL_LEFT,  // Yoke TOP
                            area);
    }
    
    // 5. Connect TOP lateral column chunk to closest top yoke only
    if (!lateralColumnIndices.empty() && !topYokeIndices.empty()) {
        // Find top-most lateral column chunk
        size_t topColIdx = lateralColumnIndices[0];
        double maxY = _nodes[topColIdx].physicalCoordinates[1];
        for (size_t colIdx : lateralColumnIndices) {
            double y = _nodes[colIdx].physicalCoordinates[1];
            if (y > maxY) {
                maxY = y;
                topColIdx = colIdx;
            }
        }
        size_t closestYoke = findClosestNode(topColIdx, topYokeIndices);
        double area = getColumnCrossSection(topColIdx);
        // With cardinal mapping: Column TOP ↔ Yoke BOTTOM
        createCoreConnection(topColIdx, ThermalNodeFace::TANGENTIAL_LEFT,  // Column TOP
                            closestYoke, ThermalNodeFace::TANGENTIAL_RIGHT, // Yoke BOTTOM
                            area);
    }
    
    // 6. Connect BOTTOM lateral column chunk to closest bottom yoke only
    if (!lateralColumnIndices.empty() && !bottomYokeIndices.empty()) {
        // Find bottom-most lateral column chunk
        size_t botColIdx = lateralColumnIndices[0];
        double minY = _nodes[botColIdx].physicalCoordinates[1];
        for (size_t colIdx : lateralColumnIndices) {
            double y = _nodes[colIdx].physicalCoordinates[1];
            if (y < minY) {
                minY = y;
                botColIdx = colIdx;
            }
        }
        size_t closestYoke = findClosestNode(botColIdx, bottomYokeIndices);
        double area = getColumnCrossSection(botColIdx);
        // With cardinal mapping: Column BOTTOM ↔ Yoke TOP
        createCoreConnection(botColIdx, ThermalNodeFace::TANGENTIAL_RIGHT, // Column BOTTOM
                            closestYoke, ThermalNodeFace::TANGENTIAL_LEFT,  // Yoke TOP
                            area);
    }
}

void Temperature::createBobbinConnections() {
    if (!hasBobbinNodes()) {
        return;
    }
    
    double bobbinK = getBobbinThermalConductivity();
    
    // Collect bobbin node indices
    size_t bobbinColumnIdx = std::numeric_limits<size_t>::max();
    size_t bobbinTopYokeIdx = std::numeric_limits<size_t>::max();
    size_t bobbinBottomYokeIdx = std::numeric_limits<size_t>::max();
    
    std::vector<size_t> coreColumnIndices;
    std::vector<size_t> coreTopYokeIndices;
    std::vector<size_t> coreBottomYokeIndices;
    
    for (size_t i = 0; i < _nodes.size(); ++i) {
        switch (_nodes[i].part) {
            case ThermalNodePartType::BOBBIN_CENTRAL_COLUMN:
                bobbinColumnIdx = i;
                break;
            case ThermalNodePartType::BOBBIN_TOP_YOKE:
                bobbinTopYokeIdx = i;
                break;
            case ThermalNodePartType::BOBBIN_BOTTOM_YOKE:
                bobbinBottomYokeIdx = i;
                break;
            case ThermalNodePartType::CORE_CENTRAL_COLUMN:
                coreColumnIndices.push_back(i);
                break;
            case ThermalNodePartType::CORE_TOP_YOKE:
                coreTopYokeIndices.push_back(i);
                break;
            case ThermalNodePartType::CORE_BOTTOM_YOKE:
                coreBottomYokeIndices.push_back(i);
                break;
            default:
                break;
        }
    }
    
    // Helper to create conduction connection with specific quadrants
    auto createConnectionWithQuadrants = [&](size_t fromIdx, ThermalNodeFace fromFace,
                                               size_t toIdx, ThermalNodeFace toFace,
                                               double dist, double area, double k) {
        ThermalResistanceElement r;
        r.nodeFromId = fromIdx;
        r.quadrantFrom = fromFace;
        r.nodeToId = toIdx;
        r.quadrantTo = toFace;
        r.type = HeatTransferType::CONDUCTION;
        
        r.resistance = ThermalResistance::calculateConductionResistance(dist, k, area);
        _resistances.push_back(r);
    };
    
    // ABT #1454: bobbin -> core conduction runs through the PLASTIC between the bobbin node (the
    // mid-plane of its wall) and the ferrite surface it rests on: half the wall thickness, over the
    // real contact area. It used to take the distance between node CENTRES (6.6 mm on PQ 26/25,
    // i.e. the whole core column radius charged as plastic) over a "height x half-depth" area,
    // 343 K/W where the wall is ~5 K/W -- so the bobbin could never carry winding heat to the core.
    // The core node itself is lumped (isothermal), as in every other core connection.
    auto bobbinVariant = _magnetic.get_mutable_coil().get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description()) {
        throw std::runtime_error("Temperature::createBobbinConnections: bobbin nodes exist but the bobbin has no "
                                 "processed description.");
    }
    auto bobbinDescription = std::get<Bobbin>(bobbinVariant).get_processed_description().value();
    const double bobbinColumnThickness = bobbinDescription.get_column_thickness();
    const double bobbinWallThickness = bobbinDescription.get_wall_thickness();
    const double bobbinColumnHalfWidth = bobbinDescription.get_column_width().value();
    const double bobbinColumnHalfDepth = bobbinDescription.get_column_depth();
    const auto bobbinColumnShape = bobbinDescription.get_column_shape();

    // 1. Bobbin column -> core central column: half the column wall, over the wall's mid-surface
    //    (its perimeter at mid-thickness times the column height).
    if (bobbinColumnIdx != std::numeric_limits<size_t>::max() && !coreColumnIndices.empty()) {
        double midHalfWidth = bobbinColumnHalfWidth - bobbinColumnThickness / 2;
        double midHalfDepth = bobbinColumnHalfDepth - bobbinColumnThickness / 2;
        double midPerimeter = ThermalNetworkNode::computeTurnLengthAtRadius(
            midHalfWidth, bobbinColumnShape, midHalfWidth, midHalfDepth);
        double contactArea = midPerimeter * _nodes[bobbinColumnIdx].dimensions.height /
                             static_cast<double>(coreColumnIndices.size());
        for (size_t coreIdx : coreColumnIndices) {
            createConnectionWithQuadrants(bobbinColumnIdx, ThermalNodeFace::RADIAL_INNER,
                                          coreIdx, ThermalNodeFace::RADIAL_OUTER,
                                          bobbinColumnThickness / 2, contactArea, bobbinK);
        }
    }

    // 2-3. Flanges -> core yokes: half the flange thickness, over the part of the flange that
    //    actually bears on the yoke. A flange is a full plate around the column, but it touches
    //    ferrite only inside the core windows -- the in-window share of its perimeter, the same
    //    depth/(width+depth) split of the wound column the radiation model uses.
    {
        auto bobbinWindows = bobbinDescription.get_winding_windows();
        if (bobbinWindows.empty() || !bobbinWindows[0].get_width() || (!bobbinWindows[0].get_coordinates() || bobbinWindows[0].get_coordinates()->empty())) {
            throw std::runtime_error("Temperature::createBobbinConnections: bobbin winding window has no width "
                                     "or coordinates; the flange-to-yoke contact is undefined.");
        }
        double windowWidth = bobbinWindows[0].get_width().value();
        double windowMidX = bobbinWindows[0].get_coordinates().value()[0];
        double flangeAnnulusArea = windowWidth * ThermalNetworkNode::computeTurnLengthAtRadius(
            windowMidX, bobbinColumnShape, bobbinColumnHalfWidth, bobbinColumnHalfDepth);
        // ABT #1816: the in-window share at the flange's mid radius (inWindowFractionAtRadius).
        double flangeContactArea = inWindowFractionAtRadius(windowMidX) * flangeAnnulusArea;
        auto closestYoke = [&](size_t fromIdx, const std::vector<size_t>& candidates) {
            size_t closestIdx = candidates[0];
            double minDist = std::numeric_limits<double>::max();
            for (size_t coreIdx : candidates) {
                double dx = _nodes[fromIdx].physicalCoordinates[0] - _nodes[coreIdx].physicalCoordinates[0];
                double dy = _nodes[fromIdx].physicalCoordinates[1] - _nodes[coreIdx].physicalCoordinates[1];
                double dist = std::sqrt(dx*dx + dy*dy);
                if (dist < minDist) {
                    minDist = dist;
                    closestIdx = coreIdx;
                }
            }
            return closestIdx;
        };
        // With cardinal mapping: Bobbin yoke TOP <-> Core yoke BOTTOM
        if (bobbinTopYokeIdx != std::numeric_limits<size_t>::max() && !coreTopYokeIndices.empty()) {
            createConnectionWithQuadrants(bobbinTopYokeIdx, ThermalNodeFace::TANGENTIAL_LEFT,
                                          closestYoke(bobbinTopYokeIdx, coreTopYokeIndices), ThermalNodeFace::TANGENTIAL_RIGHT,
                                          bobbinWallThickness / 2, flangeContactArea, bobbinK);
        }
        // Bobbin yoke BOTTOM <-> Core yoke TOP
        if (bobbinBottomYokeIdx != std::numeric_limits<size_t>::max() && !coreBottomYokeIndices.empty()) {
            createConnectionWithQuadrants(bobbinBottomYokeIdx, ThermalNodeFace::TANGENTIAL_RIGHT,
                                          closestYoke(bobbinBottomYokeIdx, coreBottomYokeIndices), ThermalNodeFace::TANGENTIAL_LEFT,
                                          bobbinWallThickness / 2, flangeContactArea, bobbinK);
        }
    }
    
    // 4. Bobbin column connects to bobbin yokes (internal bobbin conduction)
    // With cardinal mapping:
    // - Column TOP (TANGENTIAL_LEFT) connects to Top yoke LEFT (RADIAL_INNER)
    // - Column BOTTOM (TANGENTIAL_RIGHT) connects to Bottom yoke LEFT (RADIAL_INNER)
    if (bobbinColumnIdx != std::numeric_limits<size_t>::max()) {
        if (bobbinTopYokeIdx != std::numeric_limits<size_t>::max()) {
            double dx = _nodes[bobbinColumnIdx].physicalCoordinates[0] - _nodes[bobbinTopYokeIdx].physicalCoordinates[0];
            double dy = _nodes[bobbinColumnIdx].physicalCoordinates[1] - _nodes[bobbinTopYokeIdx].physicalCoordinates[1];
            double dist = std::sqrt(dx*dx + dy*dy);
            double area = _nodes[bobbinColumnIdx].dimensions.depth * _nodes[bobbinColumnIdx].dimensions.width * 0.5;
            // Column TOP ↔ Top yoke LEFT
            createConnectionWithQuadrants(bobbinColumnIdx, ThermalNodeFace::TANGENTIAL_LEFT,  // Column TOP
                                          bobbinTopYokeIdx, ThermalNodeFace::RADIAL_INNER,     // Yoke LEFT
                                          dist, area, bobbinK);
        }
        if (bobbinBottomYokeIdx != std::numeric_limits<size_t>::max()) {
            double dx = _nodes[bobbinColumnIdx].physicalCoordinates[0] - _nodes[bobbinBottomYokeIdx].physicalCoordinates[0];
            double dy = _nodes[bobbinColumnIdx].physicalCoordinates[1] - _nodes[bobbinBottomYokeIdx].physicalCoordinates[1];
            double dist = std::sqrt(dx*dx + dy*dy);
            double area = _nodes[bobbinColumnIdx].dimensions.depth * _nodes[bobbinColumnIdx].dimensions.width * 0.5;
            // Column BOTTOM ↔ Bottom yoke LEFT
            createConnectionWithQuadrants(bobbinColumnIdx, ThermalNodeFace::TANGENTIAL_RIGHT, // Column BOTTOM
                                          bobbinBottomYokeIdx, ThermalNodeFace::RADIAL_INNER,  // Yoke LEFT
                                          dist, area, bobbinK);
        }
    }
    
    // 5. Bobbin yokes connect to nearby turns on their tangential faces
    // Top yoke: TANGENTIAL_RIGHT faces toward turns (downward)
    // Bottom yoke: TANGENTIAL_LEFT faces toward turns (upward)
    std::vector<size_t> turnNodeIndices;
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part == ThermalNodePartType::TURN) {
            turnNodeIndices.push_back(i);
        }
    }
    // ABT #1454: wound (non-planar) windings reach the bobbin through createWindingToEnclosureConnections,
    // which measures the real surface-to-surface gap; this centre-distance search stays for planar only.
    if (_isPlanar) {
        createBobbinYokeToTurnConnections(bobbinTopYokeIdx, bobbinBottomYokeIdx, turnNodeIndices);
    }
}

// ============================================================================
// Connection Creation - Per Quadrant Logic
// ============================================================================

void Temperature::createTurnToTurnConnections() {
    double minConductionDist = getMinimumDistanceForConduction();
    
    std::vector<size_t> turnNodeIndices;
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part == ThermalNodePartType::TURN) {
            turnNodeIndices.push_back(i);
        }
    }
    
    if (_isToroidal) {
        createToroidalTurnToTurnConnections(turnNodeIndices, minConductionDist);
    } else if (_ringTopology) {
        // D5.2: turn-to-turn links stay inside each coil; a ring's two coils meet only across the window.
        std::map<size_t, std::vector<size_t>> turnsOfLeg;
        for (size_t i : turnNodeIndices) turnsOfLeg[_nodes[i].woundColumnIndex.value()].push_back(i);
        for (const auto& [column, legTurns] : turnsOfLeg) {
            createConcentricTurnToTurnConnections(legTurns, minConductionDist);
        }
    } else {
        createConcentricTurnToTurnConnections(turnNodeIndices, minConductionDist);
    }
}

namespace {
// Geometric tolerance for "touching": coordinates in MAS are computed in double precision from
// millimetre dimensions; 0.1 um is far below any wire, film or wall thickness, far above rounding.
constexpr double kEnclosureGeometryTolerance = 1e-7;

// ABT #1540: how two turn outlines of a concentric winding stand to each other.
struct TurnOutlineGap {
    bool facing = false;      // a face of one looks at a face of the other
    bool horizontal = false;  // the facing faces are the radial (left/right) ones
    double distance = 0.0;    // surface to surface along the facing direction; negative = one outline inside the other
};

// Two round outlines: the distance between the circles, facing along the larger centre offset
// (what this network always did). As soon as one outline is a rectangle (rectangular, foil and
// planar conductors) the extent of a turn depends on the direction: a 5.6 x 0.47 mm strip reaches
// 2.8 mm sideways and 0.24 mm up. Taking half the SMALLER side in every direction, as before,
// left two strips lying side by side 5 mm "apart", and read the facing faces from the centre
// offsets, so a strip under a round turn standing off its centre was taken as its side neighbour.
// For those pairs the gap is measured between the outlines along each axis, and two faces face
// each other only where the outlines overlap along the other axis.
TurnOutlineGap turnOutlineGap(const ThermalNetworkNode& node1, const ThermalNetworkNode& node2) {
    TurnOutlineGap gap;
    const double dx = std::abs(node1.physicalCoordinates[0] - node2.physicalCoordinates[0]);
    const double dy = std::abs(node1.physicalCoordinates[1] - node2.physicalCoordinates[1]);
    const bool round1 = node1.crossSectionalShape == TurnCrossSectionalShape::ROUND;
    const bool round2 = node2.crossSectionalShape == TurnCrossSectionalShape::ROUND;
    if (round1 && round2) {
        const double radius1 = std::min(node1.dimensions.width, node1.dimensions.height) / 2.0;
        const double radius2 = std::min(node2.dimensions.width, node2.dimensions.height) / 2.0;
        gap.facing = true;
        gap.horizontal = dx > dy;
        gap.distance = std::sqrt(dx * dx + dy * dy) - radius1 - radius2;
        return gap;
    }

    const double gapX = dx - (node1.dimensions.width + node2.dimensions.width) / 2.0;
    const double gapY = dy - (node1.dimensions.height + node2.dimensions.height) / 2.0;
    const bool overlapAlongX = gapX < -kEnclosureGeometryTolerance;
    const bool overlapAlongY = gapY < -kEnclosureGeometryTolerance;
    if (overlapAlongX && overlapAlongY) {
        // The bounding outlines penetrate: by the shallower of the two depths. A round outline
        // beyond the rectangle's corner is measured from the corner instead of from its own
        // bounding square.
        gap.facing = true;
        gap.horizontal = gapX > gapY;
        gap.distance = std::max(gapX, gapY);
        if (round1 != round2) {
            const auto& round = round1 ? node1 : node2;
            const auto& rectangle = round1 ? node2 : node1;
            const double beyondX = dx - rectangle.dimensions.width / 2.0;
            const double beyondY = dy - rectangle.dimensions.height / 2.0;
            if (beyondX > 0 && beyondY > 0) {
                gap.distance = std::sqrt(beyondX * beyondX + beyondY * beyondY) -
                               std::min(round.dimensions.width, round.dimensions.height) / 2.0;
            }
        }
    } else if (overlapAlongY) {
        gap.facing = true;
        gap.horizontal = true;
        gap.distance = gapX;
    } else if (overlapAlongX) {
        gap.facing = true;
        gap.horizontal = false;
        gap.distance = gapY;
    }
    return gap;
}

// The face of `from` that looks at `to`, for a pair facing horizontally (radial faces) or along the axis.
ThermalNodeFace faceToward(const ThermalNetworkNode& from, const ThermalNetworkNode& to, bool horizontal) {
    if (horizontal) {
        return from.physicalCoordinates[0] > to.physicalCoordinates[0] ? ThermalNodeFace::RADIAL_INNER : ThermalNodeFace::RADIAL_OUTER;
    }
    return from.physicalCoordinates[1] > to.physicalCoordinates[1] ? ThermalNodeFace::TANGENTIAL_RIGHT : ThermalNodeFace::TANGENTIAL_LEFT;
}

// ABT #2433: the turns a turn face looks at, at any distance: each with the surface gap (0 when the outlines touch or
// penetrate) and the share of the face it covers that no nearer turn already covers (the turns are taken nearest
// first, so two staggered neighbours each cover their own half and the result does not depend on the search order).
// The heat a face exchanges with those turns, by conduction across the gap and by convection out of the slot between
// them, follows the gap continuously; distance thresholds switched both on and off between neighbouring turn counts.
struct FacingTurn {
    size_t nodeIdx;
    double gap;
    double share;
};
struct FaceCover {
    std::vector<FacingTurn> facing;  // turns covering parts of the face, nearest first
    double openStrips = 0;           // share of the face no turn covers, weighted by how open each strip is
};
bool isRadialFace(ThermalNodeFace face) { return face == ThermalNodeFace::RADIAL_INNER || face == ThermalNodeFace::RADIAL_OUTER; }

// The part of a slot `gap` wide between two faces `extent` across that is closed: it conducts across the gap and does
// not reach the room. A slot wider than both walls together is open air; between the two the share goes linearly.
double closedSlotShare(double gap, double extent) { return 1.0 - std::min(1.0, gap / (2.0 * extent)); }

// A strip of a face that no turn covers is not open air when it lies between two turns of the row in front of it (a
// staggered layer over another, the last layer with one turn less): it is the bottom of the slot between them, open as
// that slot is, width / (2 x depth), and more as the row stands further off. Taken as open, a staggered layer cooled
// its inner neighbours by a third more than the aligned one at the next turn count.
std::map<std::pair<size_t, ThermalNodeFace>, FaceCover> visibleFacingTurns(const std::vector<ThermalNetworkNode>& nodes,
                                                                          const std::vector<size_t>& turnNodeIndices) {
    struct Candidate {
        size_t nodeIdx;
        double gap;
        double low;
        double high;
    };
    std::map<std::pair<size_t, ThermalNodeFace>, std::vector<Candidate>> candidates;
    for (size_t a = 0; a < turnNodeIndices.size(); ++a) {
        for (size_t b = a + 1; b < turnNodeIndices.size(); ++b) {
            const size_t i = turnNodeIndices[a], j = turnNodeIndices[b];
            const TurnOutlineGap outlineGap = turnOutlineGap(nodes[i], nodes[j]);
            if (!outlineGap.facing) continue;
            const double gap = std::max(outlineGap.distance, 0.0);
            for (const auto& [from, to] : {std::pair{i, j}, std::pair{j, i}}) {
                const ThermalNodeFace face = faceToward(nodes[from], nodes[to], outlineGap.horizontal);
                const size_t across = isRadialFace(face) ? 1 : 0;
                const double halfExtent = (isRadialFace(face) ? nodes[from].dimensions.height : nodes[from].dimensions.width) / 2.0;
                const double otherHalfExtent = (isRadialFace(face) ? nodes[to].dimensions.height : nodes[to].dimensions.width) / 2.0;
                const double centre = nodes[from].physicalCoordinates[across];
                const double otherCentre = nodes[to].physicalCoordinates[across];
                const double low = std::max(centre - halfExtent, otherCentre - otherHalfExtent);
                const double high = std::min(centre + halfExtent, otherCentre + otherHalfExtent);
                if (high - low <= kEnclosureGeometryTolerance) continue;
                candidates[{from, face}].push_back({to, gap, low, high});
            }
        }
    }
    // The row in front of a face: every turn ahead of it along the face's normal, wherever it lies across.
    struct Ahead {
        double gap;    // along the normal, between the bounding outlines
        double low;    // its span across
        double high;
        double depth;  // its extent along the normal
    };
    auto aheadOf = [&](size_t from, ThermalNodeFace face) {
        const bool radial = isRadialFace(face);
        const size_t normal = radial ? 0 : 1, across = radial ? 1 : 0;
        const double direction = (face == ThermalNodeFace::RADIAL_OUTER || face == ThermalNodeFace::TANGENTIAL_LEFT) ? 1.0 : -1.0;
        const auto& turn = nodes[from];
        const double normalExtent = radial ? turn.dimensions.width : turn.dimensions.height;
        std::vector<Ahead> ahead;
        for (size_t other : turnNodeIndices) {
            if (other == from) continue;
            const auto& node = nodes[other];
            const double otherNormalExtent = radial ? node.dimensions.width : node.dimensions.height;
            const double otherAcrossExtent = radial ? node.dimensions.height : node.dimensions.width;
            const double gap = (node.physicalCoordinates[normal] - turn.physicalCoordinates[normal]) * direction -
                               (normalExtent + otherNormalExtent) / 2.0;
            if (gap < -kEnclosureGeometryTolerance) continue;
            ahead.push_back({std::max(gap, 0.0), node.physicalCoordinates[across] - otherAcrossExtent / 2.0,
                             node.physicalCoordinates[across] + otherAcrossExtent / 2.0, otherNormalExtent});
        }
        return ahead;
    };

    std::map<std::pair<size_t, ThermalNodeFace>, FaceCover> visible;
    for (size_t turnIdx : turnNodeIndices) {
      for (ThermalNodeFace face : {ThermalNodeFace::RADIAL_INNER, ThermalNodeFace::RADIAL_OUTER, ThermalNodeFace::TANGENTIAL_LEFT,
                                   ThermalNodeFace::TANGENTIAL_RIGHT}) {
        const std::pair<size_t, ThermalNodeFace> key{turnIdx, face};
        auto& list = candidates[key];
        const auto& turn = nodes[key.first];
        const bool radial = isRadialFace(key.second);
        const double extent = radial ? turn.dimensions.height : turn.dimensions.width;
        if (!(extent > 0)) {
            throw std::runtime_error("Temperature::visibleFacingTurns: turn " + turn.name + " has no extent along its " +
                                     std::string(magic_enum::enum_name(key.second)) + " face.");
        }
        std::sort(list.begin(), list.end(), [](const Candidate& a, const Candidate& b) {
            return a.gap != b.gap ? a.gap < b.gap : a.low < b.low;
        });
        auto& cover = visible[key];
        std::vector<std::pair<double, double>> covered;  // disjoint
        for (const auto& candidate : list) {
            // The part of [low, high] that no nearer turn covers.
            std::vector<std::pair<double, double>> open{{candidate.low, candidate.high}};
            for (const auto& [coveredLow, coveredHigh] : covered) {
                std::vector<std::pair<double, double>> next;
                for (const auto& [low, high] : open) {
                    if (coveredHigh <= low || coveredLow >= high) {
                        next.push_back({low, high});
                        continue;
                    }
                    if (coveredLow > low) next.push_back({low, coveredLow});
                    if (coveredHigh < high) next.push_back({coveredHigh, high});
                }
                open = std::move(next);
            }
            double openLength = 0;
            for (const auto& [low, high] : open) openLength += high - low;
            if (openLength <= kEnclosureGeometryTolerance) continue;
            covered.insert(covered.end(), open.begin(), open.end());
            cover.facing.push_back({candidate.nodeIdx, candidate.gap, std::min(openLength / extent, 1.0)});
        }
        // The strips no turn covers, and the slot each one is the bottom of.
        std::sort(covered.begin(), covered.end());
        const size_t across = radial ? 1 : 0;
        const double faceLow = turn.physicalCoordinates[across] - extent / 2.0, faceHigh = turn.physicalCoordinates[across] + extent / 2.0;
        std::vector<std::pair<double, double>> strips;
        double cursor = faceLow;
        for (const auto& [low, high] : covered) {
            if (low > cursor + kEnclosureGeometryTolerance) strips.push_back({cursor, std::min(low, faceHigh)});
            cursor = std::max(cursor, high);
        }
        if (faceHigh > cursor + kEnclosureGeometryTolerance) strips.push_back({cursor, faceHigh});
        if (strips.empty()) continue;
        const auto ahead = aheadOf(key.first, key.second);
        for (const auto& [low, high] : strips) {
            // The nearest turn in front on each side of the strip, among those standing over it no further than
            // the nearest one does.
            double rowGap = std::numeric_limits<double>::max();
            for (const auto& wall : ahead) {
                if (wall.high >= low - extent && wall.low <= high + extent) rowGap = std::min(rowGap, wall.gap);
            }
            const Ahead* left = nullptr;
            const Ahead* right = nullptr;
            for (const auto& wall : ahead) {
                if (wall.gap > rowGap + kEnclosureGeometryTolerance) continue;
                if (wall.high <= low + kEnclosureGeometryTolerance && (!left || wall.high > left->high)) left = &wall;
                if (wall.low >= high - kEnclosureGeometryTolerance && (!right || wall.low < right->low)) right = &wall;
            }
            double exposure = 1.0;
            if (left && right) {
                const double slotWidth = right->low - left->high;
                const double depth = std::min(left->depth, right->depth);
                exposure = 1.0 - closedSlotShare(slotWidth, depth) * closedSlotShare(rowGap, extent);
            }
            cover.openStrips += exposure * (high - low) / extent;
        }
      }
    }
    return visible;
}

// The share of `from`'s face toward `to` that `to` covers (0 when a nearer turn hides it, or they do not face).
double visibleShare(const std::map<std::pair<size_t, ThermalNodeFace>, FaceCover>& visible, size_t from,
                    ThermalNodeFace face, size_t to) {
    auto found = visible.find({from, face});
    if (found == visible.end()) return 0.0;
    for (const auto& facing : found->second.facing) {
        if (facing.nodeIdx == to) return facing.share;
    }
    return 0.0;
}
} // namespace

bool Temperature::isPlanarTurn(const ThermalNetworkNode& node) const {
    if (!node.windingIndex.has_value()) {
        throw std::runtime_error("Temperature::isPlanarTurn: turn node " + node.name + " has no winding index.");
    }
    auto props = _perWindingWireProps.find(node.windingIndex.value());
    if (props == _perWindingWireProps.end()) {
        throw std::runtime_error("Temperature::isPlanarTurn: no wire properties for winding " +
                                 std::to_string(node.windingIndex.value()) + " of turn node " + node.name + ".");
    }
    return props->second.isPlanar;
}

bool Temperature::turnBetweenAlongAxis(const std::vector<size_t>& turnNodeIndices, size_t node1Idx, size_t node2Idx) const {
    // A third turn lying in the gap between the two along the axis, overlapping both radially.
    const auto& node1 = _nodes[node1Idx];
    const auto& node2 = _nodes[node2Idx];
    const auto& upper = node1.physicalCoordinates[1] > node2.physicalCoordinates[1] ? node1 : node2;
    const auto& lower = node1.physicalCoordinates[1] > node2.physicalCoordinates[1] ? node2 : node1;
    const double gapTop = upper.physicalCoordinates[1] - upper.dimensions.height / 2.0;
    const double gapBottom = lower.physicalCoordinates[1] + lower.dimensions.height / 2.0;
    const double left = std::max(node1.physicalCoordinates[0] - node1.dimensions.width / 2.0,
                                 node2.physicalCoordinates[0] - node2.dimensions.width / 2.0);
    const double right = std::min(node1.physicalCoordinates[0] + node1.dimensions.width / 2.0,
                                  node2.physicalCoordinates[0] + node2.dimensions.width / 2.0);
    for (size_t otherIdx : turnNodeIndices) {
        if (otherIdx == node1Idx || otherIdx == node2Idx) continue;
        const auto& other = _nodes[otherIdx];
        const double otherTop = other.physicalCoordinates[1] + other.dimensions.height / 2.0;
        const double otherBottom = other.physicalCoordinates[1] - other.dimensions.height / 2.0;
        const double otherLeft = other.physicalCoordinates[0] - other.dimensions.width / 2.0;
        const double otherRight = other.physicalCoordinates[0] + other.dimensions.width / 2.0;
        const bool inTheGap = otherTop > gapBottom + kEnclosureGeometryTolerance && otherBottom < gapTop - kEnclosureGeometryTolerance;
        const bool underBoth = otherRight > left + kEnclosureGeometryTolerance && otherLeft < right - kEnclosureGeometryTolerance;
        if (inTheGap && underBoth) return true;
    }
    return false;
}

void Temperature::createConcentricTurnToTurnConnections(const std::vector<size_t>& turnNodeIndices, double minConductionDist) {
    // NOTE: O(N^2) complexity over turn nodes. For designs with >1000 turns,
    // consider implementing spatial indexing (grid hash or k-d tree) for neighbor search.
    // Pure geometry-based connections - no layer or consecutiveness logic
    // ABT #2433: a face conducts to every turn that covers part of it (visibleFacingTurns), at any gap, over the area that
    // turn covers and across the air of the gap, so the conductance falls smoothly with the gap. It used to conduct only
    // below a surface distance of min(w, h) / 4, there as if the outlines touched, and not at all beyond.
    const auto visibleFacing = visibleFacingTurns(_nodes, turnNodeIndices);
    for (size_t i = 0; i < turnNodeIndices.size(); i++) {
        size_t node1Idx = turnNodeIndices[i];
        const auto& node1 = _nodes[node1Idx];
        
        for (size_t j = i + 1; j < turnNodeIndices.size(); j++) {
            size_t node2Idx = turnNodeIndices[j];
            const auto& node2 = _nodes[node2Idx];
            
            double dx = node1.physicalCoordinates[0] - node2.physicalCoordinates[0];
            double dy = node1.physicalCoordinates[1] - node2.physicalCoordinates[1];
            
            // Connection condition: surface distance < min(min_outer_dim1, min_outer_dim2) / 4
            double minOuterDim1 = std::min(node1.dimensions.width, node1.dimensions.height);
            double minOuterDim2 = std::min(node2.dimensions.width, node2.dimensions.height);
            double thresholdDist = std::min(minOuterDim1, minOuterDim2) / 4.0;
            
            // ABT #1540: surface-to-surface distance and facing faces from the turns' real outlines.
            const TurnOutlineGap outlineGap = turnOutlineGap(node1, node2);
            if (!outlineGap.facing) continue;
            const double surfaceDistance = outlineGap.distance;

            // ABT #1856: planar turns are copper on a board. Two of them stacked in one column with
            // no turn between face each other through that board's dielectric, not through air,
            // however far apart they are; a stated board layer between them is a node and the
            // insulation checks below route the pair through it instead.
            const bool throughBoard = surfaceDistance > thresholdDist && !outlineGap.horizontal &&
                                      isPlanarTurn(node1) && isPlanarTurn(node2) &&
                                      !turnBetweenAlongAxis(turnNodeIndices, node1Idx, node2Idx);
            // The closed part of the slot each face covers conducts; the open part convects (createConcentricConvectionConnections).
            const double gapBetween = std::max(surfaceDistance, 0.0);
            const double share1 = visibleShare(visibleFacing, node1Idx, faceToward(node1, node2, outlineGap.horizontal), node2Idx) *
                                  closedSlotShare(gapBetween, outlineGap.horizontal ? node1.dimensions.height : node1.dimensions.width);
            const double share2 = visibleShare(visibleFacing, node2Idx, faceToward(node2, node1, outlineGap.horizontal), node1Idx) *
                                  closedSlotShare(gapBetween, outlineGap.horizontal ? node2.dimensions.height : node2.dimensions.width);
            if (!throughBoard && !(share1 > 0) && !(share2 > 0)) continue;
            
            // Find which quadrants are facing each other
            ThermalNodeFace face1, face2;
            
            // Determine primary direction of connection
            bool moreHorizontal = outlineGap.horizontal;
            
            if (moreHorizontal) {
                // Horizontal connection - use RADIAL faces
                if (dx > 0) {
                    // node1 is to the right of node2
                    face1 = ThermalNodeFace::RADIAL_INNER;  // LEFT face of node1
                    face2 = ThermalNodeFace::RADIAL_OUTER;  // RIGHT face of node2
                } else {
                    // node1 is to the left of node2
                    face1 = ThermalNodeFace::RADIAL_OUTER;  // RIGHT face of node1
                    face2 = ThermalNodeFace::RADIAL_INNER;  // LEFT face of node2
                }
            } else {
                // Vertical connection - use TANGENTIAL faces
                if (dy > 0) {
                    // node1 is above node2
                    face1 = ThermalNodeFace::TANGENTIAL_RIGHT; // BOTTOM face of node1
                    face2 = ThermalNodeFace::TANGENTIAL_LEFT;  // TOP face of node2
                } else {
                    // node1 is below node2
                    face1 = ThermalNodeFace::TANGENTIAL_LEFT;  // TOP face of node1
                    face2 = ThermalNodeFace::TANGENTIAL_RIGHT; // BOTTOM face of node2
                }
            }
            
            ThermalResistanceElement r;
            r.nodeFromId = node1Idx;
            r.quadrantFrom = face1;
            r.nodeToId = node2Idx;
            r.quadrantTo = face2;
            r.type = HeatTransferType::CONDUCTION;

            auto* q1 = _nodes[node1Idx].getQuadrant(face1);
            auto* q2 = _nodes[node2Idx].getQuadrant(face2);

            if (q1 && q2) {
                double contactArea = throughBoard ? std::min(q1->surfaceArea, q2->surfaceArea)
                                                  : std::max(share1 * q1->surfaceArea, share2 * q2->surfaceArea);
                if (!_nodes[node1Idx].turnDescriptionIndex.has_value()) {
                    throw std::runtime_error("Temperature::createConcentricTurnToTurnConnections: Turn node " +
                                             _nodes[node1Idx].name + " is missing turnDescriptionIndex.");
                }
                if (!_nodes[node2Idx].turnDescriptionIndex.has_value()) {
                    throw std::runtime_error("Temperature::createConcentricTurnToTurnConnections: Turn node " +
                                             _nodes[node2Idx].name + " is missing turnDescriptionIndex.");
                }
                int turn1Idx = static_cast<int>(_nodes[node1Idx].turnDescriptionIndex.value());
                int turn2Idx = static_cast<int>(_nodes[node2Idx].turnDescriptionIndex.value());

                // Check if there's a solid insulation layer between these turns
                // If so, skip direct connection - turns will connect through insulation layer node
                const auto& turnsDescription = this->turnsDescription();
                bool hasSolidInsulationBetween = false;

                // A turn node that points outside the turns description is a broken network: taking it
                // as "no insulation between" connected the turns metal to metal (ABT #1462).
                checkTurnNodeIndices(turnsDescription, turn1Idx, turn2Idx,
                                     "Temperature::createConcentricTurnToTurnConnections: turn nodes " + _nodes[node1Idx].name + " / " + _nodes[node2Idx].name);
                {
                    // A failed insulation-layer query propagates: taking it as "no insulation" made a
                    // direct turn-to-turn connection and underestimated R_th (ABT #1887).
                    auto& turn1 = (*turnsDescription)[turn1Idx];
                    auto& turn2 = (*turnsDescription)[turn2Idx];
                    auto layersBetween = insulationLayersBetweenTurns(turn1, turn2);
                    hasSolidInsulationBetween = !layersBetween.empty();
                }
                
                // Also check geometrically if an insulation layer node is between these turns
                // This is important for concentric cores where insulation layers are explicit nodes
                bool insulationNodeBetween = false;
                for (size_t k = 0; k < _nodes.size(); k++) {
                    if (_nodes[k].part != ThermalNodePartType::INSULATION_LAYER) continue;
                    
                    const auto& insulationNode = _nodes[k];
                    double insX = insulationNode.physicalCoordinates[0];
                    double insY = insulationNode.physicalCoordinates[1];
                    double insWidth = insulationNode.dimensions.width;
                    double insHeight = insulationNode.dimensions.height;
                    
                    // Check if insulation layer is between the two turns
                    // For horizontal (radial) connections: insulation X should be between turn1 X and turn2 X
                    // For vertical (tangential) connections: insulation Y should be between turn1 Y and turn2 Y
                    double turn1X = node1.physicalCoordinates[0];
                    double turn1Y = node1.physicalCoordinates[1];
                    double turn2X = node2.physicalCoordinates[0];
                    double turn2Y = node2.physicalCoordinates[1];
                    
                    if (moreHorizontal) {
                        // Horizontal connection - check if insulation is between turns in X direction
                        double minTurnX = std::min(turn1X, turn2X);
                        double maxTurnX = std::max(turn1X, turn2X);
                        double insLeft = insX - insWidth / 2;
                        double insRight = insX + insWidth / 2;
                        
                        // ABT #1540: a layer separates two side-by-side turns only if it stands
                        // BETWEEN their centres: its whole radial extent inside the centre-to-centre
                        // span. The old test (any overlap with that span) was also true for a tape
                        // lying across the window UNDER or OVER the pair -- the tape between two
                        // axially stacked sections runs under the whole row -- so the turns resting
                        // on it lost their edge to each other. With exact touching, which side of
                        // the strict < the pair fell on was decided by rounding.
                        bool xOverlap = (insLeft >= minTurnX) && (insRight <= maxTurnX);
                        bool yOverlap = std::abs(insY - turn1Y) < (insHeight / 2 + node1.dimensions.height / 2);
                        
                        if (xOverlap && yOverlap) {
                            insulationNodeBetween = true;
                            break;
                        }
                    } else {
                        // Vertical connection - check if insulation is between turns in Y direction
                        double minTurnY = std::min(turn1Y, turn2Y);
                        double maxTurnY = std::max(turn1Y, turn2Y);
                        double insBottom = insY - insHeight / 2;
                        double insTop = insY + insHeight / 2;
                        
                        // ABT #1540: same rule along the axis -- the layer's whole axial extent
                        // inside the centre-to-centre span. A layer wrapped around the column BESIDE
                        // two turns stacked in one layer is not between them.
                        bool yOverlap = (insBottom >= minTurnY) && (insTop <= maxTurnY);
                        bool xOverlap = std::abs(insX - turn1X) < (insWidth / 2 + node1.dimensions.width / 2);
                        
                        if (xOverlap && yOverlap) {
                            insulationNodeBetween = true;
                            break;
                        }
                    }
                }
                
                // Only create direct turn-to-turn connection if there's NO solid insulation layer
                // Solid insulation layers are now modeled as separate thermal nodes
                if (!hasSolidInsulationBetween && !insulationNodeBetween) {
                    if (throughBoard) {
                        // The board's material is not described with the turns; the planar path
                        // takes the same through-plane FR4 conductivity for a turn on a board layer.
                        r.resistance = ThermalResistance::calculateConductionResistance(surfaceDistance, kFR4_ThermalConductivity, contactArea);
                    }
                    else {
                        // ABT #2433: and the air of the gap between the two outlines (0 when they touch); a pair a
                        // fraction of a millimetre apart was joined as if touching up to the contact distance.
                        // ABT #1816: the gap's air is kept apart and re-evaluated at its own temperature each iteration.
                        ConductionResistance resistance = ConductionResistance::flatAir(std::max(surfaceDistance, 0.0), contactArea) +
                                                          getInsulationLayerThermalResistance(turn1Idx, turn2Idx, contactArea);
                        if (q1->coating.has_value()) {
                            resistance += WireCoatingUtils::calculateCoatingResistance(q1->coating.value(), contactArea);
                        }
                        if (q2->coating.has_value()) {
                            resistance += WireCoatingUtils::calculateCoatingResistance(q2->coating.value(), contactArea);
                        }
                        r.setResistance(resistance, gapAirThermalConductivity());
                    }
                    if (throughBoard) {
                        if (q1->coating.has_value()) {
                            r.resistance += WireCoatingUtils::calculateCoatingResistance(q1->coating.value(), contactArea);
                        }
                        if (q2->coating.has_value()) {
                            r.resistance += WireCoatingUtils::calculateCoatingResistance(q2->coating.value(), contactArea);
                        }
                    }
                    
                    _resistances.push_back(r);
                }
            }
        }
    }
}

void Temperature::createToroidalTurnToTurnConnections(const std::vector<size_t>& turnNodeIndices, double minConductionDist) {
    // NOTE: O(N^2) complexity over turn nodes. For designs with >1000 turns,
    // consider implementing spatial indexing (grid hash or k-d tree) for neighbor search.
    // Pure geometry-based connections using turn rotation to determine facing quadrants
    for (size_t i = 0; i < turnNodeIndices.size(); i++) {
        size_t node1Idx = turnNodeIndices[i];
        const auto& node1 = _nodes[node1Idx];
        
        for (size_t j = i + 1; j < turnNodeIndices.size(); j++) {
            size_t node2Idx = turnNodeIndices[j];
            const auto& node2 = _nodes[node2Idx];
            
            double dx = node1.physicalCoordinates[0] - node2.physicalCoordinates[0];
            double dy = node1.physicalCoordinates[1] - node2.physicalCoordinates[1];
            double centerDistance = std::sqrt(dx*dx + dy*dy);

            // Guard against coincident turn centers (degenerate geometry).
            // Without this, the unit-vector divisions below produce NaN.
            if (centerDistance < 1e-12) continue;

            // Get minimum dimensions from both wires (used for both threshold and surface distance)
            double minDim1 = std::min(node1.dimensions.width, node1.dimensions.height);
            double minDim2 = std::min(node2.dimensions.width, node2.dimensions.height);
            double thresholdDist = std::min(minDim1, minDim2) / 4.0;

            // Calculate surface distance: center distance minus half of min dimensions
            // This is more accurate than using max dimension for rectangular wires
            double extent1 = minDim1 / 2.0;
            double extent2 = minDim2 / 2.0;
            double surfaceDistance = centerDistance - extent1 - extent2;

            if (surfaceDistance > thresholdDist) continue;

            // Get the angle of each turn (rotation around the toroid)
            double angle1 = std::atan2(node1.physicalCoordinates[1], node1.physicalCoordinates[0]);
            double angle2 = std::atan2(node2.physicalCoordinates[1], node2.physicalCoordinates[0]);

            // Direction from turn1 to turn2
            double dirX = -dx / centerDistance;  // unit vector from 1 to 2
            double dirY = -dy / centerDistance;
            
            // For each turn, determine which quadrant faces the other turn
            // Quadrant directions (in global coordinates):
            // RADIAL_OUTER:  direction = angle
            // RADIAL_INNER:  direction = angle + pi
            // TANGENTIAL_LEFT:  direction = angle + pi/2 (CCW tangent)
            // TANGENTIAL_RIGHT: direction = angle - pi/2 (CW tangent)
            
            auto getQuadrantDirection = [](double turnAngle, ThermalNodeFace face) -> std::pair<double, double> {
                switch (face) {
                    case ThermalNodeFace::RADIAL_OUTER:
                        return {std::cos(turnAngle), std::sin(turnAngle)};
                    case ThermalNodeFace::RADIAL_INNER:
                        return {std::cos(turnAngle + std::numbers::pi), std::sin(turnAngle + std::numbers::pi)};
                    case ThermalNodeFace::TANGENTIAL_LEFT:
                        return {std::cos(turnAngle + std::numbers::pi/2), std::sin(turnAngle + std::numbers::pi/2)};
                    case ThermalNodeFace::TANGENTIAL_RIGHT:
                        return {std::cos(turnAngle - std::numbers::pi/2), std::sin(turnAngle - std::numbers::pi/2)};
                    default:
                        return {0, 0};
                }
            };
            
            // Find which quadrant of turn1 best faces turn2
            // (quadrant whose direction has highest dot product with dirX,dirY)
            std::array<ThermalNodeFace, 4> faces = {
                ThermalNodeFace::RADIAL_OUTER, ThermalNodeFace::RADIAL_INNER,
                ThermalNodeFace::TANGENTIAL_LEFT, ThermalNodeFace::TANGENTIAL_RIGHT
            };
            
            double bestDot1 = -1.0;
            ThermalNodeFace face1 = ThermalNodeFace::NONE;
            for (auto face : faces) {
                auto [qx, qy] = getQuadrantDirection(angle1, face);
                double dot = qx * dirX + qy * dirY;
                if (dot > bestDot1) {
                    bestDot1 = dot;
                    face1 = face;
                }
            }
            
            // Find which quadrant of turn2 best faces turn1
            // (direction opposite to dirX, dirY)
            double bestDot2 = -1.0;
            ThermalNodeFace face2 = ThermalNodeFace::NONE;
            for (auto face : faces) {
                auto [qx, qy] = getQuadrantDirection(angle2, face);
                double dot = qx * (-dirX) + qy * (-dirY);  // opposite direction
                if (dot > bestDot2) {
                    bestDot2 = dot;
                    face2 = face;
                }
            }
            
            // Only connect if we found valid facing quadrants
            if (face1 == ThermalNodeFace::NONE || face2 == ThermalNodeFace::NONE) continue;
            
            ThermalResistanceElement r;
            r.nodeFromId = node1Idx;
            r.quadrantFrom = face1;
            r.nodeToId = node2Idx;
            r.quadrantTo = face2;
            r.type = HeatTransferType::CONDUCTION;
            
            auto* q1 = _nodes[node1Idx].getQuadrant(face1);
            auto* q2 = _nodes[node2Idx].getQuadrant(face2);
            
            if (q1 && q2) {
                double contactArea = std::min(q1->surfaceArea, q2->surfaceArea);
                if (!_nodes[node1Idx].turnDescriptionIndex.has_value()) {
                    throw std::runtime_error("Temperature::createToroidalTurnToTurnConnections: Turn node " +
                                             _nodes[node1Idx].name + " is missing turnDescriptionIndex.");
                }
                if (!_nodes[node2Idx].turnDescriptionIndex.has_value()) {
                    throw std::runtime_error("Temperature::createToroidalTurnToTurnConnections: Turn node " +
                                             _nodes[node2Idx].name + " is missing turnDescriptionIndex.");
                }
                int turn1Idx = static_cast<int>(_nodes[node1Idx].turnDescriptionIndex.value());
                int turn2Idx = static_cast<int>(_nodes[node2Idx].turnDescriptionIndex.value());

                // Check if there's a solid insulation layer between these turns
                // If so, skip direct connection - turns will connect through insulation layer node
                const auto& turnsDescription = this->turnsDescription();
                bool hasSolidInsulationBetween = false;

                // A turn node that points outside the turns description is a broken network: taking it
                // as "no insulation between" connected the turns metal to metal (ABT #1462).
                checkTurnNodeIndices(turnsDescription, turn1Idx, turn2Idx,
                                     "Temperature::createToroidalTurnToTurnConnections: turn nodes " + _nodes[node1Idx].name + " / " + _nodes[node2Idx].name);
                {
                    // A failed insulation-layer query propagates (ABT #1887), as in the concentric case.
                    auto& turn1 = (*turnsDescription)[turn1Idx];
                    auto& turn2 = (*turnsDescription)[turn2Idx];
                    auto layersBetween = insulationLayersBetweenTurns(turn1, turn2);
                    // Zero-thickness layers are geometric boundary markers, not physical insulation.
                    // Filter them out so they don't block direct turn-to-turn connections.
                    layersBetween.erase(
                        std::remove_if(layersBetween.begin(), layersBetween.end(),
                            [](const auto& layer) {
                                return layer.get_dimensions().empty() || layer.get_dimensions()[0] < 1e-9;
                            }),
                        layersBetween.end()
                    );
                    hasSolidInsulationBetween = !layersBetween.empty();
                }

                // Also check geometrically if an insulation layer node is between these turns
                // For toroidal cores: check if insulation layer is radially between the two turns
                bool insulationNodeBetween = false;
                for (size_t k = 0; k < _nodes.size(); k++) {
                    if (_nodes[k].part != ThermalNodePartType::INSULATION_LAYER) continue;

                    const auto& insulationNode = _nodes[k];
                    double insX = insulationNode.physicalCoordinates[0];
                    double insY = insulationNode.physicalCoordinates[1];

                    // Calculate radial distance of insulation layer from core center
                    double insRadius = std::sqrt(insX * insX + insY * insY);

                    // Calculate radial distances of the two turns from core center
                    double turn1X = node1.physicalCoordinates[0];
                    double turn1Y = node1.physicalCoordinates[1];
                    double turn2X = node2.physicalCoordinates[0];
                    double turn2Y = node2.physicalCoordinates[1];
                    double turn1Radius = std::sqrt(turn1X * turn1X + turn1Y * turn1Y);
                    double turn2Radius = std::sqrt(turn2X * turn2X + turn2Y * turn2Y);

                    // Calculate angular positions
                    double turn1Angle = std::atan2(turn1Y, turn1X);
                    double turn2Angle = std::atan2(turn2Y, turn2X);
                    double insAngle = std::atan2(insY, insX);

                    // Normalize angle differences to [-pi, pi]
                    auto normalizeAngleDiff = [](double diff) {
                        while (diff > std::numbers::pi) diff -= 2.0 * std::numbers::pi;
                        while (diff < -std::numbers::pi) diff += 2.0 * std::numbers::pi;
                        return diff;
                    };

                    double angleDiff1 = normalizeAngleDiff(insAngle - turn1Angle);
                    double angleDiff2 = normalizeAngleDiff(insAngle - turn2Angle);

                    // Check if insulation is angularly near both turns (within reasonable tolerance)
                    double angularTolerance = 0.5;  // ~30 degrees in radians
                    bool angularlyNearBoth = (std::abs(angleDiff1) < angularTolerance &&
                                             std::abs(angleDiff2) < angularTolerance);

                    // Check if insulation is radially between the two turns
                    double minTurnRadius = std::min(turn1Radius, turn2Radius);
                    double maxTurnRadius = std::max(turn1Radius, turn2Radius);
                    // Half a wire diameter: an IL at r within ±wireRadius of the inter-turn span is
                    // genuinely between the two turns. Using a full diameter previously caused
                    // an IL one full layer away from one of the turns to be misclassified as
                    // "between," spuriously suppressing the direct turn-to-turn edge.
                    double radiusTolerance = std::max(node1.dimensions.width, node1.dimensions.height) / 2.0;

                    bool radiallyBetween = (insRadius > minTurnRadius - radiusTolerance) &&
                                          (insRadius < maxTurnRadius + radiusTolerance);

                    if (angularlyNearBoth && radiallyBetween) {
                        insulationNodeBetween = true;
                        break;
                    }
                }

                // Only create direct turn-to-turn connection if there's NO solid insulation layer
                // Solid insulation layers are now modeled as separate thermal nodes
                if (!hasSolidInsulationBetween && !insulationNodeBetween) {
                    double baseResistance = getInsulationLayerThermalResistance(turn1Idx, turn2Idx, contactArea);
                    
                    if (q1->coating.has_value()) {
                        baseResistance += WireCoatingUtils::calculateCoatingResistance(q1->coating.value(), contactArea);
                    }
                    if (q2->coating.has_value()) {
                        baseResistance += WireCoatingUtils::calculateCoatingResistance(q2->coating.value(), contactArea);
                    }
                    
                    r.resistance = baseResistance;
                    
                    if (_config.useInterTurnInsulation && _config.interTurnInsulationThickness > 0) {
                        r.addInsulationLayer(
                            _config.interTurnInsulationThickness,
                            _config.interTurnInsulationConductivity,
                            "inter_turn_insulation",
                            "Additional insulation between turns from config"
                        );
                        r.resistance += r.calculateTotalInsulationResistance(contactArea);
                    }
                    
                    _resistances.push_back(r);
                }
            }
        }
    }
}

void Temperature::checkTurnNodeIndices(const std::optional<std::vector<Turn>>& turnsDescription, int firstTurnIndex,
                                       int secondTurnIndex, const std::string& context) {
    if (!turnsDescription) {
        throw std::runtime_error(context + ": the coil has no turns description.");
    }
    const int turnCount = static_cast<int>(turnsDescription->size());
    for (int index : {firstTurnIndex, secondTurnIndex}) {
        if (index < 0 || index >= turnCount) {
            throw std::runtime_error(context + ": turn index " + std::to_string(index) + " is outside the coil's " +
                                     std::to_string(turnCount) + " turns.");
        }
    }
}

std::optional<ConductionResistance> Temperature::planarTurnToBobbinResistance(size_t turnIdx, ThermalNodeFace turnFace, size_t bobbinIdx,
                                                               double gap, double plasticThickness) const {
    const auto& turn = _nodes[turnIdx];
    const auto& wall = _nodes[bobbinIdx];
    if (gap < -kEnclosureGeometryTolerance) {
        reportNonFittingFace(turnIdx, describeEnclosureSurface(turnFace, true), -gap);
        return std::nullopt;
    }
    if (!(plasticThickness > 0)) {
        throw std::runtime_error("Temperature::planarTurnToBobbinResistance: bobbin node " + wall.name +
                                 " has no positive wall thickness between its surface and its node.");
    }
    const double plasticK = wall.quadrants[0].thermalConductivity;
    if (!(plasticK > 0) || !std::isfinite(plasticK)) {
        throw std::runtime_error("Temperature::planarTurnToBobbinResistance: bobbin node " + wall.name +
                                 " has no positive thermal conductivity.");
    }
    const auto* q = turn.getQuadrant(turnFace);
    if (!q || !(q->surfaceArea > 0)) {
        throw std::runtime_error("Temperature::planarTurnToBobbinResistance: turn node " + turn.name + " has no " +
                                 std::string(magic_enum::enum_name(turnFace)) + " face area.");
    }
    // The turn's own film (none on a bare PCB trace) and the air between it and the wall, as for a
    // wound turn resting on its bobbin (ABT #1454), then the plastic in series.
    ConductionResistance resistance = faceToSurfaceResistance(turnIdx, turnFace, std::max(gap, 0.0), 1.0) +
                        ThermalResistance::calculateConductionResistance(plasticThickness, plasticK, q->surfaceArea);
    if (!(resistance.at(gapAirThermalConductivity()) > 0) || !std::isfinite(resistance.at(gapAirThermalConductivity()))) {
        throw std::runtime_error("Temperature::planarTurnToBobbinResistance: non-positive or non-finite resistance from " +
                                 turn.name + " to " + wall.name + ".");
    }
    return resistance;
}

void Temperature::createBobbinYokeToTurnConnections(size_t bobbinTopYokeIdx, size_t bobbinBottomYokeIdx, 
                                                     const std::vector<size_t>& turnNodeIndices) {
    auto findNearbyTurns = [&](size_t yokeIdx, ThermalNodeFace yokeFace) -> std::vector<std::pair<size_t, double>> {
        std::vector<std::pair<size_t, double>> nearbyTurns;
        if (yokeIdx == std::numeric_limits<size_t>::max()) return nearbyTurns;
        
        const auto& yokeNode = _nodes[yokeIdx];
        double yokeX = yokeNode.physicalCoordinates[0];
        double yokeY = yokeNode.physicalCoordinates[1];
        
        for (size_t turnIdx : turnNodeIndices) {
            const auto& turnNode = _nodes[turnIdx];
            double turnX = turnNode.physicalCoordinates[0];
            double turnY = turnNode.physicalCoordinates[1];
            double turnWidth = turnNode.dimensions.width;
            double turnHeight = turnNode.dimensions.height;
            
            // Threshold distance for turn-to-bobbin contact based on this turn's dimensions
            double contactThreshold = std::max(turnWidth, turnHeight) / 4.0;
            
            // Calculate distance from yoke to turn
            double dx = turnX - yokeX;
            double dy = turnY - yokeY;
            double dist = std::sqrt(dx*dx + dy*dy);
            
            // Check if turn is within contact threshold
            if (dist < contactThreshold + std::max(turnWidth, turnHeight)) {
                // Check if turn is on the correct side of the yoke
                bool correctSide = false;
                if (yokeFace == ThermalNodeFace::TANGENTIAL_RIGHT) {
                    // Top yoke: turn should be below yoke (dy < 0)
                    correctSide = dy < 0;
                } else if (yokeFace == ThermalNodeFace::TANGENTIAL_LEFT) {
                    // Bottom yoke: turn should be above yoke (dy > 0)
                    correctSide = dy > 0;
                }
                
                if (correctSide) {
                    nearbyTurns.push_back({turnIdx, dist});
                }
            }
        }
        
        return nearbyTurns;
    };
    
    // Helper to create bobbin-to-turn connection. ABT #1462: across the real gap between the turn's
    // face and the flange's surface, and half the flange's plastic (planarTurnToBobbinResistance),
    // no longer the centre distance through an invented 0.1 W/(m K) "interface".
    auto createBobbinToTurnConnection = [&](size_t bobbinIdx, ThermalNodeFace bobbinFace, size_t turnIdx) {
        ThermalResistanceElement r;
        r.nodeFromId = bobbinIdx;
        r.quadrantFrom = bobbinFace;
        r.nodeToId = turnIdx;
        r.quadrantTo = (bobbinFace == ThermalNodeFace::TANGENTIAL_RIGHT) ?
                       ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT;
        r.type = HeatTransferType::CONDUCTION;

        const auto& yoke = _nodes[bobbinIdx];
        const auto& turn = _nodes[turnIdx];
        // Top flange (its TANGENTIAL_RIGHT face looks down at the turn's top face) or bottom flange.
        const double gap = (bobbinFace == ThermalNodeFace::TANGENTIAL_RIGHT)
            ? (yoke.physicalCoordinates[1] - yoke.dimensions.height / 2.0) - (turn.physicalCoordinates[1] + turn.dimensions.height / 2.0)
            : (turn.physicalCoordinates[1] - turn.dimensions.height / 2.0) - (yoke.physicalCoordinates[1] + yoke.dimensions.height / 2.0);
        auto resistance = planarTurnToBobbinResistance(turnIdx, r.quadrantTo, bobbinIdx, gap, yoke.dimensions.height / 2.0);
        if (!resistance) {
            return;
        }
        r.setResistance(resistance.value(), gapAirThermalConductivity());
        r.length = std::max(gap, 0.0);
        r.area = _nodes[turnIdx].getQuadrant(r.quadrantTo)->surfaceArea;
        _resistances.push_back(r);
    };
    
    // Connect top bobbin yoke to nearby turns on TANGENTIAL_RIGHT face
    if (bobbinTopYokeIdx != std::numeric_limits<size_t>::max()) {
        auto nearbyTurns = findNearbyTurns(bobbinTopYokeIdx, ThermalNodeFace::TANGENTIAL_RIGHT);
        
        // Connect to all nearby turns (like toroidal core chunk approach)
        for (const auto& nearbyTurn : nearbyTurns) {
            createBobbinToTurnConnection(bobbinTopYokeIdx, ThermalNodeFace::TANGENTIAL_RIGHT, nearbyTurn.first);
        }
        // If no nearby turns, convection to air will be handled by createConvectionConnections
    }
    
    // Connect bottom bobbin yoke to nearby turns on TANGENTIAL_LEFT face
    if (bobbinBottomYokeIdx != std::numeric_limits<size_t>::max()) {
        auto nearbyTurns = findNearbyTurns(bobbinBottomYokeIdx, ThermalNodeFace::TANGENTIAL_LEFT);
        
        for (const auto& nearbyTurn : nearbyTurns) {
            createBobbinToTurnConnection(bobbinBottomYokeIdx, ThermalNodeFace::TANGENTIAL_LEFT, nearbyTurn.first);
        }
    }
}

std::set<std::pair<size_t, ThermalNodeFace>> Temperature::getConnectedQuadrants() const {
    std::set<std::pair<size_t, ThermalNodeFace>> connectedQuadrants;
    
    for (const auto& res : _resistances) {
        if (res.type == HeatTransferType::CONDUCTION) {
            // Add both from and to quadrants
            connectedQuadrants.insert({res.nodeFromId, res.quadrantFrom});
            connectedQuadrants.insert({res.nodeToId, res.quadrantTo});
        }
    }
    
    return connectedQuadrants;
}

void Temperature::createTurnToBobbinConnections() {
    // Find bobbin nodes
    std::vector<size_t> bobbinNodeIndices;
    std::vector<size_t> turnNodeIndices;
    
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part == ThermalNodePartType::BOBBIN_CENTRAL_COLUMN ||
            _nodes[i].part == ThermalNodePartType::BOBBIN_TOP_YOKE ||
            _nodes[i].part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE) {
            bobbinNodeIndices.push_back(i);
        } else if (_nodes[i].part == ThermalNodePartType::TURN) {
            turnNodeIndices.push_back(i);
        }
    }
    
    if (bobbinNodeIndices.empty()) {
        return;  // No bobbin, turns will connect directly to core
    }
    
    double minConductionDist = getMinimumDistanceForConduction();
    
    // Get already-connected quadrants to prevent multiple connections on same face
    auto connectedQuadrants = getConnectedQuadrants();
    
    // For each turn, create conduction connections for ALL quadrants touching any bobbin
    for (size_t turnIdx : turnNodeIndices) {
        auto& turnNode = _nodes[turnIdx];
        
        double turnX = turnNode.physicalCoordinates[0];
        double turnY = turnNode.physicalCoordinates[1];
        
        // Track which (face, bobbin) pairs we've already connected to avoid duplicates
        std::set<std::pair<ThermalNodeFace, size_t>> connectedPairs;
        
        for (const auto& quadrant : turnNode.quadrants) {
            if (quadrant.face == ThermalNodeFace::NONE) continue;
            
            // Skip if this quadrant is already connected to something else
            if (connectedQuadrants.count({turnIdx, quadrant.face})) continue;
            
            // For concentric turns, calculate limit position based on horizontal/vertical offset
            // (not angled like toroidal turns) - use turn node's stored dimensions
            double turnWidth = turnNode.dimensions.width;
            double turnHeight = turnNode.dimensions.height;
            double limitX, limitY;
            switch (quadrant.face) {
                case ThermalNodeFace::RADIAL_INNER:   // Left face (-X)
                    limitX = turnX - turnWidth / 2.0;
                    limitY = turnY;
                    break;
                case ThermalNodeFace::RADIAL_OUTER:   // Right face (+X)
                    limitX = turnX + turnWidth / 2.0;
                    limitY = turnY;
                    break;
                case ThermalNodeFace::TANGENTIAL_LEFT:  // Top face (+Y)
                    limitX = turnX;
                    limitY = turnY + turnHeight / 2.0;
                    break;
                case ThermalNodeFace::TANGENTIAL_RIGHT: // Bottom face (-Y)
                    limitX = turnX;
                    limitY = turnY - turnHeight / 2.0;
                    break;
                default:
                    limitX = quadrant.limitCoordinates[0];
                    limitY = quadrant.limitCoordinates[1];
                    break;
            }
            
            // Check all bobbin nodes for this quadrant
            for (size_t bobbinIdx : bobbinNodeIndices) {
                // Skip if we already connected this face to this bobbin
                if (connectedPairs.count({quadrant.face, bobbinIdx})) continue;
                
                const auto& bobbinNode = _nodes[bobbinIdx];
                bool isCentralColumn = (bobbinNode.part == ThermalNodePartType::BOBBIN_CENTRAL_COLUMN);
                bool isTopYoke = (bobbinNode.part == ThermalNodePartType::BOBBIN_TOP_YOKE);
                bool isBottomYoke = (bobbinNode.part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE);
                
                // For concentric cores, only connect specific faces to specific bobbin parts:
                // - RADIAL_INNER (LEFT face) -> Central column only
                // - TANGENTIAL_LEFT (TOP face) -> Top yoke only (if turn is at top)
                // - TANGENTIAL_RIGHT (BOTTOM face) -> Bottom yoke only (if turn is at bottom)
                // - RADIAL_OUTER (RIGHT face) -> No bobbin connection
                if (quadrant.face == ThermalNodeFace::RADIAL_INNER && !isCentralColumn) continue;
                if (quadrant.face == ThermalNodeFace::TANGENTIAL_LEFT && !isTopYoke) continue;
                if (quadrant.face == ThermalNodeFace::TANGENTIAL_RIGHT && !isBottomYoke) continue;
                if (quadrant.face == ThermalNodeFace::RADIAL_OUTER) continue;
                
                double bobbinWidth = bobbinNode.dimensions.width;
                double bobbinHeight = bobbinNode.dimensions.height;
                
                // Calculate distance to bobbin surface (not center)
                double bobbinLeft = bobbinNode.physicalCoordinates[0] - bobbinWidth / 2;
                double bobbinRight = bobbinNode.physicalCoordinates[0] + bobbinWidth / 2;
                double bobbinBottom = bobbinNode.physicalCoordinates[1] - bobbinHeight / 2;
                double bobbinTop = bobbinNode.physicalCoordinates[1] + bobbinHeight / 2;
                
                // Closest point on bobbin to the turn's limit point
                double closestX = std::max(bobbinLeft, std::min(limitX, bobbinRight));
                double closestY = std::max(bobbinBottom, std::min(limitY, bobbinTop));
                
                double dx = limitX - closestX;
                double dy = limitY - closestY;
                double dist = std::sqrt(dx*dx + dy*dy);
                
                // Check if within the expanded bounding box for conduction
                bool withinX = std::abs(limitX - bobbinNode.physicalCoordinates[0]) < (bobbinWidth / 2 + minConductionDist);
                bool withinY = std::abs(limitY - bobbinNode.physicalCoordinates[1]) < (bobbinHeight / 2 + minConductionDist);
                
                // Create conduction connection if within range
                if (withinX && withinY && dist < (minConductionDist * 2)) {
                    ThermalResistanceElement r;
                    r.nodeFromId = turnIdx;
                    r.quadrantFrom = quadrant.face;
                    r.nodeToId = bobbinIdx;
                    r.quadrantTo = ThermalNodeFace::NONE;
                    r.type = HeatTransferType::CONDUCTION;
                    
                    // ABT #1462: across the real gap from the turn's face to the wall's surface, and
                    // the plastic from that surface to the wall's mid-plane node (half the column's
                    // width, or half the flange's height), in the bobbin material's conductivity. The
                    // signed gap is measured along the face normal, so an overlap is seen, not read as 0.
                    double signedGap;
                    double plasticThickness;
                    if (isCentralColumn) {
                        signedGap = limitX - bobbinRight;
                        plasticThickness = bobbinWidth / 2.0;
                    } else if (isTopYoke) {
                        signedGap = bobbinBottom - limitY;
                        plasticThickness = bobbinHeight / 2.0;
                    } else {
                        signedGap = limitY - bobbinTop;
                        plasticThickness = bobbinHeight / 2.0;
                    }
                    auto resistance = planarTurnToBobbinResistance(turnIdx, quadrant.face, bobbinIdx, signedGap,
                                                                   plasticThickness);
                    if (!resistance) {
                        continue;
                    }
                    r.setResistance(resistance.value(), gapAirThermalConductivity());
                    r.length = std::max(signedGap, 0.0);
                    r.area = turnNode.getQuadrant(quadrant.face)->surfaceArea;

                    _resistances.push_back(r);
                    connectedPairs.insert({quadrant.face, bobbinIdx});
                    
                    if (THERMAL_DEBUG) {
                        std::cout << "Turn " << turnNode.name << " face=" << static_cast<int>(quadrant.face) 
                                  << " -> Bobbin " << bobbinNode.name 
                                  << " (distance=" << dist * 1000 << "mm)" << std::endl;
                    }
                }
            }
        }
    }
}

// ============================================================================
// ABT #1454: winding -> enclosure (bobbin / core) conduction for wound concentric windings
// ============================================================================

namespace {
// Union of covered intervals along one axis, for the shadowing sweeps. Intervals are kept
// disjoint; add() merges, uncovered() walks only the intervals overlapping the query.
class CoveredIntervals {
  public:
    double uncovered(double a, double b) const {
        double covered = 0.0;
        auto it = _intervals.upper_bound(a);
        if (it != _intervals.begin()) --it;
        for (; it != _intervals.end() && it->first < b; ++it) {
            double lo = std::max(a, it->first);
            double hi = std::min(b, it->second);
            if (hi > lo) covered += hi - lo;
        }
        return std::max(0.0, (b - a) - covered);
    }
    void add(double a, double b) {
        auto it = _intervals.upper_bound(a);
        if (it != _intervals.begin()) {
            auto previous = std::prev(it);
            if (previous->second >= a) it = previous;
        }
        while (it != _intervals.end() && it->first <= b) {
            a = std::min(a, it->first);
            b = std::max(b, it->second);
            it = _intervals.erase(it);
        }
        _intervals[a] = b;
    }
  private:
    std::map<double, double> _intervals;
};

struct WindingItem {
    size_t nodeIdx;
    double x0, x1, y0, y1;
};

// Unshadowed share of each item's face looking in -x (fromLow=true, sorted by x0 ascending) or
// +x (sorted by x1 descending); or, with alongY, in +y / -y. The item closest to the surface
// casts its span onto the ones behind it.
std::vector<double> unshadowedShares(const std::vector<WindingItem>& items, bool alongY, bool towardLow) {
    std::vector<size_t> order(items.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    auto nearEdge = [&](const WindingItem& it) {
        if (alongY) return towardLow ? it.y0 : -it.y1;
        return towardLow ? it.x0 : -it.x1;
    };
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return nearEdge(items[a]) < nearEdge(items[b]); });
    std::vector<double> shares(items.size(), 0.0);
    CoveredIntervals covered;
    for (size_t k : order) {
        const auto& it = items[k];
        double lo = alongY ? it.x0 : it.y0;
        double hi = alongY ? it.x1 : it.y1;
        if (hi <= lo) continue;
        double open = covered.uncovered(lo, hi);
        shares[k] = open > kEnclosureGeometryTolerance ? open / (hi - lo) : 0.0;
        covered.add(lo, hi);
    }
    return shares;
}

std::vector<WindingItem> collectWindingItems(const std::vector<ThermalNetworkNode>& nodes) {
    std::vector<WindingItem> items;
    for (size_t i = 0; i < nodes.size(); ++i) {
        const auto& n = nodes[i];
        if (n.part != ThermalNodePartType::TURN && n.part != ThermalNodePartType::INSULATION_LAYER) continue;
        double x = n.physicalCoordinates[0];
        double y = n.physicalCoordinates[1];
        items.push_back({i, x - n.dimensions.width / 2.0, x + n.dimensions.width / 2.0,
                         y - n.dimensions.height / 2.0, y + n.dimensions.height / 2.0});
    }
    return items;
}
} // namespace

double Temperature::bobbinFlangeRimX(const ThermalNetworkNode& turnNode) const {
    // ABT #1816: the flange rim is the outer edge of the bobbin's winding window holding the turn.
    // References only: this runs once per turn face, and a copy of the coil costs more than the solve.
    const auto& bobbinVariant = _magnetic.get_coil().get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant)) {
        throw std::runtime_error("Temperature: the bobbin is not resolved, so its flange rim is unknown");
    }
    const auto& description = std::get<Bobbin>(bobbinVariant).get_processed_description();
    if (!description) {
        throw std::runtime_error("Temperature: the bobbin has no processed description, so its flange rim is unknown");
    }
    const double turnX = turnNode.physicalCoordinates[0];
    for (const auto& window : description->get_winding_windows()) {
        const auto& coordinates = window.get_coordinates();
        const auto& width = window.get_width();
        if (!coordinates || coordinates->empty() || !width) {
            throw std::runtime_error("Temperature: a bobbin winding window has no coordinates or width");
        }
        const double left = (*coordinates)[0] - *width / 2.0;
        const double right = (*coordinates)[0] + *width / 2.0;
        if (turnX >= left && turnX <= right) return right;
    }
    throw std::runtime_error("Temperature: turn " + turnNode.name + " lies in no bobbin winding window");
}

double Temperature::gapAirThermalConductivity() const {
    // Enclosed air in the window sits between the winding and the core/bobbin; its film
    // temperature is estimated exactly as the convection model's initial guess does.
    return FluidProperties::getAirProperties(_config.ambientTemperature + kConvection_InitialDeltaT / 2.0).thermalConductivity;
}

double Temperature::inWindowFraction() const {
    auto core = _magnetic.get_core();
    if (core.get_columns().empty()) {
        throw std::runtime_error("Temperature::inWindowFraction: core has no columns; the in-window share of the "
                                 "winding wrap is undefined.");
    }
    auto mainColumn = core.find_closest_column_by_coordinates(std::vector<double>({0, 0, 0}));
    double columnWidth = mainColumn.get_width();
    double columnDepth = mainColumn.get_depth();
    if (columnWidth <= 0 || columnDepth <= 0) {
        throw std::runtime_error("Temperature::inWindowFraction: main column has non-positive width or depth.");
    }
    // ABT #3062: of the wrap's four runs (perimeter 2 (width + depth)) the runs along the depth pass through a window
    // on each side the core returns its flux on: both on a mirrored core, one on a U or C core.
    if (!core.get_processed_description()) {
        throw std::runtime_error("Temperature::inWindowFraction: core is not processed.");
    }
    const double windows = static_cast<double>(CorePiece::calculate_return_layout(
        core.get_processed_description()->get_columns(), core.get_processed_description()->get_depth()).returnSides);
    return columnDepth * windows / (2.0 * (columnWidth + columnDepth));
}

Temperature::ConcentricCoreSection Temperature::concentricCoreSection() const {
    auto core = _magnetic.get_core();
    auto processed = core.get_processed_description();
    if (!processed || processed->get_columns().empty() || !(processed->get_width() > 0)) {
        throw std::runtime_error("Temperature::concentricCoreSection: the core has no processed columns or width; the "
                                 "section the core nodes model is undefined.");
    }
    auto layout = CorePiece::calculate_return_layout(processed->get_columns(), processed->get_depth());
    auto mainColumn = core.find_closest_column_by_coordinates(std::vector<double>({0, 0, 0}));
    if (!(mainColumn.get_width() > 0)) {
        throw std::runtime_error("Temperature::concentricCoreSection: the wound column has no positive width; the yoke "
                                 "thickness is undefined.");
    }
    const double coreWidth = processed->get_width();
    const double sides = static_cast<double>(layout.returnSides);
    ConcentricCoreSection section;
    section.returnSides = layout.returnSides;
    section.outerEdgeX = layout.footprintCenterX + coreWidth / 2;
    section.yokeWidth = coreWidth / sides;
    section.yokeCenterX = section.outerEdgeX - section.yokeWidth / 2;
    section.yokeThickness = mainColumn.get_width() / sides;
    return section;
}

double Temperature::inWindowFractionAtRadius(double radius) const {
    // ABT #1816: the share of a main-column wrap at this radius that the core encloses: the part of the wrap whose
    // plan position lies inside the core's footprint, between its two plates. On an E core the footprint is as deep
    // as the column, so only the runs along the column's depth are inside; the runs across the column's width and
    // the corners lie beyond the core's depth and face the room (E 25/13/7: 0.40 at the bobbin column, 0.28 at a
    // second layer). A pot-like core (EP, P, PQ, RM) is deeper than its column and encloses most of the wrap: EP 17
    // leaves only the arc past its open front outside. The wrap's path and length are the ones the turn areas use
    // (computeTurnLengthAtRadius with the bobbin column).
    if (!_wrapGeometry) {
        auto coil = _magnetic.get_coil();
        auto bobbinVariant = coil.get_bobbin();
        if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description() ||
            !std::get<Bobbin>(bobbinVariant).get_processed_description()->get_column_width()) {
            throw std::runtime_error("Temperature::inWindowFractionAtRadius: the bobbin is not resolved or has no column "
                                     "width; the length of a wrap is undefined.");
        }
        auto description = std::get<Bobbin>(bobbinVariant).get_processed_description().value();
        auto processed = _magnetic.get_core().get_processed_description();
        if (!processed || processed->get_columns().empty() || !(processed->get_width() > 0) || !(processed->get_depth() > 0)) {
            throw std::runtime_error("Temperature::inWindowFractionAtRadius: the core has no processed width, depth or "
                                     "columns; its footprint is undefined.");
        }
        // The footprint's back edge is the column reaching furthest back (an E core's columns are all as deep as the
        // core, centred on z = 0; an EP's back wall is its lateral column); the footprint is the core's depth deep.
        // ABT #3036: the footprint is centred between the columns' outer edges, not on the wound column: a U or C
        // core's second leg lies on one side only (U 41/12/12: wound leg at x = 0, footprint -4.2 mm to 36.4 mm), so
        // the run of a wrap on the leg's open side faces the room. Symmetric cores (E, EP, PQ, ...) centre on 0
        // (CorePiece::calculate_return_layout, ABT #3062).
        double back = std::numeric_limits<double>::max();
        for (const auto& c : processed->get_columns()) {
            if (c.get_coordinates().size() < 3 || !(c.get_depth() > 0) || !(c.get_width() > 0)) {
                throw std::runtime_error("Temperature::inWindowFractionAtRadius: a core column has no z coordinate, "
                                         "width or depth; the core's footprint is undefined.");
            }
            back = std::min(back, c.get_coordinates()[2] - c.get_depth() / 2.0);
        }
        const double footprintCenterX =
            CorePiece::calculate_return_layout(processed->get_columns(), processed->get_depth()).footprintCenterX;
        _wrapGeometry = WrapGeometry{description.get_column_shape(), description.get_column_width().value(),
                                     description.get_column_depth(), footprintCenterX, processed->get_width() / 2.0,
                                     back, back + processed->get_depth()};
    }
    const auto& g = *_wrapGeometry;
    const double wrap = ThermalNetworkNode::computeTurnLengthAtRadius(radius, g.shape, g.halfWidth, g.halfDepth);
    if (!(wrap > 0)) {
        throw std::runtime_error("Temperature::inWindowFractionAtRadius: the wrap at this radius has no length.");
    }
    auto inside = [&](double x, double z) {
        return std::abs(x - g.footprintCenterX) <= g.footprintHalfWidth && z >= g.footprintBack && z <= g.footprintFront;
    };
    // an axis-aligned straight run: its length inside the footprint
    auto runAlongZ = [&](double x, double z0, double z1) {
        if (std::abs(x - g.footprintCenterX) > g.footprintHalfWidth) return 0.0;
        return std::max(0.0, std::min(z1, g.footprintFront) - std::max(z0, g.footprintBack));
    };
    auto runAlongX = [&](double z, double x0, double x1) {
        if (z < g.footprintBack || z > g.footprintFront) return 0.0;
        return std::max(0.0, std::min(x1, g.footprintCenterX + g.footprintHalfWidth) - std::max(x0, g.footprintCenterX - g.footprintHalfWidth));
    };
    // an arc about (cx, cz) of radius R from a0 to a1: exactly, split at its crossings of the footprint's four edges
    // and each piece judged by its midpoint
    auto arc = [&](double cx, double cz, double R, double a0, double a1) {
        double cuts[10]; int n = 0;
        cuts[n++] = a0;
        auto crossings = [&](double offset, bool alongX) {   // the circle meets x = offset (alongX) or z = offset
            const double c = (offset - (alongX ? cx : cz)) / R;
            if (std::abs(c) > 1.0) return;
            const double base = alongX ? std::acos(c) : std::asin(c);
            const double candidates[2] = {alongX ? base : base, alongX ? -base : std::numbers::pi - base};
            for (double a : candidates) {
                while (a < a0) a += 2.0 * std::numbers::pi;
                while (a > a0 + 2.0 * std::numbers::pi) a -= 2.0 * std::numbers::pi;
                if (a > a0 && a < a1) cuts[n++] = a;
            }
        };
        crossings(g.footprintCenterX + g.footprintHalfWidth, true); crossings(g.footprintCenterX - g.footprintHalfWidth, true);
        crossings(g.footprintBack, false); crossings(g.footprintFront, false);
        cuts[n++] = a1;
        std::sort(cuts, cuts + n);
        double in = 0.0;
        for (int k = 0; k + 1 < n; ++k) {
            const double m = 0.5 * (cuts[k] + cuts[k + 1]);
            if (inside(cx + R * std::cos(m), cz + R * std::sin(m))) in += R * (cuts[k + 1] - cuts[k]);
        }
        return in;
    };
    const double r = std::max(radius, 1e-6), pi = std::numbers::pi;
    double enclosed = 0.0;
    if (g.shape == ColumnShape::ROUND) {
        enclosed = arc(0.0, 0.0, r, 0.0, 2.0 * pi);
    } else if (g.shape == ColumnShape::OBLONG) {
        const double s = g.halfDepth - g.halfWidth;   // half the straight part, as computeTurnLengthAtRadius counts it
        enclosed = runAlongZ(r, -s, s) + runAlongZ(-r, -s, s) + arc(0.0, s, r, 0.0, pi) + arc(0.0, -s, r, pi, 2.0 * pi);
    } else {
        const double c = std::max(r - g.halfWidth, 1e-6);   // the corner radius, as computeTurnLengthAtRadius counts it
        enclosed = runAlongZ(g.halfWidth + c, -g.halfDepth, g.halfDepth) + runAlongZ(-g.halfWidth - c, -g.halfDepth, g.halfDepth) +
                   runAlongX(g.halfDepth + c, -g.halfWidth, g.halfWidth) + runAlongX(-g.halfDepth - c, -g.halfWidth, g.halfWidth) +
                   arc(g.halfWidth, g.halfDepth, c, 0.0, pi / 2.0) + arc(-g.halfWidth, g.halfDepth, c, pi / 2.0, pi) +
                   arc(-g.halfWidth, -g.halfDepth, c, pi, 1.5 * pi) + arc(g.halfWidth, -g.halfDepth, c, 1.5 * pi, 2.0 * pi);
    }
    return enclosed / wrap;
}

double Temperature::inWindowFraction(const ThermalNetworkNode& node) const {
    if (_ringTopology) return ringWindowShare(node, ThermalNodeFace::NONE);
    if (!isLateralWound(node)) {
        if (_isToroidal || _isPlanar) {
            return inWindowFraction();
        }
        if (node.physicalCoordinates.empty()) {
            throw std::runtime_error("Temperature::inWindowFraction: " + node.name + " has no coordinates.");
        }
        // ABT #1816: at the node's own radius, so a wrap's corners face the room.
        return inWindowFractionAtRadius(std::abs(node.physicalCoordinates[0]));
    }
    // A wrap around an outer leg runs through a window on ONE side only: its inner segment along
    // the leg's depth. The segment on the leg's outer face lies outside the core, and the two
    // segments across the leg's ends lie beyond the core's depth: all three face the room.
    auto leg = _magnetic.get_core().get_processed_description()->get_columns()[node.woundColumnIndex.value()];
    if (leg.get_width() <= 0 || leg.get_depth() <= 0) {
        throw std::runtime_error("Temperature::inWindowFraction: outer leg has non-positive width or depth.");
    }
    return leg.get_depth() / (2.0 * (leg.get_width() + leg.get_depth()));
}

std::pair<double, double> Temperature::surfaceFilm(const WindingWireProperties& properties, const std::string& nodeName) {
    if (!properties.wire) {
        throw std::runtime_error("Temperature::surfaceFilm: the winding of " + nodeName + " has no resolved wire.");
    }
    const Wire& wire = properties.wire.value();
    auto isBareCoating = [](const std::optional<InsulationWireCoating>& coating) {
        return !coating || (coating->get_type() && coating->get_type().value() == InsulationWireCoatingType::BARE);
    };
    auto checked = [&](double thickness, double conductivity, const std::string& what) {
        if (thickness <= 0 || conductivity <= 0) {
            throw std::runtime_error("Temperature::surfaceFilm: " + what + " of " + nodeName +
                                     " has no positive thickness or thermal conductivity.");
        }
        return std::pair<double, double>{thickness, conductivity};
    };

    const auto& coating = properties.wireCoating;
    if (wire.get_type() == WireType::LITZ && isBareCoating(coating)) {
        // An UNSERVED litz bundle is not bare metal: its outer surface is made of the strands,
        // and every catalogue strand carries its own enamel. That enamel is the film between
        // the bundle and whatever it rests on, read from the strand's own MAS record.
        auto strand = Wire::resolve_strand(wire);
        auto strandCoating = Wire::resolve_coating(strand);
        if (!strandCoating) {
            throw std::runtime_error("Temperature::surfaceFilm: " + nodeName + " is an unserved litz whose strand " +
                                     strand.get_name().value_or("(unnamed)") + " declares no coating; MAS does not say "
                                     "whether the outer strands are enamelled or bare copper.");
        }
        if (isBareCoating(strandCoating)) {
            return {0.0, 0.0};  // bare strands, bare bundle: the metal itself touches
        }
        // Wire::get_coating_* on a litz read the STRAND enamel (IEC 60317 grade table when the
        // strand gives no explicit thickness).
        return checked(Wire::get_coating_thickness(wire), Wire::get_coating_thermal_conductivity(wire),
                       "the strand enamel");
    }
    if (isBareCoating(coating)) {
        return {0.0, 0.0};
    }
    // Enamelled / insulated wire, or the serving of a served litz: the outermost layer.
    return checked(Wire::get_coating_thickness(coating.value()), Wire::get_coating_thermal_conductivity(coating.value()),
                   "the coating");
}

ConductionResistance Temperature::faceToSurfaceResistance(size_t nodeIdx, ThermalNodeFace face, double gap, double share) const {
    const auto& node = _nodes[nodeIdx];
    const auto* q = node.getQuadrant(face);
    if (!q || q->surfaceArea <= 0) {
        throw std::runtime_error("Temperature::faceToSurfaceResistance: node " + node.name + " has no " +
                                 std::string(magic_enum::enum_name(face)) + " face area.");
    }
    if (share <= 0 || share > 1.0 + 1e-9) {
        throw std::runtime_error("Temperature::faceToSurfaceResistance: face share " + std::to_string(share) +
                                 " of " + node.name + " is outside (0, 1].");
    }
    if (gap < 0) {
        throw std::runtime_error("Temperature::faceToSurfaceResistance: negative gap for " + node.name + ".");
    }
    const double kAir = gapAirThermalConductivity();
    const double area = share * q->surfaceArea;

    if (node.part == ThermalNodePartType::INSULATION_LAYER) {
        // Flat air gap in series with half the film (node at the film's mid-plane).
        double halfExtent = (face == ThermalNodeFace::RADIAL_INNER || face == ThermalNodeFace::RADIAL_OUTER)
                                ? node.dimensions.width / 2.0 : node.dimensions.height / 2.0;
        if (q->thermalConductivity <= 0) {
            throw std::runtime_error("Temperature::faceToSurfaceResistance: insulation layer " + node.name +
                                     " has no thermal conductivity.");
        }
        return ConductionResistance::flatAir(gap, area) + halfExtent / (q->thermalConductivity * area);
    }
    if (node.part != ThermalNodePartType::TURN) {
        throw std::runtime_error("Temperature::faceToSurfaceResistance: node " + node.name +
                                 " is neither a turn nor an insulation layer.");
    }
    if (!node.windingIndex) {
        throw std::runtime_error("Temperature::faceToSurfaceResistance: turn " + node.name + " has no winding index.");
    }
    auto propsIt = _perWindingWireProps.find(node.windingIndex.value());
    if (propsIt == _perWindingWireProps.end()) {
        throw std::runtime_error("Temperature::faceToSurfaceResistance: no wire properties for the winding of " +
                                 node.name + ".");
    }
    // Surface film (enamel, serving, or the outer strands' enamel of an unserved litz), as the
    // air thickness with the same resistance (thin film, heat flows across it).
    double enamelAsAir = 0.0;
    auto [filmThickness, filmConductivity] = surfaceFilm(propsIt->second, node.name);
    if (filmThickness > 0) {
        enamelAsAir = filmThickness * kAir / filmConductivity;
    }

    if (node.crossSectionalShape == TurnCrossSectionalShape::ROUND) {
        // Cylinder of radius r (outer, over the enamel) facing a plane: parallel-flow air wedge,
        // local air thickness delta(x) = a - sqrt(r^2 - x^2), a = r + gap + enamel-as-air.
        //   G = k_air * L * share * I,  I = int_{-r}^{r} dx / delta = -pi + 4a/sqrt(a^2-r^2) * atan(sqrt((a+r)/(a-r)))
        double r = node.dimensions.width / 2.0;
        double a = r + gap + enamelAsAir;
        if (a - r <= kEnclosureGeometryTolerance * 1e-3) {
            // A bare round wire touching a wall along a line: the air wedge between them conducts without limit.
            std::string what = describeNodeForPeople(nodeIdx);
            what[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(what[0])));
            throw std::runtime_error(what + " is bare wire touching " + describeEnclosureSurface(face, true) +
                                     " with no coating or gap between them, so its temperature cannot be calculated. "
                                     "Use an enamelled or insulated wire, or leave a margin to the bobbin.");
        }
        // ABT #1816: the wedge is kept as a still-air path, re-evaluated at its air's temperature each iteration.
        GapAirPath wedge;
        wedge.shape = GapAirPath::Shape::ROUND_ON_PLANE;
        wedge.gap = gap;
        wedge.radius = r;
        wedge.length = q->length;
        wedge.share = share;
        wedge.filmThickness = filmThickness;
        wedge.filmConductivity = filmConductivity;
        ConductionResistance result;
        result.air.push_back(wedge);
        return result;
    }
    // Rectangular / foil conductor: flat air gap plus enamel. Zero for bare metal in contact;
    // the caller adds the wall it rests on in series.
    return ConductionResistance::flatAir(gap, area) + (filmThickness > 0 ? filmThickness / (filmConductivity * area) : 0.0);
}

std::string Temperature::describeNodeForPeople(size_t nodeIdx) const {
    const auto& node = _nodes.at(nodeIdx);
    const auto& coil = _magnetic.get_coil();
    const auto& windings = coil.get_functional_description();
    if (node.part == ThermalNodePartType::TURN && node.turnDescriptionIndex) {
        return describe_turn_for_people(coil, node.turnDescriptionIndex.value());
    }
    if (node.part == ThermalNodePartType::TURN && node.windingIndex && node.windingIndex.value() < windings.size()) {
        return "winding '" + windings[node.windingIndex.value()].get_name() + "'";
    }
    if (node.part == ThermalNodePartType::INSULATION_LAYER && node.insulationLayerIndex && coil.get_layers_description()) {
        const auto layers = coil.get_layers_description_insulation();
        if (node.insulationLayerIndex.value() < layers.size()) {
            const auto& layer = layers[node.insulationLayerIndex.value()];
            // An insulation layer inside a winding's section separates its layers; one in an insulation
            // section separates the windings on either side of it.
            if (!layer.get_partial_windings().empty()) {
                return "the insulation between the layers of winding '" + layer.get_partial_windings().front().get_winding() + "'";
            }
            if (coil.get_sections_description()) {
                const auto sections = coil.get_sections_description().value();   // bound: never range over a temporary
                for (size_t index = 0; index < sections.size(); ++index) {
                    if (sections[index].get_name() != layer.get_section()) continue;
                    std::optional<std::string> before, after;
                    for (size_t k = index; k-- > 0;) {
                        if (!sections[k].get_partial_windings().empty()) { before = sections[k].get_partial_windings().front().get_winding(); break; }
                    }
                    for (size_t k = index + 1; k < sections.size(); ++k) {
                        if (!sections[k].get_partial_windings().empty()) { after = sections[k].get_partial_windings().front().get_winding(); break; }
                    }
                    if (before && after) {
                        return "the insulation between windings '" + before.value() + "' and '" + after.value() + "'";
                    }
                    if (before || after) {
                        return "the insulation next to winding '" + (before ? before.value() : after.value()) + "'";
                    }
                }
            }
            return "an insulation layer of the coil";
        }
    }
    return "a part of the coil";
}

std::string Temperature::describeEnclosureSurface(ThermalNodeFace face, bool hasBobbin) {
    switch (face) {
        case ThermalNodeFace::RADIAL_INNER: return hasBobbin ? "the bobbin column it is wound on" : "the core column it is wound on";
        case ThermalNodeFace::RADIAL_OUTER: return "the outer side of the core window";
        case ThermalNodeFace::TANGENTIAL_LEFT: return hasBobbin ? "the top flange of the bobbin" : "the top of the core window";
        case ThermalNodeFace::TANGENTIAL_RIGHT: return hasBobbin ? "the bottom flange of the bobbin" : "the bottom of the core window";
        case ThermalNodeFace::NONE: break;
    }
    return "the edge of the winding window";
}

std::string Temperature::doesNotFitMessage(size_t nodeIdx, const std::string& surface, double overlap) const {
    // Said in the words of the coil the user sees (winding names, turn numbers), with what to do about it.
    std::string what = describeNodeForPeople(nodeIdx);
    what[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(what[0])));
    return what + " runs " + format_significant(overlap * 1e3, 2) + " mm into " + surface +
           ": the coil does not fit in its window, so its temperature cannot be calculated. Use fewer turns, a thinner "
           "wire or thinner insulation, wind it again, or choose a core with a larger winding window.";
}

void Temperature::reportNonFittingFace(size_t nodeIdx, const std::string& surface, double overlap) const {
    std::string message = doesNotFitMessage(nodeIdx, surface, overlap);
    if (settings.get_thermal_network_strict_geometry()) {
        // A coil that does not fit its window is a winding refusal, typed as such so callers can tell it from
        // any other failure without reading the message.
        throw CoilException(ErrorCode::COIL_WINDING_ERROR, message);
    }
    // Grouped by winding: the user reads "winding 'Primary'", not one line per turn and face.
    const auto& node = _nodes.at(nodeIdx);
    const auto& windings = _magnetic.get_coil().get_functional_description();
    std::string key = (node.windingIndex && node.windingIndex.value() < windings.size())
                          ? "winding '" + windings[node.windingIndex.value()].get_name() + "'"
                          : describeNodeForPeople(nodeIdx);
    auto& entry = _nonFittingFaces[key];
    entry.faces++;
    if (overlap > entry.worstOverlap) {
        entry.worstOverlap = overlap;
        entry.worstMessage = message;
    }
}

void Temperature::logNonFittingFaces() {
    // DEBUG: the geometry check of the results (ResultsAnalyzer, "turns outside the winding window") tells the user
    // which turns do not fit; this says what the thermal network did about them.
    for (const auto& [who, entry] : _nonFittingFaces) {
        OM_DEBUG_M("Temperature", "Thermal network of " + who + ": " + std::to_string(entry.faces) +
                   (entry.faces == 1 ? " face reaches" : " faces reach") +
                   " into the surface it bears on and gets no conduction path (thermalNetworkStrictGeometry is off). Worst: " +
                   entry.worstMessage);
    }
}

void Temperature::createWindingToEnclosureConnections() {
    auto items = collectWindingItems(_nodes);
    if (items.empty()) return;
    // ABT #1735: windings on outer legs have their own enclosure (below); the main-column logic
    // sees only the main winding.
    std::vector<WindingItem> lateralItems;
    if (_lateralPlacement) {
        std::vector<WindingItem> mainItems;
        for (const auto& item : items) {
            (isLateralWound(_nodes[item.nodeIdx]) ? lateralItems : mainItems).push_back(item);
        }
        items = mainItems;
    }

    const size_t npos = std::numeric_limits<size_t>::max();
    size_t bobbinColumnIdx = npos, bobbinTopIdx = npos, bobbinBottomIdx = npos, coreColumnIdx = npos;
    for (size_t i = 0; i < _nodes.size(); ++i) {
        switch (_nodes[i].part) {
            case ThermalNodePartType::BOBBIN_CENTRAL_COLUMN: bobbinColumnIdx = i; break;
            case ThermalNodePartType::BOBBIN_TOP_YOKE: bobbinTopIdx = i; break;
            case ThermalNodePartType::BOBBIN_BOTTOM_YOKE: bobbinBottomIdx = i; break;
            case ThermalNodePartType::CORE_CENTRAL_COLUMN: if (coreColumnIdx == npos) coreColumnIdx = i; break;
            default: break;
        }
    }
    const bool hasBobbin = bobbinColumnIdx != npos && bobbinTopIdx != npos && bobbinBottomIdx != npos;

    auto bobbinVariant = _magnetic.get_mutable_coil().get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description()) {
        throw std::runtime_error("Temperature::createWindingToEnclosureConnections: bobbin is not resolved or has no "
                                 "processed description; the surface the winding rests on is undefined.");
    }
    auto bobbinDescription = std::get<Bobbin>(bobbinVariant).get_processed_description().value();
    auto bobbinWindows = bobbinDescription.get_winding_windows();
    if (bobbinWindows.empty() || !bobbinWindows[0].get_width() || !bobbinWindows[0].get_height() ||
        (!bobbinWindows[0].get_coordinates() || bobbinWindows[0].get_coordinates()->size() < 2)) {
        throw std::runtime_error("Temperature::createWindingToEnclosureConnections: bobbin winding window has no "
                                 "width, height or coordinates.");
    }
    const auto& window = bobbinWindows[0];
    const double innerSurfaceX = window.get_coordinates().value()[0] - window.get_width().value() / 2.0;
    double topSurfaceY = window.get_coordinates().value()[1] + window.get_height().value() / 2.0;
    double bottomSurfaceY = window.get_coordinates().value()[1] - window.get_height().value() / 2.0;
    // The flanges close the former's whole length: on a multi-chamber former window 0 is only its first
    // chamber, and the turns of the others were measured against that chamber's ends (a two-chamber ETD 34
    // secondary "ran 9.9 mm into the bottom flange"). The dividers between chambers are not a path here.
    auto chamberBobbin = std::get<Bobbin>(bobbinVariant);
    if (chamberBobbin.get_number_chambers() > 1) {
        for (size_t windowIndex = 1; windowIndex < bobbinWindows.size(); ++windowIndex) {
            if (!chamberBobbin.are_windows_chambers_of_same_column(0, windowIndex)) continue;
            const auto& chamber = bobbinWindows[windowIndex];
            if (!chamber.get_coordinates() || !chamber.get_height()) {
                throw std::runtime_error("Temperature::createWindingToEnclosureConnections: chamber " + std::to_string(windowIndex) +
                                         " of the bobbin has no coordinates or height.");
            }
            topSurfaceY = std::max(topSurfaceY, chamber.get_coordinates().value()[1] + chamber.get_height().value() / 2.0);
            bottomSurfaceY = std::min(bottomSurfaceY, chamber.get_coordinates().value()[1] - chamber.get_height().value() / 2.0);
        }
    }

    size_t columnTarget;
    double columnPlastic;
    if (hasBobbin) {
        columnTarget = bobbinColumnIdx;
        columnPlastic = bobbinDescription.get_column_thickness() / 2.0;  // to the wall's mid-plane node
    } else {
        if (coreColumnIdx == npos) {
            throw std::runtime_error("Temperature::createWindingToEnclosureConnections: no bobbin nodes and no core "
                                     "central column node.");
        }
        columnTarget = coreColumnIdx;
        columnPlastic = bobbinDescription.get_column_thickness();  // whole wall, down to the ferrite
    }
    const double flangePlastic = bobbinDescription.get_wall_thickness() / 2.0;
    const double plasticK = (columnPlastic > 0 || (hasBobbin && flangePlastic > 0)) ? getBobbinThermalConductivity() : 0.0;

    auto connectedQuadrants = getConnectedQuadrants();

    auto connect = [&](const WindingItem& item, ThermalNodeFace face, size_t target, double gap, double share,
                       double plasticThickness) {
        if (share <= 0) return;
        if (connectedQuadrants.count({item.nodeIdx, face})) return;  // already has its conduction path
        if (gap < -kEnclosureGeometryTolerance) {
            reportNonFittingFace(item.nodeIdx, describeEnclosureSurface(face, hasBobbin), -gap);
            return;
        }
        gap = std::max(gap, 0.0);
        const auto* q = _nodes[item.nodeIdx].getQuadrant(face);
        ConductionResistance resistance = faceToSurfaceResistance(item.nodeIdx, face, gap, share);
        double footprint = share * q->surfaceArea;
        if (plasticThickness > 0) {
            resistance += ThermalResistance::calculateConductionResistance(plasticThickness, plasticK, footprint);
        }
        const double resistanceNow = resistance.at(gapAirThermalConductivity());
        if (!(resistanceNow > 0) || !std::isfinite(resistanceNow)) {
            throw std::runtime_error("Temperature::createWindingToEnclosureConnections: non-positive or non-finite "
                                     "resistance from " + _nodes[item.nodeIdx].name + " to " + _nodes[target].name +
                                     " (bare conductor pressed on bare ferrite?).");
        }
        ThermalResistanceElement r;
        r.nodeFromId = item.nodeIdx;
        r.quadrantFrom = face;
        r.nodeToId = target;
        r.quadrantTo = ThermalNodeFace::NONE;  // the enclosure's own envelope exposure is unchanged
        r.type = HeatTransferType::CONDUCTION;
        r.area = footprint;
        r.length = gap;
        r.setResistance(resistance, gapAirThermalConductivity());
        _resistances.push_back(r);
    };

    auto innerShares = unshadowedShares(items, false, true);
    for (size_t k = 0; k < items.size(); ++k) {
        connect(items[k], ThermalNodeFace::RADIAL_INNER, columnTarget, items[k].x0 - innerSurfaceX, innerShares[k],
                columnPlastic);
    }
    // Flanges are full plates around the column, so a turn's whole top/bottom face bears on one.
    // Without a bobbin the yokes cover only the in-window share: that is done, together with the
    // lateral column, in createWindingToCoreAcrossWindowConnections.
    if (hasBobbin) {
        auto topShares = unshadowedShares(items, true, false);
        auto bottomShares = unshadowedShares(items, true, true);
        for (size_t k = 0; k < items.size(); ++k) {
            connect(items[k], ThermalNodeFace::TANGENTIAL_LEFT, bobbinTopIdx, topSurfaceY - items[k].y1, topShares[k],
                    flangePlastic);
            connect(items[k], ThermalNodeFace::TANGENTIAL_RIGHT, bobbinBottomIdx, items[k].y0 - bottomSurfaceY,
                    bottomShares[k], flangePlastic);
        }
    }

    // ABT #1735: a winding on an outer leg rests on that leg's own bobbin column: its leg-facing
    // face conducts across the gap and the whole column wall to the leg. Worked in the leg's
    // outward frame u = |x| (leg-facing = +u), so both legs share one sweep.
    if (_lateralPlacement && !lateralItems.empty()) {
        for (const auto& [legIndex, window] : _lateralPlacement->bobbinWindowOfWoundLeg) {
            auto wrap = lateralWrapGeometry(legIndex);
            const double side = wrap.axisX > 0 ? 1.0 : -1.0;
            const ThermalNodeFace legFace = side > 0 ? ThermalNodeFace::RADIAL_OUTER : ThermalNodeFace::RADIAL_INNER;
            const double restingU = std::abs(wrap.legFaceX) - wrap.wallThickness;
            const double legPlasticK = wrap.wallThickness > 0 ? getBobbinThermalConductivity() : 0.0;
            const size_t legIdx = legNodeIndex(legIndex);
            std::vector<WindingItem> legItems, uItems;
            for (const auto& item : lateralItems) {
                if (_nodes[item.nodeIdx].woundColumnIndex.value() != legIndex) continue;
                legItems.push_back(item);
                WindingItem u = item;
                if (side < 0) { u.x0 = -item.x1; u.x1 = -item.x0; }
                uItems.push_back(u);
            }
            auto shares = unshadowedShares(uItems, false, false);
            for (size_t k = 0; k < legItems.size(); ++k) {
                if (shares[k] <= 0) continue;
                if (connectedQuadrants.count({legItems[k].nodeIdx, legFace})) continue;
                double gap = restingU - uItems[k].x1;
                if (gap < -kEnclosureGeometryTolerance) {
                    throw CoilException(ErrorCode::COIL_WINDING_ERROR, doesNotFitMessage(legItems[k].nodeIdx, "the bobbin column of the outer leg it is wound on", -gap));
                }
                gap = std::max(gap, 0.0);
                const auto* q = _nodes[legItems[k].nodeIdx].getQuadrant(legFace);
                double footprint = shares[k] * q->surfaceArea;
                ConductionResistance resistance = faceToSurfaceResistance(legItems[k].nodeIdx, legFace, gap, shares[k]);
                if (wrap.wallThickness > 0) {
                    resistance += ThermalResistance::calculateConductionResistance(wrap.wallThickness, legPlasticK, footprint);
                }
                const double resistanceNow = resistance.at(gapAirThermalConductivity());
                if (!(resistanceNow > 0) || !std::isfinite(resistanceNow)) {
                    throw std::runtime_error("Temperature::createWindingToEnclosureConnections: non-positive or non-finite "
                                             "resistance from " + _nodes[legItems[k].nodeIdx].name + " to its leg.");
                }
                ThermalResistanceElement r;
                r.nodeFromId = legItems[k].nodeIdx;
                r.quadrantFrom = legFace;
                r.nodeToId = legIdx;
                r.quadrantTo = ThermalNodeFace::NONE;
                r.type = HeatTransferType::CONDUCTION;
                r.area = footprint;
                r.length = gap;
                r.setResistance(resistance, gapAirThermalConductivity());
                _resistances.push_back(r);
            }
        }
    }
}

void Temperature::createWindingToCoreAcrossWindowConnections(size_t ambientIdx) {
    auto items = collectWindingItems(_nodes);
    if (items.empty()) return;
    if (_lateralPlacement) {
        // ABT #1735: the radial across-window faces and the outer legs' windings are handled by
        // createLateralAcrossWindowConnections; here only the main winding's top/bottom faces.
        std::vector<WindingItem> mainItems;
        for (const auto& item : items) {
            if (!isLateralWound(_nodes[item.nodeIdx])) mainItems.push_back(item);
        }
        items = mainItems;
        if (items.empty()) return;
    }
    std::map<size_t, size_t> itemOfNode;
    for (size_t k = 0; k < items.size(); ++k) itemOfNode[items[k].nodeIdx] = k;

    const size_t npos = std::numeric_limits<size_t>::max();
    size_t lateralIdx = npos, topYokeIdx = npos, bottomYokeIdx = npos;
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_LATERAL_COLUMN && lateralIdx == npos) lateralIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE && topYokeIdx == npos) topYokeIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE && bottomYokeIdx == npos) bottomYokeIdx = i;
    }
    const bool hasBobbin = hasBobbinNodes();

    auto core = _magnetic.get_core();
    auto windows = core.get_winding_windows();
    if (windows.empty() || !windows[0].get_width() || !windows[0].get_height()) {
        throw std::runtime_error("Temperature::createWindingToCoreAcrossWindowConnections: core winding window has no "
                                 "width or height.");
    }
    // The window's far edge is measured from the wound column's face, not from the window's stored
    // x coordinate: stored MAS descriptions carry that coordinate as the window's inner edge (older
    // processing) or its centre (ABT #107), and reading one as the other moves the edge by half a window.
    auto woundColumn = core.find_closest_column_by_coordinates({0, 0, 0});
    const double outerSurfaceX = woundColumn.get_width() / 2.0 + windows[0].get_width().value();
    const double topSurfaceY = windows[0].get_height().value() / 2.0;
    const double bottomSurfaceY = -windows[0].get_height().value() / 2.0;
    auto outerShares = unshadowedShares(items, false, false);
    std::vector<double> topShares, bottomShares;
    if (!hasBobbin) {
        topShares = unshadowedShares(items, true, false);
        bottomShares = unshadowedShares(items, true, true);
    }

    const size_t existing = _resistances.size();
    std::vector<size_t> enclosedConvections;   // ascending: removed from the back once the loop is done
    for (size_t k = 0; k < existing; ++k) {
        const ThermalResistanceElement convection = _resistances[k];  // copy: push_back reallocates
        if (convection.nodeToId != ambientIdx || convection.area <= 0) continue;
        if (convection.type != HeatTransferType::NATURAL_CONVECTION &&
            convection.type != HeatTransferType::FORCED_CONVECTION) continue;
        auto itemIt = itemOfNode.find(convection.nodeFromId);
        if (itemIt == itemOfNode.end()) continue;
        const auto& item = items[itemIt->second];

        size_t target = npos;
        double gap = 0, sweepShare = 0;
        if (convection.quadrantFrom == ThermalNodeFace::RADIAL_OUTER && lateralIdx != npos && !_lateralPlacement) {
            target = lateralIdx; gap = outerSurfaceX - item.x1; sweepShare = outerShares[itemIt->second];
        } else if (!hasBobbin && convection.quadrantFrom == ThermalNodeFace::TANGENTIAL_LEFT && topYokeIdx != npos) {
            target = topYokeIdx; gap = topSurfaceY - item.y1; sweepShare = topShares[itemIt->second];
        } else if (!hasBobbin && convection.quadrantFrom == ThermalNodeFace::TANGENTIAL_RIGHT && bottomYokeIdx != npos) {
            target = bottomYokeIdx; gap = item.y0 - bottomSurfaceY; sweepShare = bottomShares[itemIt->second];
        }
        if (target == npos || sweepShare <= 0) continue;
        if (gap < -kEnclosureGeometryTolerance) {
            reportNonFittingFace(item.nodeIdx, describeEnclosureSurface(convection.quadrantFrom, hasBobbin), -gap);
            continue;
        }
        gap = std::max(gap, 0.0);
        const auto* q = _nodes[item.nodeIdx].getQuadrant(convection.quadrantFrom);
        double exposedShare = std::min(1.0, convection.area / q->surfaceArea);
        double share = inWindowFraction(_nodes[item.nodeIdx]) * std::min(sweepShare, exposedShare);
        if (share <= 0) continue;

        ThermalResistanceElement r;
        r.nodeFromId = item.nodeIdx;
        r.quadrantFrom = convection.quadrantFrom;
        r.nodeToId = target;
        r.quadrantTo = ThermalNodeFace::NONE;
        r.type = HeatTransferType::CONDUCTION;
        r.area = share * q->surfaceArea;
        r.length = gap;
        r.setResistance(faceToSurfaceResistance(item.nodeIdx, convection.quadrantFrom, gap, share), gapAirThermalConductivity());
        if (!(r.resistance > 0) || !std::isfinite(r.resistance)) {
            throw std::runtime_error("Temperature::createWindingToCoreAcrossWindowConnections: non-positive or "
                                     "non-finite resistance from " + _nodes[item.nodeIdx].name + ".");
        }
        _resistances.push_back(r);

        // The conducting share no longer convects; resistance scales with the remaining area. A face the core
        // encloses entirely (a pot-like core's footprint covers the whole wrap, ABT #1816) conducts all of it across
        // the window and keeps no convection to the room.
        double remainingArea = convection.area - r.area;
        if (remainingArea < -1e-12 * convection.area) {
            throw std::runtime_error("Temperature::createWindingToCoreAcrossWindowConnections: the conducting share of " +
                                     _nodes[item.nodeIdx].name + " exceeds its convecting area.");
        }
        if (remainingArea <= 1e-12 * convection.area) {
            enclosedConvections.push_back(k);
            continue;
        }
        _resistances[k].resistance *= convection.area / remainingArea;
        _resistances[k].area = remainingArea;
    }
    for (auto it = enclosedConvections.rbegin(); it != enclosedConvections.rend(); ++it) {
        _resistances.erase(_resistances.begin() + static_cast<std::ptrdiff_t>(*it));
    }
}

void Temperature::createLateralAcrossWindowConnections(size_t ambientIdx) {
    // ABT #1735 (Alf 2026-10-11, option A). With a winding on an outer leg, each window holds the
    // main winding's crossing (inner side, drawn once at +x and standing for both crossings) and,
    // if that window's leg is wound, the leg's winding (outer side). Worked per window in the
    // outward frame u = |x|: main faces look at +u, a leg winding's across-window face at -u.
    // For every vertical strip the two front faces are found; then
    //   - main front and leg-winding front face each other: they conduct across the air gap split
    //     at its mid-plane, each face's own film/wedge in series (for equal faces the mid-plane is
    //     an isotherm, so the split is exact there);
    //   - a main front with nothing in front: to the leg (across the gap, plus the leg's bobbin
    //     wall when the leg is wound), as before the split;
    //   - a leg-winding front with nothing in front: to the main column's bobbin wall.
    // Shares: a main face gives phi/2 per crossing (phi = the main wrap's in-window fraction), a
    // leg winding's face its own in-window fraction (one crossing). Top/bottom faces of a leg
    // winding bear on its flanges: their in-window share conducts to the yoke through gap and
    // flange; the rest of the wrap faces the room and keeps convecting.
    auto all = collectWindingItems(_nodes);
    if (all.empty()) return;
    const size_t npos = std::numeric_limits<size_t>::max();

    // Exposed faces: the convection resistor of each (node, face).
    std::map<std::pair<size_t, ThermalNodeFace>, size_t> convectionOf;
    for (size_t k = 0; k < _resistances.size(); ++k) {
        const auto& c = _resistances[k];
        if (c.nodeToId != ambientIdx || c.area <= 0) continue;
        if (c.type != HeatTransferType::NATURAL_CONVECTION && c.type != HeatTransferType::FORCED_CONVECTION) continue;
        if (c.nodeFromId >= _nodes.size()) continue;
        auto part = _nodes[c.nodeFromId].part;
        if (part != ThermalNodePartType::TURN && part != ThermalNodePartType::INSULATION_LAYER) continue;
        if (convectionOf.count({c.nodeFromId, c.quadrantFrom})) {
            throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: two convection resistors on " +
                                     _nodes[c.nodeFromId].name + ".");
        }
        convectionOf[{c.nodeFromId, c.quadrantFrom}] = k;
    }
    auto exposedShare = [&](size_t nodeIdx, ThermalNodeFace face) {
        auto it = convectionOf.find({nodeIdx, face});
        if (it == convectionOf.end()) return 0.0;
        const auto* q = _nodes[nodeIdx].getQuadrant(face);
        return std::min(1.0, _resistances[it->second].area / q->surfaceArea);
    };

    auto core = _magnetic.get_core();
    auto windows = core.get_winding_windows();
    if (windows.empty() || !windows[0].get_width() || !windows[0].get_height()) {
        throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: core winding window has no width or height.");
    }
    auto mainColumn = core.get_processed_description()->get_columns()[_lateralPlacement->mainColumnIndex];
    // Same far edge as the unsplit network: the wound column's face plus the window width.
    const double unwoundLegSurfaceU = mainColumn.get_width() / 2.0 + windows[0].get_width().value();
    auto bobbinVariant = _magnetic.get_mutable_coil().get_bobbin();
    auto bobbinDescription = std::get<Bobbin>(bobbinVariant).get_processed_description().value();
    if (!bobbinDescription.get_column_width()) {
        throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: bobbin has no column width.");
    }
    const double mainColumnSurfaceU = bobbinDescription.get_column_width().value();
    const double mainColumnThickness = bobbinDescription.get_column_thickness();
    const double flangeThickness = bobbinDescription.get_wall_thickness();
    const double plasticK = (mainColumnThickness > 0 || flangeThickness > 0) ? getBobbinThermalConductivity() : 0.0;
    size_t bobbinColumnIdx = npos, coreColumnIdx = npos, topYokeIdx = npos, bottomYokeIdx = npos;
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::BOBBIN_CENTRAL_COLUMN) bobbinColumnIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_CENTRAL_COLUMN && coreColumnIdx == npos) coreColumnIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE && topYokeIdx == npos) topYokeIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE && bottomYokeIdx == npos) bottomYokeIdx = i;
    }
    if (coreColumnIdx == npos || topYokeIdx == npos || bottomYokeIdx == npos) {
        throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: missing core column or yoke node.");
    }
    const bool hasBobbin = hasBobbinNodes();
    const size_t mainColumnTarget = hasBobbin ? bobbinColumnIdx : coreColumnIdx;
    const double mainColumnPlastic = hasBobbin ? mainColumnThickness / 2.0 : mainColumnThickness;
    if (mainColumnTarget == npos) {
        throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: no bobbin column node.");
    }

    // One conduction to be made: from a face, either to another face (pair) or to a solid node.
    struct Link {
        size_t from; ThermalNodeFace fromFace; double fromFraction;   // strip height / face height
        size_t to; ThermalNodeFace toFace; double toFraction;         // pair only
        bool pair; double gap; double plastic; int side;
    };
    std::vector<Link> links;
    // Strip coverage per (node, face, side), to clip by the face's exposed share.
    std::map<std::tuple<size_t, ThermalNodeFace, int>, double> covered;
    const double phiMain = inWindowFraction();

    for (int side : {1, -1}) {
        const size_t legIndex = side > 0 ? _lateralPlacement->plusLegIndex : _lateralPlacement->minusLegIndex;
        const bool legWound = isLegWound(legIndex);
        const size_t legIdx = legNodeIndex(legIndex);
        double legSurfaceU = unwoundLegSurfaceU, legPlastic = 0.0;
        if (legWound) {
            auto wrap = lateralWrapGeometry(legIndex);
            legSurfaceU = std::abs(wrap.legFaceX) - wrap.wallThickness;
            legPlastic = wrap.wallThickness;
        }
        const ThermalNodeFace acrossFace = side > 0 ? ThermalNodeFace::RADIAL_INNER : ThermalNodeFace::RADIAL_OUTER;
        // Items of this window in the u frame.
        std::vector<WindingItem> mainU, legU;
        for (const auto& item : all) {
            const auto& node = _nodes[item.nodeIdx];
            if (!isLateralWound(node)) {
                mainU.push_back(item);
            } else if (node.woundColumnIndex.value() == legIndex) {
                WindingItem u = item;
                if (side < 0) { u.x0 = -item.x1; u.x1 = -item.x0; }
                legU.push_back(u);
            }
        }
        std::vector<double> ys;
        for (const auto* group : {&mainU, &legU}) {
            for (const auto& it : *group) { ys.push_back(it.y0); ys.push_back(it.y1); }
        }
        std::sort(ys.begin(), ys.end());
        for (size_t b = 0; b + 1 < ys.size(); ++b) {
            double ya = ys[b], yb = ys[b + 1];
            if (yb - ya <= kEnclosureGeometryTolerance) continue;
            double ym = (ya + yb) / 2.0;
            const WindingItem* mainFront = nullptr;
            const WindingItem* legFront = nullptr;
            for (const auto& it : mainU) {
                if (it.y0 < ym && ym < it.y1 && (!mainFront || it.x1 > mainFront->x1)) mainFront = &it;
            }
            for (const auto& it : legU) {
                if (it.y0 < ym && ym < it.y1 && (!legFront || it.x0 < legFront->x0)) legFront = &it;
            }
            const double dy = yb - ya;
            bool mainExposed = mainFront && exposedShare(mainFront->nodeIdx, ThermalNodeFace::RADIAL_OUTER) > 0;
            bool legExposed = legFront && exposedShare(legFront->nodeIdx, acrossFace) > 0;
            if (mainFront && legFront) {
                if (!mainExposed || !legExposed) continue;  // a covered face already has its conduction path
                double mainH = mainFront->y1 - mainFront->y0, legH = legFront->y1 - legFront->y0;
                links.push_back({legFront->nodeIdx, acrossFace, dy / legH, mainFront->nodeIdx, ThermalNodeFace::RADIAL_OUTER,
                                 dy / mainH, true, legFront->x0 - mainFront->x1, 0.0, side});
                covered[{legFront->nodeIdx, acrossFace, side}] += dy / legH;
                covered[{mainFront->nodeIdx, ThermalNodeFace::RADIAL_OUTER, side}] += dy / mainH;
            } else if (mainFront && mainExposed) {
                double mainH = mainFront->y1 - mainFront->y0;
                links.push_back({mainFront->nodeIdx, ThermalNodeFace::RADIAL_OUTER, dy / mainH, legIdx, ThermalNodeFace::NONE,
                                 0.0, false, legSurfaceU - mainFront->x1, legPlastic, side});
                covered[{mainFront->nodeIdx, ThermalNodeFace::RADIAL_OUTER, side}] += dy / mainH;
            } else if (legFront && legExposed) {
                double legH = legFront->y1 - legFront->y0;
                links.push_back({legFront->nodeIdx, acrossFace, dy / legH, mainColumnTarget, ThermalNodeFace::NONE,
                                 0.0, false, legFront->x0 - mainColumnSurfaceU, mainColumnPlastic, side});
                covered[{legFront->nodeIdx, acrossFace, side}] += dy / legH;
            }
        }
    }

    // Lateral windings' top/bottom faces: in-window share to the yokes through gap + flange.
    struct FlangeLink { size_t from; ThermalNodeFace face; double share; size_t to; double gap; double plastic; };
    std::vector<FlangeLink> flangeLinks;
    for (const auto& [legIndex, windowIndex] : _lateralPlacement->bobbinWindowOfWoundLeg) {
        std::vector<WindingItem> legItems;
        for (const auto& item : all) {
            const auto& node = _nodes[item.nodeIdx];
            if (isLateralWound(node) && node.woundColumnIndex.value() == legIndex) legItems.push_back(item);
        }
        if (legItems.empty()) continue;
        double topSurfaceY, bottomSurfaceY, plastic;
        if (flangeThickness > 0) {
            auto bobbinWindow = bobbinDescription.get_winding_windows()[windowIndex];
            topSurfaceY = bobbinWindow.get_coordinates().value()[1] + bobbinWindow.get_height().value() / 2.0;
            bottomSurfaceY = bobbinWindow.get_coordinates().value()[1] - bobbinWindow.get_height().value() / 2.0;
            plastic = flangeThickness;
        } else {
            topSurfaceY = windows[0].get_height().value() / 2.0;
            bottomSurfaceY = -windows[0].get_height().value() / 2.0;
            plastic = 0.0;
        }
        auto topShares = unshadowedShares(legItems, true, false);
        auto bottomShares = unshadowedShares(legItems, true, true);
        for (size_t k = 0; k < legItems.size(); ++k) {
            double phi = inWindowFraction(_nodes[legItems[k].nodeIdx]);
            double exposedTop = exposedShare(legItems[k].nodeIdx, ThermalNodeFace::TANGENTIAL_LEFT);
            double exposedBottom = exposedShare(legItems[k].nodeIdx, ThermalNodeFace::TANGENTIAL_RIGHT);
            if (exposedTop > 0 && topShares[k] > 0) {
                flangeLinks.push_back({legItems[k].nodeIdx, ThermalNodeFace::TANGENTIAL_LEFT, phi * std::min(topShares[k], exposedTop),
                                       topYokeIdx, topSurfaceY - legItems[k].y1, plastic});
            }
            if (exposedBottom > 0 && bottomShares[k] > 0) {
                flangeLinks.push_back({legItems[k].nodeIdx, ThermalNodeFace::TANGENTIAL_RIGHT, phi * std::min(bottomShares[k], exposedBottom),
                                       bottomYokeIdx, legItems[k].y0 - bottomSurfaceY, plastic});
            }
        }
    }

    // Shares: phi per crossing, clipped so a face never conducts more than it exposes.
    auto shareOf = [&](size_t nodeIdx, ThermalNodeFace face, double fraction, int side) {
        double phi = isLateralWound(_nodes[nodeIdx]) ? inWindowFraction(_nodes[nodeIdx]) : phiMain / 2.0;
        double cover = covered.at({nodeIdx, face, side});
        double exposed = exposedShare(nodeIdx, face);
        double scale = cover > exposed ? exposed / cover : 1.0;
        return phi * fraction * scale;
    };
    std::map<std::pair<size_t, ThermalNodeFace>, double> conductingArea;
    auto checkGap = [&](double gap, size_t nodeIdx) {
        if (gap < -kEnclosureGeometryTolerance) {
            throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: " + _nodes[nodeIdx].name +
                                     " overlaps what it faces across the window by " + std::to_string(-gap * 1e3) + " mm.");
        }
        return std::max(gap, 0.0);
    };
    auto push = [&](size_t from, ThermalNodeFace fromFace, size_t to, ThermalNodeFace toFace, double area, double gap,
                    const ConductionResistance& resistance) {
        const double resistanceNow = resistance.at(gapAirThermalConductivity());
        if (!(resistanceNow > 0) || !std::isfinite(resistanceNow)) {
            throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: non-positive or non-finite "
                                     "resistance from " + _nodes[from].name + " to " + _nodes[to].name + ".");
        }
        ThermalResistanceElement r;
        r.nodeFromId = from;
        r.quadrantFrom = fromFace;
        r.nodeToId = to;
        r.quadrantTo = toFace;
        r.type = HeatTransferType::CONDUCTION;
        r.area = area;
        r.length = gap;
        r.setResistance(resistance, gapAirThermalConductivity());
        _resistances.push_back(r);
    };
    for (const auto& link : links) {
        double gap = checkGap(link.gap, link.from);
        double fromShare = shareOf(link.from, link.fromFace, link.fromFraction, link.side);
        if (fromShare <= 0) continue;
        double fromArea = fromShare * _nodes[link.from].getQuadrant(link.fromFace)->surfaceArea;
        if (link.pair) {
            double toShare = shareOf(link.to, link.toFace, link.toFraction, link.side);
            if (toShare <= 0) continue;
            double toArea = toShare * _nodes[link.to].getQuadrant(link.toFace)->surfaceArea;
            ConductionResistance resistance = faceToSurfaceResistance(link.from, link.fromFace, gap / 2.0, fromShare) +
                                faceToSurfaceResistance(link.to, link.toFace, gap / 2.0, toShare);
            push(link.from, link.fromFace, link.to, link.toFace, std::min(fromArea, toArea), gap, resistance);
            conductingArea[{link.from, link.fromFace}] += fromArea;
            conductingArea[{link.to, link.toFace}] += toArea;
        } else {
            ConductionResistance resistance = faceToSurfaceResistance(link.from, link.fromFace, gap, fromShare);
            if (link.plastic > 0) {
                resistance += ThermalResistance::calculateConductionResistance(link.plastic, plasticK, fromArea);
            }
            push(link.from, link.fromFace, link.to, ThermalNodeFace::NONE, fromArea, gap, resistance);
            conductingArea[{link.from, link.fromFace}] += fromArea;
        }
    }
    for (const auto& link : flangeLinks) {
        if (link.share <= 0) continue;
        double gap = checkGap(link.gap, link.from);
        double area = link.share * _nodes[link.from].getQuadrant(link.face)->surfaceArea;
        ConductionResistance resistance = faceToSurfaceResistance(link.from, link.face, gap, link.share);
        if (link.plastic > 0) {
            resistance += ThermalResistance::calculateConductionResistance(link.plastic, plasticK, area);
        }
        push(link.from, link.face, link.to, ThermalNodeFace::NONE, area, gap, resistance);
        conductingArea[{link.from, link.face}] += area;
    }

    // The conducting share no longer convects; resistance scales with the remaining area.
    for (const auto& [key, area] : conductingArea) {
        size_t k = convectionOf.at(key);
        double remainingArea = _resistances[k].area - area;
        if (remainingArea <= 0) {
            throw std::runtime_error("Temperature::createLateralAcrossWindowConnections: no convecting area left on " +
                                     _nodes[key.first].name + ".");
        }
        _resistances[k].resistance *= _resistances[k].area / remainingArea;
        _resistances[k].area = remainingArea;
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The ring's coil side (spec D5.3, D5.5, D5.6): here, not in TemperatureRing.cpp, because it needs this file's
// winding-item helpers. Called only when resolveRing() has set _ringTopology.
// ---------------------------------------------------------------------------------------------------------------

namespace {
// A winding item seen from its own leg: x0/x1 measured outward from the leg's axis (sign x (x - axisX)).
std::vector<WindingItem> itemsOfLeg(const std::vector<WindingItem>& items, const std::vector<ThermalNetworkNode>& nodes,
                                    const RingLeg& leg, bool inLegFrame) {
    std::vector<WindingItem> legItems;
    for (const auto& it : items) {
        const auto& node = nodes[it.nodeIdx];
        if (!node.woundColumnIndex || node.woundColumnIndex.value() != leg.columnIndex) continue;
        if (!inLegFrame) {
            legItems.push_back(it);
            continue;
        }
        const double s0 = leg.sign > 0 ? it.x0 - leg.axisX : leg.axisX - it.x1;
        const double s1 = leg.sign > 0 ? it.x1 - leg.axisX : leg.axisX - it.x0;
        legItems.push_back({it.nodeIdx, s0, s1, it.y0, it.y1});
    }
    return legItems;
}
}  // namespace

void Temperature::createRingCoilToLegConnections() {
    // D5.3 (decision 4): each coil conducts to its own leg through the air under the items nearest the leg and the
    // former's wall, which is the whole tube-to-leg path: the windings are varnished, so no air between former and leg.
    const auto& ring = *_ringTopology;
    const auto items = collectWindingItems(_nodes);
    for (const auto& leg : ring.legs) {
        if (!leg.former) continue;
        const auto& former = leg.former.value();
        const auto legItems = itemsOfLeg(items, _nodes, leg, true);
        const auto shares = unshadowedShares(legItems, false, true);
        const ThermalNodeFace legFace = leg.sign > 0 ? ThermalNodeFace::RADIAL_INNER : ThermalNodeFace::RADIAL_OUTER;
        const size_t legIdx = legNodeIndex(leg.columnIndex);
        for (size_t k = 0; k < legItems.size(); ++k) {
            if (!(shares[k] > 0)) continue;
            const size_t nodeIdx = legItems[k].nodeIdx;
            const double gap = legItems[k].x0 - former.halfWidth;
            if (gap < -kEnclosureGeometryTolerance) {
                throw CoilException(ErrorCode::COIL_WINDING_ERROR,
                                    doesNotFitMessage(nodeIdx, "the former on leg " + std::to_string(leg.columnIndex), -gap));
            }
            const double area = shares[k] * _nodes[nodeIdx].getQuadrant(legFace)->surfaceArea;
            double resistance = faceToSurfaceResistance(nodeIdx, legFace, std::max(gap, 0.0), shares[k]);
            if (former.wallThickness > 0) {
                resistance += ThermalResistance::calculateConductionResistance(former.wallThickness, ring.plasticConductivity, area);
            }
            ThermalResistanceElement r;
            r.nodeFromId = nodeIdx;
            r.quadrantFrom = legFace;
            r.nodeToId = legIdx;
            r.quadrantTo = ThermalNodeFace::NONE;
            r.type = HeatTransferType::CONDUCTION;
            r.area = area;
            r.length = std::max(gap, 0.0);
            r.resistance = resistance;
            _resistances.push_back(r);
        }
    }
}

void Temperature::createRingWindowConnections(size_t ambientIdx) {
    // D5.5 and D5.6: what a coil's window-facing faces and its ends meet. Nothing in the window convects: a face
    // exchanges heat with what stands across it by conduction through still air, and radiates to it; the window's
    // open ends see the room.
    const auto& ring = *_ringTopology;
    const double kp = ring.plasticConductivity;
    const double t0 = _config.ambientTemperature + kConvection_InitialDeltaT;

    std::map<std::pair<size_t, ThermalNodeFace>, size_t> convectionOf;
    std::map<std::pair<size_t, ThermalNodeFace>, double> faceEmissivity;   // from path 1's room radiation resistor
    for (size_t k = 0; k < _resistances.size(); ++k) {
        const auto& c = _resistances[k];
        if (c.nodeToId != ambientIdx || c.nodeFromId >= _nodes.size()) continue;
        const auto part = _nodes[c.nodeFromId].part;
        if (part != ThermalNodePartType::TURN && part != ThermalNodePartType::INSULATION_LAYER) continue;
        if (c.type == HeatTransferType::RADIATION) {
            faceEmissivity[{c.nodeFromId, c.quadrantFrom}] = c.emissivity;
            continue;
        }
        if ((c.type != HeatTransferType::NATURAL_CONVECTION && c.type != HeatTransferType::FORCED_CONVECTION) || c.area <= 0) continue;
        if (convectionOf.count({c.nodeFromId, c.quadrantFrom})) {
            throw std::runtime_error("Temperature::createRingWindowConnections: two convection resistors on " +
                                     _nodes[c.nodeFromId].name + ".");
        }
        convectionOf[{c.nodeFromId, c.quadrantFrom}] = k;
    }
    auto exposedShare = [&](size_t nodeIdx, ThermalNodeFace face) {
        auto it = convectionOf.find({nodeIdx, face});
        if (it == convectionOf.end()) return 0.0;
        return std::min(1.0, _resistances[it->second].area / _nodes[nodeIdx].getQuadrant(face)->surfaceArea);
    };
    auto emissivityOf = [&](size_t nodeIdx, ThermalNodeFace face) {
        auto it = faceEmissivity.find({nodeIdx, face});
        return it == faceEmissivity.end() ? _config.surfaceEmissivity : it->second;
    };
    auto checkGap = [&](double gap, size_t nodeIdx, const std::string& surface) {
        if (gap < -kEnclosureGeometryTolerance) {
            throw CoilException(ErrorCode::COIL_WINDING_ERROR, doesNotFitMessage(nodeIdx, surface, -gap));
        }
        return std::max(gap, 0.0);
    };
    std::map<std::pair<size_t, ThermalNodeFace>, double> conductingArea;
    auto push = [&](size_t from, ThermalNodeFace fromFace, size_t to, HeatTransferType type, double area, double gap,
                    double resistance, double emissivity, ThermalNodeFace toFace = ThermalNodeFace::NONE) {
        if (!(resistance > 0) || !std::isfinite(resistance)) {
            throw std::runtime_error("Temperature::createRingWindowConnections: non-positive or non-finite resistance from " +
                                     _nodes[from].name + " to " + _nodes[to].name + ".");
        }
        ThermalResistanceElement r;
        r.nodeFromId = from;
        r.quadrantFrom = fromFace;
        r.nodeToId = to;
        r.quadrantTo = toFace;
        r.type = type;
        r.area = area;
        r.length = gap;
        r.resistance = resistance;
        r.emissivity = emissivity;
        _resistances.push_back(r);
    };
    auto pushRadiation = [&](size_t from, ThermalNodeFace fromFace, size_t to, double area, double emissivity,
                             ThermalNodeFace toFace = ThermalNodeFace::NONE) {
        if (!_config.includeRadiation || !(area > 0)) return;
        const double h = ThermalResistance::calculateRadiationCoefficient(t0, _config.ambientTemperature, emissivity);
        push(from, fromFace, to, HeatTransferType::RADIATION, area, 0.0, 1.0 / (h * area), emissivity, toFace);
    };
    // Two grey surfaces with view factor F between them.
    auto exchangeEmissivity = [](double e1, double f, double e2) { return 1.0 / ((1.0 - e1) / e1 + 1.0 / f + (1.0 - e2) / e2); };

    // --- D5.5: across the window, in runs of strips with the same fronts and the same far surface ---
    const auto items = collectWindingItems(_nodes);
    const auto nearItems = itemsOfLeg(items, _nodes, ring.legs[0], false);
    const auto farItems = itemsOfLeg(items, _nodes, ring.legs[1], false);
    std::vector<double> ys;
    for (const auto* group : {&nearItems, &farItems}) {
        for (const auto& it : *group) { ys.push_back(it.y0); ys.push_back(it.y1); }
    }
    std::sort(ys.begin(), ys.end());
    // The surface a lone front faces: the other leg's former within its span, else that leg's window face.
    auto surfaceAcross = [&](size_t rank, double y, bool& throughWall) {
        const RingLeg& other = ring.legs[1 - rank];
        throughWall = false;
        if (other.former) {
            const auto& former = other.former.value();
            if (y > former.bottomY - former.flangeThickness && y < former.topY + former.flangeThickness) {
                throughWall = true;
                return other.axisX + other.sign * former.halfWidth;
            }
        }
        return rank == 0 ? ring.farFaceX : ring.nearFaceX;
    };
    struct Run {
        const WindingItem* front;      // a lone exposed front, or the near front of a pair
        const WindingItem* farFront;   // the far front of a pair (both exposed); nullptr for a lone front
        size_t rank;                   // 0: the near (lower-x) coil's front, facing leg 1; 1: the far coil's, facing leg 0
        double surface;                // a lone front's: what it faces across the window
        bool throughWall;
        double height;                 // the summed height of its strips
        double y0, y1;                 // where it starts and ends
    };
    std::vector<Run> runs;
    bool isRunOpen = false;   // the previous strip extended the last run
    for (size_t b = 0; b + 1 < ys.size(); ++b) {
        const double ya = ys[b], yb = ys[b + 1];
        if (yb - ya <= kEnclosureGeometryTolerance) continue;   // a repeated edge, not a strip
        const bool continues = isRunOpen;
        isRunOpen = false;
        const double ym = (ya + yb) / 2.0;
        const WindingItem* nearFront = nullptr;
        const WindingItem* farFront = nullptr;
        for (const auto& it : nearItems) {
            if (it.y0 < ym && ym < it.y1 && (!nearFront || it.x1 > nearFront->x1)) nearFront = &it;
        }
        for (const auto& it : farItems) {
            if (it.y0 < ym && ym < it.y1 && (!farFront || it.x0 < farFront->x0)) farFront = &it;
        }
        if (nearFront && farFront) {
            // Decision 2: the two coils face each other here and share one link between their fronts. A covered face
            // already has its path, so a pair with either front covered gets none (Alf's rule, ABT #1735).
            if (!(exposedShare(nearFront->nodeIdx, ThermalNodeFace::RADIAL_OUTER) > 0) ||
                !(exposedShare(farFront->nodeIdx, ThermalNodeFace::RADIAL_INNER) > 0)) {
                continue;
            }
            isRunOpen = true;
            if (continues && runs.back().front == nearFront && runs.back().farFront == farFront) {
                runs.back().height += yb - ya;
                runs.back().y1 = yb;
            }
            else {
                runs.push_back({nearFront, farFront, 0, 0.0, false, yb - ya, ya, yb});
            }
            continue;
        }
        const WindingItem* front = nearFront ? nearFront : farFront;
        if (!front) continue;
        const size_t rank = nearFront ? 0 : 1;
        const ThermalNodeFace face = rank == 0 ? ThermalNodeFace::RADIAL_OUTER : ThermalNodeFace::RADIAL_INNER;
        if (!(exposedShare(front->nodeIdx, face) > 0)) continue;
        bool throughWall = false;
        const double surface = surfaceAcross(rank, ym, throughWall);
        isRunOpen = true;
        if (continues && runs.back().front == front && !runs.back().farFront && runs.back().surface == surface &&
            runs.back().throughWall == throughWall) {
            runs.back().height += yb - ya;
            runs.back().y1 = yb;
        }
        else {
            runs.push_back({front, nullptr, rank, surface, throughWall, yb - ya, ya, yb});
        }
    }
    // How much of each front's face the runs cover, so a face never conducts more than it exposes.
    std::map<std::pair<size_t, ThermalNodeFace>, double> covered;
    auto faceOf = [](const Run& run) { return run.rank == 0 ? ThermalNodeFace::RADIAL_OUTER : ThermalNodeFace::RADIAL_INNER; };
    for (const auto& run : runs) {
        covered[{run.front->nodeIdx, faceOf(run)}] += run.height / _nodes[run.front->nodeIdx].dimensions.height;
        if (run.farFront) {
            covered[{run.farFront->nodeIdx, ThermalNodeFace::RADIAL_INNER}] += run.height / _nodes[run.farFront->nodeIdx].dimensions.height;
        }
    }
    // D5.4 x D5.5: the share of a front's window face over a run, clipped so a face never conducts more than it exposes.
    auto shareOver = [&](size_t nodeIdx, ThermalNodeFace face, double height) {
        const auto& node = _nodes[nodeIdx];
        return ringWindowShare(node, face) * (height / node.dimensions.height) *
               std::min(1.0, exposedShare(nodeIdx, face) / covered.at({nodeIdx, face}));
    };
    // The depth of a face's window run: the share of its wrap that faces the window.
    auto windowDepth = [&](size_t nodeIdx, ThermalNodeFace face) {
        const auto& node = _nodes[nodeIdx];
        return ringWindowShare(node, face) * node.getQuadrant(face)->surfaceArea / node.dimensions.height;
    };
    // The radiation of each linked run, pushed once every run of its group is known: a group is the runs between the
    // two coils' fronts, or the lone-front runs of one coil that face the same leg face or former.
    struct RunRadiation {
        size_t from;
        ThermalNodeFace fromFace;
        size_t to;                      // the far front, or the leg across
        ThermalNodeFace toFace;
        double area;                    // the exchange's area
        double fromArea, toArea;        // each end's own run area; toArea is 0 for a lone front
        double fromEmissivity, toEmissivity;
        double gap, depth, y0, y1;
    };
    std::map<std::tuple<bool, size_t, double, bool>, std::vector<RunRadiation>> radiationGroups;
    for (const auto& run : runs) {
        if (run.farFront) {
            // D5.5, decision 2, L7: the coil-to-coil link. Each front's own film and air wedge up to the gap's
            // mid-plane, in series (for equal fronts the mid-plane is an isotherm, so the split is exact there), over the
            // smaller of the two fronts' areas: Alf's pair form. Under includeRadiation the same two nodes also exchange
            // radiation with the aligned-rectangle F, and each front sees the room through the window's open ends with
            // the rest, (1 - F), of its own area. Turn-to-turn and layer links stay inside each coil (D5.2), so this is
            // the only path from one coil to the other.
            const size_t nearIdx = run.front->nodeIdx, farIdx = run.farFront->nodeIdx;
            const ThermalNodeFace nearFace = ThermalNodeFace::RADIAL_OUTER, farFace = ThermalNodeFace::RADIAL_INNER;
            const double nearShare = shareOver(nearIdx, nearFace, run.height);
            const double farShare = shareOver(farIdx, farFace, run.height);
            if (!(nearShare > 0) || !(farShare > 0)) continue;
            const double gap = checkGap(run.farFront->x0 - run.front->x1, nearIdx,
                                        "the coil on leg " + std::to_string(ring.legs[1].columnIndex) + " across the window");
            const double nearArea = nearShare * _nodes[nearIdx].getQuadrant(nearFace)->surfaceArea;
            const double farArea = farShare * _nodes[farIdx].getQuadrant(farFace)->surfaceArea;
            const double resistance = faceToSurfaceResistance(nearIdx, nearFace, gap / 2.0, nearShare) +
                                      faceToSurfaceResistance(farIdx, farFace, gap / 2.0, farShare);
            push(nearIdx, nearFace, farIdx, HeatTransferType::CONDUCTION, std::min(nearArea, farArea), gap, resistance, 0.0, farFace);
            conductingArea[{nearIdx, nearFace}] += nearArea;
            conductingArea[{farIdx, farFace}] += farArea;
            if (_config.includeRadiation && gap > 0) {
                radiationGroups[{true, 0, 0.0, false}].push_back(
                    {nearIdx, nearFace, farIdx, farFace, std::min(nearArea, farArea), nearArea, farArea, emissivityOf(nearIdx, nearFace),
                     emissivityOf(farIdx, farFace), gap, std::min(windowDepth(nearIdx, nearFace), windowDepth(farIdx, farFace)), run.y0, run.y1});
            }
            continue;
        }
        const size_t nodeIdx = run.front->nodeIdx;
        const ThermalNodeFace face = faceOf(run);
        const auto& node = _nodes[nodeIdx];
        const double cover = covered.at({nodeIdx, face});
        const double exposed = exposedShare(nodeIdx, face);
        const double share = ringWindowShare(node, face) * (run.height / node.dimensions.height) * std::min(1.0, exposed / cover);
        if (!(share > 0)) continue;
        const RingLeg& other = ring.legs[1 - run.rank];
        const double gap = checkGap(run.rank == 0 ? run.surface - run.front->x1 : run.front->x0 - run.surface, nodeIdx,
                                    "what faces it across the window (leg " + std::to_string(other.columnIndex) + ")");
        const double faceArea = node.getQuadrant(face)->surfaceArea;
        const double area = share * faceArea;
        double resistance = faceToSurfaceResistance(nodeIdx, face, gap, share);
        if (run.throughWall && other.former->wallThickness > 0) {
            resistance += ThermalResistance::calculateConductionResistance(other.former->wallThickness, kp, area);
        }
        const size_t otherIdx = legNodeIndex(other.columnIndex);
        push(nodeIdx, face, otherIdx, HeatTransferType::CONDUCTION, area, gap, resistance, 0.0);
        conductingArea[{nodeIdx, face}] += area;
        // The radiation half: to the leg or former face across, and to the room through the window's open ends over
        // the rest of the run's area. At gap 0 the view factor is undefined and the face touches what it would see, so
        // there is none (ruled 2026-12-06).
        if (_config.includeRadiation && gap > 0) {
            radiationGroups[{false, run.rank, run.surface, run.throughWall}].push_back(
                {nodeIdx, face, otherIdx, ThermalNodeFace::NONE, area, area, 0.0, emissivityOf(nodeIdx, face), _config.surfaceEmissivity, gap,
                 windowDepth(nodeIdx, face), run.y0, run.y1});
        }
    }
    for (const auto& [group, members] : radiationGroups) {
        // Ruled 2026-12-06: envelope F. A strip mid-window sees the whole of what faces it, not only its own strip, so
        // one F serves every run of a group: the aligned rectangles as tall as the group's span, as deep as its
        // shallowest front, at its area-weighted mean gap. With one run (a taped layer facing a taped layer) this is
        // the run's own rectangle.
        double low = std::numeric_limits<double>::max(), high = -std::numeric_limits<double>::max();
        double depth = std::numeric_limits<double>::max(), gapArea = 0, area = 0;
        for (const auto& m : members) {
            low = std::min(low, m.y0);
            high = std::max(high, m.y1);
            depth = std::min(depth, m.depth);
            gapArea += m.gap * m.area;
            area += m.area;
        }
        const double f = alignedRectanglesViewFactor(depth, high - low, gapArea / area);
        for (const auto& m : members) {
            pushRadiation(m.from, m.fromFace, m.to, m.area, exchangeEmissivity(m.fromEmissivity, f, m.toEmissivity), m.toFace);
            pushRadiation(m.from, m.fromFace, ambientIdx, (1.0 - f) * m.fromArea, m.fromEmissivity);
            if (m.toFace != ThermalNodeFace::NONE) pushRadiation(m.to, m.toFace, ambientIdx, (1.0 - f) * m.toArea, m.toEmissivity);
        }
    }

    // --- D5.6: the coil ends, to the flanges or, on a bare tube, to the yokes ---
    size_t topYokeIdx = _nodes.size(), bottomYokeIdx = _nodes.size();
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE) topYokeIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE) bottomYokeIdx = i;
    }
    for (const auto& leg : ring.legs) {
        if (!leg.former) continue;
        const auto& former = leg.former.value();
        const bool isFlanged = former.flangeThickness > 0;
        const auto legItems = itemsOfLeg(items, _nodes, leg, false);
        const auto topShares = unshadowedShares(legItems, true, false);
        const auto bottomShares = unshadowedShares(legItems, true, true);
        for (size_t k = 0; k < legItems.size(); ++k) {
            const size_t nodeIdx = legItems[k].nodeIdx;
            for (const bool isTop : {true, false}) {
                const ThermalNodeFace face = isTop ? ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT;
                const double unshadowed = isTop ? topShares[k] : bottomShares[k];
                const double exposed = exposedShare(nodeIdx, face);
                if (!(unshadowed > 0) || !(exposed > 0)) continue;
                const double share = ringWindowShare(_nodes[nodeIdx], face) * std::min(unshadowed, exposed);
                if (!(share > 0)) continue;
                const double surfaceY = isFlanged ? (isTop ? former.topY : former.bottomY)
                                                  : (isTop ? ring.windowHeight / 2.0 : -ring.windowHeight / 2.0);
                const double gap = checkGap(isTop ? surfaceY - legItems[k].y1 : legItems[k].y0 - surfaceY, nodeIdx,
                                            isFlanged ? "the flange of its former" : "the yoke");
                const double area = share * _nodes[nodeIdx].getQuadrant(face)->surfaceArea;
                double resistance = faceToSurfaceResistance(nodeIdx, face, gap, share);
                if (isFlanged) {
                    resistance += ThermalResistance::calculateConductionResistance(former.flangeThickness, kp, area);
                }
                const size_t yokeIdx = isTop ? topYokeIdx : bottomYokeIdx;
                push(nodeIdx, face, yokeIdx, HeatTransferType::CONDUCTION, area, gap, resistance, 0.0);
                conductingArea[{nodeIdx, face}] += area;
                if (!isFlanged) {
                    // The yoke covers the end strip and runs past it: view factor 1. A flange hides the yoke.
                    pushRadiation(nodeIdx, face, yokeIdx, area, exchangeEmissivity(emissivityOf(nodeIdx, face), 1.0, _config.surfaceEmissivity));
                }
            }
        }
    }

    // The conducting share no longer convects; resistance scales with the remaining area (Alf's tail).
    for (const auto& [key, area] : conductingArea) {
        const size_t k = convectionOf.at(key);
        const double remainingArea = _resistances[k].area - area;
        if (remainingArea <= 0) {
            throw std::runtime_error("Temperature::createRingWindowConnections: no convecting area left on " +
                                     _nodes[key.first].name + ".");
        }
        _resistances[k].resistance *= _resistances[k].area / remainingArea;
        _resistances[k].area = remainingArea;
    }
}

void Temperature::createTurnToInsulationConnections() {
    // Find all insulation layer nodes
    std::vector<size_t> insulationNodeIndices;
    std::vector<size_t> turnNodeIndices;
    
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part == ThermalNodePartType::INSULATION_LAYER) {
            insulationNodeIndices.push_back(i);
        } else if (_nodes[i].part == ThermalNodePartType::TURN) {
            turnNodeIndices.push_back(i);
        }
    }
    
    if (insulationNodeIndices.empty()) {
        return;  // No insulation layers to connect
    }
    
    if (THERMAL_DEBUG) {
        std::cout << "Creating turn-to-insulation connections: " << insulationNodeIndices.size() 
                  << " insulation layers, " << turnNodeIndices.size() << " turns" << std::endl;
    }
    

    // Get already-connected quadrants to prevent multiple connections on same face
    auto connectedQuadrants = getConnectedQuadrants();

    // Skip toroidal handling here - connections will be created after processing all insulation nodes
    // This ensures each turn connects only to the closest angular chunk of each layer
    if (!_isToroidal) {
        // For concentric cores: iterate through turns and find closest insulation layer on each side
        // This ensures turns connect to the correct insulation layer based on perpendicular distance

        // ABT #1540: a tape lying across the window (between axially stacked sections) faces the
        // turns with its top and bottom, not with its sides: it is a candidate for a turn's TOP
        // and BOTTOM faces only. Which way a layer lies is read from its MAS description.
        auto insulationLayerDescriptions = _magnetic.get_mutable_coil().get_layers_description_insulation();
        std::map<size_t, bool> liesAcrossWindow;
        for (size_t insulationIdx : insulationNodeIndices) {
            const auto& insulationNode = _nodes[insulationIdx];
            if (!insulationNode.insulationLayerIndex.has_value() ||
                insulationNode.insulationLayerIndex.value() >= insulationLayerDescriptions.size()) {
                throw std::runtime_error("Temperature::createTurnToInsulationConnections: insulation node " +
                                         insulationNode.name + " does not point to an insulation layer of the coil.");
            }
            liesAcrossWindow[insulationIdx] =
                isCartesianLayerAcrossWindow(insulationLayerDescriptions[insulationNode.insulationLayerIndex.value()]);
        }
        
        for (size_t turnIdx : turnNodeIndices) {
            const auto& turnNode = _nodes[turnIdx];
            double turnX = turnNode.physicalCoordinates[0];
            double turnY = turnNode.physicalCoordinates[1];
            double turnWidth = turnNode.dimensions.width;
            double turnHeight = turnNode.dimensions.height;
            bool turnIsRound = (turnNode.crossSectionalShape == TurnCrossSectionalShape::ROUND);
            double turnRadius = turnIsRound ? (turnWidth / 2.0) : 0.0;

            // Connection threshold: For insulation connections, use generous distance
            // Must be larger than convection blocking distance to ensure blocked faces have conduction path
            double connectionThreshold = 10.0 * std::max(turnWidth, turnHeight);  // 10x turn size

            // Find closest insulation layer on LEFT and RIGHT sides of the turn
            struct InsulationCandidate {
                size_t insulationIdx = 0;
                double distance = 0.0;  // Surface-to-surface distance
                double insulationK = 0.0;  // always set from the layer node when the candidate is taken
                double insulationWidth = 0.0;
                double insulationHeight = 0.0;
            };

            InsulationCandidate leftCandidate;
            InsulationCandidate rightCandidate;
            bool hasLeft = false;
            bool hasRight = false;
            // ABT #1540: closest tape lying across the window below and above the turn.
            InsulationCandidate belowCandidate;
            InsulationCandidate aboveCandidate;
            bool hasBelow = false;
            bool hasAbove = false;

            for (size_t insulationIdx : insulationNodeIndices) {
                const auto& insulationNode = _nodes[insulationIdx];
                if (_ringTopology && insulationNode.woundColumnIndex != turnNode.woundColumnIndex) continue;   // D5.2
                double insulationX = insulationNode.physicalCoordinates[0];
                double insulationY = insulationNode.physicalCoordinates[1];
                double insulationW = insulationNode.dimensions.width;
                double insulationH = insulationNode.dimensions.height;

                // The layer node carries its material's MAS conductivity (createInsulationLayerNodes
                // throws without one), so a non-positive value here is a broken node, not missing data.
                double insulationK = insulationNode.quadrants[0].thermalConductivity;
                if (!(insulationK > 0)) {
                    throw std::runtime_error("Temperature::createTurnToInsulationConnections: insulation layer node " +
                                             insulationNode.name + " has no positive thermal conductivity.");
                }

                // Calculate insulation layer edges (insulation is always rectangular)
                double insulationLeftEdge = insulationX - insulationW / 2.0;
                double insulationRightEdge = insulationX + insulationW / 2.0;

                // Check if turn is within the insulation layer's Y span (with tolerance)
                double insulationBottom = insulationY - insulationH / 2.0;
                double insulationTop = insulationY + insulationH / 2.0;
                double turnBottom = turnY - turnHeight / 2.0;
                double turnTop = turnY + turnHeight / 2.0;

                if (liesAcrossWindow.at(insulationIdx)) {
                    // ABT #1540: the tape lies across the window. It bears on the turn's bottom
                    // (top) face when it is under (over) the turn: their radial spans overlap, its
                    // surface is at or beyond the turn's surface within half its own thickness,
                    // and no other turn lies in between. Mirrors the LEFT/RIGHT rule below, with
                    // the axes exchanged.
                    double turnLeftEdge = turnX - turnWidth / 2.0;
                    double turnRightEdge = turnX + turnWidth / 2.0;
                    if (insulationRightEdge <= turnLeftEdge || insulationLeftEdge >= turnRightEdge) continue;

                    double distToBelow = turnBottom - insulationTop;
                    double distToAbove = insulationBottom - turnTop;
                    const double axialSideTolerance = insulationH / 2.0;
                    auto turnBetweenAxially = [&](double fromY, double toY) {
                        for (size_t otherIdx : turnNodeIndices) {
                            if (otherIdx == turnIdx) continue;
                            const auto& other = _nodes[otherIdx];
                            double otherX = other.physicalCoordinates[0];
                            if (std::abs(otherX - turnX) >= (other.dimensions.width + turnWidth) / 2.0) continue;
                            double otherY = other.physicalCoordinates[1];
                            double otherBottom = otherY - other.dimensions.height / 2.0;
                            double otherTop = otherY + other.dimensions.height / 2.0;
                            double lo = std::min(fromY, toY) - axialSideTolerance;
                            double hi = std::max(fromY, toY) + axialSideTolerance;
                            if (otherBottom >= lo && otherTop <= hi) return true;
                        }
                        return false;
                    };

                    if (distToBelow >= -axialSideTolerance && distToBelow <= connectionThreshold &&
                        (!hasBelow || distToBelow < belowCandidate.distance) &&
                        !turnBetweenAxially(insulationTop, turnBottom)) {
                        belowCandidate = {insulationIdx, distToBelow, insulationK, insulationW, insulationH};
                        hasBelow = true;
                    }
                    if (distToAbove >= -axialSideTolerance && distToAbove <= connectionThreshold &&
                        (!hasAbove || distToAbove < aboveCandidate.distance) &&
                        !turnBetweenAxially(turnTop, insulationBottom)) {
                        aboveCandidate = {insulationIdx, distToAbove, insulationK, insulationW, insulationH};
                        hasAbove = true;
                    }
                    continue;  // never a LEFT/RIGHT neighbour: its sides are its thin edges
                }

                // Use generous Y-overlap check: allow partial overlap or nearby turns
                double yTolerance = std::max(turnHeight, insulationH);
                bool yOverlaps = !(turnTop + yTolerance < insulationBottom || turnBottom - yTolerance > insulationTop);
                if (!yOverlaps) continue;

                // Calculate perpendicular distance from turn to insulation surface
                // For round turns: distance from center to nearest surface of rectangular insulation
                // For rectangular turns: edge-to-edge distance

                double distToLeft, distToRight;

                if (turnIsRound) {
                    // Round wire: calculate perpendicular distance from center to insulation surface
                    // Distance to LEFT insulation (insulation's right surface)
                    distToLeft = turnX - turnRadius - insulationRightEdge;
                    // Distance to RIGHT insulation (insulation's left surface)
                    distToRight = insulationLeftEdge - (turnX + turnRadius);
                } else {
                    // Rectangular wire: edge-to-edge distance
                    double turnLeftEdge = turnX - turnWidth / 2.0;
                    double turnRightEdge = turnX + turnWidth / 2.0;
                    distToLeft = turnLeftEdge - insulationRightEdge;
                    distToRight = insulationLeftEdge - turnRightEdge;
                }

                // ABT #1454: a layer is the LEFT (RIGHT) neighbour only if it really lies on that
                // side -- its surface at or beyond the turn's surface, within half the film's own
                // thickness (the layer's mid-plane is not behind the turn's face). The previous
                // window accepted distances down to -10x the wire size and ranked by |distance|,
                // so a layer BEHIND a turn was taken as its neighbour on the other side, the turn's
                // exposed face counted as conduction-connected, and its convection was dropped
                // (P-S-P outer primary layer: 89 C instead of ~60 C).
                const double sideTolerance = insulationW / 2.0;
                auto turnBetween = [&](double fromX, double toX) {
                    // Is another turn, overlapping this turn's axial span, between the turn's face
                    // and the layer? Then the layer is not this face's neighbour.
                    for (size_t otherIdx : turnNodeIndices) {
                        if (otherIdx == turnIdx) continue;
                        const auto& other = _nodes[otherIdx];
                        double otherY = other.physicalCoordinates[1];
                        if (std::abs(otherY - turnY) >= (other.dimensions.height + turnHeight) / 2.0) continue;
                        double otherX = other.physicalCoordinates[0];
                        double otherLeft = otherX - other.dimensions.width / 2.0;
                        double otherRight = otherX + other.dimensions.width / 2.0;
                        double lo = std::min(fromX, toX) - sideTolerance;
                        double hi = std::max(fromX, toX) + sideTolerance;
                        if (otherLeft >= lo && otherRight <= hi) return true;
                    }
                    return false;
                };

                if (distToLeft >= -sideTolerance && distToLeft <= connectionThreshold &&
                    (!hasLeft || distToLeft < leftCandidate.distance) &&
                    !turnBetween(insulationRightEdge, turnX - (turnIsRound ? turnRadius : turnWidth / 2.0))) {
                    leftCandidate = {insulationIdx, distToLeft, insulationK, insulationW, insulationH};
                    hasLeft = true;
                }

                if (distToRight >= -sideTolerance && distToRight <= connectionThreshold &&
                    (!hasRight || distToRight < rightCandidate.distance) &&
                    !turnBetween(turnX + (turnIsRound ? turnRadius : turnWidth / 2.0), insulationLeftEdge)) {
                    rightCandidate = {insulationIdx, distToRight, insulationK, insulationW, insulationH};
                    hasRight = true;
                }
            }
            
            // Create connection to LEFT insulation layer (connects to turn's LEFT face)
            // Skip if turn's LEFT face is already connected
            if (hasLeft && !connectedQuadrants.count({turnIdx, ThermalNodeFace::RADIAL_INNER})) {
                const auto& insNode = _nodes[leftCandidate.insulationIdx];
                
                ThermalResistanceElement r;
                r.nodeFromId = leftCandidate.insulationIdx;
                r.quadrantFrom = ThermalNodeFace::RADIAL_OUTER;  // Insulation's RIGHT face touches turn's LEFT
                r.nodeToId = turnIdx;
                r.quadrantTo = ThermalNodeFace::RADIAL_INNER;    // Turn's LEFT face
                r.type = HeatTransferType::CONDUCTION;
                
                auto* leftQ = turnNode.getQuadrant(ThermalNodeFace::RADIAL_INNER);
                if (!leftQ) {
                    throw std::runtime_error("Temperature: turn-to-insulation connection: turn node is missing the "
                                             "RADIAL_INNER quadrant; cannot determine contact area.");
                }
                double contactArea = leftQ->surfaceArea;
                double conductionDistance = leftCandidate.insulationWidth / 2.0;
                
                // ABT #1816: the still air of a real clearance is kept apart and re-evaluated at its own temperature.
                // ABT #1454: a real clearance between the turn and the film is still air, in series.
                r.setResistance(ConductionResistance(ThermalResistance::calculateConductionResistance(
                    conductionDistance, leftCandidate.insulationK, contactArea)) +
                                    ((leftCandidate.distance > 0) ? ConductionResistance::flatAir(leftCandidate.distance, contactArea) : ConductionResistance()),
                                gapAirThermalConductivity());
                
                _resistances.push_back(r);
                
                if (THERMAL_DEBUG) {
                    std::cout << "Turn " << turnNode.name << " (winding=" << turnNode.windingIndex.value_or(-1) 
                              << ") LEFT -> Insulation " << insNode.name 
                              << " RIGHT (dist=" << leftCandidate.distance * 1000 << "mm, R=" 
                              << r.resistance << " K/W)" << std::endl;
                }
            }
            
            // Create connection to RIGHT insulation layer (connects to turn's RIGHT face)
            // Skip if turn's RIGHT face is already connected
            if (hasRight && !connectedQuadrants.count({turnIdx, ThermalNodeFace::RADIAL_OUTER})) {
                const auto& insNode = _nodes[rightCandidate.insulationIdx];
                
                ThermalResistanceElement r;
                r.nodeFromId = rightCandidate.insulationIdx;
                r.quadrantFrom = ThermalNodeFace::RADIAL_INNER;  // Insulation's LEFT face touches turn's RIGHT
                r.nodeToId = turnIdx;
                r.quadrantTo = ThermalNodeFace::RADIAL_OUTER;    // Turn's RIGHT face
                r.type = HeatTransferType::CONDUCTION;
                
                auto* rightQ = turnNode.getQuadrant(ThermalNodeFace::RADIAL_OUTER);
                if (!rightQ) {
                    throw std::runtime_error("Temperature: turn-to-insulation connection: turn node is missing the "
                                             "RADIAL_OUTER quadrant; cannot determine contact area.");
                }
                double contactArea = rightQ->surfaceArea;
                double conductionDistance = rightCandidate.insulationWidth / 2.0;
                
                // ABT #1816: the still air of a real clearance is kept apart and re-evaluated at its own temperature.
                // ABT #1454: a real clearance between the turn and the film is still air, in series.
                r.setResistance(ConductionResistance(ThermalResistance::calculateConductionResistance(
                    conductionDistance, rightCandidate.insulationK, contactArea)) +
                                    ((rightCandidate.distance > 0) ? ConductionResistance::flatAir(rightCandidate.distance, contactArea) : ConductionResistance()),
                                gapAirThermalConductivity());
                
                _resistances.push_back(r);
                
                if (THERMAL_DEBUG) {
                    std::cout << "Turn " << turnNode.name << " (winding=" << turnNode.windingIndex.value_or(-1) 
                              << ") RIGHT -> Insulation " << insNode.name 
                              << " LEFT (dist=" << rightCandidate.distance * 1000 << "mm, R=" 
                              << r.resistance << " K/W)" << std::endl;
                }
            }

            // ABT #1540: connection to the tape lying across the window below / above the turn.
            // Half the tape (the node is its mid-plane) over the turn's face, in series with the
            // air of any real clearance, exactly like the LEFT/RIGHT connections above.
            auto connectAcrossWindowTape = [&](const InsulationCandidate& candidate, ThermalNodeFace turnFace,
                                               ThermalNodeFace tapeFace) {
                if (connectedQuadrants.count({turnIdx, turnFace})) return;
                auto* turnQuadrant = turnNode.getQuadrant(turnFace);
                if (!turnQuadrant) {
                    throw std::runtime_error("Temperature: turn-to-insulation connection: turn node " + turnNode.name +
                                             " is missing the " + std::string(magic_enum::enum_name(turnFace)) +
                                             " quadrant; cannot determine contact area.");
                }
                double contactArea = turnQuadrant->surfaceArea;
                ThermalResistanceElement r;
                r.nodeFromId = candidate.insulationIdx;
                r.quadrantFrom = tapeFace;
                r.nodeToId = turnIdx;
                r.quadrantTo = turnFace;
                r.type = HeatTransferType::CONDUCTION;
                // ABT #1816: the still air of a real clearance is kept apart and re-evaluated at its own temperature.
                r.setResistance(ConductionResistance(ThermalResistance::calculateConductionResistance(
                    candidate.insulationHeight / 2.0, candidate.insulationK, contactArea)) +
                                    ((candidate.distance > 0) ? ConductionResistance::flatAir(candidate.distance, contactArea) : ConductionResistance()),
                                gapAirThermalConductivity());
                _resistances.push_back(r);
            };
            if (hasBelow) {
                // Tape's TOP face under the turn's BOTTOM face.
                connectAcrossWindowTape(belowCandidate, ThermalNodeFace::TANGENTIAL_RIGHT, ThermalNodeFace::TANGENTIAL_LEFT);
            }
            if (hasAbove) {
                // Tape's BOTTOM face over the turn's TOP face.
                connectAcrossWindowTape(aboveCandidate, ThermalNodeFace::TANGENTIAL_LEFT, ThermalNodeFace::TANGENTIAL_RIGHT);
            }
        }
    }
    
    // ============================================================================
    // Toroidal Turn-to-Insulation Connections (Radial Proximity + Angular Matching)
    // ============================================================================
    // For each turn node:
    // 1. Check both radial sides (inner and outer surface) against all insulation layers
    // 2. If turn surface is close to layer surface (within 15% of wire radius), mark for connection
    // 3. Find the closest insulation node by angle for each matching layer
    // 4. Choose the quadrant combination (RI-RO or RO-RI) with closest limit coordinates
    size_t connectionCount = 0;
    if (_isToroidal && !insulationNodeIndices.empty()) {
        // Get core dimensions for inner/outer region detection
        auto core = _magnetic.get_core();
        auto coreDims = flatten_dimensions(core.resolve_shape().get_dimensions().value());
        
        // Group insulation nodes by layer index
        std::map<int, std::vector<size_t>> insNodesByLayer;
        for (size_t insIdx : insulationNodeIndices) {
            if (!_nodes[insIdx].insulationLayerIndex.has_value()) {
                throw std::runtime_error("Temperature::createTurnToInsulationConnections: Insulation layer node " +
                                         _nodes[insIdx].name + " is missing insulationLayerIndex.");
            }
            int layerIdx = _nodes[insIdx].insulationLayerIndex.value();
            insNodesByLayer[layerIdx].push_back(insIdx);
        }
        
        // Pre-calculate layer data for efficiency
        // Each layer has both INNER and OUTER nodes - handle them separately
        struct LayerData {
            int layerIdx;
            double layerRadius;      // Center radius from core center
            double semiThickness;    // Half of radial thickness
            bool isInner;            // true = inner side (inside core hole), false = outer side (outside core)
        };
        std::vector<LayerData> allLayers;
        for (const auto& [layerIdx, layerInsIndices] : insNodesByLayer) {
            if (layerInsIndices.empty()) continue;
            
            // Find one inner node and one outer node for this layer
            const ThermalNetworkNode* innerNode = nullptr;
            const ThermalNetworkNode* outerNode = nullptr;
            
            for (size_t insIdx : layerInsIndices) {
                const auto& node = _nodes[insIdx];
                if (node.isInnerTurn && !innerNode) {
                    innerNode = &node;
                } else if (!node.isInnerTurn && !outerNode) {
                    outerNode = &node;
                }
                if (innerNode && outerNode) break;
            }
            
            // Add inner side layer data
            if (innerNode) {
                double insX = innerNode->physicalCoordinates[0];
                double insY = innerNode->physicalCoordinates[1];
                double layerRadius = std::sqrt(insX*insX + insY*insY);
                double semiThickness = innerNode->dimensions.width / 2.0;
                allLayers.push_back({layerIdx, layerRadius, semiThickness, true});
            }
            
            // Add outer side layer data
            if (outerNode) {
                double insX = outerNode->physicalCoordinates[0];
                double insY = outerNode->physicalCoordinates[1];
                double layerRadius = std::sqrt(insX*insX + insY*insY);
                double semiThickness = outerNode->dimensions.width / 2.0;
                allLayers.push_back({layerIdx, layerRadius, semiThickness, false});
            }
        }
        
        for (size_t turnIdx : turnNodeIndices) {
            const auto& turnNode = _nodes[turnIdx];
            double turnX = turnNode.physicalCoordinates[0];
            double turnY = turnNode.physicalCoordinates[1];
            double turnRadiusPos = std::sqrt(turnX*turnX + turnY*turnY);
            double turnAngle = std::atan2(turnY, turnX);
            
            // Get turn physical dimensions
            double turnDiameter = std::max(turnNode.dimensions.width, turnNode.dimensions.height);
            double turnRadiusActual = turnDiameter / 2.0;  // Physical radius of the turn wire
            double proximityThreshold = turnRadiusActual * 0.15;  // 15% of wire radius
            
            // Check inner/outer consistency
            bool isTurnInner = turnNode.isInnerTurn;
            
            // Calculate turn's inner and outer surface radii
            double turnSurfaceInnerRadius = turnRadiusPos - turnRadiusActual;
            double turnSurfaceOuterRadius = turnRadiusPos + turnRadiusActual;
            
            // Find layers that are close on either radial side of the turn
            // (layerIdx, whichSide: -1=inner, +1=outer, radial surface gap, layer half thickness)
            struct MatchingLayer { int layerIdx; double whichSide; double surfaceGap; double semiThickness; };
            std::vector<MatchingLayer> matchingLayers;
            
            for (const auto& layer : allLayers) {
                // Skip layers on opposite side of core (inner vs outer)
                if (layer.isInner != isTurnInner) continue;
                
                // Calculate layer's inner and outer surface radii
                double layerSurfaceInnerRadius = layer.layerRadius - layer.semiThickness;
                double layerSurfaceOuterRadius = layer.layerRadius + layer.semiThickness;
                
                // Check if turn's INNER surface is close to layer's OUTER surface
                // (layer is closer to center than turn)
                double gapInner = turnSurfaceInnerRadius - layerSurfaceOuterRadius;
                if (std::abs(gapInner) < proximityThreshold) {
                    matchingLayers.push_back({layer.layerIdx, -1.0, gapInner, layer.semiThickness});  // -1 = turn's inner side
                }
                
                // Check if turn's OUTER surface is close to layer's INNER surface
                // (layer is farther from center than turn)
                double gapOuter = layerSurfaceInnerRadius - turnSurfaceOuterRadius;
                if (std::abs(gapOuter) < proximityThreshold) {
                    matchingLayers.push_back({layer.layerIdx, +1.0, gapOuter, layer.semiThickness});  // +1 = turn's outer side
                }
            }
            
            // For each matching layer, find closest node by angle and create connection
            for (const auto& [layerIdx, whichSide, surfaceGap, layerSemiThickness] : matchingLayers) {
                const auto& layerInsIndices = insNodesByLayer[layerIdx];
                
                // Find closest insulation node in this layer by angular proximity
                // Must match inner/outer side
                size_t bestInsIdx = 0;
                double bestAngleDiff = std::numeric_limits<double>::max();
                bool foundNode = false;
                
                for (size_t insIdx : layerInsIndices) {
                    const auto& insNode = _nodes[insIdx];
                    
                    // Skip nodes on opposite side (inner vs outer)
                    if (insNode.isInnerTurn != isTurnInner) continue;
                    
                    double insX = insNode.physicalCoordinates[0];
                    double insY = insNode.physicalCoordinates[1];
                    double insAngle = std::atan2(insY, insX);
                    
                    double angleDiff = std::abs(insAngle - turnAngle);
                    if (angleDiff > M_PI) angleDiff = 2.0 * M_PI - angleDiff;
                    
                    if (angleDiff < bestAngleDiff) {
                        bestAngleDiff = angleDiff;
                        bestInsIdx = insIdx;
                        foundNode = true;
                    }
                }
                
                if (!foundNode) continue;
                
                const auto& insNode = _nodes[bestInsIdx];
                
                // Get quadrants for distance checking
                auto* turnQInner = turnNode.getQuadrant(ThermalNodeFace::RADIAL_INNER);
                auto* turnQOuter = turnNode.getQuadrant(ThermalNodeFace::RADIAL_OUTER);
                auto* insQInner = insNode.getQuadrant(ThermalNodeFace::RADIAL_INNER);
                auto* insQOuter = insNode.getQuadrant(ThermalNodeFace::RADIAL_OUTER);
                
                // Determine which quadrant combination to use based on whichSide and physical proximity
                ThermalNodeFace bestTurnFace = ThermalNodeFace::NONE;
                ThermalNodeFace bestInsFace = ThermalNodeFace::NONE;
                double minQuadrantDistance = 1e9;
                
                if (whichSide < 0) {
                    // Turn's INNER surface faces the layer
                    // Valid combination: Turn RI <-> Insulation RO
                    if (turnQInner && insQOuter) {
                        double dx = turnQInner->limitCoordinates[0] - insQOuter->limitCoordinates[0];
                        double dy = turnQInner->limitCoordinates[1] - insQOuter->limitCoordinates[1];
                        minQuadrantDistance = std::sqrt(dx*dx + dy*dy);
                        bestTurnFace = ThermalNodeFace::RADIAL_INNER;
                        bestInsFace = ThermalNodeFace::RADIAL_OUTER;
                    }
                } else {
                    // Turn's OUTER surface faces the layer
                    // Valid combination: Turn RO <-> Insulation RI
                    if (turnQOuter && insQInner) {
                        double dx = turnQOuter->limitCoordinates[0] - insQInner->limitCoordinates[0];
                        double dy = turnQOuter->limitCoordinates[1] - insQInner->limitCoordinates[1];
                        minQuadrantDistance = std::sqrt(dx*dx + dy*dy);
                        bestTurnFace = ThermalNodeFace::RADIAL_OUTER;
                        bestInsFace = ThermalNodeFace::RADIAL_INNER;
                    }
                }
                
                // Only create connection if we found valid facing quadrants
                if (bestTurnFace == ThermalNodeFace::NONE || bestInsFace == ThermalNodeFace::NONE) continue;
                
                // Create the thermal resistance connection
                ThermalResistanceElement r;
                r.nodeFromId = bestInsIdx;
                r.quadrantFrom = bestInsFace;
                r.nodeToId = turnIdx;
                r.quadrantTo = bestTurnFace;
                r.type = HeatTransferType::CONDUCTION;
                
                // Calculate contact area (minimum of the two quadrant surface areas)
                auto* turnQ = turnNode.getQuadrant(bestTurnFace);
                auto* insQ = insNode.getQuadrant(bestInsFace);
                double contactArea = std::min(
                    turnQ ? turnQ->surfaceArea : 0.0,
                    insQ ? insQ->surfaceArea : 0.0
                );
                if (contactArea <= 0) {
                    // Fallback: use quadrant surface area from the turn
                    auto* fallbackQ = turnNode.getQuadrant(bestTurnFace);
                    contactArea = fallbackQ ? fallbackQ->surfaceArea : 
                                  (turnNode.dimensions.width * turnNode.dimensions.height * 0.5);
                }
                
                // The layer node carries its material's MAS conductivity (see above).
                double insulationK = insNode.quadrants[0].thermalConductivity;
                if (!(insulationK > 0)) {
                    throw std::runtime_error("Temperature::createTurnToInsulationConnections: insulation layer node " +
                                             insNode.name + " has no positive thermal conductivity.");
                }

                // ABT #1735: heat crosses the RADIAL path from the turn's surface to the layer's
                // centre -- the air gap between them (if any) and half the layer's thickness.
                // The conduction length used to be the distance between the two quadrants' limit
                // points, which sit at the TURN's angle and at the IL SEGMENT's mid-angle: on a
                // T 36/23/15 with 8 segments that chord is up to ~4 mm of "tape", turning a
                // ~0.05 mm contact into ~1000 K/W per turn and hiding the whole wrap behind it.
                (void) minQuadrantDistance;  // only selects the facing pair above
                // ABT #1816: the still air of a real clearance is kept apart and re-evaluated at its own temperature.
                r.setResistance(ConductionResistance(ThermalResistance::calculateConductionResistance(
                    layerSemiThickness, insulationK, contactArea)) +
                                    ((surfaceGap > 0) ? ConductionResistance::flatAir(surfaceGap, contactArea) : ConductionResistance()),
                                gapAirThermalConductivity());
                
                _resistances.push_back(r);
                connectionCount++;
                
                if (THERMAL_DEBUG) {
                    std::cout << "Toroidal: " << insNode.name << "[" << magic_enum::enum_name(bestInsFace) 
                              << "] -> " << turnNode.name << "[" << magic_enum::enum_name(bestTurnFace)
                              << "] side=" << (whichSide < 0 ? "inner" : "outer") 
                              << ", angleDiff=" << bestAngleDiff * 180.0 / M_PI << "deg, R=" 
                              << r.resistance << " K/W" << std::endl;
                }
            }
        }
        
        if (THERMAL_DEBUG) {
        }
    }
}

void Temperature::createInsulationLayerConnections() {
    if (!_isToroidal) return;
    
    // Group insulation layer nodes by (layerIdx, isInner) and segment index
    // Node naming convention: IL_{layerIdx}_{segIdx}_{i|o}
    // We need to connect adjacent segments tangentially and inner↔outer radially
    
    // Structure: layerGroups[layerIdx][isInner] = vector of (segIdx, nodeIdx) sorted by segIdx
    struct SegNode {
        size_t segIdx;
        size_t nodeIdx;
    };
    // Map from layerIdx -> inner nodes and outer nodes
    std::map<size_t, std::vector<SegNode>> innerNodes;  // layerIdx -> sorted by segIdx
    std::map<size_t, std::vector<SegNode>> outerNodes;
    
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part != ThermalNodePartType::INSULATION_LAYER) continue;
        
        const std::string& name = _nodes[i].name;
        // Parse IL_{layerIdx}_{segIdx}_{i|o}
        if (name.substr(0, 3) != "IL_") continue;  // Only toroidal segmented insulation nodes
        
        // Extract layerIdx and segIdx from name
        size_t firstUnderscore = name.find('_', 0);   // After "IL"
        size_t secondUnderscore = name.find('_', firstUnderscore + 1);
        size_t thirdUnderscore = name.find('_', secondUnderscore + 1);
        
        if (secondUnderscore == std::string::npos || thirdUnderscore == std::string::npos) continue;
        
        size_t layerIdx = std::stoul(name.substr(firstUnderscore + 1, secondUnderscore - firstUnderscore - 1));
        size_t segIdx = std::stoul(name.substr(secondUnderscore + 1, thirdUnderscore - secondUnderscore - 1));
        std::string suffix = name.substr(thirdUnderscore + 1);
        
        if (suffix == "i") {
            innerNodes[layerIdx].push_back({segIdx, i});
        } else if (suffix == "o") {
            outerNodes[layerIdx].push_back({segIdx, i});
        }
    }
    
    // Sort each group by segment index
    for (auto& [layerIdx, nodes] : innerNodes) {
        std::sort(nodes.begin(), nodes.end(), [](const SegNode& a, const SegNode& b) {
            return a.segIdx < b.segIdx;
        });
    }
    for (auto& [layerIdx, nodes] : outerNodes) {
        std::sort(nodes.begin(), nodes.end(), [](const SegNode& a, const SegNode& b) {
            return a.segIdx < b.segIdx;
        });
    }
    
    // Helper: create tangential connections in circular fashion for a set of segment nodes
    auto connectTangentially = [&](const std::vector<SegNode>& segNodes) {
        if (segNodes.size() < 2) return;
        
        for (size_t i = 0; i < segNodes.size(); i++) {
            size_t nextI = (i + 1) % segNodes.size();
            
            size_t fromIdx = segNodes[i].nodeIdx;
            size_t toIdx = segNodes[nextI].nodeIdx;
            
            ThermalResistanceElement r;
            r.nodeFromId = fromIdx;
            r.quadrantFrom = ThermalNodeFace::TANGENTIAL_RIGHT;
            r.nodeToId = toIdx;
            r.quadrantTo = ThermalNodeFace::TANGENTIAL_LEFT;
            r.type = HeatTransferType::CONDUCTION;
            
            auto* q1 = _nodes[fromIdx].getQuadrant(ThermalNodeFace::TANGENTIAL_RIGHT);
            auto* q2 = _nodes[toIdx].getQuadrant(ThermalNodeFace::TANGENTIAL_LEFT);
            
            if (q1 && q2) {
                double contactArea = std::min(q1->surfaceArea, q2->surfaceArea);
                r.resistance = q1->calculateConductionResistance(*q2, contactArea);
                _resistances.push_back(r);
            }
        }
    };
    
    // Connect tangentially for each layer's inner and outer node rings
    for (auto& [layerIdx, nodes] : innerNodes) {
        connectTangentially(nodes);
    }
    for (auto& [layerIdx, nodes] : outerNodes) {
        connectTangentially(nodes);
    }
    
    if (THERMAL_DEBUG) {
        std::cout << "Created insulation layer tangential connections" << std::endl;
    }
}

void Temperature::createTurnToSolidConnections() {
    if (!_isToroidal) return;
    
    auto core = _magnetic.get_core();
    auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    
    double coreOuterDiameter = dimensions["A"];
    double coreInnerDiameter = dimensions["B"];
    double windingWindowInnerRadius = coreInnerDiameter / 2.0;
    double windingWindowOuterRadius = coreOuterDiameter / 2.0;
    
    double minConductionDist = getMinimumDistanceForConduction();
    
    if (THERMAL_DEBUG) {
        std::cout << "Turn-to-core conduction: innerRadius=" << windingWindowInnerRadius 
                  << ", outerRadius=" << windingWindowOuterRadius 
                  << ", minConductionDist=" << minConductionDist << std::endl;
    }
    
    std::vector<size_t> coreNodeIndices;
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT) {
            coreNodeIndices.push_back(i);
        }
    }
    
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part != ThermalNodePartType::TURN) continue;
        
        const auto& turnNode = _nodes[i];
        
        // Determine if this is inner or outer surface node based on name
        bool isInnerNode = turnNode.name.find("_Inner") != std::string::npos;
        bool isOuterNode = turnNode.name.find("_Outer") != std::string::npos;
        
        // Inner surface nodes: check RADIAL_OUTER quadrant for contact with core's inner surface
        if (isInnerNode) {
            auto* qOuter = turnNode.getQuadrant(ThermalNodeFace::RADIAL_OUTER);
            if (THERMAL_DEBUG && qOuter) {
                double limitX = qOuter->limitCoordinates[0];
                double limitY = qOuter->limitCoordinates[1];
                double limitRadialPos = std::sqrt(limitX*limitX + limitY*limitY);
                double distToInnerCore = limitRadialPos - windingWindowInnerRadius;
                std::cout << "Inner turn node " << turnNode.name << ": limitPos=[" << limitX << "," << limitY 
                          << "], radialPos=" << limitRadialPos << ", distToCore=" << distToInnerCore << std::endl;
            }
            if (qOuter) {
                // Use limitCoordinates for accurate surface position
                double limitX = qOuter->limitCoordinates[0];
                double limitY = qOuter->limitCoordinates[1];
                double limitRadialPos = std::sqrt(limitX*limitX + limitY*limitY);
                
                // Inner node conducts to core's inner surface (windingWindowInnerRadius)
                double distToInnerCore = limitRadialPos - windingWindowInnerRadius;
                
                if (std::abs(distToInnerCore) <= minConductionDist) {
                    size_t closestCoreIdx = 0;
                    double minDist = 1e9;
                    
                    for (size_t coreIdx : coreNodeIndices) {
                        // Use core's RADIAL_INNER limitCoordinates (facing toward winding window)
                        auto* coreQuadrant = _nodes[coreIdx].getQuadrant(ThermalNodeFace::RADIAL_INNER);
                        double coreX = coreQuadrant ? coreQuadrant->limitCoordinates[0] : _nodes[coreIdx].physicalCoordinates[0];
                        double coreY = coreQuadrant ? coreQuadrant->limitCoordinates[1] : _nodes[coreIdx].physicalCoordinates[1];
                        
                        double dx = limitX - coreX;
                        double dy = limitY - coreY;
                        double dist = std::sqrt(dx*dx + dy*dy);
                        if (dist < minDist) {
                            minDist = dist;
                            closestCoreIdx = coreIdx;
                        }
                    }
                    
                    ThermalResistanceElement r;
                    r.nodeFromId = i;
                    r.quadrantFrom = ThermalNodeFace::RADIAL_OUTER;  // Turn's outer face
                    r.nodeToId = closestCoreIdx;
                    r.quadrantTo = ThermalNodeFace::RADIAL_INNER;    // Core's inner face
                    r.type = HeatTransferType::CONDUCTION;

                    if (!turnNode.turnDescriptionIndex.has_value()) {
                        throw std::runtime_error("Temperature::createTurnToCoreConnections: Turn node " +
                                                 turnNode.name + " is missing turnDescriptionIndex.");
                    }
                    int turnIdx = static_cast<int>(turnNode.turnDescriptionIndex.value());

                    // Copper conduction: from turn node center to surface
                    // Node is at wire surface, so conduction length is half the turn's width
                    double turnWidth = turnNode.dimensions.width;
                    double copperLength = turnWidth / 2.0;
                    double copperResistance = ThermalResistance::calculateConductionResistance(
                        copperLength, qOuter->thermalConductivity, qOuter->surfaceArea);
                    
                    // Insulation/enamel resistance.
                    // getInsulationLayerThermalResistance(turnIdx, -1, …) already returns the
                    // wire's coating/enamel resistance (computed from the wire's coating
                    // thickness & conductivity), so the coating must NOT be added a second
                    // time via WireCoatingUtils — doing so double-counted the enamel and
                    // over-insulated the turn-to-core path.
                    double enamelResistance = getInsulationLayerThermalResistance(turnIdx, -1, qOuter->surfaceArea);

                    double totalResistance = copperResistance + enamelResistance;
                    r.resistance = totalResistance;
                    
                    // Add turn-to-core insulation from config if enabled
                    if (_config.useTurnToCoreInsulation && _config.turnToCoreInsulationThickness > 0) {
                        r.addInsulationLayer(
                            _config.turnToCoreInsulationThickness,
                            _config.turnToCoreInsulationConductivity,
                            "turn_to_core_insulation",
                            "Insulation between turn and core from config"
                        );
                        r.resistance += r.calculateTotalInsulationResistance(qOuter->surfaceArea);
                    }
                    
                    _resistances.push_back(r);
                }
            }
        }
        
        // Outer surface nodes: check RADIAL_INNER quadrant for contact with core's outer surface
        if (isOuterNode) {
            auto* qInner = turnNode.getQuadrant(ThermalNodeFace::RADIAL_INNER);
            if (THERMAL_DEBUG && qInner) {
                double limitX = qInner->limitCoordinates[0];
                double limitY = qInner->limitCoordinates[1];
                double limitRadialPos = std::sqrt(limitX*limitX + limitY*limitY);
                double distToOuterCore = windingWindowOuterRadius - limitRadialPos;
                std::cout << "Outer turn node " << turnNode.name << ": limitPos=[" << limitX << "," << limitY 
                          << "], radialPos=" << limitRadialPos << ", distToCore=" << distToOuterCore << std::endl;
            }
            if (qInner) {
                // Use limitCoordinates for accurate surface position
                double limitX = qInner->limitCoordinates[0];
                double limitY = qInner->limitCoordinates[1];
                double limitRadialPos = std::sqrt(limitX*limitX + limitY*limitY);
                
                // Outer node conducts to core's outer surface (windingWindowOuterRadius)
                double distToOuterCore = windingWindowOuterRadius - limitRadialPos;
                
                if (std::abs(distToOuterCore) <= minConductionDist) {
                    size_t closestCoreIdx = 0;
                    double minDist = 1e9;
                    
                    for (size_t coreIdx : coreNodeIndices) {
                        // Use core's RADIAL_OUTER limitCoordinates (facing away from center)
                        auto* coreQuadrant = _nodes[coreIdx].getQuadrant(ThermalNodeFace::RADIAL_OUTER);
                        double coreX = coreQuadrant ? coreQuadrant->limitCoordinates[0] : _nodes[coreIdx].physicalCoordinates[0];
                        double coreY = coreQuadrant ? coreQuadrant->limitCoordinates[1] : _nodes[coreIdx].physicalCoordinates[1];
                        
                        double dx = limitX - coreX;
                        double dy = limitY - coreY;
                        double dist = std::sqrt(dx*dx + dy*dy);
                        if (dist < minDist) {
                            minDist = dist;
                            closestCoreIdx = coreIdx;
                        }
                    }
                    
                    ThermalResistanceElement r;
                    r.nodeFromId = i;
                    r.quadrantFrom = ThermalNodeFace::RADIAL_INNER;  // Turn's inner face (toward center)
                    r.nodeToId = closestCoreIdx;
                    r.quadrantTo = ThermalNodeFace::RADIAL_OUTER;     // Core's outer face (away from center)
                    r.type = HeatTransferType::CONDUCTION;

                    if (!turnNode.turnDescriptionIndex.has_value()) {
                        throw std::runtime_error("Temperature::createTurnToCoreConnections: Turn node " +
                                                 turnNode.name + " is missing turnDescriptionIndex.");
                    }
                    int turnIdx = static_cast<int>(turnNode.turnDescriptionIndex.value());
                    
                    // Copper conduction: from turn node center to surface
                    double turnWidth = turnNode.dimensions.width;
                    double copperLength = turnWidth / 2.0;
                    double copperResistance = ThermalResistance::calculateConductionResistance(
                        copperLength, qInner->thermalConductivity, qInner->surfaceArea);
                    
                    // Insulation/enamel resistance (see note above: do NOT also add the
                    // WireCoatingUtils coating term — getInsulationLayerThermalResistance
                    // already accounts for the wire coating, and adding both double-counts it).
                    double enamelResistance = getInsulationLayerThermalResistance(turnIdx, -1, qInner->surfaceArea);

                    double totalResistance = copperResistance + enamelResistance;
                    r.resistance = totalResistance;
                    
                    // Add turn-to-core insulation from config if enabled
                    if (_config.useTurnToCoreInsulation && _config.turnToCoreInsulationThickness > 0) {
                        r.addInsulationLayer(
                            _config.turnToCoreInsulationThickness,
                            _config.turnToCoreInsulationConductivity,
                            "turn_to_core_insulation",
                            "Insulation between turn and core from config"
                        );
                        r.resistance += r.calculateTotalInsulationResistance(qInner->surfaceArea);
                    }
                    
                    _resistances.push_back(r);
                }
            }
        }
    }
    
}

// ============================================================================
// Convection Connections - Exposed Quadrant Detection
// ============================================================================

void Temperature::createConvectionConnections() {
    size_t ambientIdx = _nodes.size() - 1;
    
    // Extract wire properties locally for convection calculations
    // IMP-3: Use cached member variables
    double wireWidth = _wireWidth;
    
    
    // Get convection coefficient
    double surfaceTemp = _config.ambientTemperature + kConvection_InitialDeltaT;
    double h_conv;
    
    if (_config.includeForcedConvection) {
        h_conv = ThermalResistance::calculateForcedConvectionCoefficient(
            _config.airVelocity, wireWidth, _config.ambientTemperature);
    } else {
        h_conv = ThermalResistance::calculateNaturalConvectionCoefficient(
            surfaceTemp, _config.ambientTemperature, wireWidth, SurfaceOrientation::VERTICAL);
    }
    
    // NOTE: h_conv is now PURE convection. Radiation used to be lumped in here
    // (h_conv += h_rad), but that made it a no-op: recalculateConvectionResistances
    // recomputes a pure-convection coefficient every iteration and overwrote the lumped
    // value, so radiation silently vanished from the converged solution. Radiation is now
    // modelled as its own parallel path below.

    // IMP-4: Dispatch to geometry-specific method
    if (_isToroidal) {
        createToroidalConvectionConnections(ambientIdx, h_conv);
    } else if (_isPlanar) {
        createPlanarConvectionConnections(ambientIdx, h_conv);
    } else {
        createConcentricConvectionConnections(ambientIdx, h_conv);
    }

    // Radiation as SEPARATE parallel paths, split by what each surface actually faces:
    //
    //   1. Exposed TURN surfaces -> the ferrite CORE part they face (NOT ambient). Inside the
    //      winding window a turn sees hot core across the window, so the NET exchange is modest.
    //      Radiating winding surfaces straight to ambient (a previous approach) grossly
    //      over-counted cooling — it applied view-factor-1 room radiation to surfaces that see
    //      ferrite, not the room.
    //
    //   2. Exposed CORE surfaces -> AMBIENT (ABT #461). The core's yokes, lateral legs and a
    //      toroid's outer surface are the component's outer envelope: they see the room, and at
    //      the temperatures a loss-loaded component reaches, radiation to the room is not a
    //      correction but the DOMINANT term — h_rad = eps*sigma*(Ts^2+Ta^2)(Ts+Ta) is ~27 W/m2K
    //      at 400 C and ~80 W/m2K at 766 C against ~10 W/m2K of natural convection. Before this
    //      path existed the model was convection-only to ambient, which is why it reported 766 C
    //      core / 1775 C hot turn on a 21 W E 25/13/7 whose Icepak reference is 388-485 C core /
    //      524 C turn (an energy balance with radiation lands at 316-371 C surface; see #461).
    //      The set of radiating faces is exactly the faces the model itself already treats as
    //      exposed — those with a convection resistor to ambient — so coverage/adiabatic-symmetry
    //      decisions are made once, by the convection builder. The CENTRAL column is excluded:
    //      it faces the winding across the window, not the room (its radiative exchange with the
    //      winding is path 1's other endpoint).
    //
    // Both paths are RADIATION-typed resistors; the iterative solver
    // (recalculateConvectionResistances) updates h_rad from BOTH endpoint temperatures.
    if (_config.includeRadiation) {
        std::vector<size_t> coreNodeIndices;
        for (size_t ci = 0; ci < _nodes.size(); ++ci) {
            const auto part = _nodes[ci].part;
            if (part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
                part == ThermalNodePartType::CORE_LATERAL_COLUMN ||
                part == ThermalNodePartType::CORE_TOP_YOKE ||
                part == ThermalNodePartType::CORE_BOTTOM_YOKE ||
                part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT) {
                coreNodeIndices.push_back(ci);
            }
        }

        // What a CONCENTRIC turn's exposed surface actually faces is set by where its wrap runs:
        // the two segments along the column DEPTH pass through the core windows and see ferrite,
        // the two segments along the column WIDTH run across the core's front/back and see the
        // room. So a turn's radiating area is split by the in-window fraction depth/(width+depth)
        // between the two paths — the window-facing share exchanges with the nearest core part,
        // the rest radiates straight to ambient (ABT #461: sending ALL of it to the core pumped
        // the front/back share into the ferrite and denied the winding its direct escape to the
        // room). The 2D section cannot see this out-of-plane split, so it comes from the wound
        // column's own aspect ratio. Toroidal and planar keep the whole area on the core path:
        // planar turns sit almost entirely inside the window, and the toroidal exposure model is
        // its own question (tracked in #461), not silently flipped here.
        double windowFacingFraction = 1.0;
        if (_isToroidal) {
            // A wound toroid's convection-exposed winding surfaces are its outer periphery and
            // top/bottom faces — they see the ROOM. The bore is a near-isothermal cavity (turns
            // facing turns at winding temperature): its wall reaches the room only through the two
            // openings, with the view factor the builder stores on each bore resistor
            // (roomViewFactor, ABT #1735), and its exchange with itself nets ~zero; and
            // the core is covered by the winding precisely where a turn could otherwise face it.
            // Radiating exposed toroidal surfaces at the core (the pre-#527 behaviour) pumped
            // winding heat into a body those surfaces do not see.
            windowFacingFraction = 0.0;
        }
        if (!_isToroidal && !_isPlanar) {
            windowFacingFraction = inWindowFraction();
        }

        if (!coreNodeIndices.empty()) {
            const size_t existingResistorCount = _resistances.size();
            for (size_t k = 0; k < existingResistorCount; ++k) {
                // Copy (not reference): push_back below may reallocate _resistances.
                const ThermalResistanceElement convectionResistor = _resistances[k];
                // The winding's exposed skin: bare turn surfaces AND the insulation wrap that
                // covers a wound-and-wrapped winding (ABT #461: on wrapped designs the insulation
                // IS the outer surface — without it the winding had no radiative path at all).
                // Both follow the same window/room split below: the wrap sees ferrite through the
                // windows exactly where the turns beneath it would.
                const auto sourcePart = convectionResistor.nodeFromId < _nodes.size()
                    ? _nodes[convectionResistor.nodeFromId].part
                    : ThermalNodePartType::AMBIENT;
                const bool isExposedWindingSurface =
                    convectionResistor.nodeToId == ambientIdx && convectionResistor.area > 0 &&
                    (sourcePart == ThermalNodePartType::TURN ||
                     sourcePart == ThermalNodePartType::INSULATION_LAYER) &&
                    (convectionResistor.type == HeatTransferType::NATURAL_CONVECTION ||
                     convectionResistor.type == HeatTransferType::FORCED_CONVECTION);
                if (!isExposedWindingSurface) continue;

                // Find the nearest core node ("opposite ferrite core part").
                const auto& sourceNode = _nodes[convectionResistor.nodeFromId];
                size_t nearestCoreIdx = coreNodeIndices[0];
                double bestDistanceSquared = std::numeric_limits<double>::max();
                for (size_t ci : coreNodeIndices) {
                    double distanceSquared = 0.0;
                    const size_t dims = std::min(sourceNode.physicalCoordinates.size(),
                                                 _nodes[ci].physicalCoordinates.size());
                    for (size_t d = 0; d < dims; ++d) {
                        double diff = sourceNode.physicalCoordinates[d] - _nodes[ci].physicalCoordinates[d];
                        distanceSquared += diff * diff;
                    }
                    if (distanceSquared < bestDistanceSquared) {
                        bestDistanceSquared = distanceSquared;
                        nearestCoreIdx = ci;
                    }
                }

                // ABT #838: the emissivity of THIS surface, not one value for the whole part.
                // An insulation wrap is the dark matte dielectric the 0.9 default describes; so
                // is enamelled wire. A turn whose winding declares NO coating is bare metal, and
                // rolled copper radiates ~0.07 -- better than an order of magnitude less. Read
                // from the winding's own wire record: absent coating is what MAS says about the
                // wire, not a value invented here.
                double surfaceEmissivity = _config.surfaceEmissivity;
                if (sourcePart == ThermalNodePartType::TURN && sourceNode.windingIndex) {
                    auto wirePropsIt = _perWindingWireProps.find(sourceNode.windingIndex.value());
                    if (wirePropsIt != _perWindingWireProps.end()) {
                        // MAS says "bare" with a coating record of type BARE (this is how every
                        // foil winding in the corpus is written), and an absent coating says the
                        // same thing. Both are the metal surface; anything else -- enamel, served,
                        // insulated, extruded -- is the dark matte dielectric.
                        const auto& coating = wirePropsIt->second.wireCoating;
                        const bool isBareMetal =
                            !coating || (coating->get_type() &&
                                         coating->get_type().value() == InsulationWireCoatingType::BARE);
                        if (isBareMetal) {
                            surfaceEmissivity = ThermalDefaults::kRadiation_BareCopperEmissivity;
                        }
                    }
                }

                // Initial guess: surface at surfaceTemp, core at ambient. The iterative
                // solver replaces this with both converged endpoint temperatures.
                double h_rad = ThermalResistance::calculateRadiationCoefficient(
                    surfaceTemp, _config.ambientTemperature, surfaceEmissivity);
                if (h_rad <= 0) continue;

                // Split the turn's radiating area by what each share of the wrap faces.
                double nodeWindowFacingFraction =
                    _ringTopology ? ringWindowShare(sourceNode, convectionResistor.quadrantFrom)
                    : (!_isToroidal && !_isPlanar) ? inWindowFraction(sourceNode) : windowFacingFraction;
                double coreFacingArea = convectionResistor.area * nodeWindowFacingFraction;
                double roomFacingArea = convectionResistor.area - coreFacingArea;
                // ABT #1735: a surface lining a cavity (a toroid's bore) reaches the room only
                // through the cavity's openings; the rest of its view is its own wall.
                if (convectionResistor.roomViewFactor) {
                    roomFacingArea *= convectionResistor.roomViewFactor.value();
                }

                if (coreFacingArea > 0 && !_ringTopology) {   // a ring's window share radiates through its window links
                    ThermalResistanceElement radiationResistor;
                    radiationResistor.nodeFromId = convectionResistor.nodeFromId;
                    radiationResistor.quadrantFrom = convectionResistor.quadrantFrom;
                    radiationResistor.nodeToId = nearestCoreIdx;
                    radiationResistor.quadrantTo = ThermalNodeFace::NONE;
                    radiationResistor.type = HeatTransferType::RADIATION;
                    radiationResistor.emissivity = surfaceEmissivity;
                    radiationResistor.area = coreFacingArea;
                    radiationResistor.orientation = convectionResistor.orientation;
                    radiationResistor.resistance = 1.0 / (h_rad * coreFacingArea);
                    _resistances.push_back(radiationResistor);
                }
                if (roomFacingArea > 0) {
                    ThermalResistanceElement radiationResistor;
                    radiationResistor.nodeFromId = convectionResistor.nodeFromId;
                    radiationResistor.quadrantFrom = convectionResistor.quadrantFrom;
                    radiationResistor.nodeToId = ambientIdx;
                    radiationResistor.quadrantTo = ThermalNodeFace::NONE;
                    radiationResistor.type = HeatTransferType::RADIATION;
                    radiationResistor.emissivity = surfaceEmissivity;
                    radiationResistor.area = roomFacingArea;
                    radiationResistor.orientation = convectionResistor.orientation;
                    radiationResistor.resistance = 1.0 / (h_rad * roomFacingArea);
                    _resistances.push_back(radiationResistor);
                }
            }
        }

        // Path 2 (ABT #461): exposed CORE surfaces radiate to AMBIENT, in parallel with their
        // convection. Same surfaces, same areas — one exposure decision, made by the convection
        // builder. Initial coefficient from the same initial-guess surface temperature; the
        // solve loop replaces it with the converged endpoint temperatures each iteration.
        {
            const size_t existingResistorCount = _resistances.size();
            for (size_t k = 0; k < existingResistorCount; ++k) {
                // Copy (not reference): push_back below may reallocate _resistances.
                const ThermalResistanceElement convectionResistor = _resistances[k];
                if (convectionResistor.nodeToId != ambientIdx || convectionResistor.area <= 0 ||
                    convectionResistor.nodeFromId >= _nodes.size()) {
                    continue;
                }
                if (convectionResistor.type != HeatTransferType::NATURAL_CONVECTION &&
                    convectionResistor.type != HeatTransferType::FORCED_CONVECTION) {
                    continue;
                }
                const auto part = _nodes[convectionResistor.nodeFromId].part;
                const bool isOuterCoreSurface =
                    part == ThermalNodePartType::CORE_LATERAL_COLUMN ||
                    part == ThermalNodePartType::CORE_TOP_YOKE ||
                    part == ThermalNodePartType::CORE_BOTTOM_YOKE ||
                    part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT ||
                    // ABT #1816: the bobbin's exposed plastic radiates to the room like the ferrite does (it had
                    // convection only).
                    part == ThermalNodePartType::BOBBIN_TOP_YOKE ||
                    part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE ||
                    part == ThermalNodePartType::BOBBIN_CENTRAL_COLUMN;
                if (!isOuterCoreSurface) continue;

                double h_rad = ThermalResistance::calculateRadiationCoefficient(
                    surfaceTemp, _config.ambientTemperature, _config.surfaceEmissivity);
                if (h_rad <= 0) continue;

                ThermalResistanceElement radiationResistor;
                radiationResistor.nodeFromId = convectionResistor.nodeFromId;
                radiationResistor.quadrantFrom = convectionResistor.quadrantFrom;
                radiationResistor.nodeToId = ambientIdx;
                radiationResistor.quadrantTo = ThermalNodeFace::NONE;
                radiationResistor.type = HeatTransferType::RADIATION;
                // ABT #1735: bare ferrite lining a toroid's bore reaches the room only through the
                // bore's openings.
                double roomFacingArea = convectionResistor.area;
                if (convectionResistor.roomViewFactor) {
                    roomFacingArea *= convectionResistor.roomViewFactor.value();
                }
                if (!(roomFacingArea > 0)) continue;
                radiationResistor.area = roomFacingArea;
                radiationResistor.orientation = convectionResistor.orientation;
                radiationResistor.resistance = 1.0 / (h_rad * roomFacingArea);
                _resistances.push_back(radiationResistor);
            }
        }
    }

    // ABT #1454: exposed winding faces that look at the core across the window conduct their
    // in-window share across the air gap (after radiation, which keeps the full exposed area).
    if (!_isToroidal && !_isPlanar && !_config.coreOnly) {
        if (_ringTopology) {
            createRingWindowConnections(ambientIdx);
        } else {
            createWindingToCoreAcrossWindowConnections(ambientIdx);
            if (_lateralPlacement) {
                createLateralAcrossWindowConnections(ambientIdx);
            }
        }
    }
}

// IMP-4: Toroidal convection connections
void Temperature::createToroidalConvectionConnections(size_t ambientIdx, double h_conv) {
    auto core = _magnetic.get_core();
    auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    double coreInnerR = dimensions["B"] / 2.0;
    double coreOuterR = dimensions["A"] / 2.0;

    bool hasInsulationLayers = false;
    bool hasOuterInsulationLayers = false;
    for (size_t i = 0; i < _nodes.size(); i++) {
        if (_nodes[i].part == ThermalNodePartType::INSULATION_LAYER) {
            hasInsulationLayers = true;
            // An IL node is on the OUTER side of the toroid if its position is beyond the
            // core OD. (Contiguous toroidals skip outer-side IL creation, so this stays
            // false there, allowing outer turns to convect to ambient directly.)
            double ilX = _nodes[i].physicalCoordinates[0];
            double ilY = _nodes[i].physicalCoordinates[1];
            double ilR = std::sqrt(ilX*ilX + ilY*ilY);
            if (ilR > coreOuterR) hasOuterInsulationLayers = true;
        }
    }

    // ABT #1735 (Alf 2026-10-11): every toroid surface convects with its OWN orientation and
    // boundary-layer length, through the existing law (ThermalResistance::
    // calculateNaturalConvectionCoefficient). The rim and the bore are vertical cylinders whose
    // boundary layer runs the wound body's height (C + 2t); the two annular faces are horizontal
    // plates, the top one hot-facing-up and the bottom one hot-facing-down, with L = area /
    // perimeter of the annulus, (R_out - R_in)/2. They used to be one lumped resistor per node,
    // evaluated as VERTICAL with L = the processed core height, which for a toroid is the OD.
    // The lengths are set here once; recalculateConvectionResistances re-reads them.
    const HeatTransferType ambientConvectionType = _config.includeForcedConvection ?
                                                   HeatTransferType::FORCED_CONVECTION :
                                                   HeatTransferType::NATURAL_CONVECTION;
    auto addConvectionToAmbient = [&](size_t nodeIdx, ThermalNodeFace face, double area,
                                      SurfaceOrientation orientation, double characteristicLength) -> ThermalResistanceElement& {
        if (!(characteristicLength > 0)) {
            throw std::runtime_error("Temperature::createToroidalConvectionConnections: surface of node " +
                                     _nodes[nodeIdx].name + " has a non-positive characteristic length (" +
                                     std::to_string(characteristicLength) + " m).");
        }
        ThermalResistanceElement r;
        r.nodeFromId = nodeIdx;
        r.quadrantFrom = face;
        r.nodeToId = ambientIdx;
        r.quadrantTo = ThermalNodeFace::NONE;
        r.type = ambientConvectionType;
        r.orientation = orientation;
        r.characteristicLength = characteristicLength;
        r.area = area;
        r.resistance = 1.0 / (h_conv * area);
        _resistances.push_back(r);
        return _resistances.back();
    };
    // A vertical cylinder of the given area plus an annular-face area split equally between the
    // top and the bottom face. A bore cylinder (cylinderRoomViewFactor set) looks at the room only
    // through the bore's two openings; its radiation path reads that fraction
    // (createConvectionConnections). Rim cylinders and annular faces face the room openly.
    auto addCylinderAndFaces = [&](size_t nodeIdx, ThermalNodeFace face, double cylinderArea, double cylinderHeight,
                                   double facesArea, double faceLength, std::optional<double> cylinderRoomViewFactor) {
        if (cylinderArea > 0) {
            auto& cylinder = addConvectionToAmbient(nodeIdx, face, cylinderArea, SurfaceOrientation::VERTICAL, cylinderHeight);
            cylinder.roomViewFactor = cylinderRoomViewFactor;
        }
        if (facesArea > 0) {
            addConvectionToAmbient(nodeIdx, face, facesArea / 2.0, SurfaceOrientation::HORIZONTAL_TOP, faceLength);
            addConvectionToAmbient(nodeIdx, face, facesArea / 2.0, SurfaceOrientation::HORIZONTAL_BOTTOM, faceLength);
        }
    };
    // Wound-body envelope, shared by the turns' envelope and the bare core between them.
    double envelopeHeight = 0.0;
    double envelopeFaceLength = 0.0;
    // ABT #1735: the bore of the wound body (radius innerEnvelopeR, height envelopeHeight) sees the
    // room only through its two openings. Every surface lining it -- the bore-side turns' envelope
    // and the bare ferrite between them -- radiates to the room with this view factor; the rest of
    // its view is the bore's own wall, a near-isothermal cavity with ~zero net exchange.
    double envelopeBoreViewFactor = 0.0;

    // ---- Envelope-based ambient interface for the wound toroid (ABT #906) ----
    // A packed toroidal winding presents its ENVELOPE to the air: the outer cylinder
    // of the wound body, its two annular faces, and the cylinder lining the core
    // hole. It does NOT present each wire's developed surface: the crevices between
    // adjacent turns, between layers, and between the winding and the core sit
    // inside the stagnant boundary layer (see kConvection_StagnantAirGap) and
    // exchange heat by conduction, not by convection to ambient. The previous
    // per-face exposure model connected up to three quarter-developed-surface faces
    // per turn to ambient (~3.5x the physical envelope on a small toroid, predicting
    // a ~2.5x-too-low temperature rise), and its binary per-face blocking could not
    // represent a half-filled outer layer either (every turn under it counted as
    // fully covered — overshooting the other way). Instead, the envelope area is
    // computed once from the wound-body dimensions and divided equally among the
    // turn nodes that form each boundary; the solver's per-iteration recalculation
    // keeps h consistent because it recomputes resistance from each element's area.
    {
        double axialLength = 0.0;
        if (dimensions.count("C") && dimensions["C"] > 0) {
            axialLength = dimensions["C"];
        }
        else {
            throw std::runtime_error("Temperature::createToroidalConvectionConnections: toroidal shape is "
                                     "missing dimension C (axial height), required for the winding envelope.");
        }

        std::vector<size_t> outerBoundaryNodes;
        std::vector<size_t> holeBoundaryNodes;
        double outerEnvelopeR = coreOuterR;
        double innerEnvelopeR = coreInnerR;
        double maximumTurnDimension = 0.0;
        for (size_t i = 0; i < _nodes.size(); i++) {
            if (_nodes[i].part != ThermalNodePartType::TURN) continue;
            const auto& node = _nodes[i];
            double nodeR = std::hypot(node.physicalCoordinates[0], node.physicalCoordinates[1]);
            double nodeMaxDim = std::max(node.dimensions.width, node.dimensions.height);
            maximumTurnDimension = std::max(maximumTurnDimension, nodeMaxDim);

            // Preserve the insulation-layer gating of the previous model: when
            // insulation layers wrap a side, the IL nodes own that side's convection
            // (created below) and the turns under them must not also convect.
            bool turnIsOuterSide = !node.isInnerTurn;
            if (hasInsulationLayers && !(turnIsOuterSide && !hasOuterInsulationLayers)) continue;

            if (turnIsOuterSide) {
                outerBoundaryNodes.push_back(i);
                outerEnvelopeR = std::max(outerEnvelopeR, nodeR + nodeMaxDim / 2.0);
            }
            else {
                holeBoundaryNodes.push_back(i);
                innerEnvelopeR = std::min(innerEnvelopeR, nodeR - nodeMaxDim / 2.0);
            }
        }

        // The wound body is the core axial height plus one wire on each face.
        envelopeHeight = axialLength + 2.0 * maximumTurnDimension;
        envelopeFaceLength = (outerEnvelopeR - innerEnvelopeR) / 2.0;
        envelopeBoreViewFactor = ThermalResistance::calculateCylinderWallToOpeningsViewFactor(innerEnvelopeR, envelopeHeight);
        double outerCylinderArea = 2.0 * std::numbers::pi * outerEnvelopeR * envelopeHeight;
        double holeCylinderArea = 2.0 * std::numbers::pi * innerEnvelopeR * envelopeHeight;
        double annularFacesArea = 2.0 * std::numbers::pi * (outerEnvelopeR * outerEnvelopeR - innerEnvelopeR * innerEnvelopeR);

        // Angular coverage of a boundary group: a sector-wound toroid's envelope only
        // exists over the wound arc, so the full-circle areas above are scaled by the
        // fraction of the circle the group actually covers. Each turn covers its own
        // angular width plus half a stagnant gap on each side (crevices narrower than
        // kConvection_StagnantAirGap are part of the envelope, not open air); the
        // covered arcs are merged and summed. A fully wound toroid merges to 1.0.
        auto boundaryCoverage = [&](const std::vector<size_t>& boundaryNodes) {
            if (boundaryNodes.empty()) return 0.0;
            std::vector<std::pair<double, double>> arcs;
            for (size_t i : boundaryNodes) {
                const auto& node = _nodes[i];
                double nodeR = std::hypot(node.physicalCoordinates[0], node.physicalCoordinates[1]);
                if (nodeR <= 0) continue;
                double nodeMaxDim = std::max(node.dimensions.width, node.dimensions.height);
                double halfWidth = (nodeMaxDim + ThermalDefaults::kConvection_StagnantAirGap) / 2.0 / nodeR;
                double angle = std::atan2(node.physicalCoordinates[1], node.physicalCoordinates[0]);
                // Normalize the arc start into [0, 2*pi)
                double start = angle - halfWidth;
                start = std::fmod(std::fmod(start, 2.0 * std::numbers::pi) + 2.0 * std::numbers::pi, 2.0 * std::numbers::pi);
                arcs.push_back({start, 2.0 * halfWidth});
            }
            if (arcs.empty()) return 0.0;
            std::sort(arcs.begin(), arcs.end());
            // Merge [start, start+length) arcs on the circle (wrap-around handled by
            // clamping the total to a full circle).
            double covered = 0.0;
            double currentStart = arcs[0].first;
            double currentEnd = arcs[0].first + arcs[0].second;
            for (size_t k = 1; k < arcs.size(); ++k) {
                if (arcs[k].first <= currentEnd) {
                    currentEnd = std::max(currentEnd, arcs[k].first + arcs[k].second);
                }
                else {
                    covered += currentEnd - currentStart;
                    currentStart = arcs[k].first;
                    currentEnd = arcs[k].first + arcs[k].second;
                }
            }
            covered += currentEnd - currentStart;
            return std::min(1.0, covered / (2.0 * std::numbers::pi));
        };
        double outerCoverage = boundaryCoverage(outerBoundaryNodes);
        double holeCoverage = boundaryCoverage(holeBoundaryNodes);

        auto connectBoundaryNodes = [&](const std::vector<size_t>& boundaryNodes, double cylinderArea,
                                        double facesArea, ThermalNodeFace face) {
            if (boundaryNodes.empty() || cylinderArea + facesArea <= 0) return;
            double cylinderShare = cylinderArea / boundaryNodes.size();
            double facesShare = facesArea / boundaryNodes.size();
            const std::optional<double> cylinderRoomViewFactor =
                face == ThermalNodeFace::RADIAL_INNER ? std::optional<double>(envelopeBoreViewFactor) : std::nullopt;
            for (size_t i : boundaryNodes) {
                size_t first = _resistances.size();
                addCylinderAndFaces(i, face, cylinderShare, envelopeHeight, facesShare, envelopeFaceLength, cylinderRoomViewFactor);
                auto* q = _nodes[i].getQuadrant(face);
                if (q && q->coating.has_value()) {
                    for (size_t k = first; k < _resistances.size(); ++k) {
                        _resistances[k].resistance +=
                            WireCoatingUtils::calculateCoatingResistance(q->coating.value(), _resistances[k].area);
                    }
                }
            }
        };

        // Each boundary carries its cylinder plus half of the two annular faces
        // (the top/bottom of the wound body span from the hole to the outer rim;
        // splitting them between the two boundary node groups keeps the total right),
        // scaled by the angular fraction of the circle that boundary actually covers.
        connectBoundaryNodes(outerBoundaryNodes, outerCylinderArea * outerCoverage, annularFacesArea / 2.0 * outerCoverage,
                             ThermalNodeFace::RADIAL_OUTER);
        connectBoundaryNodes(holeBoundaryNodes, holeCylinderArea * holeCoverage, annularFacesArea / 2.0 * holeCoverage,
                             ThermalNodeFace::RADIAL_INNER);
    }

        
    // ---- Exposed core surface of a wound toroid (ABT #1735) ----
    // The core between the turns is bare ferrite looking at the room. The envelope above hands
    // the turns only the share of the wound-body surface their own arcs cover (outerCoverage /
    // holeCoverage), so the uncovered remainder MUST be the core's, or it is in nobody's books.
    // The previous builder blocked a whole segment face as soon as one turn rested on it (and a
    // face a turn conducted into was skipped as well), so a sparsely wound toroid -- 10 turns on
    // a T 20/10/7 -- lost ~80% of its surface to ambient and ran several times hotter than the
    // same core bare. Coverage is now partial and per face, measured with exactly the arc the
    // envelope uses for a turn: its largest dimension plus one stagnant gap, as an angle at the
    // turn's own radius. Each segment face convects its uncovered fraction; the two annular faces
    // (absent from the old model even for a bare core) convect theirs too, covered where the
    // turns cross them radially -- a strip of width (d + gap) whose angular share is taken at
    // the annulus mean radius.
    // When insulation layers are present, a full-circle layer wraps the core (partial-arc
    // separators create no nodes, see createInsulationLayerNodes), so the core's bare surface
    // sees the WRAP, not the room: it conducts across the air gap the turns hold open between
    // core and tape, into the wrap layer nearest the core, and the outermost layer carries the
    // envelope to ambient (below). Without that gap path the core's only way out was through
    // the turns' contact strips -- ten turns on a T 20/10/7 -- however much bare ferrite faced
    // the tape a wire's diameter away.
    {
        const double twoPi = 2.0 * std::numbers::pi;
        const double stagnantGap = ThermalDefaults::kConvection_StagnantAirGap;
        const double coreHeight = dimensions["C"];
        const double annulusMeanR = (coreInnerR + coreOuterR) / 2.0;
        const size_t numberSegments = static_cast<size_t>(_config.toroidalSegments);
        if (numberSegments == 0) {
            throw std::runtime_error("Temperature::createToroidalConvectionConnections: toroidalSegments must be positive.");
        }
        const double segmentSpan = twoPi / numberSegments;

        // Angular arcs as [start, end) with 0 <= start < 2*pi; an arc crossing 2*pi is split.
        using Arc = std::pair<double, double>;
        auto addArc = [&](std::vector<Arc>& arcs, double centerAngle, double halfWidth) {
            double start = std::fmod(std::fmod(centerAngle - halfWidth, twoPi) + twoPi, twoPi);
            double end = start + 2.0 * halfWidth;
            if (2.0 * halfWidth >= twoPi) {
                arcs.push_back({0.0, twoPi});
            }
            else if (end > twoPi) {
                arcs.push_back({start, twoPi});
                arcs.push_back({0.0, end - twoPi});
            }
            else {
                arcs.push_back({start, end});
            }
        };
        auto mergeArcs = [](std::vector<Arc> arcs) {
            std::sort(arcs.begin(), arcs.end());
            std::vector<Arc> merged;
            for (const auto& arc : arcs) {
                if (!merged.empty() && arc.first <= merged.back().second) {
                    merged.back().second = std::max(merged.back().second, arc.second);
                }
                else {
                    merged.push_back(arc);
                }
            }
            return merged;
        };
        auto coveredFractionOfSegment = [&](const std::vector<Arc>& mergedArcs, double segmentStart) {
            double segmentEnd = segmentStart + segmentSpan;
            double covered = 0.0;
            for (const auto& arc : mergedArcs) {
                covered += std::max(0.0, std::min(arc.second, segmentEnd) - std::max(arc.first, segmentStart));
            }
            return std::clamp(covered / segmentSpan, 0.0, 1.0);
        };

        // Radial offset of the innermost wrap on each side (the tape that would lie on the core).
        double rimTapeOffset = std::numeric_limits<double>::max();
        double boreTapeOffset = std::numeric_limits<double>::max();
        for (const auto& ilNode : _nodes) {
            if (ilNode.part != ThermalNodePartType::INSULATION_LAYER) continue;
            double ilR = std::hypot(ilNode.physicalCoordinates[0], ilNode.physicalCoordinates[1]);
            if (ilNode.isInnerTurn) {
                boreTapeOffset = std::min(boreTapeOffset, coreInnerR - ilR);
            }
            else {
                rimTapeOffset = std::min(rimTapeOffset, ilR - coreOuterR);
            }
        }
        // Arcs where some turn lies between the core and that innermost wrap, at any layer: only
        // there does the wrap stand off the core. Between turns the wrap is a tensioned loop
        // around the core's cross-section, so it lies on the ferrite (a T 20/10/7 with 5 turns of
        // 0.5 mm wire: 6 mm pitch in the bore, >90% of the circumference has no turn under the
        // tape). The contact arcs above are the subset that rests on the core itself.
        std::vector<Arc> rimUnderTapeArcs, boreUnderTapeArcs, annulusUnderTapeArcs;
        std::vector<Arc> outerFaceArcs, boreFaceArcs, annulusArcs;
        for (size_t j = 0; j < _nodes.size(); j++) {
            if (_nodes[j].part != ThermalNodePartType::TURN) continue;
            double turnR = std::hypot(_nodes[j].physicalCoordinates[0], _nodes[j].physicalCoordinates[1]);
            if (turnR <= 0) continue;
            double turnMaxDim = std::max(_nodes[j].dimensions.width, _nodes[j].dimensions.height);
            double turnAngle = std::atan2(_nodes[j].physicalCoordinates[1], _nodes[j].physicalCoordinates[0]);
            double coveredWidth = turnMaxDim + stagnantGap;
            if (turnR > coreOuterR && turnR - coreOuterR < rimTapeOffset) {
                addArc(rimUnderTapeArcs, turnAngle, coveredWidth / 2.0 / turnR);
            }
            if (turnR < coreInnerR && coreInnerR - turnR < boreTapeOffset) {
                addArc(boreUnderTapeArcs, turnAngle, coveredWidth / 2.0 / turnR);
                addArc(annulusUnderTapeArcs, turnAngle, coveredWidth / 2.0 / annulusMeanR);
            }
            // Same surface-to-surface test as ABT #906: a turn rests on a face when its near
            // surface is within the stagnant gap of the core surface.
            if (turnR > coreOuterR && (turnR - turnMaxDim / 2.0) - coreOuterR < stagnantGap) {
                addArc(outerFaceArcs, turnAngle, coveredWidth / 2.0 / turnR);
            }
            if (turnR < coreInnerR && coreInnerR - (turnR + turnMaxDim / 2.0) < stagnantGap) {
                addArc(boreFaceArcs, turnAngle, coveredWidth / 2.0 / turnR);
                // Every turn crosses both annular faces between the bore and the rim.
                addArc(annulusArcs, turnAngle, coveredWidth / 2.0 / annulusMeanR);
            }
        }
        outerFaceArcs = mergeArcs(outerFaceArcs);
        boreFaceArcs = mergeArcs(boreFaceArcs);
        annulusArcs = mergeArcs(annulusArcs);
        // A turn resting on the core is under the wrap too, whatever its centre radius.
        rimUnderTapeArcs.insert(rimUnderTapeArcs.end(), outerFaceArcs.begin(), outerFaceArcs.end());
        boreUnderTapeArcs.insert(boreUnderTapeArcs.end(), boreFaceArcs.begin(), boreFaceArcs.end());
        annulusUnderTapeArcs.insert(annulusUnderTapeArcs.end(), annulusArcs.begin(), annulusArcs.end());
        rimUnderTapeArcs = mergeArcs(rimUnderTapeArcs);
        boreUnderTapeArcs = mergeArcs(boreUnderTapeArcs);
        annulusUnderTapeArcs = mergeArcs(annulusUnderTapeArcs);

        const double annularAreaPerSegment =
            2.0 * std::numbers::pi * (coreOuterR * coreOuterR - coreInnerR * coreInnerR) / numberSegments;
        if (!(coreHeight > 0) || !(annularAreaPerSegment > 0)) {
            throw std::runtime_error("Temperature::createToroidalConvectionConnections: toroidal core has a "
                                     "non-positive height or annulus; cannot build its exposed surface.");
        }

        // Bare ferrite between the turns is part of the wound body's surface: its cylinder share
        // takes the body's height and its annular share the body's face length.
        auto connectCoreSurface = [&](size_t nodeIdx, ThermalNodeFace face, double cylinderArea, double annulusArea) {
            const std::optional<double> cylinderRoomViewFactor =
                face == ThermalNodeFace::RADIAL_INNER ? std::optional<double>(envelopeBoreViewFactor) : std::nullopt;
            addCylinderAndFaces(nodeIdx, face, cylinderArea, envelopeHeight, annulusArea, envelopeFaceLength, cylinderRoomViewFactor);
        };

        // Bare core face -> the wrap layer nearest the core on that side. Where the wrap lies on
        // the ferrite (contactArea) the path is half the tape; where a turn under the tape holds
        // it off the core, add the air gap between the core surface and the tape.
        auto connectCoreSurfaceToWrap = [&](size_t coreIdx, double coreAngle, bool boreSide, double cylinderArea,
                                            double annulusArea, double contactArea) {
            double exposedArea = cylinderArea + annulusArea;
            if (exposedArea <= 0) return;
            size_t bestIdx = 0;
            double bestOffset = std::numeric_limits<double>::max();
            double bestAngleDifference = std::numeric_limits<double>::max();
            bool found = false;
            for (size_t k = 0; k < _nodes.size(); k++) {
                const auto& ilNode = _nodes[k];
                if (ilNode.part != ThermalNodePartType::INSULATION_LAYER || ilNode.isInnerTurn != boreSide) continue;
                double ilR = std::hypot(ilNode.physicalCoordinates[0], ilNode.physicalCoordinates[1]);
                double offset = boreSide ? coreInnerR - ilR : ilR - coreOuterR;
                double angleDifference = std::abs(std::atan2(ilNode.physicalCoordinates[1], ilNode.physicalCoordinates[0]) - coreAngle);
                if (angleDifference > std::numbers::pi) angleDifference = 2.0 * std::numbers::pi - angleDifference;
                // Innermost layer first, then the segment facing this one.
                bool better = !found || offset < bestOffset - 1e-9 ||
                              (std::abs(offset - bestOffset) <= 1e-9 && angleDifference < bestAngleDifference);
                if (better) {
                    found = true;
                    bestIdx = k;
                    bestOffset = offset;
                    bestAngleDifference = angleDifference;
                }
            }
            if (!found) {
                // A contiguous toroid has no rim-side wrap nodes (createInsulationLayerNodes skips
                // them); its rim is the turns' envelope, so the bare rim convects to the room.
                if (!boreSide) {
                    connectCoreSurface(coreIdx, ThermalNodeFace::RADIAL_OUTER, cylinderArea, annulusArea);
                    return;
                }
                throw std::runtime_error("Temperature::createToroidalConvectionConnections: the toroid has insulation "
                                         "layer nodes but none on the bore side to receive core segment " +
                                         _nodes[coreIdx].name + ".");
            }
            const auto& wrapNode = _nodes[bestIdx];
            double thickness = wrapNode.dimensions.width;
            double airGap = bestOffset - thickness / 2.0;
            double insulationK = wrapNode.quadrants[0].thermalConductivity;
            if (!(thickness > 0) || !(insulationK > 0)) {
                throw std::runtime_error("Temperature::createToroidalConvectionConnections: insulation layer node " +
                                         wrapNode.name + " has no thickness or conductivity.");
            }
            if (contactArea < 0 || contactArea > exposedArea * (1.0 + 1e-12)) {
                throw std::logic_error("Temperature::createToroidalConvectionConnections: core segment " +
                                       _nodes[coreIdx].name + " has a wrap contact area outside its exposed area.");
            }
            double liftedArea = std::max(0.0, exposedArea - contactArea);
            auto addPath = [&](double area, bool overAirGap) {
                if (area <= 0) return;
                ThermalResistanceElement r;
                r.nodeFromId = coreIdx;
                r.quadrantFrom = boreSide ? ThermalNodeFace::RADIAL_INNER : ThermalNodeFace::RADIAL_OUTER;
                r.nodeToId = bestIdx;
                r.quadrantTo = boreSide ? ThermalNodeFace::RADIAL_OUTER : ThermalNodeFace::RADIAL_INNER;
                r.type = HeatTransferType::CONDUCTION;
                r.area = area;
                // ABT #1816: the still air of a real clearance is kept apart and re-evaluated at its own temperature.
                r.setResistance(ConductionResistance(ThermalResistance::calculateConductionResistance(thickness / 2.0, insulationK, area)) +
                                    ((overAirGap && airGap > 0) ? ConductionResistance::flatAir(airGap, area) : ConductionResistance()),
                                gapAirThermalConductivity());
                _resistances.push_back(r);
            };
            addPath(contactArea, false);
            addPath(liftedArea, true);
        };

        for (size_t i = 0; i < _nodes.size(); i++) {
            if (_nodes[i].part != ThermalNodePartType::CORE_TOROIDAL_SEGMENT) continue;
            double midAngle = std::atan2(_nodes[i].physicalCoordinates[1], _nodes[i].physicalCoordinates[0]);
            double segmentStart = std::fmod(std::fmod(midAngle - segmentSpan / 2.0, twoPi) + twoPi, twoPi);
            // A segment starting just below 2*pi through rounding would see none of the arcs that
            // were split at 0; segment starts are multiples of the span, so snap to the nearest.
            segmentStart = std::round(segmentStart / segmentSpan) * segmentSpan;
            if (segmentStart >= twoPi - 1e-12) segmentStart = 0.0;

            auto* outerQuadrant = _nodes[i].getQuadrant(ThermalNodeFace::RADIAL_OUTER);
            auto* innerQuadrant = _nodes[i].getQuadrant(ThermalNodeFace::RADIAL_INNER);
            if (!outerQuadrant || !innerQuadrant) {
                throw std::runtime_error("Temperature::createToroidalConvectionConnections: core segment " +
                                         _nodes[i].name + " is missing a radial quadrant.");
            }
            outerQuadrant->surfaceCoverage = 1.0 - coveredFractionOfSegment(outerFaceArcs, segmentStart);
            innerQuadrant->surfaceCoverage = 1.0 - coveredFractionOfSegment(boreFaceArcs, segmentStart);
            double annulusExposed = 1.0 - coveredFractionOfSegment(annulusArcs, segmentStart);

            double outerExposedArea = outerQuadrant->surfaceArea * outerQuadrant->surfaceCoverage;
            double innerExposedArea = innerQuadrant->surfaceArea * innerQuadrant->surfaceCoverage;
            // The annular faces have no quadrant of their own (a segment has radial and
            // tangential faces only); their exposed share is lumped on the outer face's side.
            double annulusExposedArea = annularAreaPerSegment * annulusExposed;
            // Of the exposed core, the share with no turn under the innermost wrap: the wrap
            // rests on it.
            double rimContactArea = outerQuadrant->surfaceArea * (1.0 - coveredFractionOfSegment(rimUnderTapeArcs, segmentStart));
            double boreContactArea = innerQuadrant->surfaceArea * (1.0 - coveredFractionOfSegment(boreUnderTapeArcs, segmentStart));
            double annulusContactArea = annularAreaPerSegment * (1.0 - coveredFractionOfSegment(annulusUnderTapeArcs, segmentStart));
            if (!hasInsulationLayers) {
                connectCoreSurface(i, ThermalNodeFace::RADIAL_OUTER, outerExposedArea, annulusExposedArea);
                connectCoreSurface(i, ThermalNodeFace::RADIAL_INNER, innerExposedArea, 0.0);
            }
            else {
                connectCoreSurfaceToWrap(i, midAngle, false, outerExposedArea, annulusExposedArea,
                                         rimContactArea + annulusContactArea);
                connectCoreSurfaceToWrap(i, midAngle, true, innerExposedArea, 0.0, boreContactArea);
            }
        }

        // ---- Wrap on wrap (ABT #1735) ----
        // A wrap laid over a sparse winding is a tensioned loop around the cross-section like the
        // first one: between that winding's turns it lies on the wrap below it, and stands off it
        // only under a turn's footprint. The two layers had no path between them at all except
        // through the turns' contact strips (5 turns on a T 20/10/7). Each pair of consecutive
        // wraps on a side is joined, per core segment, through half of each tape where they touch
        // and across the air gap between them where a turn holds them apart. The areas are the
        // core segment's own faces (the wraps sit a fraction of a millimetre off it).
        if (hasInsulationLayers) {
            struct WrapLayer {
                double offset = 0;
                std::vector<size_t> nodes;
            };
            for (bool boreSide : {false, true}) {
                std::map<size_t, WrapLayer> byIndex;
                for (size_t k = 0; k < _nodes.size(); k++) {
                    const auto& ilNode = _nodes[k];
                    if (ilNode.part != ThermalNodePartType::INSULATION_LAYER || ilNode.isInnerTurn != boreSide) continue;
                    if (!ilNode.insulationLayerIndex.has_value()) {
                        throw std::runtime_error("Temperature::createToroidalConvectionConnections: insulation layer node " +
                                                 ilNode.name + " is missing insulationLayerIndex.");
                    }
                    double ilR = std::hypot(ilNode.physicalCoordinates[0], ilNode.physicalCoordinates[1]);
                    auto& layer = byIndex[ilNode.insulationLayerIndex.value()];
                    layer.offset = boreSide ? coreInnerR - ilR : ilR - coreOuterR;
                    layer.nodes.push_back(k);
                }
                std::vector<WrapLayer> layers;
                for (auto& [index, layer] : byIndex) layers.push_back(layer);
                std::sort(layers.begin(), layers.end(), [](const WrapLayer& a, const WrapLayer& b) { return a.offset < b.offset; });
                for (size_t l = 0; l + 1 < layers.size(); ++l) {
                    const auto& lower = layers[l];
                    const auto& upper = layers[l + 1];
                    // Turns between the two wraps on this side hold them apart.
                    std::vector<Arc> faceArcs;
                    for (const auto& turn : _nodes) {
                        if (turn.part != ThermalNodePartType::TURN || turn.isInnerTurn != boreSide) continue;
                        double turnR = std::hypot(turn.physicalCoordinates[0], turn.physicalCoordinates[1]);
                        double turnOffset = boreSide ? coreInnerR - turnR : turnR - coreOuterR;
                        if (turnR <= 0 || turnOffset <= lower.offset || turnOffset >= upper.offset) continue;
                        double turnMaxDim = std::max(turn.dimensions.width, turn.dimensions.height);
                        double turnAngle = std::atan2(turn.physicalCoordinates[1], turn.physicalCoordinates[0]);
                        double halfWidth = (turnMaxDim + stagnantGap) / 2.0;
                        addArc(faceArcs, turnAngle, halfWidth / turnR);
                    }
                    faceArcs = mergeArcs(faceArcs);
                    auto nearestNode = [&](const WrapLayer& layer, double angle) {
                        size_t best = layer.nodes.front();
                        double bestDifference = std::numeric_limits<double>::max();
                        for (size_t k : layer.nodes) {
                            double difference = std::abs(std::atan2(_nodes[k].physicalCoordinates[1], _nodes[k].physicalCoordinates[0]) - angle);
                            if (difference > std::numbers::pi) difference = twoPi - difference;
                            if (difference < bestDifference) {
                                bestDifference = difference;
                                best = k;
                            }
                        }
                        return best;
                    };
                    for (size_t i = 0; i < _nodes.size(); i++) {
                        if (_nodes[i].part != ThermalNodePartType::CORE_TOROIDAL_SEGMENT) continue;
                        double midAngle = std::atan2(_nodes[i].physicalCoordinates[1], _nodes[i].physicalCoordinates[0]);
                        double segmentStart = std::fmod(std::fmod(midAngle - segmentSpan / 2.0, twoPi) + twoPi, twoPi);
                        segmentStart = std::round(segmentStart / segmentSpan) * segmentSpan;
                        if (segmentStart >= twoPi - 1e-12) segmentStart = 0.0;
                        // The rim-side wraps also cover the annular faces (as the core's annulus goes to
                        // the rim-side wrap above); the turns crossing them are the bore-side turns.
                        const auto* faceQuadrant = _nodes[i].getQuadrant(boreSide ? ThermalNodeFace::RADIAL_INNER : ThermalNodeFace::RADIAL_OUTER);
                        if (!faceQuadrant) {
                            throw std::runtime_error("Temperature::createToroidalConvectionConnections: core segment " +
                                                     _nodes[i].name + " is missing a radial quadrant.");
                        }
                        double totalArea = faceQuadrant->surfaceArea;
                        double contactArea = faceQuadrant->surfaceArea * (1.0 - coveredFractionOfSegment(faceArcs, segmentStart));
                        if (!boreSide) {
                            // Bore-side turns between the bore wraps cross the faces between the
                            // matching rim wraps; recomputed here for the pair at the same rank.
                            std::vector<Arc> crossing;
                            for (const auto& turn : _nodes) {
                                if (turn.part != ThermalNodePartType::TURN || !turn.isInnerTurn) continue;
                                double turnR = std::hypot(turn.physicalCoordinates[0], turn.physicalCoordinates[1]);
                                double turnOffset = coreInnerR - turnR;
                                if (turnR <= 0 || turnOffset <= lower.offset || turnOffset >= upper.offset) continue;
                                double turnMaxDim = std::max(turn.dimensions.width, turn.dimensions.height);
                                double turnAngle = std::atan2(turn.physicalCoordinates[1], turn.physicalCoordinates[0]);
                                addArc(crossing, turnAngle, (turnMaxDim + stagnantGap) / 2.0 / annulusMeanR);
                            }
                            crossing = mergeArcs(crossing);
                            totalArea += annularAreaPerSegment;
                            contactArea += annularAreaPerSegment * (1.0 - coveredFractionOfSegment(crossing, segmentStart));
                        }
                        size_t lowerIdx = nearestNode(lower, midAngle);
                        size_t upperIdx = nearestNode(upper, midAngle);
                        double lowerThickness = _nodes[lowerIdx].dimensions.width;
                        double upperThickness = _nodes[upperIdx].dimensions.width;
                        double lowerK = _nodes[lowerIdx].quadrants[0].thermalConductivity;
                        double upperK = _nodes[upperIdx].quadrants[0].thermalConductivity;
                        if (!(lowerThickness > 0) || !(upperThickness > 0) || !(lowerK > 0) || !(upperK > 0)) {
                            throw std::runtime_error("Temperature::createToroidalConvectionConnections: insulation layer node " +
                                                     _nodes[lowerIdx].name + " or " + _nodes[upperIdx].name +
                                                     " has no thickness or conductivity.");
                        }
                        double airGap = upper.offset - lower.offset - lowerThickness / 2.0 - upperThickness / 2.0;
                        auto addPath = [&](double area, bool overAirGap) {
                            if (area <= 0) return;
                            ThermalResistanceElement r;
                            r.nodeFromId = lowerIdx;
                            r.quadrantFrom = boreSide ? ThermalNodeFace::RADIAL_INNER : ThermalNodeFace::RADIAL_OUTER;
                            r.nodeToId = upperIdx;
                            r.quadrantTo = boreSide ? ThermalNodeFace::RADIAL_OUTER : ThermalNodeFace::RADIAL_INNER;
                            r.type = HeatTransferType::CONDUCTION;
                            r.area = area;
                            // ABT #1816: the still air of a real clearance is kept apart and re-evaluated at its own temperature.
                            r.setResistance(ConductionResistance(ThermalResistance::calculateConductionResistance(lowerThickness / 2.0, lowerK, area) +
                                           ThermalResistance::calculateConductionResistance(upperThickness / 2.0, upperK, area)) +
                                                ((overAirGap && airGap > 0) ? ConductionResistance::flatAir(airGap, area) : ConductionResistance()),
                                            gapAirThermalConductivity());
                            _resistances.push_back(r);
                        };
                        addPath(contactArea, false);
                        addPath(totalArea - contactArea, true);
                    }
                }
            }
        }
    }

        // Insulation layer convection - only the outermost insulation layer has convection to ambient
        // Find the outermost insulation layer (highest layer index)
        int maxLayerIdx = -1;
        for (size_t i = 0; i < _nodes.size(); i++) {
            if (_nodes[i].part == ThermalNodePartType::INSULATION_LAYER) {
                if (!_nodes[i].insulationLayerIndex.has_value()) {
                    throw std::runtime_error("Temperature::createToroidalConvectionConnections: Insulation layer node " +
                                             _nodes[i].name + " is missing insulationLayerIndex.");
                }
                int layerIdx = _nodes[i].insulationLayerIndex.value();
                if (layerIdx > maxLayerIdx) {
                    maxLayerIdx = layerIdx;
                }
            }
        }

        // ABT #1735: the outermost wrap's exposed skin is its ENVELOPE, as for the turns above: the
        // cylinder the wrap forms outside the core OD, the one lining the bore, and the two
        // annular faces it covers over the core's flat faces -- all at the wrap's own offset from
        // the core. Each IL segment node used to convect its section-plane quadrant instead
        // (segment arc at the MEAN of the bore and rim radii x HALF the core height, identical for
        // the bore and the rim node, no annular faces): 13.9 cm2 for a wrap whose skin is ~44 cm2
        // on a T 36/23/15. Every wound toroid with a tape layer -- any multi-winding quick coil --
        // shed its whole loss through that third of its surface and ran 3-6x hotter than the
        // bare core. The wrap's radial offset and thickness come from the node itself (its
        // centre radius against the core surface it wraps, and its radial dimension).
        size_t outermostOuterNodes = 0;
        size_t outermostInnerNodes = 0;
        for (const auto& node : _nodes) {
            if (node.part != ThermalNodePartType::INSULATION_LAYER || !node.insulationLayerIndex.has_value() ||
                static_cast<int>(node.insulationLayerIndex.value()) != maxLayerIdx) {
                continue;
            }
            if (node.isInnerTurn) {
                ++outermostInnerNodes;
            }
            else {
                ++outermostOuterNodes;
            }
        }
        struct WrapSkin { double cylinderArea = 0, facesArea = 0, height = 0, faceLength = 0, boreRadius = 0; };
        auto wrapSkinArea = [&](const ThermalNetworkNode& node) {
            double nodeR = std::hypot(node.physicalCoordinates[0], node.physicalCoordinates[1]);
            double thickness = node.dimensions.width;
            double radialOffset = node.isInnerTurn ? coreInnerR - nodeR : nodeR - coreOuterR;
            if (!(thickness > 0) || radialOffset < 0) {
                throw std::runtime_error("Temperature::createToroidalConvectionConnections: insulation layer node " +
                                         node.name + " does not wrap the core (offset " + std::to_string(radialOffset) +
                                         " m, thickness " + std::to_string(thickness) + " m).");
            }
            double skinOffset = radialOffset + thickness / 2.0;
            double rimSkinR = coreOuterR + skinOffset;
            double boreSkinR = coreInnerR - skinOffset;
            if (!(boreSkinR > 0)) {
                throw std::runtime_error("Temperature::createToroidalConvectionConnections: insulation layer node " +
                                         node.name + " closes the bore (skin radius " + std::to_string(boreSkinR) + " m).");
            }
            WrapSkin skin;
            skin.height = dimensions["C"] + 2.0 * skinOffset;
            skin.faceLength = (rimSkinR - boreSkinR) / 2.0;
            skin.boreRadius = boreSkinR;
            // Half of the two annular faces (one face's worth) goes with each side.
            double halfAnnularFaces = std::numbers::pi * (rimSkinR * rimSkinR - boreSkinR * boreSkinR);
            double sideNodes = static_cast<double>(node.isInnerTurn ? outermostInnerNodes : outermostOuterNodes);
            skin.cylinderArea = 2.0 * std::numbers::pi * (node.isInnerTurn ? boreSkinR : rimSkinR) * skin.height / sideNodes;
            skin.facesArea = halfAnnularFaces / sideNodes;
            return skin;
        };

        // Only create convection for the outermost insulation layer
        for (size_t i = 0; i < _nodes.size(); i++) {
            if (_nodes[i].part != ThermalNodePartType::INSULATION_LAYER) continue;

            const auto& node = _nodes[i];
            if (!node.insulationLayerIndex.has_value()) {
                throw std::runtime_error("Temperature::createToroidalConvectionConnections: Insulation layer node " +
                                         node.name + " is missing insulationLayerIndex.");
            }
            int layerIdx = node.insulationLayerIndex.value();

            // Skip if not the outermost layer
            if (layerIdx != maxLayerIdx) continue;
            
            // Determine if this is inner or outer insulation node by name
            bool isOuterNode = (node.name.find("_o") != std::string::npos);
            bool isInnerNode = (node.name.find("_i") != std::string::npos);
            
            // Outer nodes: connect RADIAL_OUTER face to ambient (exposed to air)
            if (isOuterNode) {
                auto* q = node.getQuadrant(ThermalNodeFace::RADIAL_OUTER);
                if (q && q->surfaceArea > 0) {
                    auto skin = wrapSkinArea(node);
                    addCylinderAndFaces(i, ThermalNodeFace::RADIAL_OUTER, skin.cylinderArea, skin.height, skin.facesArea,
                                        skin.faceLength, std::nullopt);
                }
            }
            
            // Inner nodes: connect RADIAL_INNER face to ambient (through core hole)
            if (isInnerNode) {
                auto* q = node.getQuadrant(ThermalNodeFace::RADIAL_INNER);
                if (q && q->surfaceArea > 0) {
                    auto skin = wrapSkinArea(node);
                    // The wrap lining the bore sees the room through the bore's openings only.
                    addCylinderAndFaces(i, ThermalNodeFace::RADIAL_INNER, skin.cylinderArea, skin.height, skin.facesArea,
                                        skin.faceLength,
                                        ThermalResistance::calculateCylinderWallToOpeningsViewFactor(skin.boreRadius, skin.height));
                }
            }
        }
}

// IMP-4: Planar convection connections
void Temperature::createPlanarConvectionConnections(size_t ambientIdx, double h_conv) {
        // ============================================================================
        // Planar case: Turn quadrants connect to closest FR4 layer (conduction),
        // except top-most quadrants of top-most turns and bottom-most quadrants
        // of bottom-most turns, which connect to Tamb (convection).
        // Rule: at most ONE connection per quadrant.
        // ============================================================================

        // 1. Find FR4 insulation layer nodes
        // For planar configurations, all insulation layers are PCB substrates (FR4)
        std::vector<size_t> fr4LayerIndices;
        for (size_t i = 0; i < _nodes.size(); i++) {
            if (_nodes[i].part == ThermalNodePartType::INSULATION_LAYER) {
                fr4LayerIndices.push_back(i);
            }
        }

        // 2. Helper lambda: Find turns at LOWEST Y-coordinate (top PCB layer)
        //    Note: SVG Y-axis goes top-to-bottom, so lower Y = top of image
        auto findTopLayerTurns = [&]() -> std::vector<size_t> {
            std::vector<size_t> topTurns;
            double minY = 1e9;

            // First pass: find LOWEST Y-coordinate (top in SVG display)
            for (size_t i = 0; i < _nodes.size(); i++) {
                if (_nodes[i].part == ThermalNodePartType::TURN) {
                    double y = _nodes[i].physicalCoordinates[1];
                    if (y < minY) minY = y;
                }
            }

            // Second pass: collect all turns at this Y-coordinate (within tolerance)
            double yTolerance = 1e-5;  // Very small tolerance to detect distinct layers
            for (size_t i = 0; i < _nodes.size(); i++) {
                if (_nodes[i].part == ThermalNodePartType::TURN) {
                    double y = _nodes[i].physicalCoordinates[1];
                    if (std::abs(y - minY) < yTolerance) {
                        topTurns.push_back(i);
                    }
                }
            }

            return topTurns;
        };

        // 3. Helper lambda: Find turns at HIGHEST Y-coordinate (bottom PCB layer)
        //    Note: SVG Y-axis goes top-to-bottom, so higher Y = bottom of image
        auto findBottomLayerTurns = [&]() -> std::vector<size_t> {
            std::vector<size_t> bottomTurns;
            double maxY = -1e9;

            // First pass: find HIGHEST Y-coordinate (bottom in SVG display)
            for (size_t i = 0; i < _nodes.size(); i++) {
                if (_nodes[i].part == ThermalNodePartType::TURN) {
                    double y = _nodes[i].physicalCoordinates[1];
                    if (y > maxY) maxY = y;
                }
            }

            // Second pass: collect all turns at this Y-coordinate (within tolerance)
            double yTolerance = 1e-5;
            for (size_t i = 0; i < _nodes.size(); i++) {
                if (_nodes[i].part == ThermalNodePartType::TURN) {
                    double y = _nodes[i].physicalCoordinates[1];
                    if (std::abs(y - maxY) < yTolerance) {
                        bottomTurns.push_back(i);
                    }
                }
            }
            return bottomTurns;
        };

        // Get top and bottom layer turns
        std::vector<size_t> topLayerTurnIndices = findTopLayerTurns();
        std::vector<size_t> bottomLayerTurnIndices = findBottomLayerTurns();

        // Create a set for fast lookup
        std::set<size_t> topLayerSet(topLayerTurnIndices.begin(), topLayerTurnIndices.end());
        std::set<size_t> bottomLayerSet(bottomLayerTurnIndices.begin(), bottomLayerTurnIndices.end());

        // 4. For each turn, connect quadrants:
        //    - Top quadrant (TANGENTIAL_LEFT) of top layer turns → Ambient (convection)
        //    - Bottom quadrant (TANGENTIAL_RIGHT) of bottom layer turns → Ambient (convection)
        //    - All other quadrants → nearest FR4 quadrant (conduction)
        for (size_t i = 0; i < _nodes.size(); i++) {
            if (_nodes[i].part != ThermalNodePartType::TURN) continue;

            bool isTopLayerTurn = topLayerSet.count(i) > 0;
            bool isBottomLayerTurn = bottomLayerSet.count(i) > 0;

            for (int qIdx = 0; qIdx < 4; ++qIdx) {
                ThermalNodeFace face = _nodes[i].quadrants[qIdx].face;
                if (face == ThermalNodeFace::NONE) continue;

                auto* turnQuad = _nodes[i].getQuadrant(face);
                if (!turnQuad || turnQuad->surfaceArea <= 0) continue;

                // Exception 1: Top quadrant of top layer turns connects to ambient
                if (isTopLayerTurn && face == ThermalNodeFace::TANGENTIAL_LEFT) {
                    ThermalResistanceElement r;
                    r.nodeFromId = i;
                    r.quadrantFrom = face;
                    r.nodeToId = ambientIdx;
                    r.quadrantTo = ThermalNodeFace::NONE;
                    r.type = _config.includeForcedConvection ?
                        HeatTransferType::FORCED_CONVECTION :
                        HeatTransferType::NATURAL_CONVECTION;
                    r.resistance = turnQuad->calculateConvectionResistance(h_conv);
                    r.area = turnQuad->surfaceArea * turnQuad->surfaceCoverage;
                    _resistances.push_back(r);

                    continue;  // Skip FR4 connection for this quadrant
                }

                // Exception 2: Bottom quadrant of bottom layer turns connects to ambient
                if (isBottomLayerTurn && face == ThermalNodeFace::TANGENTIAL_RIGHT) {
                    ThermalResistanceElement r;
                    r.nodeFromId = i;
                    r.quadrantFrom = face;
                    r.nodeToId = ambientIdx;
                    r.quadrantTo = ThermalNodeFace::NONE;
                    r.type = _config.includeForcedConvection ?
                        HeatTransferType::FORCED_CONVECTION :
                        HeatTransferType::NATURAL_CONVECTION;
                    r.resistance = turnQuad->calculateConvectionResistance(h_conv);
                    r.area = turnQuad->surfaceArea * turnQuad->surfaceCoverage;
                    _resistances.push_back(r);

                    continue;  // Skip FR4 connection for this quadrant
                }

                // Default: Connect this quadrant to the closest FR4 layer quadrant via conduction
                if (!fr4LayerIndices.empty()) {
                    // No distance limit — find the nearest FR4 quadrant
                    size_t closestFr4Node = SIZE_MAX;
                    ThermalNodeFace closestFr4Quadrant = ThermalNodeFace::NONE;
                    double minDist = 1e9;

                    // Get turn quadrant limit coordinates for distance calculation
                    auto turnLimitCoords = turnQuad->limitCoordinates;

                    // Search all FR4 nodes and their quadrants
                    for (size_t fr4Idx : fr4LayerIndices) {
                        const auto& fr4Node = _nodes[fr4Idx];

                        // Check all 4 quadrants of this FR4 layer node
                        for (int qIdx = 0; qIdx < 4; ++qIdx) {
                            ThermalNodeFace fr4Face = fr4Node.quadrants[qIdx].face;
                            if (fr4Face == ThermalNodeFace::NONE) continue;

                            auto* fr4Quad = fr4Node.getQuadrant(fr4Face);
                            if (!fr4Quad || fr4Quad->surfaceArea <= 0) continue;

                            // Calculate distance between turn quadrant and FR4 quadrant
                            auto fr4LimitCoords = fr4Quad->limitCoordinates;
                            double dx = turnLimitCoords[0] - fr4LimitCoords[0];
                            double dy = turnLimitCoords[1] - fr4LimitCoords[1];
                            double dz = turnLimitCoords[2] - fr4LimitCoords[2];
                            double dist = std::sqrt(dx*dx + dy*dy + dz*dz);

                            if (dist < minDist) {
                                minDist = dist;
                                closestFr4Node = fr4Idx;
                                closestFr4Quadrant = fr4Face;
                            }
                        }
                    }

                    if (closestFr4Node != SIZE_MAX && closestFr4Quadrant != ThermalNodeFace::NONE) {
                        ThermalResistanceElement r;
                        r.nodeFromId = i;
                        r.quadrantFrom = face;
                        r.nodeToId = closestFr4Node;
                        r.quadrantTo = closestFr4Quadrant;  // Connect to specific FR4 quadrant!
                        r.type = HeatTransferType::CONDUCTION;
                        double contactArea = turnQuad->surfaceArea;
                        double thickness = std::max(minDist, 1e-6);
                        double k = kFR4_ThermalConductivity; // FR4 through-plane thermal conductivity W/(m·K)
                        r.resistance = ThermalResistance::calculateConductionResistance(
                            thickness, k, contactArea);
                        r.area = contactArea;
                        _resistances.push_back(r);

                    }
                }
            } // end quadrant loop
        } // end turn loop

        // 5. Connect FR4 insulation layer quadrants to ambient (for heat dissipation)
        // Only topmost and bottommost FR4 layers are exposed to ambient
        // Surface area is reduced by copper coverage from top/bottom turns

        // Find topmost and bottommost FR4 layers by Y-coordinate
        double fr4MaxY = -1e9;
        double fr4MinY = 1e9;
        for (size_t fr4Idx : fr4LayerIndices) {
            double fr4Y = _nodes[fr4Idx].physicalCoordinates[1];
            if (fr4Y > fr4MaxY) fr4MaxY = fr4Y;
            if (fr4Y < fr4MinY) fr4MinY = fr4Y;
        }

        // Calculate copper coverage area on top and bottom surfaces
        // Top surface: covered by top layer turns
        // Bottom surface: covered by bottom layer turns
        double topCopperArea = 0.0;
        double bottomCopperArea = 0.0;

        for (size_t turnIdx : topLayerTurnIndices) {
            // Top layer turns cover the FR4 bottom surface (they're on top, blocking bottom FR4 surface)
            // Actually, in planar, top layer is at minY (top in SVG), so they sit on the topmost FR4
            // The copper area is the turn's cross-sectional area in the XZ plane
            if (_nodes[turnIdx].dimensions.width > 0 && _nodes[turnIdx].dimensions.height > 0) {
                topCopperArea += _nodes[turnIdx].dimensions.width * _nodes[turnIdx].dimensions.height;
            }
        }

        for (size_t turnIdx : bottomLayerTurnIndices) {
            // Bottom layer turns cover the FR4 top surface
            if (_nodes[turnIdx].dimensions.width > 0 && _nodes[turnIdx].dimensions.height > 0) {
                bottomCopperArea += _nodes[turnIdx].dimensions.width * _nodes[turnIdx].dimensions.height;
            }
        }

        double fr4Tolerance = 1e-5;  // Same small tolerance to detect distinct layers
        for (size_t fr4Idx : fr4LayerIndices) {
            const auto& fr4Node = _nodes[fr4Idx];
            double fr4Y = fr4Node.physicalCoordinates[1];

            bool isTopMostFR4 = (std::abs(fr4Y - fr4MaxY) < fr4Tolerance);
            bool isBottomMostFR4 = (std::abs(fr4Y - fr4MinY) < fr4Tolerance);

            // Connect top surface of topmost FR4 layer to ambient
            // This surface is covered by bottom layer turns
            if (isTopMostFR4) {
                auto* topQuad = fr4Node.getQuadrant(ThermalNodeFace::TANGENTIAL_LEFT);
                if (topQuad && topQuad->surfaceArea > 0) {
                    // Calculate effective convection area (FR4 area - copper coverage)
                    double effectiveArea = std::max(topQuad->surfaceArea - bottomCopperArea, topQuad->surfaceArea * 0.1);
                    double areaProportion = effectiveArea / topQuad->surfaceArea;

                    ThermalResistanceElement r;
                    r.nodeFromId = fr4Idx;
                    r.quadrantFrom = ThermalNodeFace::TANGENTIAL_LEFT;
                    r.nodeToId = ambientIdx;
                    r.quadrantTo = ThermalNodeFace::NONE;
                    r.type = _config.includeForcedConvection ?
                        HeatTransferType::FORCED_CONVECTION :
                        HeatTransferType::NATURAL_CONVECTION;
                    // Resistance scales inversely with area
                    r.resistance = topQuad->calculateConvectionResistance(h_conv) / areaProportion;
                    r.area = effectiveArea;
                    _resistances.push_back(r);

                }
            }

            // Connect bottom surface of bottommost FR4 layer to ambient
            // This surface is covered by top layer turns (remember: minY = top in SVG = topmost turns)
            if (isBottomMostFR4) {
                auto* bottomQuad = fr4Node.getQuadrant(ThermalNodeFace::TANGENTIAL_RIGHT);
                if (bottomQuad && bottomQuad->surfaceArea > 0) {
                    // Calculate effective convection area (FR4 area - copper coverage)
                    double effectiveArea = std::max(bottomQuad->surfaceArea - topCopperArea, bottomQuad->surfaceArea * 0.1);
                    double areaProportion = effectiveArea / bottomQuad->surfaceArea;

                    ThermalResistanceElement r;
                    r.nodeFromId = fr4Idx;
                    r.quadrantFrom = ThermalNodeFace::TANGENTIAL_RIGHT;
                    r.nodeToId = ambientIdx;
                    r.quadrantTo = ThermalNodeFace::NONE;
                    r.type = _config.includeForcedConvection ?
                        HeatTransferType::FORCED_CONVECTION :
                        HeatTransferType::NATURAL_CONVECTION;
                    // Resistance scales inversely with area
                    r.resistance = bottomQuad->calculateConvectionResistance(h_conv) / areaProportion;
                    r.area = effectiveArea;
                    _resistances.push_back(r);

                }
            }
        }

        // 6. Connect core nodes to ambient via convection
        // In planar designs, core surfaces are exposed to air
        for (size_t i = 0; i < _nodes.size(); i++) {
            if (_nodes[i].part == ThermalNodePartType::AMBIENT) continue;

            bool isCoreNode = (_nodes[i].part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
                              _nodes[i].part == ThermalNodePartType::CORE_LATERAL_COLUMN ||
                              _nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE ||
                              _nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE);

            if (!isCoreNode) continue;

            // Build connected quadrants set for planar core convection check
            std::set<std::string> planarConnectedQuadrants;
            for (const auto& res : _resistances) {
                if (res.type == HeatTransferType::CONDUCTION) {
                    planarConnectedQuadrants.insert(std::to_string(res.nodeFromId) + "_" + std::string(magic_enum::enum_name(res.quadrantFrom)));
                    planarConnectedQuadrants.insert(std::to_string(res.nodeToId) + "_" + std::string(magic_enum::enum_name(res.quadrantTo)));
                }
            }

            // Connect only exposed (non-conduction-connected) core quadrants to ambient
            for (int qIdx = 0; qIdx < 4; ++qIdx) {
                ThermalNodeFace face = _nodes[i].quadrants[qIdx].face;
                if (face == ThermalNodeFace::NONE) continue;

                // Skip quadrants already connected by conduction (e.g., facing bobbin/winding)
                std::string qKey = std::to_string(i) + "_" + std::string(magic_enum::enum_name(face));
                if (planarConnectedQuadrants.count(qKey) > 0) continue;

                auto* coreQuad = _nodes[i].getQuadrant(face);
                if (!coreQuad || coreQuad->surfaceArea <= 0) continue;

                ThermalResistanceElement r;
                r.nodeFromId = i;
                r.quadrantFrom = face;
                r.nodeToId = ambientIdx;
                r.quadrantTo = ThermalNodeFace::NONE;
                r.type = _config.includeForcedConvection ?
                    HeatTransferType::FORCED_CONVECTION :
                    HeatTransferType::NATURAL_CONVECTION;
                r.resistance = coreQuad->calculateConvectionResistance(h_conv);
                r.area = coreQuad->surfaceArea * coreQuad->surfaceCoverage;
                _resistances.push_back(r);

            }
        }
}

// IMP-4: Concentric convection connections
Temperature::CoreExteriorAreas Temperature::calculateConcentricCoreExteriorAreas() const {
    // ABT #1459: the room-facing surface of the core, from its real geometry. Faces inside the
    // winding window (column and leg inner faces, yoke inner faces) and every face the coil wraps
    // look at the winding, not the room, and are not part of it. Each family's formula below is
    // the bounding surface minus the window openings, hand-checked on one shape (mm2):
    //   E 42/21/15  4233 = box 6057 - front/back window openings 2x30.1x30.3 - column... (see E group)
    //   EP 13        675.4 = box 767.4 - front opening 10.0x9.2
    //   EPX 9        453.6 = box 504.0 - front opening 7.2x7.0
    //   LP 23/14    1540.7 = box 1957.6 - front opening 19.41x12.4 - back aperture 14.21x12.4
    //   EL 11/4.0    316.1 = box 352.8 - front/back openings 2x9.17x2.0
    //   EPC 25      1313.2 = box 2056.6 - front/back openings 2x20.65x18.0
    //   PQ 26/25    2744.1 = box 3531.6 - front/back apertures 2x16.0x16.1 - wound column... (legs 2x(19+2x5.25)x16.1)
    //   U 20/16/7   1508.5 = box 2077.9 - window through-openings 2x6.0x16.6 - wound leg (7.5+2x7.4)x16.6
    //   C 8         5080   = box 7120 - window through-openings 2x13x30 - wound leg (20+2x11)x30
    //   UT 20        832.2 = box 1670.6 - 2x7.5x32 - wound leg (4.6+2x3.3)x32
    //   DS 26/16     see slab: two flat-cut pot halves
    //   DRH-18X22-4C 917.0 = two flange discs (18 mm, 3.2 mm bore) + two rims 3.75 mm
    //   DRS (semishielded) 130 = the finished J x K x L body
    //   DR 2.3 + SRI 3.0  23.67 = 2x(flange 4.15 + ring end 2.54) + ring cylinder 9.90 + ring bore past the flanges 2x0.19
    auto core = _magnetic.get_core();
    auto processed = core.get_processed_description();
    if (!processed) {
        throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: core has no processed description.");
    }
    const auto family = core.get_shape_family();
    auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    auto required = [&](const char* letter) {
        if (!dimensions.count(letter) || !(dimensions.at(letter) > 0)) {
            throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: shape family " +
                                     std::string(magic_enum::enum_name(family)) + " needs dimension " + letter +
                                     " for its exterior surface, and the shape does not give it.");
        }
        return dimensions.at(letter);
    };
    // A letter the shape family defines as optional (an aperture, a bore): absent means there is none.
    auto optionalLetter = [&](const char* letter) {
        return (dimensions.count(letter) && dimensions.at(letter) > 0) ? dimensions.at(letter) : 0.0;
    };
    const double pi = std::numbers::pi;
    CoreExteriorAreas areas;

    // Drums are one piece: the two flanges' outer faces and rims; the groove is the winding's.
    if (family == CoreShapeFamily::DRUM) {
        double flange = required("A");
        double secondFlange = optionalLetter("A2") > 0 ? optionalLetter("A2") : flange;
        double bore = optionalLetter("H");
        areas.plateFace = pi / 4 * (flange * flange - bore * bore);
        areas.secondPlateFace = pi / 4 * (secondFlange * secondFlange - bore * bore);
        areas.plateSideBand = pi * flange * required("D");
        areas.secondPlateSideBand = pi * secondFlange * required("F");
        return areas;
    }
    // A rod is one cylinder wound over its whole length B (its winding window is B high): the two
    // end discs face the room, the side faces the winding. A bore H is taken off the end faces.
    if (family == CoreShapeFamily::ROD) {
        double diameter = required("A");
        double bore = optionalLetter("H");
        areas.plateFace = pi / 4 * (diameter * diameter - bore * bore);
        areas.secondPlateFace = areas.plateFace;
        areas.plateSideBand = 0;
        areas.secondPlateSideBand = 0;
        return areas;
    }
    // A shielded drum (drum + ring, ABT #1658): the drum's two flanges and the ring around them,
    // all on one axis. The flange outer faces and the ring's end annuli and outer cylinder face
    // the room; the ring's bore and the flange rims face each other across the two annular
    // clearance gaps, and the groove is the winding's. Where the ring and the drum differ in
    // height, the part of the taller one standing out is room-facing too: the ring's bore above
    // a flange face (ring taller) or a flange rim above the ring's end (drum taller). As for the
    // bare drum, a bore H is taken off the flange faces.
    //   Catalogue construction: ring and drum share their mid-plane.
    //   Ring seated on a square base plate M (chamfer leg N): the plate is the bottom flange, F
    //   thick; the ring stands on it, and the plate's top face outside the ring faces the room.
    if (family == CoreShapeFamily::DRUM_RING) {
        double flange = required("A"), drumHeight = required("B"), topFlange = required("D"),
               bottomFlange = required("F"), ringOuter = required("J"), ringInner = required("K"),
               ringHeight = required("L");
        double bore = optionalLetter("H");
        if (!(ringInner > flange && ringOuter > ringInner)) {
            throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: drumRing needs A < K < J "
                                     "(flange inside the ring bore, ring wall of positive thickness).");
        }
        const double flangeFace = pi / 4 * (flange * flange - bore * bore);
        const double ringEnd = pi / 4 * (ringOuter * ringOuter - ringInner * ringInner);
        // The room-facing band above one end of the ring (positive: ring stands out; negative:
        // the drum does), given how far the ring's end sits beyond that flange's outer face.
        auto standingOutBand = [&](double ringBeyondFace, double flangeThickness, const char* which) {
            if (ringBeyondFace >= 0) return pi * ringInner * ringBeyondFace;
            if (-ringBeyondFace >= flangeThickness) {
                throw std::runtime_error(std::string("Temperature::calculateConcentricCoreExteriorAreas: the drumRing's "
                                         "ring does not reach the ") + which + " flange (it ends " +
                                         std::to_string(-ringBeyondFace) + " m below the flange face, which is " +
                                         std::to_string(flangeThickness) + " m thick); the ring does not close the core.");
            }
            return pi * flange * (-ringBeyondFace);
        };
        if (!drum_ring_has_seat_plate(dimensions)) {
            const double ringBeyondFace = (ringHeight - drumHeight) / 2;
            areas.plateFace = flangeFace + ringEnd;
            areas.secondPlateFace = areas.plateFace;
            areas.plateSideBand = pi * ringOuter * ringHeight / 2 + standingOutBand(ringBeyondFace, topFlange, "top");
            areas.secondPlateSideBand = pi * ringOuter * ringHeight / 2 + standingOutBand(ringBeyondFace, bottomFlange, "bottom");
            return areas;
        }
        auto [plateSide, chamferLeg] = drum_ring_seat_plate(dimensions);
        const double plateArea = plateSide * plateSide - 2 * chamferLeg * chamferLeg;  // four corners, N^2/2 each
        const double platePerimeter = 4 * (plateSide - 2 * chamferLeg) + 4 * std::numbers::sqrt2 * chamferLeg;
        // Top: the top flange's face and the ring's top end; the ring's top sits F + L above the
        // drum's bottom face, the top flange's face B above it.
        areas.plateFace = flangeFace + ringEnd;
        areas.plateSideBand = pi * ringOuter * ringHeight / 2 +
                              standingOutBand(bottomFlange + ringHeight - drumHeight, topFlange, "top");
        // Bottom: the plate's underside, its edge, and its top face outside the ring.
        areas.secondPlateFace = plateArea - pi * bore * bore / 4;
        areas.secondPlateSideBand = platePerimeter * bottomFlange + (plateArea - pi * ringOuter * ringOuter / 4) +
                                    pi * ringOuter * ringHeight / 2;
        return areas;
    }
    // A semishielded drum is finished as a J x K x L body that encloses the winding.
    if (family == CoreShapeFamily::DRUM_SEMISHIELDED) {
        double envelopeWidth = required("J"), envelopeDepth = required("K"), envelopeHeight = required("L");
        areas.plateFace = envelopeWidth * envelopeDepth;
        areas.secondPlateFace = areas.plateFace;
        areas.plateSideBand = (envelopeWidth + envelopeDepth) * envelopeHeight;
        areas.secondPlateSideBand = areas.plateSideBand;
        return areas;
    }

    // A moulded body is a closed A x C x B block around its cavity: the whole box faces the room.
    if (family == CoreShapeFamily::MOLDED) {
        double bodyWidth = required("A"), bodyHeight = required("B"), bodyDepth = required("C");
        areas.plateFace = bodyWidth * bodyDepth;
        areas.secondPlateFace = areas.plateFace;
        areas.plateSideBand = (bodyWidth + bodyDepth) * bodyHeight;
        areas.secondPlateSideBand = areas.plateSideBand;
        return areas;
    }
    auto windows = processed->get_winding_windows();
    if (windows.empty() || !windows[0].get_height()) {
        throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: core winding window has no height.");
    }
    const double width = processed->get_width();
    const double height = processed->get_height();
    const double depth = processed->get_depth();
    const double windowHeight = windows[0].get_height().value();
    const double yokeThickness = (height - windowHeight) / 2.0;
    if (width <= 0 || depth <= 0 || yokeThickness <= 0) {
        throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: non-positive width, depth or yoke "
                                 "thickness (height " + std::to_string(height) + ", window height " +
                                 std::to_string(windowHeight) + ").");
    }
    auto setRectangularPlates = [&]() {
        areas.plateFace = width * depth;
        areas.plateSideBand = 2.0 * (width + depth) * yokeThickness;
        areas.secondPlateFace = areas.plateFace;
        areas.secondPlateSideBand = areas.plateSideBand;
    };
    // The window's opening in the front (and back) face of a two-leg shell.
    auto roundWindowOpening = [&]() {
        double aperture = optionalLetter("G");
        if (aperture > 0) return aperture;
        double windowDiameter = required("E"), shellDepth = required("C");
        if (!(windowDiameter > shellDepth)) {
            throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: round window E does not reach "
                                     "the front face (E <= C) and the shape gives no aperture G.");
        }
        return 2.0 * std::sqrt(windowDiameter * windowDiameter / 4 - shellDepth * shellDepth / 4);
    };

    switch (family) {
        // Two-leg shells: two legs' outer faces plus the front and back faces beside the window openings.
        case CoreShapeFamily::E: case CoreShapeFamily::EI: case CoreShapeFamily::EF: case CoreShapeFamily::EFD:
        case CoreShapeFamily::EL: case CoreShapeFamily::PLANAR_E: case CoreShapeFamily::PLANAR_EL:
        case CoreShapeFamily::EPC: {
            setRectangularPlates();
            double opening = required("E");
            areas.lateralLegs = (2.0 * depth + 2.0 * (width - opening)) * windowHeight;
            break;
        }
        case CoreShapeFamily::EC: case CoreShapeFamily::EER: case CoreShapeFamily::ER: case CoreShapeFamily::ETD:
        case CoreShapeFamily::EQ: case CoreShapeFamily::PLANAR_ER: case CoreShapeFamily::PQ: case CoreShapeFamily::PQI: {
            setRectangularPlates();
            double opening = roundWindowOpening();
            areas.lateralLegs = (2.0 * depth + 2.0 * (width - opening)) * windowHeight;
            break;
        }
        // EP-type box: a bore opening at the front (E wide), an optional aperture at the back (G wide).
        case CoreShapeFamily::EP: case CoreShapeFamily::EPX: case CoreShapeFamily::EPQ: case CoreShapeFamily::EPT:
        case CoreShapeFamily::EPW: case CoreShapeFamily::LEP: case CoreShapeFamily::LP: {
            setRectangularPlates();
            double frontOpening = required("E");
            double backOpening = optionalLetter("G");
            areas.lateralLegs = (2.0 * depth + (width - frontOpening) + (width - backOpening)) * windowHeight;
            break;
        }
        // U-type ring: the coil wraps one leg (the column nearest the origin); the others face the room
        // with their outer face and both ends.
        case CoreShapeFamily::U: case CoreShapeFamily::UI: case CoreShapeFamily::UR: case CoreShapeFamily::UT:
        case CoreShapeFamily::C: {
            setRectangularPlates();
            auto columns = processed->get_columns();
            if (columns.size() < 2) {
                throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: U-type core with fewer than two legs.");
            }
            size_t woundIndex = 0;
            for (size_t i = 1; i < columns.size(); ++i) {
                if (std::abs(columns[i].get_coordinates()[0]) < std::abs(columns[woundIndex].get_coordinates()[0])) woundIndex = i;
            }
            for (size_t i = 0; i < columns.size(); ++i) {
                if (i == woundIndex) continue;
                if (columns[i].get_shape() == ColumnShape::ROUND) {
                    // A round leg shows the half of its perimeter away from the window.
                    areas.lateralLegs += pi * columns[i].get_width() / 2.0 * windowHeight;
                } else {
                    areas.lateralLegs += (columns[i].get_depth() + 2.0 * columns[i].get_width()) * windowHeight;
                }
            }
            break;
        }
        // Round pot: disc plates less the bore, the skirt less its wire slots (each slot side is a face).
        case CoreShapeFamily::P: case CoreShapeFamily::PM: {
            double diameter = required("A");
            double windowDiameter = required("E");
            double slot = optionalLetter("G");
            double bore = optionalLetter("H");
            areas.plateFace = pi / 4 * (diameter * diameter - bore * bore);
            areas.plateSideBand = pi * diameter * yokeThickness;
            areas.secondPlateFace = areas.plateFace;
            areas.secondPlateSideBand = areas.plateSideBand;
            double skirtThickness = (diameter - windowDiameter) / 2.0;
            double slotAngle = 2.0 * std::asin(std::min(1.0, slot / diameter));
            areas.lateralLegs = ((pi - slotAngle) * diameter + 4.0 * skirtThickness * (slot > 0 ? 1.0 : 0.0)) * windowHeight;
            break;
        }
        // Slab pot (DS/HS) and RS: a pot cut by two flats at +-C/2 (RS pairs one such half with an
        // uncut, unslotted round). Each half contributes its plate, its band and its half of the skirt.
        case CoreShapeFamily::DS: case CoreShapeFamily::HS: case CoreShapeFamily::RS: {
            double radius = required("A") / 2, windowRadius = required("E") / 2, halfFlats = required("C") / 2;
            double bore = optionalLetter("H");
            if (!(halfFlats < radius)) {
                throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: slab flats C must lie inside the outline A.");
            }
            double flatHalfLength = std::sqrt(radius * radius - halfFlats * halfFlats);
            double arcAngle = 4.0 * std::asin(halfFlats / radius);
            double cutPlate = 2.0 * (halfFlats * flatHalfLength + radius * radius * std::asin(halfFlats / radius)) - pi * bore * bore / 4;
            double cutBand = (arcAngle * radius + 4.0 * flatHalfLength) * yokeThickness;
            double skirtEnd = windowRadius > halfFlats ? flatHalfLength - std::sqrt(windowRadius * windowRadius - halfFlats * halfFlats)
                                                       : 2.0 * flatHalfLength;
            double halfWindow = windowHeight / 2;
            double cutSkirt = (arcAngle * radius + 4.0 * skirtEnd) * halfWindow;
            areas.plateFace = cutPlate;
            areas.plateSideBand = cutBand;
            if (family == CoreShapeFamily::RS) {
                areas.secondPlateFace = pi * radius * radius - pi * bore * bore / 4;
                areas.secondPlateSideBand = 2.0 * pi * radius * yokeThickness;
                areas.lateralLegs = cutSkirt + 2.0 * pi * radius * halfWindow;
            } else {
                areas.secondPlateFace = cutPlate;
                areas.secondPlateSideBand = cutBand;
                areas.lateralLegs = 2.0 * cutSkirt;
            }
            break;
        }
        // RM: the outline is not a rectangle the shape letters describe; the plates take the processed
        // envelope and the legs their processed outer face and ends.
        case CoreShapeFamily::RM: {
            setRectangularPlates();
            for (const auto& column : processed->get_columns()) {
                if (column.get_type() != ColumnType::LATERAL) continue;
                areas.lateralLegs += (column.get_depth() + 2.0 * column.get_width()) * windowHeight;
            }
            break;
        }
        default:
            throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: the exterior surface of shape "
                                     "family " + std::string(magic_enum::enum_name(family)) +
                                     " is not modelled; refusing to guess its convecting area.");
    }
    if (!(areas.lateralLegs > 0)) {
        throw std::runtime_error("Temperature::calculateConcentricCoreExteriorAreas: shape family " +
                                 std::string(magic_enum::enum_name(family)) + " gave no leg exterior.");
    }
    return areas;
}

void Temperature::createConcentricConvectionConnections(size_t ambientIdx, double h_conv) {
    // Track initial resistance count for symmetry correction at the end
    size_t initialResistanceCount = _resistances.size();
    
    // Build connected quadrants set ONCE (used throughout this method)
    std::set<std::string> connectedQuadrants;
    for (const auto& res : _resistances) {
        if (res.type == HeatTransferType::CONDUCTION) {
            // ABT #2433: a turn's conduction to the turn it faces does not cover the face; how much of it still
            // reaches the room through the slot between them is its exposure, below.
            if (_nodes[res.nodeFromId].part == ThermalNodePartType::TURN && _nodes[res.nodeToId].part == ThermalNodePartType::TURN) {
                continue;
            }
            connectedQuadrants.insert(std::to_string(res.nodeFromId) + "_" + std::string(magic_enum::enum_name(res.quadrantFrom)));
            connectedQuadrants.insert(std::to_string(res.nodeToId) + "_" + std::string(magic_enum::enum_name(res.quadrantTo)));
        }
    }

        // Check if we have concentric core nodes
        bool hasConcentricCoreNodes = false;
        for (const auto& node : _nodes) {
            if (node.part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
                node.part == ThermalNodePartType::CORE_TOP_YOKE ||
                node.part == ThermalNodePartType::CORE_BOTTOM_YOKE) {
                hasConcentricCoreNodes = true;
                break;
            }
        }
        
        if (hasConcentricCoreNodes) {
            // Concentric core - quadrant-specific convection with symmetry boundary
            // connectedQuadrants already built above - reuse it

            // ABT #2433: a turn face looking at another turn across a slot loses heat to the room only through the slot's
            // opening. The two walls of a slot together get no more than its width, gap / (2 x face extent) each, and the
            // whole face once the slot is wider than both; an axial slot opens on the winding's outward side, so that
            // share is scaled by how much of the turn's outward side sees past the winding. The faces used to convect
            // fully up to a pitch of 1.5 turn sizes and not at all below it: one turn more moved a layer across that step.
            std::vector<size_t> turnNodeIndices;
            for (size_t i = 0; i < _nodes.size(); ++i) {
                if (_nodes[i].part == ThermalNodePartType::TURN) turnNodeIndices.push_back(i);
            }
            const auto visibleFacing = [&] {
                if (!_ringTopology) return visibleFacingTurns(_nodes, turnNodeIndices);
                // D5.2: on a ring each leg's turns are searched alone; the two coils never face each other turn to turn.
                std::map<size_t, std::vector<size_t>> turnsOfLeg;
                for (size_t i : turnNodeIndices) turnsOfLeg[_nodes[i].woundColumnIndex.value()].push_back(i);
                std::map<std::pair<size_t, ThermalNodeFace>, FaceCover> merged;
                for (const auto& [column, legTurns] : turnsOfLeg) merged.merge(visibleFacingTurns(_nodes, legTurns));
                return merged;
            }();
            // The depth an axial slot (between two turns of a layer) runs before it reaches the room: from the turn's
            // inner edge to the outer surface of the winding over it, whether the layers above are aligned with it or
            // staggered (its share unshadowed by the next layer made a staggered layer's slots open and an aligned
            // one's closed: a 50 K odd/even zig-zag over the turn count).
            std::vector<double> outwardSlotDepth(_nodes.size(), 0.0);
            // The spans along the axis of everything over each turn (turns and insulation further out): what can cap
            // the mouth of the slot beside it (a foil or tape layer over the whole height caps every slot under it).
            std::vector<std::vector<std::pair<double, double>>> outwardSpans(_nodes.size());
            {
                std::map<std::optional<size_t>, std::vector<WindingItem>> itemsPerColumn;
                for (const auto& item : collectWindingItems(_nodes)) {
                    itemsPerColumn[_lateralPlacement ? _nodes[item.nodeIdx].woundColumnIndex : std::nullopt].push_back(item);
                }
                for (const auto& [column, items] : itemsPerColumn) {
                    const auto& first = _nodes[items.front().nodeIdx];
                    const bool outwardIsLow = isLateralWound(first) && lateralSide(first) > 0;
                    for (const auto& item : items) {
                        if (_nodes[item.nodeIdx].part != ThermalNodePartType::TURN) continue;
                        double outerEdge = outwardIsLow ? item.x0 : item.x1;
                        for (const auto& other : items) {
                            const bool overlapsAlongAxis = std::min(item.y1, other.y1) - std::max(item.y0, other.y0) > kEnclosureGeometryTolerance;
                            if (!overlapsAlongAxis) continue;
                            if (outwardIsLow ? other.x1 <= item.x1 + kEnclosureGeometryTolerance
                                             : other.x0 >= item.x0 - kEnclosureGeometryTolerance) {
                                outerEdge = outwardIsLow ? std::min(outerEdge, other.x0) : std::max(outerEdge, other.x1);
                            }
                        }
                        for (const auto& other : items) {
                            if (other.nodeIdx == item.nodeIdx) continue;
                            const bool further = outwardIsLow ? other.x1 <= item.x0 + kEnclosureGeometryTolerance
                                                              : other.x0 >= item.x1 - kEnclosureGeometryTolerance;
                            if (further) outwardSpans[item.nodeIdx].push_back({other.y0, other.y1});
                        }
                        outwardSlotDepth[item.nodeIdx] = outwardIsLow ? item.x1 - outerEdge : outerEdge - item.x0;
                    }
                }
            }
            auto turnFaceExposure = [&](size_t nodeIdx, ThermalNodeFace face) {
                auto found = visibleFacing.find({nodeIdx, face});
                if (found == visibleFacing.end()) return 1.0;
                const auto& turn = _nodes[nodeIdx];
                const double extent = isRadialFace(face) ? turn.dimensions.height : turn.dimensions.width;
                // An axial slot (between turns of a layer) opens through the winding's build over it; a radial one
                // (between layers, or across the window to another winding) along its length.
                const double slotDepth = isRadialFace(face) ? extent : outwardSlotDepth[nodeIdx];
                if (!(slotDepth > 0)) {
                    throw std::runtime_error("Temperature::createConcentricConvectionConnections: turn " + turn.name +
                                             " has no slot depth on its " + std::string(magic_enum::enum_name(face)) + " face.");
                }
                // The share of an axial slot's mouth that nothing further out covers.
                auto openMouth = [&](double gap) {
                    if (isRadialFace(face) || !(gap > kEnclosureGeometryTolerance)) return 1.0;
                    const double edge = face == ThermalNodeFace::TANGENTIAL_LEFT ? turn.physicalCoordinates[1] + turn.dimensions.height / 2.0
                                                                                 : turn.physicalCoordinates[1] - turn.dimensions.height / 2.0 - gap;
                    std::vector<std::pair<double, double>> spans;
                    for (const auto& [low, high] : outwardSpans[nodeIdx]) {
                        const double a = std::max(low, edge), b = std::min(high, edge + gap);
                        if (b > a) spans.push_back({a, b});
                    }
                    std::sort(spans.begin(), spans.end());
                    double covered = 0, cursor = edge;
                    for (const auto& [a, b] : spans) {
                        if (b > cursor) {
                            covered += b - std::max(a, cursor);
                            cursor = b;
                        }
                    }
                    return std::max(0.0, 1.0 - covered / gap);
                };
                double exposure = found->second.openStrips;
                for (const auto& facing : found->second.facing) {
                    exposure += facing.share * openMouth(facing.gap) * (1.0 - closedSlotShare(facing.gap, slotDepth));
                }
                // A face its turns cover whole comes out at 1 - (shares summing to 1): rounding, not an opening.
                return exposure < 1e-9 ? 0.0 : std::min(exposure, 1.0);
            };

            for (size_t i = 0; i < _nodes.size(); i++) {
                if (_nodes[i].part == ThermalNodePartType::AMBIENT) continue;
                
                // Check if this is a central column node or yoke (symmetry boundary on LEFT side)
                bool isCentralColumn = (_nodes[i].part == ThermalNodePartType::CORE_CENTRAL_COLUMN);
                bool isYoke = (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE ||
                              _nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE);
                bool isTurn = (_nodes[i].part == ThermalNodePartType::TURN);
                // ABT #1459: core exterior comes from the real core geometry, added below.
                if (isCentralColumn || isYoke || _nodes[i].part == ThermalNodePartType::CORE_LATERAL_COLUMN) continue;
                
                // Check each quadrant for convection exposure
                for (int qIdx = 0; qIdx < 4; ++qIdx) {
                    ThermalNodeFace face = _nodes[i].quadrants[qIdx].face;
                    if (face == ThermalNodeFace::NONE) continue;
                    
                    // Skip if this quadrant is already connected by conduction
                    std::string qKey = std::to_string(i) + "_" + std::string(magic_enum::enum_name(face));
                    if (connectedQuadrants.count(qKey) > 0) continue;
                    
                    // Symmetry boundary: Central column's LEFT face (RADIAL_INNER) is adiabatic
                    if (isCentralColumn && face == ThermalNodeFace::RADIAL_INNER) continue;
                    
                    // Symmetry boundary: Yoke's LEFT face (RADIAL_INNER) is adiabatic
                    if (isYoke && face == ThermalNodeFace::RADIAL_INNER) continue;
                    
                    // For turns: check if quadrant is blocked by another turn
                    if (isTurn) {
                        bool isBlocked = false;
                        double turnX = _nodes[i].physicalCoordinates[0];
                        double turnY = _nodes[i].physicalCoordinates[1];
                        
                        double turnWidth = _nodes[i].dimensions.width;
                        double turnHeight = _nodes[i].dimensions.height;

                        // Check if there's an insulation layer to the right of this turn
                        // If so, block RIGHT, TOP, and BOTTOM faces from convection
                        bool hasInsulationToRight = false;
                        double turnRightEdge = turnX + turnWidth / 2;
                        double turnTop = turnY + turnHeight / 2;
                        double turnBottom = turnY - turnHeight / 2;
                        
                        // ABT #1735: "outward" is away from the column the turn is wound on: +x for
                        // the main column and the -x leg, -x for the +x leg; and only a layer
                        // wrapping the same column covers it.
                        const bool outwardIsMinusX = isLateralWound(_nodes[i]) && lateralSide(_nodes[i]) > 0;
                        for (size_t j = 0; j < _nodes.size(); j++) {
                            if (_nodes[j].part != ThermalNodePartType::INSULATION_LAYER) continue;
                            if (_lateralPlacement && _nodes[j].woundColumnIndex != _nodes[i].woundColumnIndex) continue;
                            
                            double insX = _nodes[j].physicalCoordinates[0];
                            double insY = _nodes[j].physicalCoordinates[1];
                            double insWidth = _nodes[j].dimensions.width;
                            double insHeight = _nodes[j].dimensions.height;
                            
                            double insLeftEdge = insX - insWidth / 2;
                            double insTop = insY + insHeight / 2;
                            double insBottom = insY - insHeight / 2;
                            
                            // Check if insulation layer is to the right of this turn
                            // AND overlaps in Y (vertically)
                            bool isToTheRight = outwardIsMinusX ? (insX + insWidth / 2 <= turnX - turnWidth / 2)
                                                                : (insLeftEdge >= turnRightEdge);
                            bool overlapsVertically = !(insBottom > turnTop || insTop < turnBottom);
                            
                            if (isToTheRight && overlapsVertically) {
                                hasInsulationToRight = true;
                                if (THERMAL_DEBUG) {
                                    std::cout << "Turn " << _nodes[i].name << " has insulation layer to right: " 
                                              << _nodes[j].name << std::endl;
                                }
                                break;
                            }
                        }
                        
                        // Block RIGHT, TOP, and BOTTOM faces if there's insulation to the right
                        const ThermalNodeFace outwardFace = outwardIsMinusX ? ThermalNodeFace::RADIAL_INNER
                                                                            : ThermalNodeFace::RADIAL_OUTER;
                        if (hasInsulationToRight && 
                            (face == outwardFace || 
                             face == ThermalNodeFace::TANGENTIAL_LEFT || 
                             face == ThermalNodeFace::TANGENTIAL_RIGHT)) {
                            isBlocked = true;
                            // Update surface coverage to show as covered (for schematic visualization)
                            auto* q = _nodes[i].getQuadrant(face);
                            if (q) {
                                q->surfaceCoverage = 0.0;
                            }
                            if (THERMAL_DEBUG) {
                                std::cout << "Turn " << _nodes[i].name << " " 
                                          << magic_enum::enum_name(face) 
                                          << " face blocked by insulation to right" << std::endl;
                            }
                        }
                        
                        if (isBlocked) continue;

                        const double exposure = turnFaceExposure(i, face);
                        _nodes[i].getQuadrant(face)->surfaceCoverage = exposure;
                        if (!(exposure > 0)) continue;
                    }
                    
                    // All other exposed quadrants get convection
                    auto* q = _nodes[i].getQuadrant(face);
                    if (q && q->surfaceArea > 0) {
                        ThermalResistanceElement r;
                        r.nodeFromId = i;
                        r.quadrantFrom = face;
                        r.nodeToId = ambientIdx;
                        r.quadrantTo = ThermalNodeFace::NONE;
                        r.type = _config.includeForcedConvection ? 
                                 HeatTransferType::FORCED_CONVECTION : 
                                 HeatTransferType::NATURAL_CONVECTION;
                        r.resistance = q->calculateConvectionResistance(h_conv);
                        r.area = q->surfaceArea * q->surfaceCoverage;
                        // ABT #1816: between the bobbin flanges the air in front of a turn's outward face
                        // is still: the outer edge of the winding window bounds a recess the plume does not
                        // enter (an Elenbaas check on the E25 flyback finds no flowing channel there). Its
                        // conduction sits in series with the surface film, from the face to the flange rim.
                        // Under forced airflow the recess is swept, so it applies to natural convection only.
                        if (isTurn && r.type == HeatTransferType::NATURAL_CONVECTION && hasBobbinNodes() &&
                            !_isPlanar && !_lateralPlacement && face == ThermalNodeFace::RADIAL_OUTER) {
                            const double faceX = _nodes[i].physicalCoordinates[0] + _nodes[i].dimensions.width / 2.0;
                            const double rimX = bobbinFlangeRimX(_nodes[i]);
                            const double depth = rimX - faceX;
                            if (depth > 0 && r.area > 0) {
                                GapAirPath path;
                                path.gap = depth;
                                path.area = r.area;
                                r.gapAir.push_back(path);
                                r.resistance += path.resistance(gapAirThermalConductivity());
                            }
                        }
                        _resistances.push_back(r);
                    }
                }
            }
        } else {
            // Non-toroidal, non-concentric core (e.g., E/ETD shapes) - simplified convection
            for (size_t i = 0; i < _nodes.size(); i++) {
                if (_nodes[i].part == ThermalNodePartType::AMBIENT) continue;
                
                ThermalResistanceElement r;
                r.nodeFromId = i;
                r.quadrantFrom = ThermalNodeFace::NONE;
                r.nodeToId = ambientIdx;
                r.quadrantTo = ThermalNodeFace::NONE;
                r.type = _config.includeForcedConvection ? 
                         HeatTransferType::FORCED_CONVECTION : 
                         HeatTransferType::NATURAL_CONVECTION;
                double surfaceArea = _nodes[i].getTotalSurfaceArea();
                r.resistance = ThermalResistance::calculateConvectionResistance(h_conv, surfaceArea);
                r.area = surfaceArea;  // Store area for forced convection calculation
                _resistances.push_back(r);
            }
        }
    
    // Half-core symmetry correction: the CORE is modelled at half its depth, so its
    // convection surfaces represent only one half — double their area (halve R) to
    // account for the symmetric other half. Turns are NOT halved: they come from the
    // real winding at full geometry (a round turn is a full 2*pi*r loop independent of
    // core depth), so doubling their convection would over-cool the winding. The same
    // holds for INSULATION_LAYER since ABT #461: their quadrant areas are full-wrap
    // (axial span x computeTurnLengthAtRadius), exactly like turns. Skip both.
    for (size_t i = initialResistanceCount; i < _resistances.size(); ++i) {
        if (_resistances[i].type == HeatTransferType::NATURAL_CONVECTION ||
            _resistances[i].type == HeatTransferType::FORCED_CONVECTION) {
            size_t fromId = _resistances[i].nodeFromId;
            if (fromId < _nodes.size() && (_nodes[fromId].part == ThermalNodePartType::TURN ||
                                           _nodes[fromId].part == ThermalNodePartType::INSULATION_LAYER)) {
                continue;  // full-geometry wrap surfaces, not half-depth sections
            }
            _resistances[i].resistance /= 2.0;
            _resistances[i].area *= 2.0;
        }
    }

    // ABT #1459: the core's room-facing surface. The core used to convect from its quarter-model
    // quadrants doubled once (one lateral leg, half the plates, and the in-window face of the leg
    // counted as exterior): 13.4 cm2 on PQ 26/25 against ~26 cm2 of real exterior.
    if (_ringTopology) {
        addRingCoreExterior(ambientIdx, h_conv);   // both legs and both yokes, at full depth
    } else if (hasConcentricCoreNodes) {
        auto exterior = calculateConcentricCoreExteriorAreas();
        size_t topYokeIdx = _nodes.size(), bottomYokeIdx = _nodes.size(), lateralIdx = _nodes.size();
        for (size_t i = 0; i < _nodes.size(); ++i) {
            if (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE && topYokeIdx == _nodes.size()) topYokeIdx = i;
            if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE && bottomYokeIdx == _nodes.size()) bottomYokeIdx = i;
            if (_nodes[i].part == ThermalNodePartType::CORE_LATERAL_COLUMN && lateralIdx == _nodes.size()) lateralIdx = i;
        }
        if (topYokeIdx == _nodes.size() || bottomYokeIdx == _nodes.size()) {
            throw std::runtime_error("Temperature::createConcentricConvectionConnections: concentric core without top "
                                     "or bottom yoke node.");
        }
        auto addExterior = [&](size_t nodeIdx, ThermalNodeFace face, double area) {
            if (!(area > 0)) return;  // a face this family does not have (a drum's legs)
            ThermalResistanceElement r;
            r.nodeFromId = nodeIdx;
            r.quadrantFrom = face;
            r.nodeToId = ambientIdx;
            r.quadrantTo = ThermalNodeFace::NONE;
            r.type = _config.includeForcedConvection ? HeatTransferType::FORCED_CONVECTION
                                                     : HeatTransferType::NATURAL_CONVECTION;
            r.area = area;
            r.resistance = ThermalResistance::calculateConvectionResistance(h_conv, area);
            _resistances.push_back(r);
        };
        addExterior(topYokeIdx, ThermalNodeFace::TANGENTIAL_LEFT, exterior.plateFace);
        addExterior(topYokeIdx, ThermalNodeFace::RADIAL_OUTER, exterior.plateSideBand);
        addExterior(bottomYokeIdx, ThermalNodeFace::TANGENTIAL_RIGHT, exterior.secondPlateFace);
        addExterior(bottomYokeIdx, ThermalNodeFace::RADIAL_OUTER, exterior.secondPlateSideBand);
        if (_lateralPlacement) {
            // ABT #1735: each outer leg owns half of the legs' exterior (its outer face and its two
            // ends). A WOUND leg's faces over the window height are wrapped by its bobbin and winding
            // -- they look at the winding, not the room, exactly like the main column's -- and its
            // heat leaves through the winding (createWindingToEnclosureConnections).
            for (size_t legIndex : {_lateralPlacement->plusLegIndex, _lateralPlacement->minusLegIndex}) {
                if (!isLegWound(legIndex)) {
                    addExterior(legNodeIndex(legIndex), ThermalNodeFace::RADIAL_OUTER, exterior.lateralLegs / 2.0);
                }
            }
        } else if (lateralIdx != _nodes.size()) {
            addExterior(lateralIdx, ThermalNodeFace::RADIAL_OUTER, exterior.lateralLegs);
        } else if (exterior.lateralLegs > 0) {
            throw std::runtime_error("Temperature::createConcentricConvectionConnections: the core has a leg exterior "
                                     "but the network built no lateral column node to carry it.");
        }
    }

    // ABT #1816: the flanges' overhang. A flange is a plate around the whole column; the core yoke covers it only
    // inside the windows (the in-window share of its annulus). Beyond the core's depth its outer face and its rim
    // face the room; the quadrant model gave a flange only its in-window strip (27 mm2 per flange on E 25/13/7,
    // against ~180 mm2 of flange the 3D reference cools). The outer faces look up (top flange) and down (bottom
    // flange) with the column axis vertical, as the OMFEM 3D reference is solved.
    if (hasConcentricCoreNodes && hasBobbinNodes() && !_isPlanar && !_lateralPlacement) {
        auto bobbin = std::get<Bobbin>(_magnetic.get_mutable_coil().get_bobbin());
        auto description = bobbin.get_processed_description().value();
        auto windows = description.get_winding_windows();
        const double windowWidth = windows[0].get_width().value();
        const double windowMidX = windows[0].get_coordinates().value()[0];
        const double halfWidth = description.get_column_width().value();
        const double halfDepth = description.get_column_depth();
        const auto shape = description.get_column_shape();
        const double wall = description.get_wall_thickness();
        const double annulus = windowWidth * ThermalNetworkNode::computeTurnLengthAtRadius(windowMidX, shape, halfWidth, halfDepth);
        const double rim = wall * ThermalNetworkNode::computeTurnLengthAtRadius(windowMidX + windowWidth / 2.0, shape, halfWidth, halfDepth);
        const double overhang = 1.0 - inWindowFractionAtRadius(windowMidX);
        for (size_t i = 0; i < _nodes.size(); ++i) {
            const bool top = _nodes[i].part == ThermalNodePartType::BOBBIN_TOP_YOKE;
            const bool bottom = _nodes[i].part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE;
            if (!top && !bottom) continue;
            auto add = [&](double area, SurfaceOrientation orientation) {
                if (area <= 0) return;   // a flange the core's footprint encloses entirely has no room-facing face
                ThermalResistanceElement r;
                r.nodeFromId = i;
                r.quadrantFrom = top ? ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT;
                r.nodeToId = ambientIdx;
                r.quadrantTo = ThermalNodeFace::NONE;
                r.type = _config.includeForcedConvection ? HeatTransferType::FORCED_CONVECTION : HeatTransferType::NATURAL_CONVECTION;
                r.area = area;
                r.orientation = orientation;
                r.resistance = ThermalResistance::calculateConvectionResistance(h_conv, area);
                _resistances.push_back(r);
            };
            add(overhang * annulus, top ? SurfaceOrientation::HORIZONTAL_TOP : SurfaceOrientation::HORIZONTAL_BOTTOM);
            add(overhang * rim, SurfaceOrientation::VERTICAL);
        }
    }
}

// ============================================================================
// Helper Functions
// ============================================================================

double Temperature::calculateSurfaceDistance(const ThermalNetworkNode& node1, 
                                              const ThermalNetworkNode& node2) const {
    // Calculate true surface-to-surface distance by subtracting wire extents
    double dx = node1.physicalCoordinates[0] - node2.physicalCoordinates[0];
    double dy = node1.physicalCoordinates[1] - node2.physicalCoordinates[1];
    double dz = (node1.physicalCoordinates.size() > 2 && node2.physicalCoordinates.size() > 2)
                ? (node1.physicalCoordinates[2] - node2.physicalCoordinates[2]) : 0.0;
    double centerDistance = std::sqrt(dx*dx + dy*dy + dz*dz);
    
    // Subtract extents (half of minimum dimension) for each node
    double extent1 = std::min(node1.dimensions.width, node1.dimensions.height) / 2.0;
    double extent2 = std::min(node2.dimensions.width, node2.dimensions.height) / 2.0;
    double surfaceDistance = centerDistance - extent1 - extent2;
    
    return std::max(surfaceDistance, 0.0);
}

bool Temperature::shouldConnectQuadrants(const ThermalNetworkNode& node1, ThermalNodeFace face1,
                                          const ThermalNetworkNode& node2, ThermalNodeFace face2) const {
    // Use evaluateTurnPairDistance for consistent threshold logic
    auto geom = evaluateTurnPairDistance(node1, node2);
    return geom.shouldConnect;
}

double Temperature::calculateContactArea(const ThermalNodeQuadrant& q1, const ThermalNodeQuadrant& q2) const {
    if (q1.length <= 1e-9) {
        throw std::runtime_error("Temperature::calculateContactArea: Quadrant length is effectively zero (" +
                                 std::to_string(q1.length) + "). Cannot calculate contact area.");
    }
    if (q2.length <= 1e-9) {
        throw std::runtime_error("Temperature::calculateContactArea: Quadrant length is effectively zero (" +
                                 std::to_string(q2.length) + "). Cannot calculate contact area.");
    }
    double minLength = std::min(q1.length, q2.length);
    double height = q1.surfaceArea / q1.length;
    return height * minLength;
}

const std::optional<std::vector<Turn>>& Temperature::turnsDescription() {
    if (!_turnsDescriptionRead) {
        _turnsDescription = _magnetic.get_coil().get_turns_description();
        _turnsDescriptionRead = true;
    }
    return _turnsDescription;
}

const std::vector<Layer>& Temperature::insulationLayers() {
    if (!_insulationLayers) {
        const auto& coil = _magnetic.get_coil();
        if (!coil.get_sections_description()) {
            throw std::invalid_argument("Missing sections description");
        }
        if (!coil.get_layers_description()) {
            throw std::invalid_argument("Missing layers description");
        }
        _insulationLayers = coil.get_layers_description_insulation();
    }
    return _insulationLayers.value();
}

std::vector<Layer> Temperature::insulationLayersBetweenTurns(const Turn& firstTurn, const Turn& secondTurn) {
    if (_ringTopology) {
        // D5.2: only the first turn's own coil's tapes. A CONTIGUOUS window tests y only, so the other coil's tape at
        // a height between two touching turns would drop their link.
        static const std::vector<Layer> noTapes;
        const auto tapes = _ringTopology->insulationLayersOfColumn.find(woundColumnOfSection(firstTurn.get_section(), "turn " + firstTurn.get_name()));
        return StrayCapacitance::get_insulation_layers_between_two_turns_in_place(
            firstTurn, secondTurn, _magnetic.get_mutable_coil(), tapes == _ringTopology->insulationLayersOfColumn.end() ? noTapes : tapes->second);
    }
    const auto& layers = insulationLayers();
    return StrayCapacitance::get_insulation_layers_between_two_turns_in_place(firstTurn, secondTurn, _magnetic.get_mutable_coil(), layers);
}

double Temperature::getInsulationLayerThermalResistance(int turnIdx1, int turnIdx2, double contactArea) {
    if (contactArea <= 0.0) {
        throw std::runtime_error("Temperature::getInsulationLayerThermalResistance: Contact area is zero or negative (" +
                                 std::to_string(contactArea) + "). Cannot calculate thermal resistance.");
    }

    auto& coil = _magnetic.get_mutable_coil();
    const auto& turnsDescription = this->turnsDescription();

    if (turnIdx2 < 0) {
        // Turn-to-solid connection: read coating from the wire itself, no defaults.
        if (!turnsDescription || turnIdx1 < 0 || turnIdx1 >= static_cast<int>(turnsDescription->size())) {
            throw std::runtime_error("Temperature::getInsulationLayerThermalResistance: turnIdx1 " +
                                     std::to_string(turnIdx1) + " is out of range for turnsDescription.");
        }
        auto& turn = (*turnsDescription)[turnIdx1];
        size_t windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        Wire wire = coil.resolve_wire(windingIndex);
        double insulationThickness = wire.get_coating_thickness();
        double insulationK = wire.get_coating_thermal_conductivity();
        return ThermalResistance::calculateConductionResistance(insulationThickness, insulationK, contactArea);
    }

    if (!turnsDescription) {
        throw std::runtime_error("Temperature::getInsulationLayerThermalResistance: coil has no turnsDescription.");
    }
    if (turnIdx1 < 0 || turnIdx1 >= static_cast<int>(turnsDescription->size()) ||
        turnIdx2 >= static_cast<int>(turnsDescription->size())) {
        throw std::runtime_error("Temperature::getInsulationLayerThermalResistance: turn indices out of range (" +
                                 std::to_string(turnIdx1) + ", " + std::to_string(turnIdx2) + ") for turnsDescription size " +
                                 std::to_string(turnsDescription->size()) + ".");
    }

    auto& turn1 = (*turnsDescription)[turnIdx1];
    auto& turn2 = (*turnsDescription)[turnIdx2];

    auto layersBetween = insulationLayersBetweenTurns(turn1, turn2);

    double totalLayerResistance = 0.0;
    for (const auto& layer : layersBetween) {
        double layerThickness = coil.get_insulation_layer_thickness(layer);

        auto insulationMaterialOpt = layer.get_insulation_material();
        if (!insulationMaterialOpt.has_value()) {
            // [TEMP-FAIL-LAYER] dump full identity of offending layer
            std::string layerName = layer.get_name();
            std::string layerSection = layer.get_section().value_or("<no-section>");
            auto dims = layer.get_dimensions();
            auto coords = layer.get_coordinates();
            std::string dimsStr = "[";
            for (size_t k = 0; k < dims.size(); ++k) { if (k) dimsStr += ","; dimsStr += std::to_string(dims[k]); }
            dimsStr += "]";
            std::string coordsStr = "[";
            for (size_t k = 0; k < coords.size(); ++k) { if (k) coordsStr += ","; coordsStr += std::to_string(coords[k]); }
            coordsStr += "]";
            throw std::runtime_error("Temperature::getInsulationLayerThermalResistance: insulation layer between turns " +
                                     std::to_string(turnIdx1) + " and " + std::to_string(turnIdx2) +
                                     " has no insulation_material defined in MAS. Layer name='" + layerName +
                                     "' section='" + layerSection + "' dims=" + dimsStr + " coords=" + coordsStr + ".");
        }
        auto& insulationMaterial = insulationMaterialOpt.value();
        double layerK;
        if (std::holds_alternative<MAS::InsulationMaterial>(insulationMaterial)) {
            auto material = std::get<MAS::InsulationMaterial>(insulationMaterial);
            if (!material.get_thermal_conductivity().has_value()) {
                throw std::runtime_error("Temperature::getInsulationLayerThermalResistance: insulation material '" +
                                         material.get_name() +
                                         "' has no thermal_conductivity defined in MAS.");
            }
            layerK = material.get_thermal_conductivity().value();
        } else {
            std::string materialName = std::get<std::string>(insulationMaterial);
            layerK = ThermalResistance::getMaterialThermalConductivity(materialName);
        }

        totalLayerResistance += ThermalResistance::calculateConductionResistance(
            layerThickness, layerK, contactArea);
    }

    return totalLayerResistance;
}

bool Temperature::hasBobbinNodes() const {
    for (const auto& node : _nodes) {
        if (node.part == ThermalNodePartType::BOBBIN_CENTRAL_COLUMN) {
            return true;
        }
    }
    return false;
}

void Temperature::calculateSchematicScaling() {
    if (_nodes.empty()) {
        _scaleFactor = 1.0;
        return;
    }
    
    if (THERMAL_DEBUG) {
    }
    
    // Find bounding box of all physical coordinates
    // Skip insulation layer nodes to avoid excessive scaling from widely spaced layers
    double minX = 1e9, maxX = -1e9;
    double minY = 1e9, maxY = -1e9;
    
    for (const auto& node : _nodes) {
        if (node.physicalCoordinates.size() >= 2) {
            // Skip insulation layer nodes for scaling calculation
            if (node.part == ThermalNodePartType::INSULATION_LAYER) {
                continue;
            }
            minX = std::min(minX, node.physicalCoordinates[0]);
            maxX = std::max(maxX, node.physicalCoordinates[0]);
            minY = std::min(minY, node.physicalCoordinates[1]);
            maxY = std::max(maxY, node.physicalCoordinates[1]);
        }
    }
    
    // Calculate dimensions
    double width = maxX - minX;
    double height = maxY - minY;
    
    // Target schematic size (pixels)
    const double targetWidth = 400.0;
    const double targetHeight = 400.0;
    const double margin = 50.0;
    
    // Calculate scale factor to fit within target size
    double scaleX = (targetWidth - 2 * margin) / (width > 1e-6 ? width : 1.0);
    double scaleY = (targetHeight - 2 * margin) / (height > 1e-6 ? height : 1.0);
    _scaleFactor = std::min(scaleX, scaleY);
    
    // Center offset
    double centerX = (minX + maxX) / 2.0;
    double centerY = (minY + maxY) / 2.0;
    double schematicCenterX = targetWidth / 2.0;
    double schematicCenterY = targetHeight / 2.0;
    
    // Set schematic coordinates for each node based on physical coordinates
    for (auto& node : _nodes) {
        if (node.physicalCoordinates.size() >= 2) {
            double x = node.physicalCoordinates[0];
            double y = node.physicalCoordinates[1];
            
            // Transform: scale and center
            double schematicX = schematicCenterX + (x - centerX) * _scaleFactor;
            double schematicY = schematicCenterY + (y - centerY) * _scaleFactor;
            
            node.schematicCoordinates = {schematicX, schematicY};
        } else {
            // Default position for nodes without coordinates
            node.schematicCoordinates = {schematicCenterX, schematicCenterY};
        }
    }
    
    if (THERMAL_DEBUG) {
        std::cout << "Schematic scaling: scale=" << _scaleFactor 
                  << ", bounds=[" << minX*1000 << "," << minY*1000 << " to " 
                  << maxX*1000 << "," << maxY*1000 << "]mm" << std::endl;
    }
}

void Temperature::plotSchematic() {
    if (_config.schematicOutputPath.empty()) return;
    
    std::filesystem::path outFile = _config.schematicOutputPath;
    std::filesystem::create_directories(outFile.parent_path());
    
    json schematic;
    schematic["nodes"] = json::array();
    for (const auto& node : _nodes) {
        schematic["nodes"].push_back(node.toJson());
    }
    
    schematic["resistances"] = json::array();
    for (const auto& res : _resistances) {
        json r;
        r["nodeFromId"] = res.nodeFromId;
        r["quadrantFrom"] = magic_enum::enum_name(res.quadrantFrom);
        r["nodeToId"] = res.nodeToId;
        r["quadrantTo"] = magic_enum::enum_name(res.quadrantTo);
        r["type"] = magic_enum::enum_name(res.type);
        r["resistance"] = res.resistance;
        schematic["resistances"].push_back(r);
    }
    
    std::ofstream file(outFile.string() + ".json");
    file << schematic.dump(2);
    file.close();
}

// ============================================================================
// Solver
// ============================================================================


// IMP-5: Recalculate temperature-dependent convection/radiation resistances
void Temperature::recalculateConvectionResistances(const std::vector<double>& temperatures) {
    // Convection and radiation are SEPARATE resistor types here (h_conv is pure convection;
    // see createConvectionConnections). RADIATION resistors — turn->core and core->ambient
    // (ABT #461) — are re-evaluated from BOTH endpoint temperatures each iteration, which is
    // what makes the T^3-dependent coefficient converge with the solution. A historical note:
    // radiation was once lumped into h_conv at build and silently overwritten here; and a later
    // attempt radiated EVERY surface to ambient at view factor 1, over-cooling badly (interior
    // winding surfaces see ferrite, not the room). The split model above replaces both.
    // Characteristic length for the convection correlations: the COMPONENT's height, the
    // scale of the boundary layer that actually develops along a compact magnetic part
    // (ABT #461). The previous per-resistor sqrt(area) fed millimetre lengths into the
    // Rayleigh correlation — a laminar thin-boundary-layer regime that returned h of
    // 25-53 W/m2K on small facets against the 5-15 physical for these sizes, silently
    // compensating the under-counted wrap areas fixed alongside this.
    double characteristicLength = 0.0;
    {
        auto processedCore = _magnetic.get_core().get_processed_description();
        if (!processedCore || processedCore->get_height() <= 0) {
            throw std::runtime_error("Temperature::recalculateConvectionResistances: core processed "
                                     "description with a positive height is required for the "
                                     "convection characteristic length.");
        }
        characteristicLength = processedCore->get_height();
    }
    for (auto& res : _resistances) {
        if (res.nodeFromId >= temperatures.size()) continue;
        double surfaceTemp = temperatures[res.nodeFromId];
        double ambientTemp = _config.ambientTemperature;
        // ABT #1735: a surface whose builder set its own boundary-layer length uses it for the
        // natural-convection term (the forced term's length is the flow length over the part).
        double naturalLength = res.characteristicLength ? res.characteristicLength.value() : characteristicLength;
        if (res.type == HeatTransferType::CONDUCTION && !res.gapAir.empty()) {
            // ABT #1816: the still air in a conduction path sits between its two ends, so its conductivity is taken at
            // their mean temperature, not at the room's: in a winding at 270 C it conducts about 60 % better.
            double otherTemp = (res.nodeToId < temperatures.size()) ? temperatures[res.nodeToId] : ambientTemp;
            double kAir = FluidProperties::getAirProperties((surfaceTemp + otherTemp) / 2.0).thermalConductivity;
            double total = res.solidResistance;
            for (const auto& path : res.gapAir) total += path.resistance(kAir);
            res.resistance = total;
        } else if (res.type == HeatTransferType::NATURAL_CONVECTION && res.area > 0) {
            double h_new = ThermalResistance::calculateNaturalConvectionCoefficient(
                surfaceTemp, ambientTemp, naturalLength, res.orientation);
            if (h_new > 0) {
                res.resistance = 1.0 / (h_new * res.area);
                // ABT #1816: still air between the flanges, in series, at its film temperature.
                if (!res.gapAir.empty()) {
                    double kAir = FluidProperties::getAirProperties((surfaceTemp + ambientTemp) / 2.0).thermalConductivity;
                    for (const auto& path : res.gapAir) res.resistance += path.resistance(kAir);
                }
            }
        } else if (res.type == HeatTransferType::FORCED_CONVECTION && res.area > 0) {
            // ABT #838: MIXED convection, the same law applyForcedConvectionCooling uses when it
            // builds these resistors -- h = (h_natural^3 + h_forced^3)^(1/3). This used to be pure
            // forced convection, a SECOND and independent implementation, so the blend survived
            // only until the first recalculation and buoyancy was then dropped for the rest of the
            // solve. At low airflow the two differ by tens of percent (they converge only once
            // forced dominates), and the natural term is the one that carries the surface's own
            // temperature rise. One law, evaluated here every iteration from the current
            // temperatures, is what the two callers now share.
            double h_forced = ThermalResistance::calculateForcedConvectionCoefficient(
                _config.airVelocity, characteristicLength, surfaceTemp);
            double h_natural = ThermalResistance::calculateNaturalConvectionCoefficient(
                surfaceTemp, ambientTemp, naturalLength, res.orientation);
            double h_new = CoolingUtils::calculateMixedConvectionCoefficient(h_natural, h_forced);
            if (h_new > 0) res.resistance = 1.0 / (h_new * res.area);
        } else if (res.type == HeatTransferType::RADIATION && res.area > 0) {
            // Radiation connects a winding surface to the facing core node (not ambient),
            // so evaluate the coefficient from BOTH endpoint temperatures.
            double otherTemp = (res.nodeToId < temperatures.size())
                                   ? temperatures[res.nodeToId]
                                   : _config.ambientTemperature;
            double h_rad = ThermalResistance::calculateRadiationCoefficient(
                surfaceTemp, otherTemp, res.emissivity);  // ABT #838: this surface's own value
            if (h_rad > 0) res.resistance = 1.0 / (h_rad * res.area);
        }
    }
}

std::vector<size_t> Temperature::nodesWithoutPathToRoots(size_t nodeCount,
                                                         const std::vector<ThermalResistanceElement>& resistances,
                                                         const std::vector<size_t>& roots) {
    std::vector<std::vector<size_t>> adjacency(nodeCount);
    for (const auto& res : resistances) {
        if (res.nodeFromId >= nodeCount || res.nodeToId >= nodeCount) {
            throw std::runtime_error(
                "Temperature::nodesWithoutPathToRoots: resistance references a node index out of range (from=" +
                std::to_string(res.nodeFromId) + ", to=" + std::to_string(res.nodeToId) + ", node count=" +
                std::to_string(nodeCount) + ").");
        }
        adjacency[res.nodeFromId].push_back(res.nodeToId);
        adjacency[res.nodeToId].push_back(res.nodeFromId);
    }
    std::vector<bool> reached(nodeCount, false);
    std::vector<size_t> frontier;
    for (size_t root : roots) {
        if (root < nodeCount && !reached[root]) {
            reached[root] = true;
            frontier.push_back(root);
        }
    }
    while (!frontier.empty()) {
        const size_t current = frontier.back();
        frontier.pop_back();
        for (size_t neighbour : adjacency[current]) {
            if (!reached[neighbour]) {
                reached[neighbour] = true;
                frontier.push_back(neighbour);
            }
        }
    }
    std::vector<size_t> stranded;
    for (size_t i = 0; i < nodeCount; ++i) {
        if (!reached[i]) {
            stranded.push_back(i);
        }
    }
    return stranded;
}

ThermalResult Temperature::solveThermalCircuit() {
    size_t n = _nodes.size();
    if (n == 0) {
        throw std::runtime_error("Temperature::solveThermalCircuit: Thermal network has zero nodes. "
                                 "The thermal model was not properly built.");
    }

    // Find the ambient node (look for AMBIENT part type, not just last node)
    size_t ambientIdx = n - 1;  // Default to last node
    for (size_t i = 0; i < n; ++i) {
        if (_nodes[i].isAmbient()) {
            ambientIdx = i;
            break;
        }
    }
    
    std::vector<double> temperatures(n, _config.ambientTemperature);
    std::vector<double> powerInputs(n, 0.0);
    
    for (size_t i = 0; i < n; ++i) {
        powerInputs[i] = _nodes[i].powerDissipation;
    }
    
    size_t iteration = 0;
    bool converged = false;
    std::vector<double> oldTemperatures = temperatures;
    
    // The conductance matrix is built straight into the augmented system [G | P] the solver
    // eliminates in place: column n holds the power inputs (and the fixed temperatures).
    SimpleMatrix G(n, n + 1, 0.0);
    while (iteration < _config.maxIterations && !converged) {
        // IMP-5
        if (iteration > 0) { recalculateConvectionResistances(temperatures); }

        G.setZero();

        for (const auto& res : _resistances) {
            size_t i = res.nodeFromId;
            size_t j = res.nodeToId;

            // Both endpoints must reference real nodes. The previous code guarded only
            // `if (j < n)` and, when j was out of range, added g to G(i,i) with no
            // off-diagonal term — silently grounding node i to an implicit 0 K reference
            // (0 °C, not ambient), corrupting the solution. A resistor pointing outside the
            // node set is a build inconsistency, so fail loudly instead.
            if (i >= n || j >= n) {
                throw std::runtime_error(
                    "Temperature::solveThermalCircuit: resistance references a node index out of range (from=" +
                    std::to_string(i) + ", to=" + std::to_string(j) + ", node count=" + std::to_string(n) +
                    "). The thermal network was built inconsistently.");
            }

            double g = 1.0 / std::max(res.resistance, 1e-9);
            G(i, i) += g;
            G(j, j) += g;
            G(i, j) -= g;
            G(j, i) -= g;
        }

        // Set ambient node as fixed temperature
        G.setRowZero(ambientIdx);
        G(ambientIdx, ambientIdx) = 1.0;
        powerInputs[ambientIdx] = _config.ambientTemperature;
        
        // Set any fixed temperature nodes (cold plate, etc.)
        for (size_t i = 0; i < n; ++i) {
            if (_nodes[i].isFixedTemperature && i != ambientIdx) {
                G.setRowZero(i);
                G(i, i) = 1.0;
                powerInputs[i] = _nodes[i].temperature;
            }
        }
        
        // Diagnose disconnected nodes before attempting solve. CONNECTIVITY, not degree (see
        // nodesWithoutPathToRoots): measured on the RM 10/13 field report, eleven runaway litz
        // turns outside the core kept their convection to ambient, so only the one turn left
        // inside the window was stranded -- but an island whose members only touch each other
        // passed the old G(i,i) test and went to a singular solve.
        // The network's topology (its nodes and which of them each resistor joins) is the same at
        // every iteration -- only the convection and radiation values are recalculated -- so its
        // connectivity is checked once, at the first iteration.
        if (iteration == 0) {
            std::vector<size_t> roots;
            for (size_t i = 0; i < n; ++i) {
                if (i == ambientIdx || _nodes[i].isFixedTemperature) {
                    roots.push_back(i);
                }
            }
            std::vector<size_t> disconnectedNodes = nodesWithoutPathToRoots(n, _resistances, roots);
            if (!disconnectedNodes.empty()) {
                std::string msg = "Temperature::solveThermalCircuit: " + std::to_string(disconnectedNodes.size()) + " disconnected node(s) found (no thermal path to ambient or any fixed-temperature node; an island is listed with all its members):\n";
                for (size_t idx : disconnectedNodes) {
                    msg += "  Node " + std::to_string(idx) + ": name='" + _nodes[idx].name + "' part=";
                    switch (_nodes[idx].part) {
                        case ThermalNodePartType::TURN:                  msg += "TURN"; break;
                        case ThermalNodePartType::CORE_CENTRAL_COLUMN:   msg += "CORE_CENTRAL_COLUMN"; break;
                        case ThermalNodePartType::CORE_LATERAL_COLUMN:   msg += "CORE_LATERAL_COLUMN"; break;
                        case ThermalNodePartType::CORE_TOP_YOKE:         msg += "CORE_TOP_YOKE"; break;
                        case ThermalNodePartType::CORE_BOTTOM_YOKE:      msg += "CORE_BOTTOM_YOKE"; break;
                        case ThermalNodePartType::CORE_TOROIDAL_SEGMENT: msg += "CORE_TOROIDAL_SEGMENT"; break;
                        case ThermalNodePartType::INSULATION_LAYER:      msg += "INSULATION_LAYER"; break;
                        case ThermalNodePartType::AMBIENT:               msg += "AMBIENT"; break;
                        default:                                          msg += "OTHER"; break;
                    }
                    msg += " power=" + std::to_string(_nodes[idx].powerDissipation) + "W";
                    if (_nodes[idx].physicalCoordinates.size() >= 2) {
                        msg += " at (" + std::to_string(_nodes[idx].physicalCoordinates[0] * 1000) + ", "
                             + std::to_string(_nodes[idx].physicalCoordinates[1] * 1000) + ") mm";
                    }
                    // Nearest neighbours: makes the missed-connection geometry visible in the error.
                    std::vector<std::pair<double, size_t>> byDistance;
                    for (size_t j = 0; j < n; ++j) {
                        if (j == idx || _nodes[j].physicalCoordinates.size() < 2 ||
                            _nodes[idx].physicalCoordinates.size() < 2) continue;
                        double dx = _nodes[j].physicalCoordinates[0] - _nodes[idx].physicalCoordinates[0];
                        double dy = _nodes[j].physicalCoordinates[1] - _nodes[idx].physicalCoordinates[1];
                        byDistance.push_back({std::sqrt(dx * dx + dy * dy), j});
                    }
                    std::sort(byDistance.begin(), byDistance.end());
                    msg += "; nearest:";
                    for (size_t k = 0; k < std::min<size_t>(3, byDistance.size()); ++k) {
                        msg += " " + _nodes[byDistance[k].second].name + " ("
                             + std::to_string(byDistance[k].first * 1000) + " mm)";
                    }
                    msg += "\n";
                }
                throw std::runtime_error(msg);
            }
        }

        try {
            // IMP-10: Non-throwing solve
            bool solveSuccess = true;
            for (size_t i = 0; i < n; ++i) {
                G(i, n) = powerInputs[i];
            }
            temperatures = SimpleMatrix::solve_augmented_in_place(G, solveSuccess);
            if (!solveSuccess) {
                throw std::runtime_error("Temperature::solveThermalCircuit: Thermal matrix is singular (not solvable). "
                                         "This indicates disconnected thermal nodes or missing boundary conditions.");
            }
        } catch (const std::exception& e) {
            throw std::runtime_error("Temperature::solveThermalCircuit: Solver failed with exception: " +
                                     std::string(e.what()));
        }
        
        // Check for NaN or infinite temperatures
        bool hasInvalidTemps = false;
        for (size_t i = 0; i < n; ++i) {
            if (!std::isfinite(temperatures[i])) {
                hasInvalidTemps = true;
            }
        }
        if (hasInvalidTemps) {
            throw std::runtime_error("Temperature::solveThermalCircuit: Solver produced NaN or infinite temperatures at iteration " +
                                     std::to_string(iteration) + ". This indicates a numerical instability in the thermal network.");
        }

        // Under-relax the update (ABT #461). The radiation resistors' coefficients go as T^3,
        // and with radiation now carrying most of the heat at high temperature, the plain
        // fixed-point iteration (solve at last iteration's coefficients, swap in the new
        // temperatures wholesale) overshoots and oscillates between a hot and a cold state
        // instead of settling. Blending each new solution half-way with the previous one is
        // the standard damping for temperature-dependent-coefficient loops; the convergence
        // test below then measures the APPLIED step, so the criterion keeps its meaning.
        // Fixed nodes are exempt so a Dirichlet boundary (ambient, cold plate) is never
        // relaxed away from its imposed value.
        if (iteration > 0) {
            for (size_t i = 0; i < n; ++i) {
                if (i == ambientIdx || _nodes[i].isFixedTemperature) continue;
                temperatures[i] = 0.5 * temperatures[i] + 0.5 * oldTemperatures[i];
            }
        }

        converged = true;
        for (size_t i = 0; i < n; ++i) {
            if (std::abs(temperatures[i] - oldTemperatures[i]) > _config.convergenceTolerance) {
                converged = false;
                break;
            }
        }

        oldTemperatures = temperatures;
        iteration++;
    }
    
    for (size_t i = 0; i < n; ++i) {
        _nodes[i].temperature = temperatures[i];
    }

    // ABT #1816: each iteration solves with resistances built from the previous iteration's
    // temperatures, so on exit they lag the reported ones by a step. Re-evaluate them once from
    // the final temperatures, so the network handed back (and every heat flow read from it) is
    // the one those temperatures belong to.
    recalculateConvectionResistances(temperatures);

    // Diagnostic (ABT #461): converged heat budget — where each watt exits, grouped by
    // (source part, transfer type), with per-path effective h. Enabled with OM_THERMAL_BUDGET=1.
    // This is what exposed the halved core loss (input printed 0.83 W of a real 1.46 W) and the
    // winding bottleneck (watts leaving through under-counted areas at inflated effective h).
    if (std::getenv("OM_THERMAL_BUDGET")) {
        auto partName = [&](size_t idx) -> std::string {
            return std::string(magic_enum::enum_name(_nodes[idx].part));
        };
        std::map<std::string, double> flowToAmbient;
        std::map<std::string, double> areaToAmbient;
        double totalToAmbient = 0;
        for (const auto& res : _resistances) {
            if (res.nodeToId != ambientIdx || res.nodeFromId >= n) continue;
            double q = (temperatures[res.nodeFromId] - temperatures[ambientIdx]) / std::max(res.resistance, 1e-12);
            std::string key = partName(res.nodeFromId) + "/" + std::string(magic_enum::enum_name(res.type));
            flowToAmbient[key] += q;
            areaToAmbient[key] += res.area;
            totalToAmbient += q;
        }
        double totalInput = 0;
        for (size_t i = 0; i < n; ++i) {
            if (i != ambientIdx && !_nodes[i].isFixedTemperature) totalInput += _nodes[i].powerDissipation;
        }
        double maxTemp = _config.ambientTemperature;
        for (size_t i = 0; i < n; ++i) maxTemp = std::max(maxTemp, temperatures[i]);
        std::cout << "[BUDGET] input = " << totalInput << " W, to ambient = " << totalToAmbient
                  << " W, converged = " << converged << " in " << iteration
                  << " iters, maxT = " << maxTemp << "\n";
        for (auto& kv : flowToAmbient) {
            std::cout << "[BUDGET]   " << kv.first << " : " << kv.second << " W  (area " << areaToAmbient[kv.first] * 1e4 << " cm2)\n";
        }
        // Effective h per ambient-facing path: q / (A * dT) tells whether a coefficient is inflated.
        std::map<std::string, double> dTn, dTd;
        for (const auto& res : _resistances) {
            if (res.nodeToId != ambientIdx || res.nodeFromId >= n || res.area <= 0) continue;
            std::string key = partName(res.nodeFromId) + "/" + std::string(magic_enum::enum_name(res.type));
            double dT = temperatures[res.nodeFromId] - temperatures[ambientIdx];
            dTn[key] += dT * res.area;
            dTd[key] += res.area;
        }
        for (auto& kv : flowToAmbient) {
            double meanDT = dTd[kv.first] > 0 ? dTn[kv.first] / dTd[kv.first] : 0;
            if (meanDT > 0 && areaToAmbient[kv.first] > 0) {
                std::cout << "[BUDGET]   " << kv.first << " : h_eff = "
                          << kv.second / (areaToAmbient[kv.first] * meanDT) << " W/m2K at mean dT " << meanDT << "\n";
            }
        }
    }

    // ABT #837: a diverged fixed point must not be reported as a temperature. `converged` was
    // set faithfully here and then checked by NOTHING in src/ — every production consumer
    // (MagneticSimulator's core-loss iteration and datasheet builder, Magnetic::
    // calculate_rated_current's bisection, the adviser's temperature filter) read
    // maximumTemperature straight out and published or gated on it. A non-convergent solve
    // returns whatever the last relaxed iterate happened to be, which is not an estimate of
    // anything. Refuse instead: per the no-fallbacks rule, a loud failure is worth more than a
    // confident wrong number, and rated currents and datasheet temperature rises are derived
    // from this value.
    if (!converged && _config.requireConvergence) {
        throw ThermalNetworkNotConvergedException(
            "No steady temperature: the thermal model does not settle for these losses (it did not converge in " +
            std::to_string(_config.maxIterations) + " iterations, tolerance " +
            format_significant(_config.convergenceTolerance) + " K), so no temperature is given. Lower the "
            "losses of this operating point or improve its cooling.");
    }

    ThermalResult result;
    result.converged = converged;
    result.iterationsToConverge = iteration;
    result.thermalResistances = _resistances;
    
    result.maximumTemperature = _config.ambientTemperature;
    for (size_t i = 0; i < n; ++i) {
        // Skip the ambient node by IDENTITY, not by position: the previous `i < n - 1`
        // assumed ambient was the last node, but applyHeatsinkCooling / applyColdPlateCooling
        // append their nodes AFTER ambient, so the old loop both omitted a real node and
        // (when cooling was applied) scanned the ambient node into the maximum.
        if (_nodes[i].part == ThermalNodePartType::AMBIENT) continue;
        result.nodeTemperatures[_nodes[i].name] = temperatures[i];
        if (temperatures[i] > result.maximumTemperature) {
            result.maximumTemperature = temperatures[i];
        }
        if (THERMAL_DEBUG && _nodes[i].part == ThermalNodePartType::TURN) {
            std::cout << "  " << _nodes[i].name << ": " << temperatures[i] << "°C" << std::endl;
        }
    }
    double totalPower = 0.0;
    for (size_t i = 0; i < n; ++i) {
        totalPower += _nodes[i].powerDissipation;
    }
    
    if (totalPower > 0) {
        result.totalThermalResistance = (result.maximumTemperature - _config.ambientTemperature) / totalPower;
    } else {
        result.totalThermalResistance = 0;
    }
    
    double coreTempSum = 0.0;
    size_t coreCount = 0;
    double coilTempSum = 0.0;
    size_t coilCount = 0;
    
    for (size_t i = 0; i < n; ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT ||
            _nodes[i].part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
            _nodes[i].part == ThermalNodePartType::CORE_LATERAL_COLUMN ||
            _nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE ||
            _nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE) {
            coreTempSum += temperatures[i];
            coreCount++;
            if (!result.maximumCoreTemperature || temperatures[i] > result.maximumCoreTemperature.value()) {
                result.maximumCoreTemperature = temperatures[i];
            }
        } else if (_nodes[i].part == ThermalNodePartType::TURN) {
            coilTempSum += temperatures[i];
            coilCount++;
            if (!result.maximumTurnTemperature || temperatures[i] > result.maximumTurnTemperature.value()) {
                result.maximumTurnTemperature = temperatures[i];
                result.hottestTurnCoordinates = _nodes[i].physicalCoordinates;
            }
        }
    }
    
    result.averageCoreTemperature = coreCount > 0 ? coreTempSum / coreCount : _config.ambientTemperature;
    result.averageCoilTemperature = coilCount > 0 ? coilTempSum / coilCount : _config.ambientTemperature;
    if (coilCount > 0) {
        result.averageTurnTemperature = coilTempSum / coilCount;
    }
    result.methodUsed = "Quadrant-based Thermal Equivalent Circuit";
    
    return result;
}

double Temperature::getBulkThermalResistance() const {
    double totalPower = 0.0;
    for (const auto& node : _nodes) {
        totalPower += node.powerDissipation;
    }
    
    if (totalPower <= 0) return 0.0;
    
    double maxTemp = _config.ambientTemperature;
    for (const auto& node : _nodes) {
        if (node.temperature > maxTemp) {
            maxTemp = node.temperature;
        }
    }
    
    return (maxTemp - _config.ambientTemperature) / totalPower;
}

std::map<std::string, double> Temperature::getTemperaturesByComponentType() const {
    std::map<std::string, double> result;
    
    for (const auto& node : _nodes) {
        if (node.part == ThermalNodePartType::AMBIENT) continue;
        
        std::string category;
        switch (node.part) {
            case ThermalNodePartType::CORE_CENTRAL_COLUMN:
            case ThermalNodePartType::CORE_LATERAL_COLUMN:
            case ThermalNodePartType::CORE_TOP_YOKE:
            case ThermalNodePartType::CORE_BOTTOM_YOKE:
            case ThermalNodePartType::CORE_TOROIDAL_SEGMENT:
                category = "core";
                break;
            case ThermalNodePartType::BOBBIN_CENTRAL_COLUMN:
            case ThermalNodePartType::BOBBIN_TOP_YOKE:
            case ThermalNodePartType::BOBBIN_BOTTOM_YOKE:
                category = "bobbin";
                break;
            case ThermalNodePartType::TURN:
                if (node.windingIndex.has_value()) {
                    category = "winding " + std::to_string(node.windingIndex.value());
                } else {
                    category = "winding";
                }
                break;
            case ThermalNodePartType::INSULATION_LAYER:
                category = "insulation";
                break;
            case ThermalNodePartType::HEATSINK:
                category = "heatsink";
                break;
            case ThermalNodePartType::COLD_PLATE:
                category = "cold plate";
                break;
            default:
                continue;
        }
        
        auto it = result.find(category);
        if (it == result.end()) {
            result[category] = node.temperature;
        } else {
            it->second = std::max(it->second, node.temperature);
        }
    }
    
    return result;
}

std::map<std::string, double> Temperature::getTemperaturePerTurn() const {
    // For toroidal cores, a single turn is split into inner/outer nodes
    // (e.g. "Turn_W0_T3_Inner", "Turn_W0_T3_Outer"). We merge them by
    // stripping the suffix and taking the maximum.
    std::map<std::string, double> result;
    
    for (const auto& node : _nodes) {
        if (node.part != ThermalNodePartType::TURN) continue;
        
        std::string key = node.name;
        // Strip "_Inner" or "_Outer" suffix to group toroidal half-nodes
        const std::string innerSuffix = "_Inner";
        const std::string outerSuffix = "_Outer";
        if (key.size() > innerSuffix.size() &&
            key.compare(key.size() - innerSuffix.size(), innerSuffix.size(), innerSuffix) == 0) {
            key = key.substr(0, key.size() - innerSuffix.size());
        } else if (key.size() > outerSuffix.size() &&
                   key.compare(key.size() - outerSuffix.size(), outerSuffix.size(), outerSuffix) == 0) {
            key = key.substr(0, key.size() - outerSuffix.size());
        }
        
        auto it = result.find(key);
        if (it == result.end()) {
            result[key] = node.temperature;
        } else {
            it->second = std::max(it->second, node.temperature);
        }
    }
    
    return result;
}

double Temperature::getTemperatureAtPoint(const std::vector<double>& point) const {
    if (point.size() < 2) {
        throw std::runtime_error("Temperature::getTemperatureAtPoint: Point must have at least 2 coordinates (x, y).");
    }
    
    double minDist = 1e9;
    double nearestTemp = _config.ambientTemperature;
    
    for (const auto& node : _nodes) {
        if (node.part == ThermalNodePartType::AMBIENT) continue;
        
        double dx = node.physicalCoordinates[0] - point[0];
        double dy = node.physicalCoordinates[1] - point[1];
        double dist = std::sqrt(dx*dx + dy*dy);
        
        if (dist < minDist) {
            minDist = dist;
            nearestTemp = node.temperature;
        }
    }
    
    return nearestTemp;
}

// ============================================================================
// Cooling Application Methods
// ============================================================================

void Temperature::applyMasCooling(const MAS::Cooling& cooling) {
    auto type = CoolingUtils::detectCoolingType(cooling);
    
    if (THERMAL_DEBUG) {
    }
    
    switch (type) {
        case CoolingType::FORCED_CONVECTION:
            applyForcedConvection(cooling);
            break;
        case CoolingType::HEATSINK:
            applyHeatsinkCooling(cooling);
            break;
        case CoolingType::COLD_PLATE:
            applyColdPlateCooling(cooling);
            break;
        case CoolingType::NATURAL_CONVECTION:
            // Default behavior, no special handling needed
            break;
        case CoolingType::UNKNOWN:
            std::cerr << "Warning: Unknown cooling type in MAS::Cooling" << std::endl;
            break;
    }
}

void Temperature::applyForcedConvection(const MAS::Cooling& cooling) {
    if (!cooling.get_velocity().has_value() || cooling.get_velocity().value().empty()) {
        throw std::runtime_error("Temperature::applyForcedConvection: Forced convection requested but velocity is missing or empty.");
    }
    
    // Use the MAGNITUDE of the velocity vector, not just the x-component: airflow
    // specified along y or z (or any diagonal) previously collapsed to ~0 and silently
    // degraded forced convection to natural.
    const std::vector<double> velocityComponents = cooling.get_velocity().value();
    double velocity = 0.0;
    for (double component : velocityComponents) {
        velocity += component * component;
    }
    velocity = std::sqrt(velocity); // m/s, vector magnitude

    // Store velocity in config so recalculateConvectionResistances can use it
    _config.airVelocity = velocity;
    _config.includeForcedConvection = true;
    
    if (THERMAL_DEBUG) {
    }
    
    for (auto& resistance : _resistances) {
        if (resistance.type == HeatTransferType::NATURAL_CONVECTION) {
            // Skip resistances with zero or invalid area
            if (resistance.area <= 1e-15) {
                if (THERMAL_DEBUG) {
                    std::cerr << "Warning: Skipping forced convection for resistance with invalid area: " << resistance.area << std::endl;
                }
                continue;
            }
            
            // Get current surface temperature and ambient
            double surfaceTemp = _nodes[resistance.nodeFromId].temperature;
            double ambientTemp = _config.ambientTemperature;
            
            // Calculate forced convection coefficient
            double charLength = std::sqrt(resistance.area);
            double h_forced = CoolingUtils::calculateForcedConvectionCoefficient(
                surfaceTemp, ambientTemp, velocity, charLength);
            
            // Calculate natural convection coefficient (from existing resistance)
            double h_natural = 1.0 / (std::max(resistance.resistance, 1e-9) * resistance.area);
            
            // Mixed convection formula
            double h_total = CoolingUtils::calculateMixedConvectionCoefficient(h_natural, h_forced);
            
            // Update resistance (ensure we don't get infinity)
            if (h_total > 1e-9) {
                resistance.resistance = 1.0 / (h_total * resistance.area);
                resistance.type = HeatTransferType::FORCED_CONVECTION;
            }
        }
    }
}

// ABT #1611 (Alf 2026-10-24): only the face of a node that touches the plate conducts into it. A
// yoke (core or bobbin, concentric) touches with its face normal to the plate: TANGENTIAL_LEFT is its
// +Y face, TANGENTIAL_RIGHT its -Y face (initializeConcentricCoreQuadrants). A toroidal segment's
// exterior faces are its two radial faces (the tangential ones join it to its neighbours); the one
// whose outward normal points at the plate is the one in contact.
static double plate_contact_area(const ThermalNetworkNode& node, double plateDirectionY) {
    if (node.part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT) {
        double x = node.physicalCoordinates[0];
        double y = node.physicalCoordinates[1];
        double radius = std::hypot(x, y);
        if (!(radius > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Temperature: toroidal segment " + node.name + " sits at the ring centre, so its radial faces have no direction");
        }
        // Outward normal of RADIAL_OUTER is (x, y)/r; RADIAL_INNER's is its opposite.
        double outerNormalTowardPlate = (y / radius) * plateDirectionY;
        ThermalNodeFace contactFace = outerNormalTowardPlate > 0 ? ThermalNodeFace::RADIAL_OUTER : ThermalNodeFace::RADIAL_INNER;
        if (outerNormalTowardPlate == 0) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Temperature: toroidal segment " + node.name + " has no radial face pointing at the plate");
        }
        auto quadrant = node.getQuadrant(contactFace);
        if (!quadrant || !(quadrant->surfaceArea > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Temperature: toroidal segment " + node.name + " has no area on the face touching the plate");
        }
        return quadrant->surfaceArea;
    }
    auto quadrant = node.getQuadrant(plateDirectionY > 0 ? ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT);
    if (!quadrant || !(quadrant->surfaceArea > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Temperature: node " + node.name + " has no area on the face touching the plate");
    }
    return quadrant->surfaceArea;
}

// ABT #1611 (Alf 2026-10-24): a heatsink or cold plate conducts through its interface; without the
// interface's area-specific resistance there is no number to use (was a silent 0.5 K/W).
static double interface_area_specific_resistance(const MAS::Cooling& cooling, const std::string& coolingName) {
    if (!cooling.get_interface_thermal_resistance()) {
        // An error in the operating conditions, not in the magnetic: an adviser stops on it (ABT #2376).
        throw InvalidOperatingConditionsException(ErrorCode::MISSING_DATA,
            "Temperature: the " + coolingName + " has no interfaceThermalResistance (area-specific, K*m^2/W) "
            "for the thermal interface between the core and the " + coolingName);
    }
    return cooling.get_interface_thermal_resistance().value();
}

void Temperature::applyHeatsinkCooling(const MAS::Cooling& cooling) {
    // NOTE: Heatsink currently always mounts on top yoke (for concentric cores).
    // Future improvement: add heatsinkPlacement config option (TOP, BOTTOM, SIDE)
    // to support different mounting orientations.
    // Find top yoke node (for concentric cores)
    size_t topYokeIdx = static_cast<size_t>(-1);
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE ||
            _nodes[i].part == ThermalNodePartType::BOBBIN_TOP_YOKE) {
            topYokeIdx = i;
            break;
        }
    }
    
    if (topYokeIdx == static_cast<size_t>(-1) && _isToroidal) {
        // ABT #2376: the heatsink model mounts on the top yoke, and a toroid's thermal network is a ring of
        // segments with no top yoke. Mounting a heatsink on a toroid (on which face, through which segments)
        // is a model that does not exist yet; the cold-plate model does attach to the toroid's segments.
        throw NotImplementedException("Temperature: heatsink cooling of a toroidal core (the heatsink model mounts on a "
                                      "top yoke, which a toroid does not have; a cold plate can be used instead)");
    }
    if (topYokeIdx == static_cast<size_t>(-1)) {
        throw std::runtime_error("Temperature::applyHeatsinkCooling: No top yoke node found for heatsink mounting. "
                                 "Heatsink cooling cannot be applied without a top yoke or bobbin top yoke node.");
    }
    
    if (THERMAL_DEBUG) {
    }
    
    // Create heatsink node
    ThermalNetworkNode heatsinkNode;
    heatsinkNode.name = "Heatsink";
    heatsinkNode.part = ThermalNodePartType::HEATSINK;
    heatsinkNode.temperature = _config.ambientTemperature;
    heatsinkNode.physicalCoordinates = _nodes[topYokeIdx].physicalCoordinates;
    heatsinkNode.physicalCoordinates[1] += 0.02;  // 20mm above top yoke
    
    size_t heatsinkIdx = _nodes.size();
    _nodes.push_back(heatsinkNode);
    
    // Create TIM resistance from the provided area-specific interface resistance.
    // Gate ONLY on interface_thermal_resistance: it is the value actually used
    // (R_total = R_specific / area). The previous code also required
    // interface_thickness, which is never used in the computation, so a user who
    // supplied only the (correct) area-specific resistance had it silently dropped
    // in favour of the default.
 // interface_thermal_resistance is area-specific resistance (K*m^2/W), over the top face only.
    double contactArea = plate_contact_area(_nodes[topYokeIdx], +1.0);
    double timResistance = interface_area_specific_resistance(cooling, "heatsink") / contactArea;
    
    ThermalResistanceElement timR;
    timR.nodeFromId = topYokeIdx;
    timR.quadrantFrom = ThermalNodeFace::NONE;
    timR.nodeToId = heatsinkIdx;
    timR.quadrantTo = ThermalNodeFace::NONE;
    timR.type = HeatTransferType::CONDUCTION;
    timR.resistance = timResistance;
    timR.area = contactArea;
    _resistances.push_back(timR);
    
    // Create heatsink-to-ambient resistance
    double r_heatsink = cooling.get_thermal_resistance().value();  // K/W
    
    size_t ambientIdx = static_cast<size_t>(-1);
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].isAmbient()) {
            ambientIdx = i;
            break;
        }
    }
    
    if (ambientIdx != static_cast<size_t>(-1)) {
        ThermalResistanceElement hsR;
        hsR.nodeFromId = heatsinkIdx;
        hsR.quadrantFrom = ThermalNodeFace::NONE;
        hsR.nodeToId = ambientIdx;
        hsR.quadrantTo = ThermalNodeFace::NONE;
        hsR.type = HeatTransferType::HEATSINK_CONVECTION;
        hsR.resistance = r_heatsink;
        hsR.area = 1.0;  // Heatsink thermal resistance is already total
        _resistances.push_back(hsR);
    }
}

void Temperature::applyColdPlateCooling(const MAS::Cooling& cooling) {
    if (!cooling.get_maximum_temperature().has_value()) {
        throw std::runtime_error("Temperature::applyColdPlateCooling: Cold plate cooling requested but maximum_temperature is missing.");
    }

    double coldPlateTemp = cooling.get_maximum_temperature().value();
    
    if (THERMAL_DEBUG) {
    }
    
    // Find bottom surface nodes (core bottom or bobbin bottom for concentric, 
    // bottom segments for toroidal)
    std::vector<size_t> surfaceNodes;
    double minY = 1e9;
    
    // First pass: find minimum Y coordinate of core nodes
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE ||
            _nodes[i].part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE ||
            _nodes[i].part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT) {
            minY = std::min(minY, _nodes[i].physicalCoordinates[1]);
        }
    }
    
    // Calculate proximity threshold based on core size
    // For toroidal cores, use 10% of core outer radius as proximity threshold
    double coldPlateProximityThreshold = 0.005;  // Default 5mm
    auto core = _magnetic.get_core();
    if (core.get_shape_family() == CoreShapeFamily::T) {
        auto coreDims = flatten_dimensions(core.resolve_shape().get_dimensions().value());
        if (coreDims.find("A") != coreDims.end()) {
            coldPlateProximityThreshold = 0.1 * coreDims["A"] / 2.0;  // 10% of outer radius
        }
    }
    
    // Second pass: collect nodes near the bottom (within proximity threshold of minY)
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE ||
            _nodes[i].part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE) {
            surfaceNodes.push_back(i);
        } else if (_nodes[i].part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT) {
            // For toroidal, include segments near the bottom
            if (std::abs(_nodes[i].physicalCoordinates[1] - minY) < coldPlateProximityThreshold) {
                surfaceNodes.push_back(i);
            }
        }
    }
    
    if (surfaceNodes.empty()) {
        throw std::runtime_error("Temperature::applyColdPlateCooling: No surface nodes found for cold plate attachment. "
                                 "Cold plate cooling requires core bottom yoke, bobbin bottom yoke, or toroidal segments.");
    }
    
    // Create cold plate node with fixed temperature
    // Note: We add this as a regular node (not AMBIENT) with fixed temperature flag
    // The solver will treat it as a fixed temperature boundary
    ThermalNetworkNode coldPlateNode;
    coldPlateNode.name = "ColdPlate";
    coldPlateNode.part = ThermalNodePartType::COLD_PLATE;
    coldPlateNode.temperature = coldPlateTemp;
    coldPlateNode.isFixedTemperature = true;
    
    // Calculate center position of surface nodes
    double avgX = 0.0, avgY = 0.0;
    for (size_t idx : surfaceNodes) {
        avgX += _nodes[idx].physicalCoordinates[0];
        avgY += _nodes[idx].physicalCoordinates[1];
    }
    avgX /= surfaceNodes.size();
    avgY /= surfaceNodes.size();
    
    coldPlateNode.physicalCoordinates = {avgX, avgY - 0.01, 0.0};  // 10mm below
    
    size_t coldPlateIdx = _nodes.size();
    _nodes.push_back(coldPlateNode);
    
    // Connect surface nodes to cold plate
    for (size_t nodeIdx : surfaceNodes) {
 // Gate ONLY on interface_thermal_resistance, as the heatsink does: interface_thickness is not
        // used in the computation. Issue 25: it is area-specific (K*m^2/W), R = R_specific / area,
        // over the face that touches the plate (ABT #1611).
        double contactArea = plate_contact_area(_nodes[nodeIdx], -1.0);
        double timResistance = interface_area_specific_resistance(cooling, "cold plate") / contactArea;
        
        ThermalResistanceElement r;
        r.nodeFromId = nodeIdx;
        r.quadrantFrom = ThermalNodeFace::NONE;
        r.nodeToId = coldPlateIdx;
        r.quadrantTo = ThermalNodeFace::NONE;
        r.type = HeatTransferType::CONDUCTION;
        r.resistance = timResistance;
        r.area = contactArea;
        _resistances.push_back(r);
    }
}

} // namespace OpenMagnetics
