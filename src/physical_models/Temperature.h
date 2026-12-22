#pragma once

/**
 * @file Temperature.h
 * @brief Thermal analysis system for magnetic components
 * 
 * @author OpenMagnetics Team
 * @date 2024-2025
 * 
 * @section overview Overview
 * 
 * This module provides comprehensive thermal analysis for magnetic components
 * (inductors, transformers) by modeling heat generation, conduction, convection,
 * and radiation. It creates a thermal equivalent circuit and solves for
 * temperature distribution.
 * 
 * @section theory Physical Theory
 * 
 * The thermal model is based on the thermal-electrical analogy:
 * - Temperature (T) ↔ Voltage (V)
 * - Heat flow (Q) ↔ Current (I)
 * - Thermal resistance (Rth) ↔ Electrical resistance (R)
 * 
 * Key equations:
 * - Conduction: R_th = L / (k × A)  [K/W]
 *   where L = length, k = thermal conductivity, A = cross-sectional area
 * 
 * - Convection: R_th = 1 / (h × A)  [K/W]
 *   where h = convection coefficient [W/(m²·K)]
 * 
 * - Natural convection coefficient (Churchill & Chu correlation):
 *   Nu_L = {0.825 + 0.387 Ra_L^(1/6) / [1 + (0.492/Pr)^(9/16)]^(8/27)}²
 *   h = Nu_L × k_air / L
 * 
 * - Radiation: R_th = 1 / (h_rad × A)
 *   where h_rad = ε × σ × (T_s² + T_a²)(T_s + T_a)  [Stefan-Boltzmann law]
 * 
 * @section architecture Architecture
 * 
 * The system uses a node-based thermal network:
 * 
 * 1. **ThermalNetworkNode**: Represents discrete temperature points
 *    - Core nodes: Central column, yokes, toroidal segments
 *    - Turn nodes: Individual windings with quadrant subdivision
 *    - Ambient node: Reference temperature boundary
 * 
 * 2. **ThermalNodeQuadrant**: Subdivision of turn surfaces for directional heat transfer
 *    - TOROIDAL: RI (Radial Inner), RO (Radial Outer), TL (Tangential Left), TR (Tangential Right)
 *    - CONCENTRIC: L (Left), R (Right), T (Top), B (Bottom)
 * 
 * 3. **ThermalResistanceElement**: Connections between node quadrants
 *    - Type: CONDUCTION, NATURAL_CONVECTION, FORCED_CONVECTION, RADIATION
 *    - Calculated based on geometry and material properties
 * 
 * @section algorithm Connection Algorithm
 * 
 * Turn-to-Turn Connections (Purely Geometric):
 * - Condition: surface_distance < min(wire_width, wire_height) / 4
 * - Surface distance = center_distance - extent1 - extent2
 * - Extent = min(wire_dimensions) / 2 for each wire
 * - Facing quadrants determined by dot product of direction vectors
 * 
 * Convection to Air (Purely Geometric):
 * - Blocked if object exists in quadrant direction within wire_max_dim distance
 * - Minimum radial difference > wire_min_dim/4 to avoid tangential neighbor blocking
 * - Angular tolerance: 0.3 rad (~17°)
 * 
 * @section references References
 * 
 * 1. Churchill & Chu (1975) - Correlating equations for laminar and turbulent free
 *    convection from a vertical plate. Int. J. Heat Mass Transfer.
 * 
 * 2. Incropera & DeWitt (2002) - Fundamentals of Heat and Mass Transfer, 6th Ed.
 *    Wiley. Chapter 7 (External Convection).
 * 
 * 3. Kyaw et al. (2018) - Thermal modeling of litz wire windings. IEEE Trans. Magn.
 * 
 * 4. López et al. (2019) - Anisotropic thermal conductivity in magnetic component
 *    windings. IEEE Trans. Power Electron.
 * 
 * 5. Mukosiej et al. (2022) - Thermal modeling of high-frequency magnetic components
 *    using homogenization techniques. IEEE Trans. Power Electron.
 * 
 * @section ferrite_materials Ferrite Thermal Properties
 * 
 * Material         Thermal Conductivity (W/m·K)  Source
 * ------------------------------------------------------------------------
 * 3C90 (Ferroxcube)        4.0-4.5            Ferroxcube Datasheet
 * 3C95 (Ferroxcube)        4.0-4.5            Ferroxcube Datasheet
 * 3C97 (Ferroxcube)        4.5-5.0            Ferroxcube Datasheet
 * N87 (TDK)                4.0-4.5            TDK Datasheet
 * N97 (TDK)                4.0-4.5            TDK Datasheet
 * PC40 (TDK)               4.0                TDK Datasheet
 * PC95 (TDK)               4.0                TDK Datasheet
 * 
 * @section copper_wire Copper Wire Properties
 * 
 * Property                    Value                      Source
 * ------------------------------------------------------------------------
 * Thermal Conductivity        385-400 W/(m·K)           CRC Handbook
 * Electrical Resistivity      1.68×10⁻⁸ Ω·m            @ 20°C
 * Temperature Coefficient     0.00393 /°C              α (resistance)
 * Enamel Insulation Thickness 20-50 μm                 IEC 60317
 * Enamel k                    0.2-0.4 W/(m·K)          Polyimide
 * 
 * @section air_properties Air Properties (@ 25°C, 1 atm)
 * 
 * Property                    Value
 * ------------------------------------------------------------------------
 * Density                     1.184 kg/m³
 * Thermal Conductivity        0.0261 W/(m·K)
 * Kinematic Viscosity         15.7×10⁻⁶ m²/s
 * Prandtl Number              0.71
 * Thermal Expansion Coeff.    3.35×10⁻³ /K
 */

#include "ThermalNode.h"
#include "ThermalResistance.h"
#include "Magnetic.h"
#include "json.hpp"
#include <MAS.hpp>
#include <vector>
#include <memory>
#include <map>
#include <set>

using json = nlohmann::json;
using namespace MAS;

namespace OpenMagnetics {

// SimpleMatrix (the dense thermal-circuit solver) is defined as a file-local
// implementation detail in Temperature.cpp — it is not part of the public API.

/**
 * @brief Cooling types for thermal analysis
 */
enum class CoolingType {
    NATURAL_CONVECTION,   // Default when no cooling specified
    FORCED_CONVECTION,    // velocity is set
    HEATSINK,             // thermal_resistance is set, no maximum_temperature
    COLD_PLATE,           // maximum_temperature is set
    UNKNOWN
};

/**
 * @brief Utility class for cooling configuration
 */
class CoolingUtils {
public:
    /**
     * @brief Detect cooling type from MAS::Cooling object
     */
    static CoolingType detectCoolingType(const MAS::Cooling& cooling);
    
    /**
     * @brief Check if cooling is natural convection
     */
    static bool isNaturalConvection(const MAS::Cooling& cooling);
    
    /**
     * @brief Check if cooling is forced convection
     */
    static bool isForcedConvection(const MAS::Cooling& cooling);
    
    /**
     * @brief Check if cooling is heatsink
     */
    static bool isHeatsink(const MAS::Cooling& cooling);
    
    /**
     * @brief Check if cooling is cold plate
     */
    static bool isColdPlate(const MAS::Cooling& cooling);
    
    /**
     * @brief Calculate forced convection coefficient
     */
    static double calculateForcedConvectionCoefficient(
        double surfaceTemp,
        double ambientTemp,
        double velocity,
        double characteristicLength,
        double fluidConductivity = 0.0261,  // W/m·K for air at 25°C
        double kinematicViscosity = 15.7e-6,  // m²/s for air at 25°C
        double prandtlNumber = 0.71);
    
    /**
     * @brief Calculate mixed convection coefficient (natural + forced)
     */
    static double calculateMixedConvectionCoefficient(
        double h_natural,
        double h_forced);
};


/**
 * @brief Output structure for thermal analysis results
 */
struct ThermalResult {
    std::string methodUsed;
    double maximumTemperature;
    double averageCoreTemperature;
    double averageCoilTemperature;
    // ABT #838: the core's own hot spot (maximum over CORE nodes only) and the mean over TURN
    // nodes. Unlike the two averages above, these are left EMPTY when the network has no node of
    // that kind instead of reporting the ambient temperature, so a caller that needs the core's
    // or the winding's temperature can tell "not modelled" from "at ambient".
    std::optional<double> maximumCoreTemperature;
    std::optional<double> averageTurnTemperature;
    // ABT #3528: the hottest TURN node, its temperature and its centre; empty when the network has no turn node.
    std::optional<double> maximumTurnTemperature;
    std::vector<double> hottestTurnCoordinates;
    std::map<std::string, double> nodeTemperatures;
    double totalThermalResistance;
    size_t iterationsToConverge;
    bool converged;
    std::vector<ThermalResistanceElement> thermalResistances;
};

/**
 * @brief Configuration for thermal analysis
 * 
 * This structure controls all aspects of the thermal simulation, including:
 * - Model fidelity (per-turn vs per-layer vs single coil node)
 * - Physics inclusion (convection types, radiation)
 * - Material properties (thermal conductivities)
 * - Insulation modeling (inter-turn, turn-to-core)
 * - Solver settings (convergence tolerance, max iterations)
 * - Output options (schematic generation)
 * 
 * @note Default values are set for typical ferrite core + copper winding
 *       applications at natural convection conditions.
 */
struct TemperatureConfig {
    // Core settings
    int toroidalSegments = 8;           // Number of segments for toroidal cores
    double ambientTemperature = 25.0;   // Ambient temperature in Celsius
    
    // Loss inputs
    double coreLosses = 0.0;            // Total core losses in W
    double windingLosses = 0.0;         // Total winding losses in W (if no per-turn distribution)
    std::optional<WindingLossesOutput> windingLossesOutput;  // Per-turn losses from MKF simulation (preferred)
    
    // Thermal model configuration
    double convergenceTolerance = 0.1;  // Temperature convergence criterion (°C)
    size_t maxIterations = 100;         // Maximum solver iterations
    // ABT #837: a solve that did not converge returns whatever the last relaxed iterate
    // happened to be, which is not an estimate of anything — so by default the solver now
    // REFUSES rather than handing a diverged number to callers that publish it (datasheet
    // temperature rise, rated currents, the adviser's temperature gate). Set this false ONLY
    // when you are not asking for a temperature at all: the schematic exporters cap
    // maxIterations to build the resistance network and draw it, and legitimately never
    // intend to solve it.
    bool requireConvergence = true;
    
    // Inter-turn insulation (electrical insulation tape between turns)
    bool useInterTurnInsulation = false;        // Enable inter-turn insulation layers
    double interTurnInsulationThickness = 0.0;  // Thickness of insulation between turns (m)
    double interTurnInsulationConductivity = 0.2; // Thermal conductivity of insulation (W/m·K)
    
    // Turn-to-core insulation
    bool useTurnToCoreInsulation = false;       // Enable insulation between turns and core
    double turnToCoreInsulationThickness = 0.0; // Thickness of insulation between turn and core (m)
    double turnToCoreInsulationConductivity = 0.2; // Thermal conductivity (W/m·K)
    
    // Convection settings
    bool includeForcedConvection = false;
    double airVelocity = 0.0;           // Air velocity for forced convection (m/s)
    bool includeRadiation = true;
    double surfaceEmissivity = ThermalDefaults::kConvection_DefaultEmissivity; // IMP-2
    
    // Model resolution
    bool nodePerCoilLayer = false;      // Create separate nodes for coil layers
    bool nodePerCoilTurn = false;       // Create separate nodes for each turn (per-turn model)
    
    // Output settings
    bool plotSchematic = true;          // Whether to generate schematic visualization
    std::string schematicOutputPath = "output/thermal_schematic.svg";
    bool coreOnly = false;              // Skip turn/bobbin nodes; only core nodes solved

    // ===== NEW: MAS Cooling Configuration =====
    // Optional MAS cooling object (from OperatingConditions)
    std::optional<MAS::Cooling> masCooling;
    
    // Factory method to create config from MAS inputs
    static TemperatureConfig fromMasOperatingConditions(
        const MAS::OperatingConditions& conditions);

    // THE one way to configure a full-network solve from a simulated operating
    // point (ABT #906): ambient + cooling from the operating point's conditions,
    // core losses and the per-turn winding-loss distribution from the simulated
    // output, no schematic side effect. MagneticSimulator (outputs[].temperature,
    // datasheet thermal block) and the temperature-field plot wrappers (WASM,
    // PyOM) must all build their config through here, so the exported MAS and
    // the UI temperature map can never disagree again.
    static TemperatureConfig fromSimulatedOutput(
        const MAS::OperatingPoint& operatingPoint,
        const MAS::Outputs& output);
};

struct RingTopology;                        // TemperatureRing.h

/**
 * @brief Main class for thermal analysis of magnetic components
 * 
 * This class acts as a wrapper that:
 * 1. Analyzes a Magnetic component and breaks it into thermal nodes
 * 2. Determines thermal connections between nodes (conduction/convection)
 * 3. Calculates thermal resistances
 * 4. Creates and solves the thermal equivalent circuit
 * 5. Generates schematic visualization
 * 
 * Architecture:
 * - For toroidal cores: Each turn has 2 nodes (inner/outer), each with 4 quadrants
 * - For concentric cores: Each turn has 1 node with a single quadrant
 * - Core nodes: Fixed number of segments for toroidal, 4 nodes for concentric
 * - Thermal resistances connect specific quadrants of specific nodes
 */
class Temperature {
private:
    Magnetic _magnetic;
    TemperatureConfig _config;
    
    std::vector<ThermalNetworkNode> _nodes;
    std::vector<ThermalResistanceElement> _resistances;

    // Faces of the coil that reach into the surface they bear on, collected while the network is built with
    // thermalNetworkStrictGeometry off (with it on, the first one throws). Logged once per winding when the
    // network is done: a coil wound for another core has every turn in it, on every pass of the solver.
    struct NonFittingFaces {
        size_t faces = 0;
        double worstOverlap = 0;
        std::string worstMessage;
    };
    mutable std::map<std::string, NonFittingFaces> _nonFittingFaces;
    
    double _scaleFactor = 1.0;  // Scale factor for schematic coordinates
    
    // Wire properties cache
    double _wireWidth = 0.001;      // Wire width (radial dimension) in meters
    double _wireHeight = 0.001;     // Wire height (axial dimension) in meters
    double _wireThermalCond = 385.0; // Copper thermal conductivity
    bool _isToroidal = false;
    bool _isPlanar = false;         // True for planar windings (PCB traces)
    bool _isRoundWire = false;      // True for round wires and litz
    std::optional<InsulationWireCoating> _wireCoating;  // Wire coating for thermal calculations
    bool _turnsDescriptionRead = false;  // _turnsDescription holds the coil's turns (see turnsDescription())
    std::optional<std::vector<Turn>> _turnsDescription;
    std::optional<std::vector<Layer>> _insulationLayers;  // the coil's insulation layers (see insulationLayers())
    
    // =========================================================================
    // IMP-NEW-06: Per-winding wire properties for multi-winding transformers
    // =========================================================================
    struct WindingWireProperties {
        double wireWidth = 0.001;
        double wireHeight = 0.001;
        double wireThermalCond = 385.0;
        bool isRoundWire = false;
        bool isPlanar = false;
        std::optional<InsulationWireCoating> wireCoating;
        // The winding's resolved wire, kept so the film on its outer surface can be read from
        // MAS where a face actually touches something (surfaceFilm, ABT #1454).
        std::optional<Wire> wire;
    };
    std::map<size_t, WindingWireProperties> _perWindingWireProps;
    bool isPlanarTurn(const ThermalNetworkNode& node) const;
    /// True when another turn lies in the axial gap between two turns, radially under both.
    bool turnBetweenAlongAxis(const std::vector<size_t>& turnNodeIndices, size_t node1Idx, size_t node2Idx) const;

    // ABT #1735: a winding wound on a lateral leg of a three-column shell. The concentric
    // network then splits the lateral-column node into the two legs and gives the wound leg's
    // winding its own enclosure (its leg, the flanges, the shared -x window).
    struct LateralPlacement {
        // On a two-leg ring this is kNoMainColumn (TemperatureRing.h): neither leg is the main column.
        size_t mainColumnIndex;
        size_t plusLegIndex;               // outer leg at +x (processed column index)
        size_t minusLegIndex;              // outer leg at -x
        std::map<size_t, size_t> bobbinWindowOfWoundLeg;  // wound outer leg -> bobbin window of its winding
        std::map<std::string, size_t> columnOfSection;    // section name -> wound column
    };
    std::optional<LateralPlacement> _lateralPlacement;
    void resolveLateralPlacement();
    /// Column a turn/layer of section @p sectionName is wound around (lateral placement only).
    size_t woundColumnOfSection(const std::optional<std::string>& sectionName, const std::string& what) const;
    bool isLateralWound(const ThermalNetworkNode& node) const;
    /// +1 / -1: side of the leg a lateral-wound node is wound on.
    double lateralSide(const ThermalNetworkNode& node) const;
    bool isLegWound(size_t columnIndex) const;
    /// Wrap of a lateral leg's winding: the leg's own bobbin column (leg + one column-wall thickness),
    /// as Coil::get_wound_column_frame_for_section builds it.
    struct LateralWrap { double axisX; double halfWidth; double halfDepth; double legFaceX; double wallThickness; ColumnShape shape; };
    LateralWrap lateralWrapGeometry(size_t columnIndex) const;
    size_t legNodeIndex(size_t columnIndex) const;
    // A two-leg ring (U, UI, UR, UT, C) runs its own core nodes, formers and window links. Set by resolveRing()
    // exactly when the ring network runs; null for every other core, so a branch on it leaves the mirrored
    // network and the three-column lateral path as they are.
    std::shared_ptr<const RingTopology> _ringTopology;
    void resolveRing();
    void createRingCoreNodes();
    void createRingCoreConnections();
    void addRingCoreExterior(size_t ambientIdx, double h_conv);
    void createRingCoilToLegConnections();
    void createRingWindowConnections(size_t ambientIdx);
    double ringWindowShare(const ThermalNetworkNode& node, ThermalNodeFace face) const;
    // The film on a conductor's OUTER surface, the one that rests on a bobbin, core or wrap:
    // {thickness, thermal conductivity}; thickness 0 means bare metal. For litz it is the
    // serving when there is one and the outer strands' own enamel when there is not (ABT #1454).
    static std::pair<double, double> surfaceFilm(const WindingWireProperties& properties, const std::string& nodeName);
    
    double getMinimumDistanceForConduction() const {
        // Threshold for conduction: accounts for actual gap between surfaces
        // For turns on a toroidal core, the gap is typically wireWidth/2 (half wire extends inward/outward from center)
        // Using wireWidth ensures we capture conduction across reasonable gaps including bobbin/padding
        if (_isRoundWire) {
            return std::max(_wireWidth, _wireHeight) * 0.25;  // 25% of wire diameter
        } else {
            return std::min(_wireWidth, _wireHeight) * 0.25;  // 25% of wire thickness
        }
    }
    
    double getMaximumDistanceForConvection() const {
        if (_isRoundWire) {
            return std::max(_wireWidth, _wireHeight);  // wireDiameter
        } else {
            return std::min(_wireWidth, _wireHeight);  // min(width,height)
        }
    }
    
public:
    /**
     * @brief Constructor with magnetic component only
     */
    explicit Temperature(const Magnetic& magnetic, 
                        const TemperatureConfig& config = TemperatureConfig())
        : _magnetic(magnetic), _config(config) {}
    
    /**
     * @brief Main method to calculate temperatures
     * 
     * Process flow:
     * 1. Create core nodes (toroidal segments or concentric structure)
     * 2. Create turn nodes with quadrant initialization
     * 3. Calculate distances between node surfaces
     * 4. Create thermal resistances between connecting quadrants
     * 5. Solve thermal circuit
     * 
     * @return Temperature calculation result
     */
    ThermalResult calculateTemperatures();
    
    /**
     * @brief Get the list of thermal nodes
     */
    const std::vector<ThermalNetworkNode>& getNodes() const { return _nodes; }
    
    /**
     * @brief Get the list of thermal resistances
     */
    const std::vector<ThermalResistanceElement>& getResistances() const { return _resistances; }

    /**
     * @brief Throws unless both turn indices of a turn-to-turn edge name a turn of @p turnsDescription.
     *
     * A turn node indexing no turn is a broken network; the builders used to read it as "no
     * insulation between" and connect the two turns metal to metal. Static and public so the rule
     * is testable without a network that breaks it. @p context prefixes the message.
     */
    static void checkTurnNodeIndices(const std::optional<std::vector<Turn>>& turnsDescription, int firstTurnIndex,
                                     int secondTurnIndex, const std::string& context);

    /**
     * @brief Nodes with no path over the resistances to any of `roots` (ambient, cold plates).
     *
     * CONNECTIVITY, not degree: a node whose only edges lead to other stranded nodes has a
     * non-zero conductance diagonal and passed the old G(i,i) test, yet the whole island floats
     * and the solve is singular. Static and public so the rule is testable on a bare graph.
     * Returns the stranded node indices in index order.
     */
    static std::vector<size_t> nodesWithoutPathToRoots(size_t nodeCount,
                                                       const std::vector<ThermalResistanceElement>& resistances,
                                                       const std::vector<size_t>& roots);
    
    /**
     * @brief Get configuration
     */
    const TemperatureConfig& getConfig() const { return _config; }
    
    /**
     * @brief Get temperature at a specific 3D point using nearest node interpolation
     * @param point 3D coordinates [x, y, z] in meters
     * @return Temperature at that point in °C
     */
    double getTemperatureAtPoint(const std::vector<double>& point) const;
    
    /**
     * @brief Set configuration
     */
    void setConfig(const TemperatureConfig& config) { _config = config; }
    
    /**
     * @brief Get bulk thermal resistance (Tmax - Tambient) / Ptotal
     */
    double getBulkThermalResistance() const;
    
    /**
     * @brief Get maximum temperature per component category after solving.
     * 
     * Returns a map with keys like "core", "bobbin", "winding 0", "winding 1", 
     * "insulation", "heatsink" and the maximum temperature across all nodes of 
     * that category. Turn nodes are grouped by winding index.
     * 
     * Must be called after calculateTemperatures().
     */
    std::map<std::string, double> getTemperaturesByComponentType() const;
    
    /**
     * @brief Get solved temperature for each individual turn, keyed by turn name.
     * 
     * For toroidal cores where a turn is split into inner/outer nodes, 
     * returns the maximum of the two.
     * 
     * Must be called after calculateTemperatures().
     */
    std::map<std::string, double> getTemperaturePerTurn() const;

private:
    // =========================================================================
    // Material Properties
    // =========================================================================
    
    /**
     * @brief Get core thermal conductivity from actual material data
     * 
     * Resolves the core material and returns resolve_core_material_heat_conductivity(...).value:
     * the MAS value, or a flagged class/family/all-sourced estimate (absence never throws).
     */
    double getCoreThermalConductivity() const;
    // getCoreThermalConductivity's answer, resolved at its first call: the node and connection builders of one network
    // all ask for it, and nothing in the network changes the core.
    mutable std::optional<double> _coreThermalConductivity;
    
    /**
     * @brief Get bobbin thermal conductivity from bobbin material data
     *
     * The bobbin's material (functional description) through
     * resolve_bobbin_material_thermal_conductivity: its MAS value, or a WARNING-flagged estimate
     * from its polymer class (ABT #1643). A material name MAS has no record of throws
     * MATERIAL_NOT_FOUND. A bobbin that states no material is Defaults().defaultBobbinMaterial
     * (PET), the same answer the stray-capacitance model gives (Alf's ruling 2026-09-12).
     */
    double getBobbinThermalConductivity() const;
    
    // =========================================================================
    // Node Creation
    // =========================================================================
    
    /**
     * @brief Extract wire properties from coil and cache them
     */
    void extractWireProperties();
    
    /**
     * @brief Extract wire from first winding in coil
     * @return Optional wire object (null if no wire found)
     */
    std::optional<Wire> extractWire() const;
    
    /**
     * @brief Create all thermal nodes (core and turns)
     */
    void createThermalNodes();
    
    /**
     * @brief Create core nodes for concentric core types (E, ETD, PQ, etc.)
     * TODO: Implement proper quadrant support for concentric cores
     */
    void createConcentricCoreNodes();
    
    /**
     * @brief Create core nodes for toroidal cores (segmented ring)
     */
    void createToroidalCoreNodes();
    
    /**
     * @brief Create bobbin nodes if present
     */
    void createBobbinNodes();
    
    /**
     * @brief Create turn nodes with quadrant initialization
     * 
     * For toroidal: 2 nodes per turn (inner/outer), each with 4 quadrants
     * For concentric: 1 node per turn, single quadrant
     */
    void createTurnNodes();
    
    // =========================================================================
    // Resistance Creation
    // =========================================================================
    
    /**
     * @brief Create all thermal resistances between node quadrants
     * 
     * Checks distances between node surfaces and creates resistances
     * between connecting quadrants.
     * 
     * Connection types created:
     * - Core-to-core conduction (through core material)
     * - Turn-to-turn conduction (when surfaces are close)
     * - Turn-to-bobbin conduction (when in contact)
     * - Convection/radiation to ambient (exposed surfaces)
     */
    void createThermalResistances();
    
    /**
     * @brief Create core-to-core conduction resistances
     * 
     * For concentric cores: connects central column to yokes, yokes to lateral columns
     * Resistance formula: R = L / (k_core × A)
     * where L is path length, A is cross-sectional area
     */
    void createConcentricCoreConnections();
    
    /**
     * @brief Create core-to-core conduction resistances for toroidal cores
     * 
     * Connects adjacent segments in the toroidal ring.
     * Also creates connection from innermost segments to ambient (inner window).
     */
    void createToroidalCoreConnections();
    
    /**
     * @brief Create bobbin-related conduction resistances
     */
    void createBobbinConnections();
    
    /**
     * @brief Create connections from bobbin yokes to nearby turns
     * @param bobbinTopYokeIdx Index of top bobbin yoke node
     * @param bobbinBottomYokeIdx Index of bottom bobbin yoke node  
     * @param turnNodeIndices Vector of turn node indices
     */
    void createBobbinYokeToTurnConnections(size_t bobbinTopYokeIdx, size_t bobbinBottomYokeIdx,
                                           const std::vector<size_t>& turnNodeIndices);
    
    /**
     * @brief Create turn-to-turn conduction resistances based on distance
     * 
     * For toroidal: connects quadrants of adjacent turns if surfaces are close
     * For concentric: standard distance-based connections
     */
    void createTurnToTurnConnections();
    
    /**
     * @brief Create turn-to-turn connections for concentric cores
     * 
     * Connects adjacent turns through appropriate quadrants based on relative position.
     * 
     * Connection criteria:
     * - surface_distance < min(wire_dims) / 4
     * - surface_distance = center_distance - extent1 - extent2
     * - extent = min(wire_width, wire_height) / 2
     * 
     * @param turnNodeIndices List of turn node indices to connect
     * @param minConductionDist Minimum distance for conduction threshold
     */
    void createConcentricTurnToTurnConnections(const std::vector<size_t>& turnNodeIndices, double minConductionDist);
    
    /**
     * @brief Create turn-to-turn connections for toroidal cores
     * 
     * Connects turns through radial and tangential faces based on geometric proximity.
     * 
     * Connection Logic:
     * 1. Calculate center distance between all turn pairs
     * 2. Calculate surface distance using wire extents
     * 3. If surface_distance < threshold, find facing quadrants using dot product
     * 4. Create conduction resistance between facing quadrants
     * 
     * Facing quadrant determination:
     * - Calculate turn angles using atan2(y, x)
     * - Quadrant directions derived from turn angle
     * - Best facing pair found via maximum dot product with connection direction
     * 
     * @param turnNodeIndices List of turn node indices to connect
     * @param minConductionDist Minimum distance for conduction threshold
     */
    void createToroidalTurnToTurnConnections(const std::vector<size_t>& turnNodeIndices, double minConductionDist);
    
    /**
     * @brief Create turn-to-bobbin conduction resistances for concentric cores
     * 
     * Checks turn quadrant limit coordinates against bobbin surfaces
     * Creates connections when turns are close to bobbin walls
     */
    void createTurnToBobbinConnections();

    /**
     * @brief ABT #1454: conduction from a wound (concentric, non-planar) winding to what encloses
     * it: the bobbin column and flanges, or -- without a bobbin -- the core column.
     *
     * Sort-and-sweep (O(N log N)) over turn and insulation-layer nodes finds, for each item, the
     * share of its column-facing face (and, with a bobbin, of its top/bottom face) that no other
     * item shadows. That share conducts across the real gap to the enclosure surface: an air
     * wedge plus enamel for round wire, flat conduction for rectangular wire and film, plus the
     * plastic wall in series. Throws on overlapping geometry and on a bare round wire in line
     * contact (the wedge conductance diverges).
     */
    void createWindingToEnclosureConnections();

    /**
     * @brief ABT #1454: winding faces that the convection builder left exposed and that face the
     * core across the window (outer faces -> lateral column; top/bottom faces -> yokes when there
     * is no bobbin) conduct their in-window share across the air gap (Rayleigh ~ 1-100 in a
     * millimetre gap: conduction regime); the rest keeps its convection.
     */
    void createWindingToCoreAcrossWindowConnections(size_t ambientIdx);

    /**
     * @brief Resistance (K/W) from an item's face to a flat parallel surface a gap g away.
     * Round turns: air wedge + enamel; rectangular turns: flat air + enamel; insulation film:
     * flat air + half the film. @p shareOfFace is the unshadowed share of the face.
     */
    ConductionResistance faceToSurfaceResistance(size_t nodeIdx, ThermalNodeFace face, double gap, double shareOfFace) const;

    // The part a node stands for, named as the user sees the coil: "turn 3 of winding 'Primary'",
    // "the insulation between windings 'Primary' and 'Secondary'". For messages a person reads.
    std::string describeNodeForPeople(size_t nodeIdx) const;
    // The surface a winding face bears on, for the same messages.
    static std::string describeEnclosureSurface(ThermalNodeFace face, bool hasBobbin);
    // Why the network refuses a coil part that reaches `overlap` metres into `surface`, and what to do.
    std::string doesNotFitMessage(size_t nodeIdx, const std::string& surface, double overlap) const;
    // A face of `nodeIdx` reaches `overlap` metres into `surface`: throws when the geometry is strict, else records
    // it for logNonFittingFaces (the face gets no conduction path).
    void reportNonFittingFace(size_t nodeIdx, const std::string& surface, double overlap) const;
    void logNonFittingFaces();

    /**
     * @brief ABT #1462: resistance (K/W) from a PCB-planar turn's face to a bobbin wall node: the
     * turn's film and the air across the real surface-to-surface gap (faceToSurfaceResistance), plus
     * @p plasticThickness of the wall's own plastic, in the bobbin node's conductivity. An overlap
     * beyond tolerance throws (or, with thermalNetworkStrictGeometry off, logs and returns nullopt:
     * no conduction path), as createWindingToEnclosureConnections does.
     */
    std::optional<ConductionResistance> planarTurnToBobbinResistance(size_t turnIdx, ThermalNodeFace turnFace, size_t bobbinIdx,
                                                       double gap, double plasticThickness) const;

    /// Air thermal conductivity for enclosed gaps, at the convection model's initial film temperature.
    double gapAirThermalConductivity() const;
    double bobbinFlangeRimX(const ThermalNetworkNode& turnNode) const;

    /// Share of a concentric wrap that lies inside the core windows: column depth / (width + depth) on a mirrored
    /// core (both depth runs pass through a window); half that on a U or C core (ABT #3062: one window).
    double inWindowFraction() const;
    /// ABT #3062: the 2D section the concentric core nodes model, from the processed columns. On a core mirrored about
    /// the wound column the section is its +x half (0 to coreWidth / 2) and stands for both halves; on a U or C core it
    /// is the whole core (its footprint, centred between the legs' outer edges). The yoke spans the section, as thick
    /// as the wound column's width over the sides its flux returns on; the outer leg's centre sits a half leg in from
    /// the section's outer edge.
    struct ConcentricCoreSection {
        size_t returnSides;      // 2 mirrored, 1 U/C
        double outerEdgeX;       // the section's (and the core footprint's) +x edge
        double yokeCenterX;      // the yoke node's centre: coreWidth / 4 mirrored, the footprint centre on a U/C core
        double yokeWidth;        // coreWidth / returnSides
        double yokeThickness;    // wound column width / returnSides
    };
    ConcentricCoreSection concentricCoreSection() const;
    /// ABT #1735: in-window share of THIS node's wrap: the main column's for main-wound nodes; for a
    /// lateral leg only its inner segment runs through a window, depth / (2 (width + depth)).
    double inWindowFraction(const ThermalNetworkNode& node) const;
    /// ABT #1816: in-window share of a main-column wrap at this radius: (2 x core column depth) / wrap length.
    double inWindowFractionAtRadius(double radius) const;
    /// The bobbin column and core depth inWindowFractionAtRadius reads, resolved once per network.
    // ABT #1816: a main-column wrap (bobbin column shape and half dimensions) and the core's plan footprint
    // (|x - footprintCenterX| <= footprintHalfWidth, footprintBack <= z <= footprintFront), whose plates enclose what lies inside.
    struct WrapGeometry { ColumnShape shape; double halfWidth; double halfDepth;
                          double footprintCenterX; double footprintHalfWidth; double footprintBack; double footprintFront; };
    mutable std::optional<WrapGeometry> _wrapGeometry;
    /// ABT #1735: across-window conduction in the shared -x window and the lateral leg's flanges.
    void createLateralAcrossWindowConnections(size_t ambientIdx);

    /// ABT #1459: exposed (room-facing) outer surface of a concentric core, from its real geometry.
    struct CoreExteriorAreas {
        double plateFace = 0;             // top piece's outer plate face (drum: first flange)
        double plateSideBand = 0;         // top piece's side band: plate perimeter x yoke thickness
        double secondPlateFace = 0;       // bottom piece's outer plate face
        double secondPlateSideBand = 0;   // bottom piece's side band
        double lateralLegs = 0;           // room-facing faces over the window height (legs, skirt, ends)
    };
    CoreExteriorAreas calculateConcentricCoreExteriorAreas() const;

    /**
     * @brief Get set of quadrants that are already connected by conduction
     * 
     * Builds a set of (nodeId, face) pairs from existing resistance connections
     * to prevent multiple connections on the same quadrant.
     * 
     * @return Set of pairs (nodeId, face) representing used quadrants
     */
    std::set<std::pair<size_t, ThermalNodeFace>> getConnectedQuadrants() const;
    
    /**
     * @brief Create turn-to-core conduction resistances based on distance
     * 
     * For toroidal: inner turn quadrants connect to inner core, outer to outer
     * For concentric: turns connect to core if no bobbin present
     */
    void createTurnToSolidConnections();
    
    /**
     * @brief Create thermal nodes for insulation layers
     * 
     * Creates nodes for solid insulation layers between turns or sections.
     * Each insulation layer becomes a thermal node with 4 quadrants (faces)
     * that can conduct heat to/from adjacent turns.
     * 
     * Insulation layers have no heat generation but provide conduction paths
     * between turns that are separated by insulation material.
     */
    void createInsulationLayerNodes();
    
    /**
     * @brief Create connections between turns and insulation layers
     * 
     * Geometrically determines which turns are adjacent to each insulation
     * layer quadrant and creates conduction resistances between them.
     * 
     * Connections are based on spatial proximity - if a turn is close enough
     * to an insulation layer face, a thermal connection is created.
     */
    void createTurnToInsulationConnections();
    
    /**
     * @brief Create tangential connections between adjacent insulation layer segments
     * 
     * For toroidal cores, insulation layers are continuous entities wrapped around the core.
     * Each layer is discretized into angular segments (matching core segmentation), with
     * inner (_i) and outer (_o) nodes per segment. This method connects adjacent segments
     * tangentially in a circular fashion (segment N connects to segment 0), and also
     * connects inner to outer nodes within each segment radially.
     * This mirrors createToroidalCoreConnections() for core segments.
     */
    void createInsulationLayerConnections();
    
    /**
     * @brief Create convection resistances to ambient
     * 
     * Creates convection connections for exposed quadrants
     */
    void createConvectionConnections();
    void createToroidalConvectionConnections(size_t ambientIdx, double h_conv);
    void createPlanarConvectionConnections(size_t ambientIdx, double h_conv);
    void createConcentricConvectionConnections(size_t ambientIdx, double h_conv);
    
    // =========================================================================
    // Helper Methods
    // =========================================================================
    
    /**
     * @brief Calculate surface-to-surface distance between two nodes
     * @return Distance in meters, negative if overlapping
     */
    double calculateSurfaceDistance(const ThermalNetworkNode& node1, 
                                    const ThermalNetworkNode& node2) const;
    
    /**
     * @brief Check if two turn quadrants should be connected
     * @return true if surfaces are within contact threshold
     */
    bool shouldConnectQuadrants(const ThermalNetworkNode& node1, ThermalNodeFace face1,
                                const ThermalNetworkNode& node2, ThermalNodeFace face2) const;
    
    /**
     * @brief Get insulation layer thermal resistance between turns
     */
    double getInsulationLayerThermalResistance(int turnIdx1, int turnIdx2, double contactArea);

    /**
     * @brief The coil's turns description, copied once per network (ABT #838)
     *
     * The MAS getter returns the turns BY VALUE; the turn-to-turn connections read it for every
     * touching pair, which copied the whole description O(N^2) times (0.8 s per network for a
     * 492-turn coil).
     */
    const std::optional<std::vector<Turn>>& turnsDescription();

    /**
     * @brief The coil's insulation layers, read once per network (ABT #1840)
     *
     * Coil::get_layers_description_insulation copies every layer of the coil (the MAS getter returns them
     * BY VALUE); the turn-to-turn connections asked for it for every touching pair. Throws, every time it
     * is asked, what StrayCapacitance::get_insulation_layers_between_two_turns_in_place throws for a coil
     * without sections or layers description.
     */
    const std::vector<Layer>& insulationLayers();

    /**
     * @brief StrayCapacitance::get_insulation_layers_between_two_turns_in_place on insulationLayers()
     */
    std::vector<Layer> insulationLayersBetweenTurns(const Turn& firstTurn, const Turn& secondTurn);
    
    /**
     * @brief Calculate contact area between two quadrants
     */
    double calculateContactArea(const ThermalNodeQuadrant& q1, const ThermalNodeQuadrant& q2) const;
    
    // IMP-NEW-11: Common turn-pair geometry evaluation helper
    struct TurnPairGeometry {
        double centerDistance = 0.0;
        double surfaceDistance = 0.0;
        double thresholdDistance = 0.0;
        bool shouldConnect = false;
    };
    TurnPairGeometry evaluateTurnPairDistance(
        const ThermalNetworkNode& n1, const ThermalNetworkNode& n2) const {
        TurnPairGeometry g;
        if (n1.physicalCoordinates.size() < 2 || n2.physicalCoordinates.size() < 2) {
            return g;  // Cannot evaluate, return defaults (shouldConnect=false)
        }
        double dx = n1.physicalCoordinates[0] - n2.physicalCoordinates[0];
        double dy = n1.physicalCoordinates[1] - n2.physicalCoordinates[1];
        g.centerDistance = std::sqrt(dx*dx + dy*dy);
        double ext1 = std::min(n1.dimensions.width, n1.dimensions.height) / 2.0;
        double ext2 = std::min(n2.dimensions.width, n2.dimensions.height) / 2.0;
        g.thresholdDistance = std::min(ext1, ext2) * 0.5;
        g.surfaceDistance = (g.centerDistance < 1e-9) ? 0.0 : g.centerDistance - ext1 - ext2;
        g.shouldConnect = (g.surfaceDistance <= g.thresholdDistance);
        return g;
    }
    
    void recalculateConvectionResistances(const std::vector<double>& temperatures); // IMP-5
    void calculateSchematicScaling();
    void plotSchematic();
    ThermalResult solveThermalCircuit();
    
    bool hasBobbinNodes() const;
    
    // =========================================================================
    // Cooling Application Methods
    // =========================================================================
    
    /**
     * @brief Apply MAS cooling configuration
     */
    void applyMasCooling(const MAS::Cooling& cooling);
    
    /**
     * @brief Apply forced convection cooling
     */
    void applyForcedConvection(const MAS::Cooling& cooling);
    
    /**
     * @brief Apply heatsink cooling (top mount for concentric cores)
     */
    void applyHeatsinkCooling(const MAS::Cooling& cooling);
    
    /**
     * @brief Apply cold plate cooling (bottom mount)
     */
    void applyColdPlateCooling(const MAS::Cooling& cooling);
};

} // namespace OpenMagnetics
