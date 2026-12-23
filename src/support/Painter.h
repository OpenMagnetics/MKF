#pragma once

#include "constructive_models/Core.h"
#include "constructive_models/Magnetic.h"
#include "physical_models/Temperature.h"
#include "physical_models/StrayCapacitance.h"
#include "physical_models/CoreLosses.h"
#include "support/Utils.h"
#include <MAS.hpp>
#include <set>
#include "svg.hpp"
#include "support/Exceptions.h"

using namespace MAS;

namespace OpenMagnetics {

enum class ColorPalette {
    BLUE_TO_RED,    // Cold (blue) to hot (red) - traditional thermal
    RED_TO_BLUE,    // Hot (red) to cold (blue) - reversed
    VIRIDIS,        // Purple to yellow - perceptually uniform
    PLASMA,         // Purple to pink to yellow
    INFERNO,        // Black to red to yellow
    MAGMA,          // Black to purple to white
    GRAYSCALE       // Black to white
};

// What paint_core_flux_density colours the core's cells by (ABT #2534):
//   PEAK                  - |B| at the instant the wound column's flux is largest (the saturation view).
//   ALTERNATING_AMPLITUDE - (max - min) / 2 of each cell's B over the period (the loss view).
//   ANIMATION             - |B| at every sample of the period, played as an SVG animation.
//   VOLUMETRIC_LOSSES     - each cell's core losses (W/m3): its own B(t) priced by MKF's core-loss model.
enum class CoreFluxDensityView {
    PEAK,
    ALTERNATING_AMPLITUDE,
    ANIMATION,
    VOLUMETRIC_LOSSES
};

// Where a loop of paint_bh_loop comes from:
//   CORE              - the core's B(t) = flux / Ae (the loop MKF prices, CoreLossesRoshenModel::get_dynamic_bh_loop).
//   CORNER_CELL       - the most loaded corner cell of the core's flux density map (CoreMagneticFluxDensity).
enum class BhLoopSource {
    CORE,
    CORNER_CELL
};

// One loop of a B-H plot: the model's loop and its peak point, the sample of largest |B| (its tip: of the samples at
// that |B|, the one of largest |H|).
struct BhLoopPlotLoop {
    BhLoopSource source;
    RoshenDynamicBhLoop loop;
    size_t peakIndex;
    // The map's cell the loop is of; nullopt for the core's B = flux / Ae.
    std::optional<size_t> cellIndex;
    // The cell's region (its label), empty for the core.
    std::string region;
};

// What paint_bh_loop and paint_bh_loop_animation draw, all of it the models' own numbers.
struct BhLoopPlot {
    std::string materialName;
    std::string shapeName;
    double frequency;
    double temperature;
    // The material's B_sat at the operating temperature (the flux density map's).
    double saturationFluxDensity;
    // The material's static Roshen major loop at the operating temperature.
    RoshenMajorBhLoop majorLoop;
    // CORE first, then CORNER_CELL when the core has corners (a toroid or a rod has none).
    std::vector<BhLoopPlotLoop> loops;
    // The first winding's current over one period (its standardized waveform), for paint_bh_waveform_animation.
    std::string currentWindingName;
    std::vector<double> currentTime;
    std::vector<double> current;
    // The instants the animation steps through: paint_core_flux_density's ANIMATION frames, so the two play in step.
    std::vector<double> frameTimes;
};

// Which plane a whole-magnetic drawing projects (ABT #617, Alf 2026-08-10):
//   XY - the classic winding-window cross-section (radial x, axial y), symmetric half.
//   YZ - the CONNECTION-FACE view (depth z horizontal, axial y vertical), drawn WITHOUT
//        symmetry: both +-z faces are painted (they genuinely differ - the dragback
//        descents displace one face's crossings), and every dragback lane is drawn as a
//        vertical copper run at its ride-displaced depth, mirroring the 3D realization.
//   XZ - the TOP-DOWN view, looking along the column axis (ABT #685). The only projection that
//        shows the winding as it is laid: rings around the column, each return occupying a lane
//        through them, and every ring outside a lane BULGING over it. XY cannot show a lane (out
//        of plane) and YZ flattens the rings, so a bump reads there as a depth offset instead of
//        as the radial displacement it is. Drawn from Coil::get_connection_layout().
enum class PainterProjection {
    XY,
    YZ,
    XZ,
};

enum class ElectricFieldVisualizationModel {
    LEGACY,       // Original convex-hull area + band-proportion approach
    SDF_PHYSICS   // the stray-capacitance model's energy, element by element (calculate_electric_energy_painting)
};


class PainterInterface {
 private:
 protected:

    // Convert uint to hex string
    std::string uint_to_hex(const uint32_t color, std::string prefix = "0x") {
        std::stringstream stream;
        stream << prefix << std::setfill ('0') << std::setw(6) << std::hex << color;
        return stream.str();
    }

    std::string key_to_rgb_color(uint32_t i) {
        std::stringstream stream;
        stream << "rgb(" << std::setfill (' ') << std::setw(3) << ((i >> 16) & 0xFF) << ", " << std::setfill (' ') << std::setw(3) << ((i >> 8) & 0xFF) << ", " << std::setfill (' ') << std::setw(3) << ((i >> 0) & 0xFF) << ")";
        return stream.str(); 
    }

    std::string key_to_rgb_color(std::string s) {
        if (s[0] != '0') {
            return s;
        }
        auto i = stoi(s, 0, 16);
        std::stringstream stream;
        stream << "rgb(" << std::setfill (' ') << std::setw(3) << ((i >> 16) & 0xFF) << ", " << std::setfill (' ') << std::setw(3) << ((i >> 8) & 0xFF) << ", " << std::setfill (' ') << std::setw(3) << ((i >> 0) & 0xFF) << ")";
        return stream.str();
    }

    // Convert hex color string (#RRGGBB or RRGGBB) to uint32_t
    uint32_t hex_to_uint(const std::string& hex) {
        std::string hexStr = hex;
        
        // Remove leading '#' if present
        if (!hexStr.empty() && hexStr[0] == '#') {
            hexStr = hexStr.substr(1);
        }
        
        // Handle short format (3 digits) - expand to 6 digits
        if (hexStr.length() == 3) {
            hexStr = std::string() + hexStr[0] + hexStr[0] + 
                     hexStr[1] + hexStr[1] + 
                     hexStr[2] + hexStr[2];
        }
        
        if (hexStr.rfind("0x", 0) == 0 || hexStr.rfind("0X", 0) == 0) {
            hexStr = hexStr.substr(2);
        }
        if (hexStr.length() != 6 || hexStr.find_first_not_of("0123456789abcdefABCDEF") != std::string::npos) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Painter colour '" + hex + "' is not #rrggbb, 0xrrggbb or #rgb");
        }
        uint32_t colorValue = static_cast<uint32_t>(std::stoul(hexStr, nullptr, 16));

        return colorValue;
    }

    // Clamp value between min and max
    double clamp(double value, double minVal, double maxVal) {
        if (value < minVal) return minVal;
        if (value > maxVal) return maxVal;
        return value;
    }

    uint32_t get_uint_color_from_ratio(double ratio) {
        // We want 4 regions (red->yellow, yellow->green, green->cyan, cyan->blue)
        int normalized = int(ratio * 256 * 4);
        if (normalized > 1023) normalized = 1023;
        
        int region = normalized / 256;
        int x = normalized % 256;
        
        uint8_t r = 0, g = 0, b = 0;
        
        switch (region)
        {
        case 0: // Red to Yellow: Red stays 255, Green increases from 0 to 255
            r = 255;
            g = x;
            b = 0;
            break;
        case 1: // Yellow to Green: Green stays 255, Red decreases from 255 to 0
            r = 255 - x;
            g = 255;
            b = 0;
            break;
        case 2: // Green to Cyan: Green stays 255, Blue increases from 0 to 255
            r = 0;
            g = 255;
            b = x;
            break;
        case 3: // Cyan to Blue: Blue stays 255, Green decreases from 255 to 0
            r = 0;
            g = 255 - x;
            b = 255;
            break;
        }
        
        // Return color in RGB format: 0x00RRGGBB
        return (r << 16) + (g << 8) + b;
    }

    // Get color from palette based on ratio (0.0 to 1.0)
    uint32_t get_uint_color_from_palette(double ratio, ColorPalette palette) {
        ratio = clamp(ratio, 0.0, 1.0);
        
        uint8_t r = 0, g = 0, b = 0;
        
        switch (palette) {
        case ColorPalette::BLUE_TO_RED: {
            // Dark blue (0,0,150) -> Purple -> Magenta -> Soft red (200,0,0)
            // Softer colors for less contrast
            r = static_cast<uint8_t>(ratio * 200);
            g = 0;
            b = static_cast<uint8_t>((1.0 - ratio) * 150);
            break;
        }
        case ColorPalette::RED_TO_BLUE: {
            // Soft red (200,0,0) -> Purple -> Magenta -> Dark blue (0,0,150)
            // Softer colors for less contrast
            r = static_cast<uint8_t>((1.0 - ratio) * 200);
            g = 0;
            b = static_cast<uint8_t>(ratio * 150);
            break;
        }
        case ColorPalette::VIRIDIS: {
            // Approximation of matplotlib's viridis
            if (ratio < 0.2) {
                double t = ratio / 0.2;
                r = static_cast<uint8_t>(68 + t * (59 - 68));
                g = static_cast<uint8_t>(1 + t * (82 - 1));
                b = static_cast<uint8_t>(84 + t * (139 - 84));
            } else if (ratio < 0.4) {
                double t = (ratio - 0.2) / 0.2;
                r = static_cast<uint8_t>(59 + t * (33 - 59));
                g = static_cast<uint8_t>(82 + t * (145 - 82));
                b = static_cast<uint8_t>(139 + t * (140 - 139));
            } else if (ratio < 0.6) {
                double t = (ratio - 0.4) / 0.2;
                r = static_cast<uint8_t>(33 + t * (53 - 33));
                g = static_cast<uint8_t>(145 + t * (183 - 145));
                b = static_cast<uint8_t>(140 + t * (121 - 140));
            } else if (ratio < 0.8) {
                double t = (ratio - 0.6) / 0.2;
                r = static_cast<uint8_t>(53 + t * (122 - 53));
                g = static_cast<uint8_t>(183 + t * (209 - 183));
                b = static_cast<uint8_t>(121 + t * (81 - 121));
            } else {
                double t = (ratio - 0.8) / 0.2;
                r = static_cast<uint8_t>(122 + t * (253 - 122));
                g = static_cast<uint8_t>(209 + t * (231 - 209));
                b = static_cast<uint8_t>(81 + t * (37 - 81));
            }
            break;
        }
        case ColorPalette::PLASMA: {
            // Approximation of matplotlib's plasma
            if (ratio < 0.33) {
                double t = ratio / 0.33;
                r = static_cast<uint8_t>(13 + t * (126 - 13));
                g = static_cast<uint8_t>(8 + t * (3 - 8));
                b = static_cast<uint8_t>(135 + t * (186 - 135));
            } else if (ratio < 0.67) {
                double t = (ratio - 0.33) / 0.34;
                r = static_cast<uint8_t>(126 + t * (240 - 126));
                g = static_cast<uint8_t>(3 + t * (97 - 3));
                b = static_cast<uint8_t>(186 + t * (59 - 186));
            } else {
                double t = (ratio - 0.67) / 0.33;
                r = static_cast<uint8_t>(240 + t * (240 - 240));
                g = static_cast<uint8_t>(97 + t * (249 - 97));
                b = static_cast<uint8_t>(59 + t * (33 - 59));
            }
            break;
        }
        case ColorPalette::INFERNO: {
            // Approximation of matplotlib's inferno
            if (ratio < 0.25) {
                double t = ratio / 0.25;
                r = static_cast<uint8_t>(t * 66);
                g = static_cast<uint8_t>(t * 10);
                b = static_cast<uint8_t>(t * 104);
            } else if (ratio < 0.5) {
                double t = (ratio - 0.25) / 0.25;
                r = static_cast<uint8_t>(66 + t * (180 - 66));
                g = static_cast<uint8_t>(10 + t * (20 - 10));
                b = static_cast<uint8_t>(104 + t * (22 - 104));
            } else if (ratio < 0.75) {
                double t = (ratio - 0.5) / 0.25;
                r = static_cast<uint8_t>(180 + t * (252 - 180));
                g = static_cast<uint8_t>(20 + t * (128 - 20));
                b = static_cast<uint8_t>(22 + t * (20 - 22));
            } else {
                double t = (ratio - 0.75) / 0.25;
                r = static_cast<uint8_t>(252);
                g = static_cast<uint8_t>(128 + t * (252 - 128));
                b = static_cast<uint8_t>(20 + t * (164 - 20));
            }
            break;
        }
        case ColorPalette::MAGMA: {
            // Approximation of matplotlib's magma
            if (ratio < 0.33) {
                double t = ratio / 0.33;
                r = static_cast<uint8_t>(t * 91);
                g = static_cast<uint8_t>(t * 21);
                b = static_cast<uint8_t>(t * 131);
            } else if (ratio < 0.67) {
                double t = (ratio - 0.33) / 0.34;
                r = static_cast<uint8_t>(91 + t * (222 - 91));
                g = static_cast<uint8_t>(21 + t * (73 - 21));
                b = static_cast<uint8_t>(131 + t * (104 - 131));
            } else {
                double t = (ratio - 0.67) / 0.33;
                r = static_cast<uint8_t>(222 + t * (252 - 222));
                g = static_cast<uint8_t>(73 + t * (253 - 73));
                b = static_cast<uint8_t>(104 + t * (191 - 104));
            }
            break;
        }
        case ColorPalette::GRAYSCALE: {
            uint8_t gray = static_cast<uint8_t>(ratio * 255);
            r = g = b = gray;
            break;
        }
        }
        
        // Return color in RGB format: 0x00RRGGBB
        return (r << 16) + (g << 8) + b;
    }

    struct CoatingInfo {
        double strokeWidth;
        size_t numberLines;
        double lineRadiusIncrease;
        std::string coatingColor;
    };

    ComplexField calculate_magnetic_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1);
    Field calculate_electric_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1,
                                   ElectricFieldVisualizationModel model = ElectricFieldVisualizationModel::LEGACY);
  public:
    // The electric energy the stray-capacitance model stores, painted where each of its elements' own fields
    // puts it (ABT painter fix 3). Every capacitance StrayCapacitance reports is 2W/dV^2 of an energy W that is a
    // sum over elements (turn-to-turn pairs, turn-to-core faces); each element's 1/2 C |dV|^2, per unit of its
    // length, is distributed by StrayCapacitance::sample_electric_energy_element and binned into the painter's
    // pixel tiling. Potentials: per winding, the rms phasor of its voltage at the harmonic, times the winding's
    // linear divider (calculate_voltages_per_turn); the core is held at its coreElectricalReference potential, or
    // floats (charge balanced, or two bodies for a split gap).
    struct ElectricEnergyPainting {
        Field field;                                                  // per pixel cell, J/m^3 (zero cells kept)
        std::vector<StrayCapacitance::ElectricEnergyElement> elements;
        std::vector<double> energyPerLength;                          // J/m, per element
        double totalEnergyPerLengthInPlane = 0;                       // J/m, sum over in-plane elements
        double placedEnergyPerLength = 0;                             // J/m, binned into the cells
        double unplacedEnergyPerLength = 0;                           // J/m, in-plane energy the sampler has no place for
        double outsideGridEnergyPerLength = 0;                        // J/m, placed outside the painted window
        double outOfPlaneEnergyPerLength = 0;                         // J/m, elements not in the plane (toroid top/bottom runs)
        double gapEnergy = 0;                                         // J, the split-core gap capacitance
        double totalEnergy = 0;                                       // J, sum of every element's energy plus gapEnergy
        double cellWidth = 0;
        double cellHeight = 0;
    };
    static ElectricEnergyPainting calculate_electric_energy_painting(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1);
  protected:

    CoatingInfo process_coating(double insulationThickness, InsulationWireCoating coating) {
        InsulationWireCoatingType insulationWireCoatingType = coating.get_type().value();
        size_t numberLines = 0;
        double strokeWidth = 0;
        double lineRadiusIncrease = 0;
        auto coatingColor = settings.get_painter_color_insulation();

        switch (insulationWireCoatingType) {
        case InsulationWireCoatingType::BARE:
            break;
        case InsulationWireCoatingType::ENAMELLED:
            if (!coating.get_grade()) {
                throw std::runtime_error("Enamelled wire missing grade");
            }
            numberLines = coating.get_grade().value() + 1;
            lineRadiusIncrease = insulationThickness / coating.get_grade().value() * 2;
            coatingColor = settings.get_painter_color_enamel();
            break;
        case InsulationWireCoatingType::SERVED:
        case InsulationWireCoatingType::INSULATED:
            {
                if (!coating.get_number_layers()) {
                    throw std::runtime_error("Insulated wire missing number layers");
                }
                numberLines = coating.get_number_layers().value() + 1;
                lineRadiusIncrease = insulationThickness / coating.get_number_layers().value() * 2;
                if (insulationWireCoatingType == InsulationWireCoatingType::SERVED) {
                    coatingColor = settings.get_painter_color_silk();
                }
                else {
                    coatingColor = settings.get_painter_color_fep();
                    if (coating.get_material()) {
                        std::string coatingMaterial = Wire::resolve_coating_insulation_material(coating).get_name();
                        if (coatingMaterial == "PFA") {
                            coatingColor = settings.get_painter_color_pfa();
                        }
                        else if (coatingMaterial == "FEP") {
                            coatingColor = settings.get_painter_color_fep();
                        }
                        else if (coatingMaterial == "ETFE") {
                            coatingColor = settings.get_painter_color_etfe();
                        }
                        else if (coatingMaterial == "TCA") {
                            coatingColor = settings.get_painter_color_tca();
                        }
                        else {
                            throw std::runtime_error("Unknown insulated wire material");
                        }

                    }
                }
            }
            break;
        default:
            throw std::runtime_error("Coating type plot not implemented yet");
        }
        strokeWidth = insulationThickness / 10 / numberLines;
        CoatingInfo coatingInfo;
        coatingInfo.strokeWidth = strokeWidth;
        coatingInfo.numberLines = numberLines;
        coatingInfo.lineRadiusIncrease = lineRadiusIncrease;
        coatingInfo.coatingColor = coatingColor;

        return coatingInfo;
    }

 public:
    virtual void paint_magnetic_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1, std::optional<ComplexField> inputField = std::nullopt) = 0;
    virtual void paint_electric_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1, std::optional<Field> inputField = std::nullopt, ElectricFieldVisualizationModel model = ElectricFieldVisualizationModel::LEGACY, ColorPalette colorPalette = ColorPalette::VIRIDIS) = 0;
    virtual void paint_wire_losses(Magnetic magnetic, std::optional<Outputs> outputs = std::nullopt, std::optional<OperatingPoint> operatingPoint = std::nullopt, double temperature=defaults.ambientTemperature) = 0;
    virtual void paint_temperature_field(Magnetic magnetic, const std::map<std::string, double>& nodeTemperatures, bool showColorBar = false, ColorPalette palette = ColorPalette::BLUE_TO_RED, double ambientTemperature = 25.0, const std::string& textColor = "#000000", const std::string& bgColor = "") = 0;
    virtual std::string export_svg() = 0;
    virtual void export_png() = 0;
    virtual void paint_core(Magnetic magnetic) = 0;
    // Toroids: the ring-plane field of the toroidal leakage model on the painter grid (see Painter.cpp).
    ComplexField calculate_toroidal_magnetic_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1);
    virtual void paint_bobbin(Magnetic magnetic) = 0;
    virtual void paint_coil_sections(Magnetic magnetic) = 0;
    virtual void paint_coil_layers(Magnetic magnetic) = 0;
    virtual void paint_wire(Wire wire) = 0;
    virtual void paint_coil_turns(Magnetic magnetic, bool skipMarginAndLayers = false) = 0;
    virtual void paint_wire_with_current_density(Wire wire, OperatingPoint operatingPoint, size_t windingIndex = 0) = 0;
    virtual void paint_wire_with_current_density(Wire wire, SignalDescriptor current, double frequency, double temperature=defaults.ambientTemperature) = 0;
    virtual void paint_waveform(Waveform waveform) = 0;
    virtual void paint_waveform(std::vector<double> waveform, std::optional<std::vector<double>> time = std::nullopt) = 0;
    virtual void paint_curve(Curve2D curve2D, bool logScale = false) = 0;
    virtual void paint_rectangle(double xCoordinate, double yCoordinate, double xDimension, double yDimension) = 0;
    virtual void paint_circle(double xCoordinate, double yCoordinate, double radius) = 0;
};

class Painter : public PainterInterface {
 private:

    std::filesystem::path _filepath = ".";
    std::filesystem::path _filename = "_.svg";
    double _extraDimension = 1;
    double _opacity = 1;
    double _imageHeight = 0;
    double _imageWidth = 0;
    double _scale = constants.coilPainterScale;
    bool _fieldPainted = false;
    // Set by paint_wire: the frame is the wire's own canvas (set_image_size(Wire)), so
    // export_svg must not replace it with autoscale's bounding box plus default margins.
    bool _frameFixedByWire = false;
    // Set by the B-H plots: they draw on a fixed pixel canvas, which export_svg keeps.
    bool _frameFixedByPlot = false;
    void paint_bh_loop_graph(const BhLoopPlot& plot, bool animated);
    std::optional<CoreShapeFamily> _coreFamily = std::nullopt;

    std::vector<double> get_image_size(Magnetic magnetic);
    void set_opacity(double opacity) {
        _opacity = opacity;
    }
    void paint_two_piece_set_core(Core core);
    void paint_piece_and_plate_core(Core core);
    void paint_toroidal_core(Core core);
    // Drum-family + molded single-solid cross-sections (ABT #366/#362/#357): these have no
    // mirrored halves, so the two-piece-set reconstruction draws them wrong.
    void paint_drum_family_core(Core core);
    void paint_two_piece_set_bobbin(Magnetic magnetic);
    void paint_two_piece_set_coil_sections(Magnetic magnetic);
    void paint_toroidal_coil_sections(Magnetic magnetic);
    void paint_two_piece_set_coil_layers(Magnetic magnetic);
    void paint_toroidal_coil_layers(Magnetic magnetic);
    void paint_two_piece_set_coil_turns(Magnetic magnetic, bool skipMarginAndLayers = false);
    void paint_toroidal_coil_turns(Magnetic magnetic, bool skipMarginAndLayers = false);
    // ABT #685: the straight inner<->outer face crossings, split so the core can be drawn
    // between the below-core returns and the over-core runs.
    void paint_toroidal_turn_connections(Magnetic magnetic, bool below);
    void paint_two_piece_set_margin(Magnetic magnetic);
    // Alf, 2026-10-27: real winding draws the whole magnetic; ABT #2747: so does the painterWholeSection
    // setting, with ideal winding too. True when the -x half is drawn.
    static bool draws_whole_section();
    static bool mirrorIdealWholeSection(Coil coil);
    // ABT #2713: true when what is computed for the +x window holds, reflected about the main column's axis, for the -x one:
    // the whole section is drawn, the core is symmetric about that axis with one winding window, and the coil is wound. With
    // ideal winding the coil is a solid of revolution; under real winding a field plot is the section half way round
    // (Coil::azimuthShown), which is where the turns cross -x.
    static bool computed_half_holds_at_both_sides(Magnetic& magnetic);
    // While true, paint_rectangle and paint_circle draw each shape at -x as well.
    bool _paintsBothSides = false;
    // The colour scale of a painted field, drawn by export_svg to the right of everything else.
    struct ColorBar {
        std::string quantity;
        std::string unit;
        double minimum;
        double maximum;
        bool logarithmic;
        bool uniform;  // one value everywhere: the bar states that value alone
        std::string minimumColor;
        std::string maximumColor;
    };
    std::optional<ColorBar> _colorBar;
    // Widens the frame for the bar and returns the bar's own SVG.
    std::string frame_color_bar();
    // The sections round the main column (drawn at -x as well); empty unless draws_whole_section().
    std::set<std::string> sections_wound_round_the_main_column(Magnetic& magnetic);
    // The -x crossing of every turn round the main column, keyed by turn index, already at -x: under real winding the
    // revolution half way round (Coil::get_revolutions_at_half_path), with ideal winding the turn's +x crossing
    // reflected about the main column's axis (an ideal coil is a solid of revolution about it). Empty when
    // mainColumnSections is.
    static std::map<size_t, std::vector<double>> far_crossings_round_the_main_column(Coil& coil, const std::set<std::string>& mainColumnSections);
    // The same crossings keyed by the turn whose losses and temperature the revolution has: the station it ENDS at, which
    // carries its length (ABT #3574). Empty for a toroid, whose turns state both crossings.
    std::map<size_t, std::vector<double>> far_crossings_by_ending_turn(Magnetic& magnetic);
    static bool wraps_the_main_column(const std::set<std::string>& mainColumnSections, const std::optional<std::string>& section,
                                      const std::string& what);
    void paint_toroidal_margin(Magnetic magnetic);

    // Coil painting must work whether or not the magnetic has a core (a chip
    // bead, or a coil rendered in isolation, has none). These helpers derive the
    // canvas height / layout family / toroid radius from the core when present,
    // and from the coil's bobbin winding window otherwise.
    bool prepare_coil_canvas(Magnetic& magnetic);
    void paint_yz_projection(Magnetic magnetic);
    void paint_xz_projection(Magnetic magnetic);
    double get_toroidal_initial_radius(Magnetic& magnetic);

    void set_image_size(Wire wire);
    void set_image_size(Magnetic magnetic);
    void paint_round_wire(double xCoordinate, double yCoordinate, Wire wire, std::optional<std::string> label = std::nullopt);
    void paint_litz_wire(double xCoordinate, double yCoordinate, Wire wire, std::optional<std::string> label = std::nullopt);
    // A litz turn the wind compressed (Coil::wind, litz deformation): a rectangle with rounded corners of
    // the turn's own dimensions in the coating colour -- for a rectangular turn the corner radius that keeps
    // the round bundle's area (Wire::compressed_litz_corner_radius), half its short side for an oval one --
    // and inside its serving
    // (Wire::litz_serving_thickness) the bundle's copper.
    void paint_compressed_litz_wire(double xCoordinate, double yCoordinate, Wire wire, double width, double height,
                                    double cornerRadius, std::optional<std::string> label = std::nullopt);
    // A litz turn as the wind laid it: compressed when the turn says so (rectangular or oval), the
    // round bundle otherwise, labelled with the given label.
    void paint_litz_turn(double xCoordinate, double yCoordinate, const Wire& wire, const Turn& turn, const std::string& label);
    // A rectangle with rounded corners of these outer sides and corner radius, sampled along the arcs.
    void paint_rounded_rectangle(double xCoordinate, double yCoordinate, double width, double height, double cornerRadius,
                                 std::string cssClassName, SVG::Group* group, std::optional<std::string> label = std::nullopt);
    void paint_rectangular_wire(double xCoordinate, double yCoordinate, Wire wire, double angle, std::vector<double> center, std::optional<std::string> label = std::nullopt);
    void paint_rectangle(double xCoordinate, double yCoordinate, double xDimension, double yDimension, std::string cssClassName, SVG::Group* group = nullptr, double angle = 0, std::vector<double> center = {0, 0}, std::optional<std::string> label = std::nullopt);
    void paint_circle(double xCoordinate, double yCoordinate, double radius, std::string cssClassName, SVG::Group* group = nullptr, double fillAngle=360, double angle = 0, std::vector<double> center = {0, 0}, std::optional<std::string> label = std::nullopt);
    void paint_field_point(double xCoordinate, double yCoordinate, double xDimension, double yDimension, std::string color, std::string label);
    // The group the current field's points go into (a new one per painted field, so a field keeps its place in the
    // drawing order) and the CSS class of each colour used by field points.
    SVG::Group* _fieldPointGroup = nullptr;
    std::map<std::string, std::string> _fieldPointClasses;

 public:
    // Colour of value on the linear scale [minimumValue, maximumValue] between the two end colours
    // (each "#rrggbb", "0xrrggbb" or "#rgb"), always returned as "#rrggbb". Values beyond the scale,
    // including +-inf, take the end colour; NaN throws.
    std::string get_color(double minimumValue, double maximumValue, std::string minimumColor, std::string maximumColor, double value);
    SVG::SVG _root;
    Painter() = default;
    Painter(std::filesystem::path filepath){
        _filename = filepath.filename();
        _filepath = filepath.remove_filename();
        _root = SVG::SVG();
        
        _root.style(".ferrite").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_ferrite()), std::regex("0x"), "#"));
        _root.style(".bobbin").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_bobbin()), std::regex("0x"), "#"));
        _root.style(".bobbin_translucent").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_bobbin()), std::regex("0x"), "#")).set_attr("opacity", 0.5);
        _root.style(".margin").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_margin()), std::regex("0x"), "#"));
        _root.style(".margin_translucent").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_margin()), std::regex("0x"), "#")).set_attr("opacity", 0.5);
        _root.style(".spacer").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_spacer()), std::regex("0x"), "#"));
        _root.style(".shunt").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_shunt()), std::regex("0x"), "#"));
        _root.style(".copper_overlap").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_copper_overlap()), std::regex("0x"), "#"));
        _root.style(".copper_outside_window").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_copper_overlap()), std::regex("0x"), "#"));
        _root.style(".copper").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_copper()), std::regex("0x"), "#"));
        _root.style(".copper_translucent").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_copper()), std::regex("0x"), "#")).set_attr("opacity", 0.5);
        _root.style(".insulation").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_insulation()), std::regex("0x"), "#"));
        _root.style(".insulation_translucent").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_insulation()), std::regex("0x"), "#")).set_attr("opacity", 0.5);
        _root.style(".fr4").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_fr4()), std::regex("0x"), "#"));
        _root.style(".fr4_translucent").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_fr4()), std::regex("0x"), "#")).set_attr("opacity", 0.5);
        _root.style(".current_density").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_current_density()), std::regex("0x"), "#"));
        _root.style(".text").set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_text()), std::regex("0x"), "#"));
        _root.style(".white").set_attr("fill", "#ffffff");
        _root.style(".point").set_attr("fill", "#ff0000");
    };
    virtual ~Painter() = default;

    void paint_magnetic_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1, std::optional<ComplexField> inputField = std::nullopt);
    void paint_electric_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex = 1, std::optional<Field> inputField = std::nullopt, ElectricFieldVisualizationModel model = ElectricFieldVisualizationModel::LEGACY, ColorPalette colorPalette = ColorPalette::VIRIDIS);
    void paint_wire_losses(Magnetic magnetic, std::optional<Outputs> outputs = std::nullopt, std::optional<OperatingPoint> operatingPoint = std::nullopt, double temperature=defaults.ambientTemperature);

    // Statics promoted from the deleted Painter wrapper (used by callers).
    static double get_pixel_proportion_between_turns(std::vector<double> firstTurnCoordinates, std::vector<double> firstTurnDimensions, TurnCrossSectionalShape firstTurncrossSectionalShape, std::vector<double> secondTurnCoordinates, std::vector<double> secondTurnDimensions, TurnCrossSectionalShape secondTurncrossSectionalShape, std::vector<double> pixelCoordinates, double dimension);
    static double get_pixel_area_between_turns(std::vector<double> firstTurnCoordinates, std::vector<double> firstTurnDimensions, TurnCrossSectionalShape firstTurncrossSectionalShape, std::vector<double> secondTurnCoordinates, std::vector<double> secondTurnDimensions, TurnCrossSectionalShape secondTurncrossSectionalShape, std::vector<double> pixelCoordinates, double dimension);
    static std::pair<double, double> get_pixel_dimensions(Magnetic magnetic);

    std::string export_svg();
    void export_png() {
        throw std::runtime_error("Not implemented in basic painter");
    }
    // Draw the whole magnetic (core + bobbin + turns + connections) in one call, in the
    // requested projection. XY is the classic recipe; YZ is the connection-face view (no
    // symmetry, dragbacks as displaced lanes) - see PainterProjection.
    void paint_magnetic(Magnetic magnetic, PainterProjection projection = PainterProjection::XY);
    void paint_core(Magnetic magnetic);
    // The flux density inside the core, cell by cell (CoreMagneticFluxDensity), over the operating point's flux
    // waveform as MKF computes it. Paints the core itself: call it instead of paint_core. Cells at or above the
    // material's B_sat are outlined in the PEAK view.
    void paint_core_flux_density(Magnetic magnetic, OperatingPoint operatingPoint, CoreFluxDensityView view = CoreFluxDensityView::PEAK,
                                 ColorPalette palette = ColorPalette::INFERNO, bool showColorBar = true);
    // The B-H loops of the core under the operating point, at its ambient temperature: the loop MKF prices
    // for the core, B(t) = flux / Ae (CoreLossesRoshenModel::get_dynamic_bh_loop: a DC-biased excitation's loop centred at
    // (B_dc, H_dc) and widened by the DC-bias factor), and the loops of the wound column's and of the corners' most loaded
    // cells of the flux density map (CoreMagneticFluxDensity::calculate_cell_bh_loop), over the material's static major
    // loop. Throws whenever a model cannot give a loop (no Roshen data, a waveform with minor loops, a bias at
    // saturation, a most loaded cell of another material).
    static BhLoopPlot calculate_bh_loop_plot(Magnetic magnetic, OperatingPoint operatingPoint);
    // The B-H graph: the loops, their peak point (H_pk, B_pk) with values and, biased, the DC point (H_dc, B_dc), a
    // horizontal B_sat line at the operating temperature with each loop's margin to it, and in the legend each loop's
    // volumetric loss f * oint H dB split into hysteresis, eddy current and excess. Replaces the painter's drawing.
    void paint_bh_loop(Magnetic magnetic, OperatingPoint operatingPoint);
    void paint_bh_loop(const BhLoopPlot& plot);
    // The same graph animated over the period: a dot runs round every loop and its trace draws itself, on the frames
    // and clock of paint_core_flux_density's ANIMATION view, so the two SVGs play in step.
    void paint_bh_loop_animation(Magnetic magnetic, OperatingPoint operatingPoint);
    void paint_bh_loop_animation(const BhLoopPlot& plot);
    // The first winding's current and every loop's B over one period, each with a dot that steps through the same
    // frames as paint_bh_loop_animation (and paint_core_flux_density's ANIMATION): at every frame the dots mark the
    // instant the B-H loop's dots are at.
    void paint_bh_waveform_animation(Magnetic magnetic, OperatingPoint operatingPoint);
    void paint_bh_waveform_animation(const BhLoopPlot& plot);
    void paint_bobbin(Magnetic magnetic);
    // Magnetic shunts (MAS-RFC 0015): each sheet's rectangle in the 2D section, at its coordinates
    // (x radial, y axial) with its width and height. Only the +x half is drawn, like the rest of the
    // section. No-op when the magnetic has no shunts.
    void paint_shunts(Magnetic magnetic);
    void paint_coil_sections(Magnetic magnetic);
    void paint_coil_layers(Magnetic magnetic);
    // Debug overlay: draws the space reserved by terminal/connection leads (from
    // Coil::get_connection_reserved_spaces) as rectangles. Empty unless there are multi-layer
    // sections; useful to visualise real winding geometry.
    void paint_coil_connections(Magnetic magnetic);
    // Alf, 2026-10-25 (draw and report; ABT #2061/#2071): the copper of the drawn design that overlaps
    // other copper -- turn stations overlapping each other, terminal leads across turns, terminal
    // leads through each other -- filled in the copper-overlap colour (red), one polygon per overlap
    // with a <title> naming the two coppers. The regions are Coil::judge_copper_overlaps' own, never
    // recomputed here, so the picture and analyze_results' findings are the same overlaps. A painter
    // does not weld; a consumer that does (MVB++'s CAD) fuses the overlaps instead. XY projection.
    void paint_copper_overlaps(Magnetic magnetic);
    // Alf, 2026-10-25 (ABT #2071): the copper of turns outside their winding window (in the ferrite or
    // past the former), filled in the copper-overlap colour (red), class copper_outside_window, one
    // polygon per piece with a <title> naming the turn and its overrun. The regions are
    // Coil::judge_turns_outside_window's own, the same turns analyze_results reports. XY projection.
    void paint_copper_outside_window(Magnetic magnetic);
    // Overlay for a coil whose wind did not fit (XY projection): every rectangular winding window
    // as a red dashed outline, and every turn whose copper leaves all of them ringed in red. The
    // coil is still drawn as wound, so the user SEES where it overflows instead of getting a bare
    // "does not fit". Round (toroidal) windows are not outlined: their turns are placed in polar
    // coordinates this rectangle test does not cover, and the caller's reason text stands alone.
    void paint_winding_fit_problems(Magnetic magnetic);
    void paint_wire(Wire wire);
    void paint_coil_turns(Magnetic magnetic, bool skipMarginAndLayers = false);
    void paint_temperature_field(Magnetic magnetic, const std::map<std::string, double>& nodeTemperatures, bool showColorBar = false, ColorPalette palette = ColorPalette::BLUE_TO_RED, double ambientTemperature = 25.0, const std::string& textColor = "#000000", const std::string& bgColor = "");

    /**
     * @brief Paint a schematic of the thermal equivalent circuit
     * 
     * Creates an SVG schematic showing:
     * - Thermal nodes as circles with temperature labels
     * - Thermal resistances as resistor symbols between nodes
     * - Power sources (losses) at dissipating nodes
     * - Ambient node with ground symbol
     * 
     * The layout is automatic based on node positions:
     * - Core nodes on the left
     * - Coil/winding nodes in the center
     * - Ambient at the bottom
     * 
     * @param nodes Vector of thermal nodes from the circuit
     * @param resistances Vector of thermal resistance elements
     * @param width SVG width in pixels
     * @param height SVG height in pixels
     * @return SVG string of the schematic
     */
    std::string paint_thermal_circuit_schematic(
        const std::vector<ThermalNetworkNode>& nodes,
        const std::vector<ThermalResistanceElement>& resistances,
        double width = 1200,
        double height = 800,
        bool showQuadrantLabels = true);
    
    void paint_wire_with_current_density(Wire wire, OperatingPoint operatingPoint, size_t windingIndex = 0) {
        throw std::runtime_error("Not implemented in basic painter");
    }
    void paint_wire_with_current_density(Wire wire, SignalDescriptor current, double frequency, double temperature=defaults.ambientTemperature) {
        throw std::runtime_error("Not implemented in basic painter");
    }
    void paint_waveform(Waveform waveform);
    void paint_waveform(std::vector<double> waveform, std::optional<std::vector<double>> time = std::nullopt);
    void paint_curve(Curve2D curve2D, bool logScale = false);
    void paint_rectangle(double xCoordinate, double yCoordinate, double xDimension, double yDimension);
    void paint_circle(double xCoordinate, double yCoordinate, double radius);
    
    /**
     * @brief Paint waveforms from an OperatingPoint
     * 
     * Extracts voltage and current waveforms from all windings in the operating point
     * and renders them as SVG.
     * 
     * @param operatingPoint The operating point containing winding excitations
     * @param title Optional title for the plot
     * @param width SVG width in pixels
     * @param height SVG height in pixels
     * @return SVG string
     */
    std::string paint_operating_point_waveforms(
        const OperatingPoint& operatingPoint,
        const std::string& title = "Operating Point Waveforms",
        double width = 1200,
        double height = 800);
    
    /**
     * @brief Paint a single waveform as SVG
     * 
     * @param waveform The waveform to plot
     * @param name Name/label for the waveform
     * @param color Line color (hex format, e.g., "#FF0000")
     * @param xOffset X offset within the SVG
     * @param yOffset Y offset within the SVG
     * @param plotWidth Width of the plot area
     * @param plotHeight Height of the plot area
     */
    void paint_waveform_svg(
        const Waveform& waveform,
        const std::string& name,
        const std::string& color,
        double xOffset,
        double yOffset,
        double plotWidth,
        double plotHeight);
};

} // namespace OpenMagnetics
