// The ring network: the thermal network of a two-leg core (U, UI, UR, UT, C). Both legs and both yokes stand where
// they are, at full depth: no half model, nothing mirrored. Temperature.cpp calls these members only when
// resolveRing() has set _ringTopology; every other core keeps the concentric network and its three-column lateral
// path unchanged.

#include "physical_models/Temperature.h"
#include "physical_models/TemperatureRing.h"
#include "physical_models/ThermalResistance.h"
#include "support/Exceptions.h"
#include "support/Logger.h"
#include "support/Utils.h"
#include "Constants.h"
#include "Defaults.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <set>
#include <string>
#include <variant>

namespace OpenMagnetics {

bool isTwoLegRingFamily(MAS::CoreShapeFamily family) {
    switch (family) {
        case MAS::CoreShapeFamily::U:
        case MAS::CoreShapeFamily::UI:
        case MAS::CoreShapeFamily::UR:
        case MAS::CoreShapeFamily::UT:
        case MAS::CoreShapeFamily::C:
            return true;
        default:
            return false;
    }
}

namespace {

// Upstream's end-face clip (ABT #1816, Temperature::inWindowFractionAtRadius) on any axis-aligned rectangle: the
// length of the wrap of `radius` about a leg that lies inside [xLo, xHi] x [zLo, zHi]. The frame is the leg's own:
// its axis at x = 0, z = 0. Straight runs and arcs are cut at the rectangle's edges and each piece is judged by its
// midpoint. An IRREGULAR former is taken as RECTANGULAR, as computeTurnLengthAtRadius takes it.
double wrapLengthInside(double radius, ColumnShape shape, double halfWidth, double halfDepth,
                        double xLo, double xHi, double zLo, double zHi) {
    auto inside = [&](double x, double z) { return x >= xLo && x <= xHi && z >= zLo && z <= zHi; };
    auto runAlongZ = [&](double x, double z0, double z1) {
        if (x < xLo || x > xHi) return 0.0;
        return std::max(0.0, std::min(z1, zHi) - std::max(z0, zLo));
    };
    auto runAlongX = [&](double z, double x0, double x1) {
        if (z < zLo || z > zHi) return 0.0;
        return std::max(0.0, std::min(x1, xHi) - std::max(x0, xLo));
    };
    auto arc = [&](double cx, double cz, double R, double a0, double a1) {
        double cuts[10];
        int n = 0;
        cuts[n++] = a0;
        auto crossings = [&](double offset, bool alongX) {   // the circle meets x = offset (alongX) or z = offset
            const double c = (offset - (alongX ? cx : cz)) / R;
            if (std::abs(c) > 1.0) return;
            const double base = alongX ? std::acos(c) : std::asin(c);
            const double candidates[2] = {base, alongX ? -base : std::numbers::pi - base};
            for (double a : candidates) {
                while (a < a0) a += 2.0 * std::numbers::pi;
                while (a > a0 + 2.0 * std::numbers::pi) a -= 2.0 * std::numbers::pi;
                if (a > a0 && a < a1) cuts[n++] = a;
            }
        };
        crossings(xHi, true); crossings(xLo, true);
        crossings(zLo, false); crossings(zHi, false);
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
    if (shape == ColumnShape::ROUND) {
        return arc(0.0, 0.0, r, 0.0, 2.0 * pi);
    }
    const double c = std::max(r - halfWidth, 1e-6);   // the corner radius, as computeTurnLengthAtRadius counts it
    return runAlongZ(halfWidth + c, -halfDepth, halfDepth) + runAlongZ(-halfWidth - c, -halfDepth, halfDepth) +
           runAlongX(halfDepth + c, -halfWidth, halfWidth) + runAlongX(-halfDepth - c, -halfWidth, halfWidth) +
           arc(halfWidth, halfDepth, c, 0.0, pi / 2.0) + arc(-halfWidth, halfDepth, c, pi / 2.0, pi) +
           arc(-halfWidth, -halfDepth, c, pi, 1.5 * pi) + arc(halfWidth, -halfDepth, c, 1.5 * pi, 2.0 * pi);
}

std::string millimetres(double metres) {
    return std::to_string(metres * 1000.0) + " mm";
}

// What the coil says about a ring, read before any node is built (spec D2, guards R1-R6, R8, R9).
struct RingCoilReading {
    std::map<std::string, size_t> columnOfSection;   // section name -> column it is wound on
    std::map<size_t, size_t> windowOfLeg;            // wound column -> its merged bobbin window
    std::optional<size_t> sectionlessColumn;
};

RingCoilReading readRingCoil(const Magnetic& magnetic, const RingTopology& ring, const std::string& who) {
    const auto& coil = magnetic.get_coil();
    auto core = magnetic.get_core();
    auto refuse = [&](const std::string& what) {
        return InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, who + what);
    };
    auto bobbinVariant = coil.get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description()) {
        throw refuse("the bobbin is not resolved or not processed");
    }
    if (!coil.get_sections_description() || !coil.get_layers_description()) {
        throw refuse("the coil has no sections or no layers description");
    }
    const auto windows = std::get<Bobbin>(bobbinVariant).get_processed_description()->get_winding_windows();
    const size_t coreWindows = core.get_processed_description()->get_winding_windows().size();
    auto legOf = [&](size_t column) -> const RingLeg& {
        return ring.legs[0].columnIndex == column ? ring.legs[0] : ring.legs[1];
    };

    RingCoilReading reading;
    const auto sectionsDescription = coil.get_sections_description().value();
    for (const auto& section : sectionsDescription) {
        const std::string& name = section.get_name();
        const size_t windowIndex = coil.resolve_section_winding_window_index(section);
        if (windowIndex >= windows.size()) {
            throw refuse("section " + name + " names bobbin window " + std::to_string(windowIndex) + " of " +
                         std::to_string(windows.size()));
        }
        const auto edge = windows[windowIndex].get_column();
        const size_t column = edge ? static_cast<size_t>(edge.value()) : core.get_main_column_index();
        if (column >= 2) {
            throw refuse("bobbin window " + std::to_string(windowIndex) + " names column " + std::to_string(column) +
                         " of a core with two");
        }
        auto known = reading.columnOfSection.find(name);
        if (known != reading.columnOfSection.end() && known->second != column) {
            throw refuse("section " + name + " is named on both legs");   // R8
        }
        reading.columnOfSection[name] = column;
        // R6: with a window per leg on the core, a bobbin that also lists one window per core window must put each
        // section on its core window's column. A one-window record names its leg on its own window (`column`), and
        // its window 0 need not be the core's window 0: a lone record on leg 1 is still window 0 (ruled 2026-12-06).
        if (coreWindows > 1 && windows.size() == coreWindows && core.get_winding_window_column_index(windowIndex) != column) {
            throw refuse("section " + name + " sits in core window " + std::to_string(windowIndex) + " but is wound on column " +
                         std::to_string(column));
        }
        const RingLeg& leg = legOf(column);
        const auto& window = windows[windowIndex];
        if (!window.get_coordinates() || !window.get_width() || !window.get_height()) {
            throw refuse("bobbin window " + std::to_string(windowIndex) + " has no coordinates, width or height");   // R5
        }
        const double sectionX = section.get_coordinates()[0];
        if (!(leg.sign * (sectionX - leg.axisX) > 0)) {
            throw refuse("section " + name + " is drawn on the far side of its leg");   // R2
        }
        if (std::abs(sectionX - window.get_coordinates().value()[0]) > window.get_width().value() / 2.0 + 1e-9) {
            throw refuse("section " + name + " lies outside the bobbin window it names");   // R3
        }
        if (section.get_type() != ElectricalType::CONDUCTION) continue;
        auto wound = reading.windowOfLeg.find(column);
        if (wound != reading.windowOfLeg.end() && wound->second != windowIndex) {
            throw NotImplementedException(who + "a leg wound from two bobbin windows (chambers)");   // R4
        }
        if (window.get_sections_orientation() != windows[0].get_sections_orientation() || window.get_shape() != windows[0].get_shape()) {
            throw NotImplementedException(who + "bobbin windows of different orientation or shape");   // R9
        }
        reading.windowOfLeg[column] = windowIndex;
    }
    if (reading.windowOfLeg.empty()) {
        throw refuse("no conduction section is wound on either leg");
    }
    // A turn or layer that names no section is on the column of the bobbin's one window (C32); with more windows the
    // column is unknown.
    if (windows.size() == 1) {
        const auto edge = windows[0].get_column();
        reading.sectionlessColumn = edge ? static_cast<size_t>(edge.value()) : core.get_main_column_index();
    }
    auto checkNamed = [&](const std::optional<std::string>& section, const std::string& what) {
        if (section ? reading.columnOfSection.count(section.value()) == 0 : !reading.sectionlessColumn) {
            throw refuse(what + (section ? " names section " + section.value() + ", which the coil does not describe"
                                         : " names no section, and the bobbin has more than one window"));
        }
    };
    if (coil.get_turns_description()) {
        const auto turns = coil.get_turns_description().value();
        for (const auto& turn : turns) checkNamed(turn.get_section(), "turn " + turn.get_name());
    }
    const auto layersDescription = coil.get_layers_description().value();
    for (const auto& layer : layersDescription) checkNamed(layer.get_section(), "layer " + layer.get_name());
    return reading;
}

// The record a wound leg's former comes from: with a bobbin list, the element owning the leg's merged window; else the
// scalar bobbin. Returns the record and that window's index in it.
std::pair<Bobbin, size_t> formerRecord(const Coil& coil, size_t mergedWindow, RingFormer::Source& source) {
    const auto& list = coil.get_per_column_bobbins();
    if (!list || list->empty()) {
        source = RingFormer::Source::SCALAR_RECORD;
        return {std::get<Bobbin>(coil.get_bobbin()), mergedWindow};
    }
    size_t start = 0;
    for (const auto& element : list.value()) {
        Bobbin record = std::holds_alternative<Bobbin>(element) ? std::get<Bobbin>(element)
                                                                : find_bobbin_by_name(std::get<std::string>(element));
        const size_t count = record.get_processed_description()->get_winding_windows().size();
        if (mergedWindow < start + count) {
            source = RingFormer::Source::OWN_RECORD;
            return {record, mergedWindow - start};
        }
        start += count;
    }
    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
        "Temperature: no element of the bobbin list owns merged window " + std::to_string(mergedWindow));
}

// The bobbin material's name by getBobbinThermalConductivity's rule: the record's own, else the default.
std::string formerMaterialName(const Bobbin& record) {
    auto description = record.get_functional_description();
    if (description && description->get_material()) {
        const auto material = description->get_material().value();
        return std::holds_alternative<std::string>(material) ? std::get<std::string>(material)
                                                             : std::get<MAS::InsulationMaterial>(material).get_name();
    }
    return Defaults().defaultBobbinMaterial;
}

// The conductivity of a former's plastic, by getBobbinThermalConductivity's rule applied to the former's own record.
// That member reads the merged bobbin, which a bobbin list builds from its element 0: a lone coil on leg 1 then took
// element 0's plastic for its wall and its frozen film, a silent wrong answer when the two elements differ.
double formerConductivity(const Bobbin& record) {
    auto description = record.get_functional_description();
    std::optional<InsulationMaterial> material;
    if (description && description->get_material()) {
        const auto named = description->get_material().value();
        if (std::holds_alternative<MAS::InsulationMaterial>(named)) {
            material = InsulationMaterial(std::get<MAS::InsulationMaterial>(named));
        }
        else {
            try {
                material = find_insulation_material_by_name(std::get<std::string>(named));
            }
            catch (const InvalidInputException&) {
                throw MaterialException(ErrorCode::MATERIAL_NOT_FOUND,
                    "Bobbin material '" + std::get<std::string>(named) + "' has no record in the MAS insulation materials: its "
                    "thermal conductivity can be neither read nor estimated from its polymer class. Add the material to MAS "
                    "or name one it has.");
            }
        }
    }
    if (!material) {
        material = find_insulation_material_by_name(Defaults().defaultBobbinMaterial);
    }
    return resolve_bobbin_material_thermal_conductivity(material.value()).value;
}

// Spec D2, C8: the former of a wound leg. The record describes it when its window for the leg starts at its column
// surface, measured from this leg's axis; else the winder's own frame for a leg that is not the main one: the leg plus
// the record's column wall.
RingFormer ringFormer(const Coil& coil, const RingLeg& leg, size_t mergedWindow, const std::string& who) {
    RingFormer former;
    auto [record, localWindow] = formerRecord(coil, mergedWindow, former.source);
    const auto processed = record.get_processed_description().value();
    const auto window = processed.get_winding_windows()[localWindow];
    const double columnWidth = processed.get_column_width().value_or(processed.get_column_depth());
    const double t = processed.get_column_thickness();
    if (window.get_coordinates() && window.get_width() &&
        std::abs(std::abs(window.get_coordinates().value()[0] - leg.axisX) - window.get_width().value() / 2.0 - columnWidth) <= 1e-6) {
        former.shape = processed.get_column_shape();
        former.halfWidth = columnWidth;
        former.halfDepth = processed.get_column_depth();
    }
    else {
        OM_DEBUG_M("Temperature", "Two-leg core: the bobbin record does not describe the former of leg " + std::to_string(leg.columnIndex) +
                   "; it is taken as the leg plus the record's column wall");
        former.source = RingFormer::Source::LEG_PLUS_WALL;
        former.shape = leg.shape;
        former.halfWidth = leg.width / 2.0 + t;
        former.halfDepth = leg.depth / 2.0 + t;
    }
    former.wallThickness = t;
    former.flangeThickness = processed.get_wall_thickness();
    if (former.shape == ColumnShape::OBLONG) {
        throw NotImplementedException(who + "an oblong former on a two-leg core");   // R11
    }
    // R7: the bore must clear the leg; a round bore around a rectangular leg must clear its corners.
    const double boreX = former.halfWidth - former.wallThickness, boreZ = former.halfDepth - former.wallThickness;
    const bool isTight = former.shape == ColumnShape::ROUND && leg.shape != ColumnShape::ROUND
                             ? boreX < std::hypot(leg.width / 2.0, leg.depth / 2.0) - 1e-7
                             : boreX < leg.width / 2.0 - 1e-7 || boreZ < leg.depth / 2.0 - 1e-7;
    if (isTight) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            who + "the former of leg " + std::to_string(leg.columnIndex) + " has a bore smaller than its leg");
    }
    const double clearanceX = boreX - leg.width / 2.0, clearanceZ = boreZ - leg.depth / 2.0;
    if (clearanceX > 1e-4 || clearanceZ > 1e-4) {
        OM_DEBUG_M("Temperature", "Two-leg core: the former of leg " + std::to_string(leg.columnIndex) + " clears its leg by " +
                   millimetres(clearanceX) + " on the x faces and " + millimetres(clearanceZ) +
                   " on the z faces; the clearance is charged nothing (the varnish fills it)");
    }
    return former;
}

}  // namespace

double alignedRectanglesViewFactor(double width, double height, double gap) {
    // Two aligned parallel rectangles, width x height, `gap` apart (Incropera, Table 13.2).
    const double x = width / gap, y = height / gap;
    const double x2 = 1.0 + x * x, y2 = 1.0 + y * y;
    return 2.0 / (std::numbers::pi * x * y) *
           (std::log(std::sqrt(x2 * y2 / (x2 + y2 - 1.0))) + x * std::sqrt(y2) * std::atan(x / std::sqrt(y2)) +
            y * std::sqrt(x2) * std::atan(y / std::sqrt(x2)) - x * std::atan(x) - y * std::atan(y));
}

// ---------------------------------------------------------------------------------------------------------------
// The ring description (spec D1.2, D2)
// ---------------------------------------------------------------------------------------------------------------

void Temperature::resolveRing() {
    auto core = _magnetic.get_core();
    auto processed = core.get_processed_description();
    if (!processed) {
        throw CoreNotProcessedException("the thermal network of a two-leg core");
    }
    const auto columns = processed->get_columns();
    const std::string family(magic_enum::enum_name(core.get_shape_family()));
    // A ring family that fails these checks is broken data, not a case to fall back from.
    if (columns.size() != 2) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Temperature: a " + family + " core must have two legs; this one has " + std::to_string(columns.size()) + " columns");
    }
    for (const auto& column : columns) {
        if (column.get_coordinates().size() < 3 || std::abs(column.get_coordinates()[2]) > 1e-12) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Temperature: a leg of this " + family + " core does not stand at z = 0");
        }
    }
    const size_t lower = columns[0].get_coordinates()[0] <= columns[1].get_coordinates()[0] ? 0 : 1;
    const std::array<size_t, 2> order = {lower, 1 - lower};
    const auto& c0 = columns[order[0]];
    const auto& c1 = columns[order[1]];
    if (std::abs(c1.get_coordinates()[0] - c0.get_coordinates()[0]) < (c0.get_width() + c1.get_width()) / 2.0) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Temperature: the two legs of this " + family + " core overlap in x");
    }
    const auto windows = processed->get_winding_windows();
    if (windows.empty() || !windows[0].get_width() || !windows[0].get_height()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Temperature: the winding window of this " + family + " core has no width or height");
    }

    RingTopology ring;
    for (size_t rank = 0; rank < 2; ++rank) {
        const auto& column = columns[order[rank]];
        RingLeg& leg = ring.legs[rank];
        leg.columnIndex = order[rank];
        leg.axisX = column.get_coordinates()[0];
        leg.width = column.get_width();
        leg.depth = column.get_depth();
        leg.height = column.get_height();
        leg.area = column.get_area();
        leg.shape = column.get_shape();
        leg.sign = rank == 0 ? 1.0 : -1.0;
    }
    // The window's far face is taken from the window width, as the three-column code does; a UR's legs differ, so
    // its second leg's own face can stand elsewhere (1.6 mm on UR 64/40/20).
    ring.nearFaceX = ring.legs[0].axisX + ring.legs[0].width / 2.0;
    ring.farFaceX = ring.nearFaceX + windows[0].get_width().value();
    const double secondLegFace = ring.legs[1].axisX - ring.legs[1].width / 2.0;
    if (std::abs(secondLegFace - ring.farFaceX) > 1e-6) {
        OM_DEBUG_M("Temperature", "Two-leg core: the window's far face is taken at " + millimetres(ring.farFaceX) +
                   " from the window width; the second leg's face stands at " + millimetres(secondLegFace));
    }
    ring.planMinX = ring.legs[0].axisX - ring.legs[0].width / 2.0;
    ring.planMaxX = ring.legs[1].axisX + ring.legs[1].width / 2.0;
    ring.windowHeight = windows[0].get_height().value();
    ring.coreWidth = processed->get_width();
    ring.coreDepth = processed->get_depth();
    ring.xMid = (ring.planMinX + ring.planMaxX) / 2.0;

    // Yokes: the plate of a piece-and-plate core is the top yoke, B2 thick; otherwise the two halves share the height.
    const double yokes = processed->get_height() - ring.legs[0].height;
    ring.topYoke = yokes / 2.0;
    ring.bottomYoke = yokes / 2.0;
    if (core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE) {
        auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
        if (dimensions.contains("B2")) {
            ring.topYoke = dimensions["B2"];
            ring.bottomYoke = yokes - dimensions["B2"];
        }
    }
    if (!(ring.topYoke > 0) || !(ring.bottomYoke > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Temperature: the yokes of this " + family + " core have no thickness (top " + millimetres(ring.topYoke) +
            ", bottom " + millimetres(ring.bottomYoke) + ")");
    }
    ring.topYokeY = (ring.windowHeight + ring.topYoke) / 2.0;
    ring.bottomYokeY = -(ring.windowHeight + ring.bottomYoke) / 2.0;
    ring.coilRead = !_config.coreOnly;
    if (!ring.coilRead) {
        _ringTopology = std::make_shared<const RingTopology>(ring);
        return;
    }

    // The coil: which leg each section is wound on, and the former of each wound leg.
    const std::string who = "Temperature (magnetic '" + _magnetic.get_reference() + "'): ";
    const auto reading = readRingCoil(_magnetic, ring, who);
    const auto& coil = _magnetic.get_coil();
    std::set<std::string> formerMaterials;
    for (auto& leg : ring.legs) {
        auto wound = reading.windowOfLeg.find(leg.columnIndex);
        if (wound == reading.windowOfLeg.end()) continue;
        leg.bobbinWindow = wound->second;
        RingFormer former = ringFormer(coil, leg, wound->second, who);
        const auto window = std::get<Bobbin>(coil.get_bobbin()).get_processed_description()->get_winding_windows()[wound->second];
        former.bottomY = window.get_coordinates().value()[1] - window.get_height().value() / 2.0;
        former.topY = window.get_coordinates().value()[1] + window.get_height().value() / 2.0;
        leg.former = former;
        RingFormer::Source source;
        const auto record = formerRecord(coil, wound->second, source).first;
        formerMaterials.insert(formerMaterialName(record));
        ring.plasticConductivity = formerConductivity(record);   // R10 below: every wound former names this plastic
    }
    if (formerMaterials.size() > 1) {
        throw NotImplementedException(who + "two formers of different plastics on one two-leg core");   // R10
    }
    ring.sectionlessColumn = reading.sectionlessColumn;
    for (const auto& layer : coil.get_layers_description_insulation()) {
        const auto section = layer.get_section();
        const size_t column = section ? reading.columnOfSection.at(section.value()) : reading.sectionlessColumn.value();
        ring.insulationLayersOfColumn[column].push_back(layer);
    }

    // Alf's tagging (ABT #1735) then works unedited: neither leg is the main column, so every coil node is "lateral
    // wound", and the higher-x leg is the plus leg, whose coil lies at x < its axis.
    LateralPlacement placement;
    placement.mainColumnIndex = kNoMainColumn;
    placement.plusLegIndex = ring.legs[1].columnIndex;
    placement.minusLegIndex = ring.legs[0].columnIndex;
    placement.bobbinWindowOfWoundLeg = reading.windowOfLeg;
    placement.columnOfSection = reading.columnOfSection;
    _lateralPlacement = placement;
    _ringTopology = std::make_shared<const RingTopology>(ring);
}

// ---------------------------------------------------------------------------------------------------------------
// Core nodes and the loss split (spec D3, D4)
// ---------------------------------------------------------------------------------------------------------------

void Temperature::createRingCoreNodes() {
    const auto& ring = *_ringTopology;
    auto core = _magnetic.get_core();
    const auto effective = core.get_processed_description()->get_effective_parameters();
    const double k = getCoreThermalConductivity();

    // One ring carries one flux: a section of area A runs at Ae / A times the engine's flux density, and the core
    // loss density goes as about its 2.5th power, so each node's share is area x path x (Ae / area)^2.5.
    const double ae = effective.get_effective_area();
    double yokePath = (effective.get_effective_length() - ring.legs[0].height - ring.legs[1].height) / 2.0;
    if (!(yokePath > 0)) {
        OM_DEBUG_M("Temperature", "Two-leg core: the effective length is not longer than the two legs, so each yoke's "
                   "loss path is taken as the core width");
        yokePath = ring.coreWidth;
    }
    auto weight = [&](double area, double path) { return area * path * std::pow(ae / area, 2.5); };
    const std::array<double, 2> legWeights = {weight(ring.legs[0].area, ring.legs[0].height),
                                              weight(ring.legs[1].area, ring.legs[1].height)};
    const double topWeight = weight(ring.topYoke * ring.coreDepth, yokePath);
    const double bottomWeight = weight(ring.bottomYoke * ring.coreDepth, yokePath);
    const double total = legWeights[0] + legWeights[1] + topWeight + bottomWeight;

    auto addLeg = [&](size_t rank) {
        const RingLeg& leg = ring.legs[rank];
        ThermalNetworkNode node;
        node.part = ThermalNodePartType::CORE_LATERAL_COLUMN;
        node.name = "Core_Column_" + std::to_string(leg.columnIndex);
        node.temperature = _config.ambientTemperature;
        node.powerDissipation = _config.coreLosses * legWeights[rank] / total;
        node.physicalCoordinates = {leg.axisX, 0, 0};
        node.initializeConcentricCoreQuadrants(leg.width, leg.height, leg.depth, k);
        _nodes.push_back(node);
    };
    auto addYoke = [&](ThermalNodePartType part, const std::string& name, double thickness, double y, double share) {
        ThermalNetworkNode node;
        node.part = part;
        node.name = name;
        node.temperature = _config.ambientTemperature;
        node.powerDissipation = _config.coreLosses * share / total;
        node.physicalCoordinates = {ring.xMid, y, 0};
        node.initializeConcentricCoreQuadrants(ring.coreWidth, thickness, ring.coreDepth, k);
        _nodes.push_back(node);
    };
    // Column 0 first, then the yokes, then the other leg: today's order, so "first top yoke" look-ups still work.
    const size_t firstRank = ring.legs[0].columnIndex == 0 ? 0 : 1;
    addLeg(firstRank);
    addYoke(ThermalNodePartType::CORE_TOP_YOKE, "Core_Top_Yoke", ring.topYoke, ring.topYokeY, topWeight);
    addYoke(ThermalNodePartType::CORE_BOTTOM_YOKE, "Core_Bottom_Yoke", ring.bottomYoke, ring.bottomYokeY, bottomWeight);
    addLeg(1 - firstRank);
}

// ---------------------------------------------------------------------------------------------------------------
// Core links (spec D5.1)
// ---------------------------------------------------------------------------------------------------------------

void Temperature::createRingCoreConnections() {
    const auto& ring = *_ringTopology;
    auto core = _magnetic.get_core();
    const double k = getCoreThermalConductivity();
    const double kAir = gapAirThermalConductivity();
    const bool isPieceAndPlate = core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE;

    // A spacer conducts through its own plastic: the core's SPACER element nearest the leg, else the default.
    auto spacerConductivity = [&](const RingLeg& leg) {
        std::optional<MAS::CoreGeometricalDescriptionElement> nearest;
        if (auto elements = core.get_geometrical_description()) {
            for (const auto& element : *elements) {
                if (element.get_type() != CoreGeometricalDescriptionElementType::SPACER) continue;
                if (!element.get_coordinates().size()) continue;
                if (!nearest || std::abs(element.get_coordinates()[0] - leg.axisX) <
                                    std::abs(nearest->get_coordinates()[0] - leg.axisX)) {
                    nearest = element;
                }
            }
        }
        InsulationMaterial material;
        if (nearest && nearest->get_insulation_material()) {
            const auto named = nearest->get_insulation_material().value();
            material = std::holds_alternative<std::string>(named) ? find_insulation_material_by_name(std::get<std::string>(named))
                                                                  : InsulationMaterial(std::get<MAS::InsulationMaterial>(named));
        } else {
            OM_DEBUG_M("Temperature", "Two-leg core: the spacer on leg " + std::to_string(leg.columnIndex) +
                       " names no material; it is taken as " + Defaults().defaultSpacerMaterial);
            material = find_insulation_material_by_name(Defaults().defaultSpacerMaterial);
        }
        return resolve_bobbin_material_thermal_conductivity(material).value;
    };

    // The gaps in series with each leg-to-yoke link: [rank][0 = top, 1 = bottom]. A gap in the middle half of a leg
    // sits at that leg's only node, and carries about nothing when both yokes are loaded alike: it is left out.
    std::array<std::array<double, 2>, 2> gapTerm{};
    for (const auto& gap : core.get_functional_description().get_gapping()) {
        if (!gap.get_coordinates()) {
            OM_DEBUG_M("Temperature", "Two-leg core: a gap without coordinates is left out of the thermal network");
            continue;
        }
        const auto coordinates = gap.get_coordinates().value();
        const size_t column = core.find_closest_column_index_by_coordinates(coordinates);
        const size_t rank = ring.legs[0].columnIndex == column ? 0 : 1;
        const RingLeg& leg = ring.legs[rank];
        if (gap.get_type() == GapType::ADDITIVE && isPieceAndPlate) {
            // A spacer of a piece-and-plate core lies between the leg's tip and the plate (the top yoke), whatever y
            // the gapping states for it (MKF places it mid-leg).
            gapTerm[rank][0] += gap.get_length() / (spacerConductivity(leg) * leg.area);
            continue;
        }
        // A spacer of a two-piece set sits at the mating plane, in the middle half, like any mid-leg gap.
        const double offset = coordinates[1];
        if (gap.get_type() == GapType::ADDITIVE || std::abs(offset) <= leg.height / 4.0) {
            OM_DEBUG_M("Temperature", "Two-leg core: a gap of " + millimetres(gap.get_length()) + " in the middle half of leg " +
                       std::to_string(leg.columnIndex) + " is left out of the thermal network");
            continue;
        }
        gapTerm[rank][offset > 0 ? 0 : 1] += gap.get_length() / (kAir * leg.area);
    }

    auto legIndex = [&](const RingLeg& leg) { return legNodeIndex(leg.columnIndex); };
    size_t topIdx = _nodes.size(), bottomIdx = _nodes.size();
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE) topIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE) bottomIdx = i;
    }
    for (size_t rank = 0; rank < 2; ++rank) {
        const RingLeg& leg = ring.legs[rank];
        for (size_t side = 0; side < 2; ++side) {
            const double thickness = side == 0 ? ring.topYoke : ring.bottomYoke;
            ThermalResistanceElement r;
            r.nodeFromId = legIndex(leg);
            r.quadrantFrom = side == 0 ? ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT;
            r.nodeToId = side == 0 ? topIdx : bottomIdx;
            r.quadrantTo = side == 0 ? ThermalNodeFace::TANGENTIAL_RIGHT : ThermalNodeFace::TANGENTIAL_LEFT;
            r.type = HeatTransferType::CONDUCTION;
            // up the leg into the yoke, then along the yoke to its node, on the node centre lines
            r.resistance = ThermalResistance::calculateConductionResistance(leg.height / 2.0 + thickness / 2.0, k, leg.area) +
                           ThermalResistance::calculateConductionResistance(std::abs(leg.axisX - ring.xMid), k,
                                                                            thickness * ring.coreDepth) +
                           gapTerm[rank][side];
            _resistances.push_back(r);
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The core's room-facing surface (spec D5.8)
// ---------------------------------------------------------------------------------------------------------------

void Temperature::addRingCoreExterior(size_t ambientIdx, double h_conv) {
    const auto& ring = *_ringTopology;
    auto addExterior = [&](size_t nodeIdx, ThermalNodeFace face, double area) {
        if (!(area > 0)) return;
        ThermalResistanceElement r;
        r.nodeFromId = nodeIdx;
        r.quadrantFrom = face;
        r.nodeToId = ambientIdx;
        r.quadrantTo = ThermalNodeFace::NONE;
        r.type = _config.includeForcedConvection ? HeatTransferType::FORCED_CONVECTION : HeatTransferType::NATURAL_CONVECTION;
        r.area = area;
        r.resistance = ThermalResistance::calculateConvectionResistance(h_conv, area);
        _resistances.push_back(r);
    };
    size_t topIdx = _nodes.size(), bottomIdx = _nodes.size();
    for (size_t i = 0; i < _nodes.size(); ++i) {
        if (_nodes[i].part == ThermalNodePartType::CORE_TOP_YOKE) topIdx = i;
        if (_nodes[i].part == ThermalNodePartType::CORE_BOTTOM_YOKE) bottomIdx = i;
    }
    const double plate = ring.coreWidth * ring.coreDepth;
    const double rim = 2.0 * (ring.coreWidth + ring.coreDepth);
    addExterior(topIdx, ThermalNodeFace::TANGENTIAL_LEFT, plate);
    addExterior(topIdx, ThermalNodeFace::RADIAL_OUTER, rim * ring.topYoke);
    addExterior(bottomIdx, ThermalNodeFace::TANGENTIAL_RIGHT, plate);
    addExterior(bottomIdx, ThermalNodeFace::RADIAL_OUTER, rim * ring.bottomYoke);

    // The film of the former's wall in series with its convection, frozen at the solver's first guess: the solver
    // recomputes a convection resistor from its film and area alone, so a series term can only ride in the area.
    auto frozenFilm = [&](const RingFormer& former) {
        const double ambient = _config.ambientTemperature;
        const double t0 = ambient + ThermalDefaults::kConvection_InitialDeltaT;
        const double height = _magnetic.get_core().get_processed_description()->get_height();
        double h0 = ThermalResistance::calculateNaturalConvectionCoefficient(t0, ambient, height, SurfaceOrientation::VERTICAL);
        double velocity = -1;
        if (_config.masCooling && CoolingUtils::isForcedConvection(_config.masCooling.value()) &&
            _config.masCooling->get_velocity()) {
            velocity = 0;
            const auto components = _config.masCooling->get_velocity().value();
            for (double component : components) velocity += component * component;
            velocity = std::sqrt(velocity);
        } else if (_config.includeForcedConvection) {
            velocity = _config.airVelocity;
        }
        if (velocity >= 0) {
            h0 = CoolingUtils::calculateMixedConvectionCoefficient(
                h0, ThermalResistance::calculateForcedConvectionCoefficient(velocity, height, t0));
        }
        if (_config.includeRadiation) {
            h0 += ThermalResistance::calculateRadiationCoefficient(t0, ambient, _config.surfaceEmissivity);
        }
        if (!(former.wallThickness > 0)) return 1.0;
        return 1.0 / (1.0 + h0 * former.wallThickness / ring.plasticConductivity);
    };

    // A leg shows the room its outer face and both ends. Under its coil the coil covers it; a former's wall past the
    // coil puts the wall in series; past the former the ferrite is bare.
    for (const RingLeg& leg : ring.legs) {
        const double roomRim = leg.shape == ColumnShape::ROUND ? std::numbers::pi * leg.width / 2.0 : leg.depth + 2.0 * leg.width;
        const size_t idx = legNodeIndex(leg.columnIndex);
        if (!ring.coilRead || !leg.former) {
            addExterior(idx, ThermalNodeFace::RADIAL_OUTER, roomRim * ring.windowHeight);
            continue;
        }
        double coilLow = 0, coilHigh = 0;
        bool hasCoil = false;
        for (const auto& node : _nodes) {
            if (node.part != ThermalNodePartType::TURN && node.part != ThermalNodePartType::INSULATION_LAYER) continue;
            if (!node.woundColumnIndex || node.woundColumnIndex.value() != leg.columnIndex) continue;
            const double low = node.physicalCoordinates[1] - node.dimensions.height / 2.0;
            const double high = node.physicalCoordinates[1] + node.dimensions.height / 2.0;
            coilLow = hasCoil ? std::min(coilLow, low) : low;
            coilHigh = hasCoil ? std::max(coilHigh, high) : high;
            hasCoil = true;
        }
        const RingFormer& former = leg.former.value();
        const double formerSpan = std::min(former.topY - former.bottomY + 2.0 * former.flangeThickness, ring.windowHeight);
        const double coilSpan = hasCoil ? std::min(coilHigh - coilLow, formerSpan) : 0.0;
        addExterior(idx, ThermalNodeFace::RADIAL_OUTER, (formerSpan - coilSpan) * roomRim * frozenFilm(former));
        addExterior(idx, ThermalNodeFace::RADIAL_OUTER, (ring.windowHeight - formerSpan) * roomRim);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The window share of a face (spec D5.4)
// ---------------------------------------------------------------------------------------------------------------

double Temperature::ringWindowShare(const ThermalNetworkNode& node, ThermalNodeFace face) const {
    const auto& ring = *_ringTopology;
    if (!node.woundColumnIndex) {
        throw std::logic_error("Temperature::ringWindowShare: " + node.name + " carries no leg");
    }
    const RingLeg* leg = nullptr;
    for (const auto& candidate : ring.legs) {
        if (candidate.columnIndex == node.woundColumnIndex.value()) leg = &candidate;
    }
    if (!leg || !leg->former) {
        throw std::logic_error("Temperature::ringWindowShare: " + node.name + " names a leg with no former");
    }
    const RingFormer& former = leg->former.value();
    const ColumnShape shape = former.shape == ColumnShape::ROUND ? ColumnShape::ROUND : ColumnShape::RECTANGULAR;
    auto wrap = [&](double radius) {
        const double length = ThermalNetworkNode::computeTurnLengthAtRadius(radius, shape, former.halfWidth, former.halfDepth);
        if (!(length > 0)) {
            throw std::runtime_error("Temperature::ringWindowShare: the wrap of " + node.name + " has no length");
        }
        return length;
    };
    const double radius = std::abs(node.physicalCoordinates[0] - leg->axisX);
    if (face == ThermalNodeFace::TANGENTIAL_LEFT || face == ThermalNodeFace::TANGENTIAL_RIGHT) {
        // An end face looks up at the yoke: the part of its wrap under the yokes' footprint faces the window.
        const double inside = wrapLengthInside(radius, shape, former.halfWidth, former.halfDepth,
                                               ring.planMinX - leg->axisX, ring.planMaxX - leg->axisX,
                                               -ring.coreDepth / 2.0, ring.coreDepth / 2.0);
        return inside / wrap(radius);
    }
    if (shape == ColumnShape::ROUND) {
        return 0.25;
    }
    // A radial face looks sideways: only the window-side straight run inside the core's depth faces the window. The
    // face away from the leg's axis sits at r + width / 2; on the higher-x leg that face is RADIAL_INNER.
    double faceRadius = radius;
    if (face == ThermalNodeFace::RADIAL_INNER || face == ThermalNodeFace::RADIAL_OUTER) {
        const bool isAway = (face == ThermalNodeFace::RADIAL_OUTER) == (leg->sign > 0);
        faceRadius = radius + (isAway ? 1.0 : -1.0) * node.dimensions.width / 2.0;
    }
    return std::min(2.0 * former.halfDepth, ring.coreDepth) / wrap(faceRadius);
}

}  // namespace OpenMagnetics
