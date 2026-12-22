// Two-leg cores (U, UI, UR, UT, C) in the thermal network: the fixtures, the solve and dump helpers,
// and the dumps the ring work is gated on.
//
// The fixtures are generic catalogue shapes. A coil on the second leg is never wound by the engine:
// its winder frames a leg that is not the main one as leg plus wall, not as the tube the coil sits on.
// It is stated instead as the exact mirror of the coil on the first leg (mirrorToLeg1), about the
// midline between the two legs' axes.
//
// Dumps: with MKF_THERMAL_DUMP_DIR set, the hidden cases write one text file per network, one line per
// node and per resistor, every value at 17 significant digits. A later build is compared against
// them, so a three-leg core whose network moves by a last bit is caught.

#include "physical_models/Temperature.h"
#include "physical_models/TemperatureRing.h"
#include "constructive_models/Bobbin.h"
#include "constructive_models/Magnetic.h"
#include "advisers/MagneticFilter.h"
#include "advisers/CoreAdviser.h"
#include "physical_models/CoreLosses.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingOhmicLosses.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "processors/Inputs.h"
#include "processors/MagneticSimulator.h"
#include "support/Painter.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "support/Exceptions.h"
#include "Defaults.h"
#include "TestingUtils.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <magic_enum.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>
#include <regex>
#include <optional>
#include <set>
#include <sstream>
#include <source_location>
#include <string>
#include <tuple>
#include <vector>
#if defined(__GNUG__)
#include <cxxabi.h>
#endif

using namespace MAS;
using namespace OpenMagnetics;
using json = nlohmann::json;

namespace {

// ---------------------------------------------------------------------------------------------
// Building blocks
// ---------------------------------------------------------------------------------------------

json windingJson(const std::string& name, int64_t numberTurns, const std::string& wire, const std::string& isolationSide) {
    return json{{"name", name}, {"numberTurns", numberTurns}, {"numberParallels", 1},
                {"isolationSide", isolationSide}, {"wire", wire}};
}

json toJson(const OpenMagnetics::Bobbin& bobbin) {
    json result;
    to_json(result, bobbin);
    return result;
}

json toJson(const OpenMagnetics::Coil& coil) {
    json result;
    to_json(result, coil);
    return result;
}

double sumOfLegAxes(const OpenMagnetics::Core& core) {
    auto columns = core.get_processed_description()->get_columns();
    if (columns.size() != 2) {
        throw std::runtime_error("a two-leg fixture needs a core with two columns, this one has " + std::to_string(columns.size()));
    }
    return columns[0].get_coordinates()[0] + columns[1].get_coordinates()[0];
}

// The engine's winding of `windings` in bobbin window 0, which wraps the main leg.
OpenMagnetics::Coil windOnWindowZero(const OpenMagnetics::Core& core, const json& bobbin, const std::vector<json>& windings,
                                     WindingOrientation orientation = WindingOrientation::OVERLAPPING) {
    json coilJson;
    coilJson["bobbin"] = bobbin;
    coilJson["functionalDescription"] = windings;
    OpenMagnetics::Coil coil(coilJson, false);
    coil.set_winding_orientation(orientation);
    coil.set_core_columns(core.get_processed_description()->get_columns());
    if (!coil.wind()) {
        throw std::runtime_error("the engine could not wind the first leg's coil");
    }
    if (!coil.get_turns_description() || !coil.get_sections_description() || !coil.get_layers_description()) {
        throw std::runtime_error("the first leg's coil was wound without its sections, layers or turns");
    }
    return coil;
}

OpenMagnetics::Magnetic assemble(const OpenMagnetics::Core& core, const json& coilJson) {
    OpenMagnetics::Coil coil(coilJson, false);
    coil.set_core_columns(core.get_processed_description()->get_columns());
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    return magnetic;
}

// Each winding name in `text`, as a whole word, followed by `suffix`: "Primary section 0" becomes
// "Primary B section 0", and "Insulation between Primary and Secondary section 1" renames both.
std::string renameWindings(const std::string& text, std::vector<std::string> names, const std::string& suffix) {
    if (suffix.empty()) {
        return text;
    }
    std::sort(names.begin(), names.end(), [](const std::string& a, const std::string& b) { return a.size() > b.size(); });
    std::string renamed;
    size_t position = 0;
    while (position < text.size()) {
        bool matched = false;
        if (position == 0 || text[position - 1] == ' ') {
            for (const auto& name : names) {
                size_t end = position + name.size();
                if (!name.empty() && text.compare(position, name.size(), name) == 0 && (end == text.size() || text[end] == ' ')) {
                    renamed += name + suffix;
                    position = end;
                    matched = true;
                    break;
                }
            }
        }
        if (!matched) {
            renamed += text[position++];
        }
    }
    return renamed;
}

void mirrorPoint(json& point, double axisSum) {
    point[0] = axisSum - point[0].get<double>();
}

// The mirror of a coil's windings, sections, layers and turns about the midline between the two legs
// (x -> x0 + x1 - x; a second crossing, the turn's image on the far side of its own leg, follows the
// same rule), placed in bobbin window `window`. Lengths, dimensions and insulation are copied, so both
// legs have the same copper to the last digit. Windings take `windingSuffix` and groups `groupSuffix`
// after their names (empty: names kept). A mirrored turn winds the other way round.
json mirrorCoilParts(const json& coil, double axisSum, int64_t window, const std::string& windingSuffix, const std::string& groupSuffix) {
    std::vector<std::string> names;
    for (const auto& winding : coil.at("functionalDescription")) {
        names.push_back(winding.at("name").get<std::string>());
    }
    auto rename = [&](const std::string& text) { return renameWindings(text, names, windingSuffix); };
    auto renamePartials = [&](json& partials) {
        for (auto& partial : partials) {
            partial["winding"] = rename(partial.at("winding").get<std::string>());
        }
    };
    json parts;
    parts["functionalDescription"] = json::array();
    for (auto winding : coil.at("functionalDescription")) {
        winding["name"] = rename(winding.at("name").get<std::string>());
        winding["windingWindow"] = window;
        parts["functionalDescription"].push_back(winding);
    }
    parts["groupsDescription"] = json::array();
    if (coil.contains("groupsDescription") && coil.at("groupsDescription").is_array()) {
        for (auto group : coil.at("groupsDescription")) {
            group["name"] = group.at("name").get<std::string>() + groupSuffix;
            group["windingWindow"] = window;
            mirrorPoint(group["coordinates"], axisSum);
            renamePartials(group["partialWindings"]);
            parts["groupsDescription"].push_back(group);
        }
    }
    parts["sectionsDescription"] = json::array();
    for (auto section : coil.at("sectionsDescription")) {
        section["name"] = rename(section.at("name").get<std::string>());
        section["windingWindow"] = window;
        if (section.contains("group") && section.at("group").is_string()) {
            section["group"] = section.at("group").get<std::string>() + groupSuffix;
        }
        mirrorPoint(section["coordinates"], axisSum);
        renamePartials(section["partialWindings"]);
        parts["sectionsDescription"].push_back(section);
    }
    parts["layersDescription"] = json::array();
    for (auto layer : coil.at("layersDescription")) {
        layer["name"] = rename(layer.at("name").get<std::string>());
        if (layer.contains("section") && layer.at("section").is_string()) {
            layer["section"] = rename(layer.at("section").get<std::string>());
        }
        mirrorPoint(layer["coordinates"], axisSum);
        if (layer.contains("additionalCoordinates") && layer.at("additionalCoordinates").is_array()) {
            for (auto& point : layer["additionalCoordinates"]) mirrorPoint(point, axisSum);
        }
        renamePartials(layer["partialWindings"]);
        parts["layersDescription"].push_back(layer);
    }
    parts["turnsDescription"] = json::array();
    for (auto turn : coil.at("turnsDescription")) {
        turn["name"] = rename(turn.at("name").get<std::string>());
        turn["winding"] = rename(turn.at("winding").get<std::string>());
        for (const char* key : {"section", "layer"}) {
            if (turn.contains(key) && turn.at(key).is_string()) {
                turn[key] = rename(turn.at(key).get<std::string>());
            }
        }
        mirrorPoint(turn["coordinates"], axisSum);
        if (turn.contains("additionalCoordinates") && turn.at("additionalCoordinates").is_array()) {
            for (auto& point : turn["additionalCoordinates"]) mirrorPoint(point, axisSum);
        }
        if (turn.contains("orientation") && turn.at("orientation").is_string()) {
            turn["orientation"] = turn.at("orientation") == "clockwise" ? "counterClockwise" : "clockwise";
        }
        parts["turnsDescription"].push_back(turn);
    }
    return parts;
}

// `coil` with its own windings and layout replaced by `parts`.
json replaceParts(json coil, const json& parts) {
    for (const char* key : {"functionalDescription", "groupsDescription", "sectionsDescription", "layersDescription", "turnsDescription"}) {
        coil[key] = parts.at(key);
    }
    if (coil["groupsDescription"].empty()) {
        coil["groupsDescription"] = nullptr;
    }
    return coil;
}

// `coil` with `parts` added after its own windings and layout.
json appendParts(json coil, const json& parts) {
    for (const char* key : {"functionalDescription", "groupsDescription", "sectionsDescription", "layersDescription", "turnsDescription"}) {
        if (!coil.contains(key) || !coil.at(key).is_array()) {
            coil[key] = json::array();
        }
        for (const auto& item : parts.at(key)) {
            coil[key].push_back(item);
        }
    }
    if (coil["groupsDescription"].empty()) {
        coil["groupsDescription"] = nullptr;
    }
    return coil;
}

// The coil with every section named by `drop`, and that section's layers and turns, taken out; a
// winding left with no turn goes too.
json dropSections(json coil, const std::set<std::string>& drop) {
    auto keep = [&](const json& item, const char* key) {
        return !(item.contains(key) && item.at(key).is_string() && drop.count(item.at(key).get<std::string>()));
    };
    json sections = json::array(), layers = json::array(), turns = json::array();
    for (const auto& section : coil.at("sectionsDescription")) {
        if (!drop.count(section.at("name").get<std::string>())) sections.push_back(section);
    }
    for (const auto& layer : coil.at("layersDescription")) {
        if (keep(layer, "section")) layers.push_back(layer);
    }
    std::set<std::string> woundWindings;
    for (const auto& turn : coil.at("turnsDescription")) {
        if (keep(turn, "section")) {
            turns.push_back(turn);
            woundWindings.insert(turn.at("winding").get<std::string>());
        }
    }
    json windings = json::array();
    for (const auto& winding : coil.at("functionalDescription")) {
        if (woundWindings.count(winding.at("name").get<std::string>())) windings.push_back(winding);
    }
    if (coil.contains("groupsDescription") && coil.at("groupsDescription").is_array()) {
        for (auto& group : coil["groupsDescription"]) {
            json partials = json::array();
            for (const auto& partial : group.at("partialWindings")) {
                if (woundWindings.count(partial.at("winding").get<std::string>())) partials.push_back(partial);
            }
            group["partialWindings"] = partials;
        }
    }
    coil["sectionsDescription"] = sections;
    coil["layersDescription"] = layers;
    coil["turnsDescription"] = turns;
    coil["functionalDescription"] = windings;
    return coil;
}

// The sections of a one-leg coil from its leg outwards (distance of the section's centre from the axis).
std::vector<json> sectionsFromAxis(const json& coil, double axisX) {
    std::vector<json> sections(coil.at("sectionsDescription").begin(), coil.at("sectionsDescription").end());
    std::stable_sort(sections.begin(), sections.end(), [&](const json& a, const json& b) {
        return std::abs(a.at("coordinates")[0].get<double>() - axisX) < std::abs(b.at("coordinates")[0].get<double>() - axisX);
    });
    return sections;
}

// The coil's outermost sections taken off until the outermost is of `type` ("conduction" or "insulation").
json trimToOutermost(const json& coil, double axisX, const std::string& type) {
    auto sections = sectionsFromAxis(coil, axisX);
    std::set<std::string> drop;
    while (!sections.empty() && sections.back().at("type") != type) {
        drop.insert(sections.back().at("name").get<std::string>());
        sections.pop_back();
    }
    if (sections.empty()) {
        throw std::runtime_error("the coil has no " + type + " section to end on");
    }
    return dropSections(coil, drop);
}

void clearSectionNames(json& coil) {
    for (const char* key : {"turnsDescription", "layersDescription"}) {
        for (auto& item : coil[key]) item.erase("section");
    }
}

// A bobbin record that keeps only window `window` of `bobbin`.
json bobbinWithOneWindow(json bobbin, size_t window) {
    auto& windows = bobbin["processedDescription"]["windingWindows"];
    windows = json::array({windows.at(window)});
    return bobbin;
}

// The mirror of a one-window bobbin record about the midline between the legs, wrapping `column`.
json mirroredBobbin(json bobbin, double axisSum, int64_t column) {
    auto& window = bobbin["processedDescription"]["windingWindows"][0];
    mirrorPoint(window["coordinates"], axisSum);
    window["column"] = column;
    return bobbin;
}

// A one-window bobbin record refitted to leg `column` of a two-leg core: a tube `tube` thick around the leg, of the
// leg's shape, its bore `clearance` larger than the leg on each side (none by default), and the window `width` wide,
// starting at the tube on the side facing the other leg.
json recordFittingLeg(json record, const OpenMagnetics::Core& core, size_t column, double tube, double width, double clearance = 0.0) {
    const auto columns = core.get_processed_description()->get_columns();
    const auto& leg = columns.at(column);
    const double sign = columns.at(1 - column).get_coordinates()[0] > leg.get_coordinates()[0] ? 1.0 : -1.0;
    auto& processed = record["processedDescription"];
    processed["columnWidth"] = leg.get_width() / 2 + clearance + tube;
    processed["columnDepth"] = leg.get_depth() / 2 + clearance + tube;
    processed["columnThickness"] = tube;
    processed["columnShape"] = leg.get_shape();
    auto& window = processed["windingWindows"][0];
    window["width"] = width;
    window["area"] = width * window.at("height").get<double>();
    window["coordinates"][0] = leg.get_coordinates()[0] + sign * (leg.get_width() / 2 + clearance + tube + width / 2);
    window["column"] = column;
    return record;
}

// ---------------------------------------------------------------------------------------------
// The two-leg fixtures (spec D8.1)
// ---------------------------------------------------------------------------------------------

const std::string kUiShape = "UI 93/76/16";
const std::string kUiMaterial = "3C97";

OpenMagnetics::Core uiCore(const json& gapping = json::array()) {
    return OpenMagneticsTesting::get_quick_core(kUiShape, gapping, 1, kUiMaterial);
}

// One gap per leg of a two-leg core, in column order: `first` on the first leg, `second` on the other.
// (get_ground_gap and get_spacer_gap state three, for a three-leg core.) Given without coordinates, the
// core places each at its leg's end against the plate.
json gapPerLeg(const json& first, const json& second) {
    return json::array({first, second});
}

json gapJson(const std::string& type, double length) {
    return json{{"type", type}, {"length", length}};
}

json uiQuickBobbin(const OpenMagnetics::Core& core) {
    return toJson(OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001));
}

std::vector<json> uiRoundWinding(int64_t numberTurns = 100, const std::string& wire = "Round 0.475 - Grade 1") {
    return {windingJson("Primary", numberTurns, wire, "primary")};
}

// The fork's midline-cut recipe (Test_Painter_UI_Core_Bobbin_Window_Cut_At_The_Midline_Mirrors_About_It):
// one record, a 1 mm tube with 2.5 mm of bore clearance on the window side, window 0 the first leg's
// half of the shared window cut at the midline, window 1 its mirror.
json uiCutBobbin(const OpenMagnetics::Core& core) {
    auto columns = core.get_processed_description()->get_columns();
    double nearFace = columns[0].get_coordinates()[0] + columns[0].get_width() / 2;
    double farFace = columns[1].get_coordinates()[0] - columns[1].get_width() / 2;
    double midline = (nearFace + farFace) / 2;
    const double boreGap = 0.0025;
    const double tubeThickness = 0.001;
    double windowStart = nearFace + boreGap + tubeThickness;
    double windowWidth = midline - windowStart;
    double windowHeight = core.get_processed_description()->get_winding_windows()[0].get_height().value();
    json bobbin = uiQuickBobbin(core);
    auto& processed = bobbin["processedDescription"];
    processed["columnWidth"] = windowStart;
    processed["columnThickness"] = tubeThickness;
    for (size_t windowIndex = 0; windowIndex < 2; ++windowIndex) {
        auto& window = processed["windingWindows"][windowIndex];
        window["width"] = windowWidth;
        window["height"] = windowHeight;
        window["area"] = windowWidth * windowHeight;
        window["coordinates"][0] = windowIndex == 0 ? windowStart + windowWidth / 2 : 2 * midline - windowStart - windowWidth / 2;
    }
    return bobbin;
}

int64_t secondLegColumn(const json& scalarBobbin) {
    return scalarBobbin.at("processedDescription").at("windingWindows").at(1).at("column").get<int64_t>();
}

// A one-coil ring wound by the engine from a quick coil, as `Temperature: U Core` builds one.
OpenMagnetics::Magnetic quickRing(const std::string& shape, int64_t numberTurns, const std::string& material) {
    auto coil = OpenMagneticsTesting::get_quick_coil({numberTurns}, {1}, shape, 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::CONTIGUOUS, CoilAlignment::CENTERED, CoilAlignment::CENTERED);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core(shape, json::array(), 1, material));
    magnetic.set_coil(coil);
    return magnetic;
}

// A spacer the user states on a piece-and-plate core, which MKF does not add itself: one sheet of
// Kapton between each leg's tip and the plate.
OpenMagnetics::Core withSpacerElements(OpenMagnetics::Core core, double thickness) {
    auto elements = core.get_geometrical_description().value();
    const auto columns = core.get_processed_description()->get_columns();
    for (const auto& column : columns) {
        CoreGeometricalDescriptionElement spacer;
        spacer.set_type(CoreGeometricalDescriptionElementType::SPACER);
        spacer.set_insulation_material(std::string("Kapton HN"));
        spacer.set_dimensions(std::vector<double>{column.get_width(), thickness, column.get_depth()});
        spacer.set_coordinates(std::vector<double>{column.get_coordinates()[0],
                                                   column.get_coordinates()[1] + column.get_height() / 2 + thickness / 2,
                                                   column.get_coordinates()[2]});
        elements.push_back(spacer);
    }
    core.set_geometrical_description(elements);
    return core;
}

bool isUiFixture(const std::string& id) {
    return (id.rfind("F-UI-", 0) == 0 && id != "F-UI-SENTINEL") || id == "F-BIG";
}

// The mirror of every winding of `magnetic` onto the second leg, which leaves the first bare. Names are
// kept, so the turns of the two magnetics pair by name. The magnetic's bobbin must have a window 1
// wrapping the second leg.
OpenMagnetics::Magnetic mirrorToLeg1(const OpenMagnetics::Magnetic& magnetic) {
    const auto& core = magnetic.get_core();
    json coil = toJson(magnetic.get_coil());
    return assemble(core, replaceParts(coil, mirrorCoilParts(coil, sumOfLegAxes(core), 1, "", "")));
}

// `magnetic` with its mirror added on the second leg; the mirror's windings and groups are named with a
// " B" after the first leg's names.
OpenMagnetics::Magnetic withMirrorOnLeg1(const OpenMagnetics::Magnetic& magnetic) {
    const auto& core = magnetic.get_core();
    json coil = toJson(magnetic.get_coil());
    return assemble(core, appendParts(coil, mirrorCoilParts(coil, sumOfLegAxes(core), 1, " B", " B")));
}

// Every two-leg fixture of spec D8.1, by id. The UI fixtures turn the per-column winding windows on
// (the core then has a window per leg) and leave them on, as the multi-column tests do, so the solve
// sees the same settings the core was built with; every other fixture turns them off. Callers reset
// Settings.
OpenMagnetics::Magnetic ringFixture(const std::string& id) {
    auto& settings = Settings::GetInstance();
    settings.set_core_per_column_winding_windows(isUiFixture(id) || id == "F-UR-AB" || id == "F-UR-AB-TAPE" || id == "F-UR-AB-LIST" ||
                                                 id == "F-UR-B-LIST" || id == "F-UR-B-ONE" || id == "F-UR-AB-LIST-BORE");

    if (id == "F-U1") {
        return quickRing("U 93/76/30", 15, "N87");
    }
    if (id == "F-U1-NOSEC") {
        auto magnetic = quickRing("U 93/76/30", 15, "N87");
        json coil = toJson(magnetic.get_coil());
        clearSectionNames(coil);
        return assemble(magnetic.get_core(), coil);
    }
    if (id == "F-UR") return quickRing("UR 64/40/20", 15, "3C97");
    if (id == "F-UR-AB") {
        // Both legs of a UR wound, with a window per leg. Its legs differ in width, so the window's midline stands
        // between the narrow leg and the midpoint of the two axes. The wide leg has five layers, the outermost
        // between that midpoint and the midline: nearer the narrow leg's axis, and wound on the wide leg. The narrow
        // leg has a short coil, the mirror of one wound on the wide leg, which leaves most of that layer's height
        // facing it across the window.
        auto core = OpenMagneticsTesting::get_quick_core("UR 64/40/20", json::array(), 1, "3C97");
        json bobbin = toJson(OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001));
        json wide = toJson(windOnWindowZero(core, bobbin, {windingJson("Primary", 120, "Round 2.00 - Grade 1", "primary")}));
        json narrow = toJson(windOnWindowZero(core, bobbin, {windingJson("Secondary", 10, "Round 0.475 - Grade 1", "secondary")}));
        return assemble(core, appendParts(wide, mirrorCoilParts(narrow, sumOfLegAxes(core), 1, "", " B")));
    }
    if (id == "F-UR-AB-TAPE") {
        // F-UR-AB with the wide leg's coil ending on a foil, which the engine lays between two tapes. The primary's
        // four layers end between the axes' midpoint and the window's midline, and the tapes and the foil stand there
        // too: nearer the narrow leg's axis, and wound on the wide leg.
        auto core = OpenMagneticsTesting::get_quick_core("UR 64/40/20", json::array(), 1, "3C97");
        json bobbin = toJson(OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001));
        json wide = toJson(windOnWindowZero(core, bobbin, {windingJson("Primary", 88, "Round 2.24 - Grade 1", "primary"),
                                                           windingJson("Secondary", 1, "Foil 0.2", "secondary")}));
        json narrow = toJson(windOnWindowZero(core, bobbin, {windingJson("Tertiary", 10, "Round 0.475 - Grade 1", "tertiary")}));
        return assemble(core, appendParts(wide, mirrorCoilParts(narrow, sumOfLegAxes(core), 1, "", " B")));
    }
    if (id == "F-UR-AB-LIST" || id == "F-UR-B-LIST" || id == "F-UR-B-ONE" || id == "F-UR-AB-LIST-BORE") {
        // F-UR-AB's coils on formers that each fit their own leg: a list of two one-window records with a 1 mm tube.
        // The wide leg's is the quick bobbin's window 0. The narrow leg's is no mirror of it: its column width is that
        // leg's half width plus the tube, from that leg's axis, and its window runs from its tube to the wide leg's.
        // AB-LIST winds both legs. B-LIST winds the narrow leg alone, so nothing cuts its flanges at the window's
        // midline. B-ONE is B-LIST's coil on the narrow leg's record alone: one window, naming that leg, and no list.
        // AB-LIST-BORE is AB-LIST with a 0.5 mm bore clearance on the narrow leg: that record's column width (11.5 mm)
        // is no longer the leg's half width plus the tube (11 mm), so only a read of that record's own column width
        // puts its tube where its window starts.
        auto core = OpenMagneticsTesting::get_quick_core("UR 64/40/20", json::array(), 1, "3C97");
        json bobbin = toJson(OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001));
        json wide = toJson(windOnWindowZero(core, bobbin, {windingJson("Primary", 120, "Round 2.00 - Grade 1", "primary")}));
        json narrow = toJson(windOnWindowZero(core, bobbin, {windingJson("Secondary", 10, "Round 0.475 - Grade 1", "secondary")}));
        const auto columns = core.get_processed_description()->get_columns();
        const double tube = 0.001;
        const double clearance = id == "F-UR-AB-LIST-BORE" ? 0.0005 : 0.0;
        const double wideTubeFace = columns[0].get_coordinates()[0] + bobbin.at("processedDescription").at("columnWidth").get<double>();
        const double narrowTubeFace = columns[1].get_coordinates()[0] - columns[1].get_width() / 2 - clearance - tube;
        json narrowRecord = recordFittingLeg(bobbinWithOneWindow(bobbin, 1), core, 1, tube, narrowTubeFace - wideTubeFace, clearance);
        json list = json::array({bobbinWithOneWindow(bobbin, 0), narrowRecord});
        const double axisSum = sumOfLegAxes(core);
        if (id == "F-UR-AB-LIST" || id == "F-UR-AB-LIST-BORE") {
            json coil = appendParts(wide, mirrorCoilParts(narrow, axisSum, 1, "", " B"));
            coil["bobbin"] = list;
            return assemble(core, coil);
        }
        json lone = replaceParts(narrow, mirrorCoilParts(narrow, axisSum, id == "F-UR-B-LIST" ? 1 : 0, "", ""));
        if (id == "F-UR-B-LIST") {
            lone["bobbin"] = list;
        } else {
            lone["bobbin"] = narrowRecord;
        }
        return assemble(core, lone);
    }
    if (id == "F-UT") return quickRing("UT 20", 10, "3C97");
    if (id == "F-C") return quickRing("C 8", 8, "3C97");
    if (id == "F-UI-SENTINEL") {
        // As the cross-referencer builds one: no bobbin, no wire, no layout.
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(uiCore());
        OpenMagnetics::Coil coil;
        coil.set_bobbin(DUMMY_SENTINEL_NAME);
        OpenMagnetics::Winding winding;
        winding.set_number_turns(20);
        winding.set_wire(DUMMY_SENTINEL_NAME);
        coil.set_functional_description({winding});
        magnetic.set_coil(coil);
        return magnetic;
    }

    // UI 93/76/16 with a window per leg. The first leg is column 0, at x = 0.
    const double residual = Constants().residualGap;
    auto core = (id == "F-UI-GAP") ? uiCore(gapPerLeg(gapJson("subtractive", 0.001), gapJson("residual", residual)))
              : (id == "F-UI-SPACER" || id == "F-UI-SPACER-ELEMENT") ? uiCore(gapPerLeg(gapJson("additive", 0.00025), gapJson("additive", 0.00025)))
              : uiCore();
    if (id == "F-UI-SPACER-ELEMENT") {
        core = withSpacerElements(core, 0.00025);
    }
    const double axisSum = sumOfLegAxes(core);
    const double firstAxis = core.get_processed_description()->get_columns()[0].get_coordinates()[0];
    json quick = uiQuickBobbin(core);
    const int64_t secondColumn = secondLegColumn(quick);

    if (id == "F-UI-A" || id == "F-UI-GAP" || id == "F-UI-SPACER" || id == "F-UI-SPACER-ELEMENT") {
        return assemble(core, toJson(windOnWindowZero(core, quick, uiRoundWinding())));
    }
    if (id == "F-UI-B") {
        return mirrorToLeg1(ringFixture("F-UI-A"));
    }
    if (id == "F-UI-AB") {
        return withMirrorOnLeg1(ringFixture("F-UI-A"));
    }
    if (id == "F-UI-PAST-MIDLINE" || id == "F-UI-PAST-MIDLINE-B-UNCROSSED") {
        // One coil on the first leg, in the quick bobbin's window, which spans the whole core window. Its secondary runs
        // past the window's midline, which on equal legs is the axes' midpoint: those turns and the tape over them stand
        // nearer the second leg's axis, and are wound on the first leg. PAST-MIDLINE leaves the second leg bare.
        // B-UNCROSSED puts F-UI-TAPE's first-leg coil, wound with the second crossings turned off, on the second leg:
        // a leg with tapes whose turns show no second crossing.
        json first = toJson(windOnWindowZero(core, quick, {windingJson("Primary", 40, "Round 4.00 - Grade 1", "primary"),
                                                           windingJson("Secondary", 8, "Round 4.00 - Grade 1", "secondary")}));
        if (id == "F-UI-PAST-MIDLINE") {
            return assemble(core, first);
        }
        settings.set_coil_include_additional_coordinates(false);
        json second = toJson(windOnWindowZero(core, quick, {windingJson("Primary", 40, "Round 0.475 - Grade 1", "primary"),
                                                            windingJson("Secondary", 5, "Foil 0.2", "secondary")}));
        settings.set_coil_include_additional_coordinates(true);
        return assemble(core, appendParts(first, mirrorCoilParts(second, axisSum, 1, " B", " B")));
    }
    if (id == "F-BIG") {
        return withMirrorOnLeg1(assemble(core, toJson(windOnWindowZero(core, quick, uiRoundWinding(550, "Round 0.25 - Grade 1")))));
    }
    if (id == "F-UI-TAPE-MARKER" || id == "F-UI-TAPE-UNDER") {
        // F-UI-TAPE with its first leg changed. MARKER: the tape between that leg's primary and its foil drawn with no
        // thickness, as the winder draws its marker between touching layers. UNDER: that tape laid on the leg's former,
        // and the primary moved out by its thickness to rest on it.
        const auto tape = ringFixture("F-UI-TAPE");
        json coil = toJson(tape.get_coil());
        const std::string tapeSection = "Insulation between Primary and Secondary section 1";
        auto isOfTapeSection = [&](const json& item) {
            return item.contains("section") && item.at("section").is_string() && item.at("section").get<std::string>() == tapeSection;
        };
        if (id == "F-UI-TAPE-MARKER") {
            size_t marked = 0;
            for (auto& layer : coil["layersDescription"]) {
                if (layer.at("type") == "insulation" && isOfTapeSection(layer)) {
                    layer["dimensions"][0] = 0.0;
                    ++marked;
                }
            }
            if (marked != 1) {
                throw std::runtime_error("F-UI-TAPE has " + std::to_string(marked) + " layers in " + tapeSection + ", not one");
            }
            return assemble(tape.get_core(), coil);
        }
        // The first leg is at x = 0 with its window on the +x side, so "out" is +x, and -x for a second crossing.
        const std::string innerSection = "Primary section 0";
        auto isOfInnerSection = [&](const json& item) {
            return item.contains("section") && item.at("section").is_string() && item.at("section").get<std::string>() == innerSection;
        };
        std::optional<double> formerFace, thickness;
        for (const auto& section : coil.at("sectionsDescription")) {
            if (section.at("name") == innerSection) {
                formerFace = section.at("coordinates")[0].get<double>() - section.at("dimensions")[0].get<double>() / 2;
            }
            if (section.at("name") == tapeSection) {
                thickness = section.at("dimensions")[0].get<double>();
            }
        }
        if (!formerFace || !thickness) {
            throw std::runtime_error("F-UI-TAPE lacks section " + innerSection + " or " + tapeSection);
        }
        auto moveOut = [&](json& point) { point[0] = point[0].get<double>() + (point[0].get<double>() > 0 ? 1 : -1) * thickness.value(); };
        auto moveItemOut = [&](json& item) {
            moveOut(item["coordinates"]);
            if (item.contains("additionalCoordinates") && item.at("additionalCoordinates").is_array()) {
                for (auto& point : item["additionalCoordinates"]) moveOut(point);
            }
        };
        for (auto& section : coil["sectionsDescription"]) {
            if (section.at("name") == innerSection) moveItemOut(section);
            if (section.at("name") == tapeSection) section["coordinates"][0] = formerFace.value() + thickness.value() / 2;
        }
        for (auto& layer : coil["layersDescription"]) {
            if (isOfInnerSection(layer)) moveItemOut(layer);
            if (isOfTapeSection(layer)) layer["coordinates"][0] = formerFace.value() + thickness.value() / 2;
        }
        for (auto& turn : coil["turnsDescription"]) {
            if (isOfInnerSection(turn)) moveItemOut(turn);
        }
        return assemble(tape.get_core(), coil);
    }
    if (id == "F-UI-TAPE" || id == "F-UI-TAPE-B") {
        // A round winding, then a foil; the engine lays its mechanical tape between them.
        std::vector<json> windings = {windingJson("Primary", 40, "Round 0.475 - Grade 1", "primary"),
                                      windingJson("Secondary", 5, "Foil 0.2", "secondary")};
        json first = toJson(windOnWindowZero(core, quick, windings));
        if (id == "F-UI-TAPE") {
            return assemble(core, appendParts(first, mirrorCoilParts(first, axisSum, 1, " B", " B")));
        }
        // Unequal fronts: the first leg ends on its foil with no tape over it; the second leg, the
        // mirror of the same coil, ends on a tape. (The engine lays a tape over the foil, so today it is
        // the first leg that is trimmed.)
        json firstLeg = trimToOutermost(first, firstAxis, "conduction");
        json secondLeg = trimToOutermost(first, firstAxis, "insulation");
        return assemble(core, appendParts(firstLeg, mirrorCoilParts(secondLeg, axisSum, 1, " B", " B")));
    }
    if (id == "F-UI-CONTIG") {
        // Both legs wound with their sections stacked along the leg: two sections and a tape on the
        // first, three sections and two tapes, at other heights, on the second. Each is wound in the
        // cut record's half of the window: in the quick bobbin's window, which spans the whole core
        // window, the two coils overlapped by 1.5 mm across it.
        json cutBobbin = uiCutBobbin(core);
        json first = toJson(windOnWindowZero(core, cutBobbin, {windingJson("Primary", 30, "Round 0.475 - Grade 1", "primary"),
                                                               windingJson("Secondary", 30, "Round 0.475 - Grade 1", "secondary")},
                                             WindingOrientation::CONTIGUOUS));
        json second = toJson(windOnWindowZero(core, cutBobbin, {windingJson("Tertiary", 20, "Round 0.475 - Grade 1", "primary"),
                                                            windingJson("Quaternary", 20, "Round 0.475 - Grade 1", "secondary"),
                                                            windingJson("Quinary", 20, "Round 0.475 - Grade 1", "tertiary")},
                                              WindingOrientation::CONTIGUOUS));
        return assemble(core, appendParts(first, mirrorCoilParts(second, axisSum, 1, "", " B")));
    }

    // The first leg's coil, as F-UI-A winds it, for the fixtures that change only the bobbin.
    json first = toJson(windOnWindowZero(core, quick, uiRoundWinding()));
    json both = appendParts(first, mirrorCoilParts(first, axisSum, 1, " B", " B"));
    // A list of two records, element 1 the mirror of element 0: each starts its window at its own
    // leg's tube.
    json firstRecord = bobbinWithOneWindow(quick, 0);
    json secondRecord = mirroredBobbin(firstRecord, axisSum, secondColumn);

    if (id == "F-UI-LIST" || id == "F-UI-TUBE" || id == "F-UI-LIST-FLANGE") {
        if (id == "F-UI-TUBE") {
            firstRecord["processedDescription"]["wallThickness"] = 0.0;
            secondRecord["processedDescription"]["wallThickness"] = 0.0;
        }
        if (id == "F-UI-LIST-FLANGE") {
            // The second leg's record has flanges half as thick as the first's.
            secondRecord["processedDescription"]["wallThickness"] = firstRecord.at("processedDescription").at("wallThickness").get<double>() / 2;
        }
        both["bobbin"] = json::array({firstRecord, secondRecord});
        return assemble(core, both);
    }
    if (id == "F-UI-UNEQUAL") {
        // The second record's window a third as tall, about the same centre; its coil the mirror of the
        // first coil's innermost layer, cut to that window: shorter and thinner. (Half as tall, as D8.1
        // states, leaves the first coil 0.2 mm past the second former's span with its flanges, less than
        // one turn: no strip of it would face the bare window face, the case T23 checks.)
        auto& window = secondRecord["processedDescription"]["windingWindows"][0];
        const double height = window.at("height").get<double>() / 3;
        const double centreY = window.at("coordinates")[1].get<double>();
        window["height"] = height;
        window["area"] = window.at("width").get<double>() * height;

        json layer;
        for (const auto& candidate : first.at("layersDescription")) {
            if (candidate.at("type") == "conduction") { layer = candidate; break; }
        }
        json cut = first;
        cut["layersDescription"] = json::array();
        cut["turnsDescription"] = json::array();
        for (const auto& turn : first.at("turnsDescription")) {
            double halfHeight = turn.at("dimensions")[1].get<double>() / 2;
            if (turn.at("layer") == layer.at("name") && std::abs(turn.at("coordinates")[1].get<double>() - centreY) + halfHeight <= height / 2) {
                cut["turnsDescription"].push_back(turn);
            }
        }
        layer["dimensions"][1] = height;
        layer["coordinates"][1] = centreY;
        cut["layersDescription"].push_back(layer);
        json section;
        for (const auto& candidate : first.at("sectionsDescription")) {
            if (candidate.at("name") == layer.at("section")) { section = candidate; break; }
        }
        section["dimensions"] = layer.at("dimensions");
        section["coordinates"] = layer.at("coordinates");
        cut["sectionsDescription"] = json::array({section});
        cut["functionalDescription"][0]["numberTurns"] = cut["turnsDescription"].size();
        json unequal = appendParts(first, mirrorCoilParts(cut, axisSum, 1, " B", " B"));
        unequal["bobbin"] = json::array({firstRecord, secondRecord});
        return assemble(core, unequal);
    }
    if (id == "F-UI-CUT" || id == "F-UI-CUT-LIST" || id == "F-UI-CUT-LIST-THICK") {
        json cutBobbin = uiCutBobbin(core);
        json cutFirst = toJson(windOnWindowZero(core, cutBobbin, uiRoundWinding()));
        json cutBoth = appendParts(cutFirst, mirrorCoilParts(cutFirst, axisSum, 1, " B", " B"));
        if (id != "F-UI-CUT") {
            cutBoth["bobbin"] = json::array({bobbinWithOneWindow(cutBobbin, 0), bobbinWithOneWindow(cutBobbin, 1)});
        }
        if (id == "F-UI-CUT-LIST-THICK") {
            // The second leg's record has a tube half as thick, with the same outer face: its bore stands 0.5 mm
            // further from the leg. (Thicker, it would no longer clear the leg's depth.)
            cutBoth["bobbin"][1]["processedDescription"]["columnThickness"] = 0.0005;
        }
        return assemble(core, cutBoth);
    }
    if (id == "F-UI-B-NOSEC") {
        // One coil on the second leg alone, on a one-window record whose window wraps that leg, with no
        // turn or layer naming its section.
        json lone = replaceParts(first, mirrorCoilParts(first, axisSum, 0, "", ""));
        lone["bobbin"] = secondRecord;
        clearSectionNames(lone);
        return assemble(core, lone);
    }
    throw std::invalid_argument("no ring fixture " + id);
}


// ---------------------------------------------------------------------------------------------
// The three-leg and EP fixtures whose networks must not move (spec D8.1 F-SHELL, D8.2 T8)
// ---------------------------------------------------------------------------------------------

struct ShellFixture {
    OpenMagnetics::Magnetic magnetic;
    double coreLoss = 0;
    std::vector<double> turnLosses;   // one per turn, in turnsDescription order; empty: no copper loss
    TemperatureConfig base;
};

std::filesystem::path femReferencesPath() {
    return OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "omfem_thermal_2d_references.json");
}

std::filesystem::path masExamplesDir() {
    return std::filesystem::path(std::source_location::current().file_name()).parent_path() / ".." / "MAS" / "examples";
}

// `total` shared among the turns by length: uniform current density.
std::vector<double> lengthSplit(const OpenMagnetics::Magnetic& magnetic, double total) {
    auto turns = magnetic.get_coil().get_turns_description().value();
    double totalLength = 0;
    for (const auto& turn : turns) totalLength += turn.get_length();
    std::vector<double> losses;
    for (const auto& turn : turns) losses.push_back(total * turn.get_length() / totalLength);
    return losses;
}

OpenMagnetics::Magnetic quickShell(const std::string& shape, int64_t numberTurns, const json& gapping, const std::string& material) {
    auto coil = OpenMagneticsTesting::get_quick_coil({numberTurns}, {1}, shape, 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::CONTIGUOUS, CoilAlignment::CENTERED, CoilAlignment::CENTERED);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core(shape, gapping, 1, material));
    magnetic.set_coil(coil);
    return magnetic;
}

OpenMagnetics::Magnetic autocompletedFromTestData(const std::string& fileName) {
    auto mas = OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fileName));
    return OpenMagnetics::magnetic_autocomplete(mas.get_magnetic());
}

// Alf's ABT #1735 E 42/21/20 with per-column windows: windings[i] in bobbin window windows[i].
OpenMagnetics::Magnetic abt1735Shell(const std::vector<int64_t>& turns, const std::vector<int64_t>& windows) {
    auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::parse("[]"), 1, "3C97");
    json coilJson;
    coilJson["bobbin"] = toJson(OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001));
    coilJson["functionalDescription"] = json::array();
    const std::vector<std::string> names = {"Primary", "Secondary", "Tertiary"};
    const std::vector<std::string> sides = {"primary", "secondary", "tertiary"};
    for (size_t i = 0; i < turns.size(); ++i) {
        coilJson["functionalDescription"].push_back(windingJson(names[i], turns[i], "Round 0.475 - Grade 1", sides[i]));
    }
    OpenMagnetics::Coil coil(coilJson, false);
    for (size_t i = 0; i < windows.size(); ++i) {
        if (windows[i] != 0) coil.get_mutable_functional_description()[i].set_winding_window(windows[i]);
    }
    coil.set_core_columns(core.get_processed_description()->get_columns());
    if (!coil.wind()) {
        throw std::runtime_error("the ABT 1735 shell could not be wound");
    }
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    return magnetic;
}

const std::string kFemPrefix = "F-SHELL-FEM-";

// The ids of F-SHELL, with the T8 shells (EP 17, EP 10, EPX 7 with a coil) among them.
std::vector<std::string> shellFixtureIds() {
    std::vector<std::string> ids = {
        "F-SHELL-E", "F-SHELL-ETD", "F-SHELL-PQ", "F-SHELL-RM", "F-SHELL-E-CORE-ONLY", "F-SHELL-220KW",
        "F-SHELL-ABT1735-MINUS", "F-SHELL-ABT1735-PLUS", "F-SHELL-ABT1735-BOTH", "F-SHELL-ABT1735-MAIN",
        "F-SHELL-E25-FLYBACK", "F-SHELL-E25-CONTIGUOUS", "F-SHELL-EP17", "F-SHELL-EP10", "F-SHELL-EPX7",
    };
    json references = json::parse(std::ifstream(femReferencesPath()));
    for (auto& [name, reference] : references.at("examples").items()) {
        if (reference.at("status") != "ok") continue;
        ids.push_back(kFemPrefix + name.substr(0, name.rfind(".json")));
    }
    return ids;
}


// Each shell as its TestTemperature.cpp case builds it, with fixed losses: the solve is all that is
// compared, so no loss model runs. The ABT 1735 cases turn the per-column windows on and leave them on,
// as Alf's cases do through their solve; the others turn them off.
ShellFixture shellFixture(const std::string& id) {
    auto& settings = Settings::GetInstance();
    settings.set_core_per_column_winding_windows(id.rfind("F-SHELL-ABT1735-", 0) == 0);
    ShellFixture fixture;
    auto copper = [&](double total) { fixture.turnLosses = lengthSplit(fixture.magnetic, total); };
    auto abt = [&](const std::vector<int64_t>& turns, const std::vector<int64_t>& windows) {
        fixture.magnetic = abt1735Shell(turns, windows);
        fixture.coreLoss = 0.2;
        fixture.turnLosses.assign(fixture.magnetic.get_coil().get_turns_description()->size(), 0.02);
    };
    if (id == "F-SHELL-E") {               // Temperature: E Core
        fixture.magnetic = quickShell("E 42/21/15", 20, OpenMagneticsTesting::get_ground_gap(0.0005), "N87");
        fixture.coreLoss = 1.0;
        copper(1.0);
    } else if (id == "F-SHELL-ETD") {      // Temperature: ETD Core
        fixture.magnetic = quickShell("ETD 39/20/13", 15, json::array(), "3C95");
        fixture.coreLoss = 1.0;
        copper(1.0);
    } else if (id == "F-SHELL-PQ") {       // Temperature: PQ Core
        fixture.magnetic = quickShell("PQ 26/25", 18, json::array(), "N87");
        fixture.coreLoss = 1.0;
        copper(1.0);
    } else if (id == "F-SHELL-RM") {       // Temperature: RM Core
        fixture.magnetic = quickShell("RM 8", 12, json::array(), "3C97");
        fixture.coreLoss = 0.8;
        copper(0.5);
    } else if (id == "F-SHELL-E-CORE-ONLY") {   // Temperature: coreOnly mode concentric E-core
        fixture.magnetic = quickShell("E 42/21/15", 10, json::array(), "N87");
        fixture.coreLoss = 0.5;
        fixture.base.coreOnly = true;
    } else if (id == "F-SHELL-220KW") {    // Temperature: 220kW Transformer, 4 m/s of air
        fixture.magnetic = autocompletedFromTestData("220kW_trafo.json");
        fixture.coreLoss = 100.0;
        copper(200.0);
        MAS::Cooling cooling;
        cooling.set_velocity(std::vector<double>{4.0, 0.0, 0.0});
        cooling.set_temperature(fixture.base.ambientTemperature);
        fixture.base.masCooling = cooling;
    } else if (id == "F-SHELL-ABT1735-MINUS") {
        abt({20, 10}, {0, 2});
    } else if (id == "F-SHELL-ABT1735-PLUS") {
        abt({20, 10}, {0, 1});
    } else if (id == "F-SHELL-ABT1735-BOTH") {
        abt({20, 10, 10}, {0, 1, 2});
    } else if (id == "F-SHELL-ABT1735-MAIN") {
        abt({20, 10}, {0, 0});
    } else if (id == "F-SHELL-E25-FLYBACK") {        // the two E 25 OMFEM 3D cases
        fixture.magnetic = autocompletedFromTestData("concentric_flyback_rectangular_column.json");
        fixture.coreLoss = 0.5;
        copper(0.5);
    } else if (id == "F-SHELL-E25-CONTIGUOUS") {
        fixture.magnetic = autocompletedFromTestData("concentric_transformer_contiguous_rectangular_wire.json");
        fixture.coreLoss = 0.5;
        copper(0.5);
    } else if (id == "F-SHELL-EP17") {     // the flange case
        fixture.magnetic = autocompletedFromTestData("simple_inductor.json");
        fixture.coreLoss = 0.3;
        copper(0.3);
    } else if (id == "F-SHELL-EP10") {
        fixture.magnetic = quickShell("EP 10", 8, json::array(), "3C97");
        fixture.coreLoss = 0.2;
        copper(0.2);
    } else if (id == "F-SHELL-EPX7") {
        fixture.magnetic = quickShell("EPX 7", 5, json::array(), "3C97");
        fixture.coreLoss = 0.2;
        copper(0.2);
    } else if (id.rfind(kFemPrefix, 0) == 0) {   // the FEM battery, at its references' losses
        std::string name = id.substr(kFemPrefix.size()) + ".json";
        json reference = json::parse(std::ifstream(femReferencesPath())).at("examples").at(name);
        auto mas = OpenMagneticsTesting::mas_loader((masExamplesDir() / name).string());
        fixture.magnetic = OpenMagnetics::magnetic_autocomplete(mas.get_magnetic());
        fixture.base.ambientTemperature = reference.at("ambient").get<double>();
        fixture.coreLoss = reference.at("p_core").get<double>();
        copper(reference.at("p_cu").get<double>());
    } else {
        throw std::invalid_argument("no shell fixture " + id);
    }
    return fixture;
}

// ---------------------------------------------------------------------------------------------
// Solve
// ---------------------------------------------------------------------------------------------

struct RingSolved {
    ThermalResult result;
    std::vector<ThermalNetworkNode> nodes;
    std::vector<ThermalResistanceElement> resistances;
    double heatToAmbient;
    double injected;
};

// `base` with the losses set: the core's, and each turn's from `turnLosses` (by name, in
// turnsDescription order). Comparisons between two solves need a tight convergence: the default stops
// at 0.1 K.
TemperatureConfig lossConfig(const OpenMagnetics::Magnetic& magnetic, double coreLoss, const std::vector<double>& turnLosses,
                             TemperatureConfig base) {
    TemperatureConfig config = base;
    config.coreLosses = coreLoss;
    config.plotSchematic = false;
    config.convergenceTolerance = 1e-9;
    config.maxIterations = 2000;
    config.windingLosses = 0;
    config.windingLossesOutput.reset();
    if (turnLosses.empty()) {
        return config;
    }
    auto turns = magnetic.get_coil().get_turns_description().value();
    if (turns.size() != turnLosses.size()) {
        throw std::invalid_argument("lossConfig: " + std::to_string(turnLosses.size()) + " losses for " + std::to_string(turns.size()) + " turns");
    }
    std::vector<WindingLossesPerElement> perTurn;
    for (size_t t = 0; t < turns.size(); ++t) {
        OhmicLosses ohmic;
        ohmic.set_losses(turnLosses[t]);
        ohmic.set_method_used("test");
        ohmic.set_origin(ResultOrigin::SIMULATION);
        WindingLossesPerElement element;
        element.set_name(turns[t].get_name());
        element.set_ohmic_losses(ohmic);
        perTurn.push_back(element);
        config.windingLosses += turnLosses[t];
    }
    WindingLossesOutput lossesOutput;
    lossesOutput.set_winding_losses_per_turn(perTurn);
    lossesOutput.set_winding_losses(config.windingLosses);
    lossesOutput.set_origin(ResultOrigin::SIMULATION);
    lossesOutput.set_method_used("test");
    config.windingLossesOutput = lossesOutput;
    return config;
}

// The heat that leaves through the network's sinks: the ambient node and any cold plate, each read
// from the resistors joining a free node to it, at the solved temperatures.
double heatIntoSinks(const std::vector<ThermalNetworkNode>& nodes, const std::vector<ThermalResistanceElement>& resistances) {
    auto isSink = [&](size_t i) {
        return nodes[i].part == ThermalNodePartType::AMBIENT || nodes[i].part == ThermalNodePartType::COLD_PLATE || nodes[i].isFixedTemperature;
    };
    double heat = 0;
    for (const auto& r : resistances) {
        bool fromSink = isSink(r.nodeFromId), toSink = isSink(r.nodeToId);
        if (fromSink == toSink || !(r.resistance > 0.0)) continue;
        size_t source = fromSink ? r.nodeToId : r.nodeFromId;
        size_t sink = fromSink ? r.nodeFromId : r.nodeToId;
        heat += (nodes[source].temperature - nodes[sink].temperature) / r.resistance;
    }
    return heat;
}

RingSolved solveWithTurnLosses(const OpenMagnetics::Magnetic& magnetic, double coreLoss, const std::vector<double>& turnLosses,
                               const TemperatureConfig& base) {
    Temperature temperature(magnetic, lossConfig(magnetic, coreLoss, turnLosses, base));
    RingSolved solved;
    solved.result = temperature.calculateTemperatures();
    REQUIRE(solved.result.converged);
    solved.nodes = temperature.getNodes();
    solved.resistances = temperature.getResistances();
    solved.injected = 0;
    for (const auto& node : solved.nodes) solved.injected += node.powerDissipation;
    solved.heatToAmbient = heatIntoSinks(solved.nodes, solved.resistances);
    return solved;
}

// The core's columns by x: leg 0 is the lower x, as RingTopology orders them. Returns each column's leg.
std::vector<size_t> legOfColumn(const OpenMagnetics::Core& core) {
    auto columns = core.get_processed_description()->get_columns();
    std::vector<size_t> order(columns.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return columns[a].get_coordinates()[0] < columns[b].get_coordinates()[0];
    });
    std::vector<size_t> legs(columns.size());
    for (size_t rank = 0; rank < order.size(); ++rank) legs[order[rank]] = rank;
    return legs;
}

// The column each section wraps: the bobbin window the section names, and that window's column edge
// (else the main column), the chain the thermal model reads.
std::map<std::string, size_t> columnOfSection(const OpenMagnetics::Magnetic& magnetic) {
    auto coil = magnetic.get_coil();
    auto core = magnetic.get_core();
    auto windows = coil.resolve_bobbin().get_processed_description()->get_winding_windows();
    std::map<std::string, size_t> columns;
    const auto sections = coil.get_sections_description().value();
    for (const auto& section : sections) {
        size_t window = coil.resolve_section_winding_window_index(section);
        if (window >= windows.size()) {
            throw std::runtime_error("section " + section.get_name() + " names bobbin window " + std::to_string(window) + " of " +
                                     std::to_string(windows.size()));
        }
        auto edge = windows[window].get_column();
        columns[section.get_name()] = edge ? static_cast<size_t>(edge.value()) : core.get_main_column_index();
    }
    return columns;
}

// Each turn's leg (0 = lower x): from its section. A turn that names no section is on the column of
// the bobbin's one window, else on the main column (spec C32); with more windows it has no leg.
std::vector<size_t> legOfTurns(const OpenMagnetics::Magnetic& magnetic) {
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    auto legs = legOfColumn(core);
    auto sectionColumns = coil.get_sections_description() ? columnOfSection(magnetic) : std::map<std::string, size_t>{};
    auto windows = coil.resolve_bobbin().get_processed_description()->get_winding_windows();
    std::vector<size_t> turnLegs;
    const auto turns = coil.get_turns_description().value();
    for (const auto& turn : turns) {
        if (turn.get_section()) {
            turnLegs.push_back(legs[sectionColumns.at(turn.get_section().value())]);
            continue;
        }
        if (windows.size() != 1) {
            throw std::invalid_argument("turn " + turn.get_name() + " names no section, and the bobbin has " +
                                        std::to_string(windows.size()) + " windows");
        }
        auto edge = windows[0].get_column();
        turnLegs.push_back(legs[edge ? static_cast<size_t>(edge.value()) : core.get_main_column_index()]);
    }
    return turnLegs;
}

// The magnetic solved at fixed losses, with its network. `base` carries cooling, radiation and coreOnly.
[[maybe_unused]] RingSolved ringSolve(OpenMagnetics::Magnetic magnetic, double coreLoss, double lossPerTurn, TemperatureConfig base = {}) {
    std::vector<double> turnLosses;
    if (lossPerTurn > 0) {
        turnLosses.assign(magnetic.get_coil().get_turns_description().value().size(), lossPerTurn);
    }
    return solveWithTurnLosses(magnetic, coreLoss, turnLosses, base);
}

// As ringSolve, each turn taking the loss of its leg (0 = the leg at lower x).
[[maybe_unused]] RingSolved ringSolvePerLeg(OpenMagnetics::Magnetic magnetic, double coreLoss, std::array<double, 2> lossPerTurnOnLeg) {
    std::vector<double> turnLosses;
    for (size_t leg : legOfTurns(magnetic)) turnLosses.push_back(lossPerTurnOnLeg.at(leg));
    return solveWithTurnLosses(magnetic, coreLoss, turnLosses, TemperatureConfig{});
}

// ---------------------------------------------------------------------------------------------
// Dumps
// ---------------------------------------------------------------------------------------------


std::optional<std::filesystem::path> dumpDir() {
    const char* dir = std::getenv("MKF_THERMAL_DUMP_DIR");
    if (dir == nullptr || std::string(dir).empty()) return std::nullopt;
    std::filesystem::create_directories(dir);
    return std::filesystem::path(dir);
}

template <typename T>
std::string optionalText(const std::optional<T>& value) {
    if (!value) return "-";
    std::ostringstream text;
    text << std::setprecision(17) << value.value();
    return text.str();
}

std::string oneLine(std::string text) {
    std::replace(text.begin(), text.end(), '\t', ' ');
    std::replace(text.begin(), text.end(), '\n', ' ');
    std::replace(text.begin(), text.end(), '\r', ' ');
    return text;
}

std::string typeName(const std::exception& e) {
#if defined(__GNUG__)
    int status = 0;
    char* demangled = abi::__cxa_demangle(typeid(e).name(), nullptr, nullptr, &status);
    std::string name = (status == 0 && demangled) ? demangled : typeid(e).name();
    std::free(demangled);
    return name;
#else
    return typeid(e).name();
#endif
}

// A refusal in place of a network: its type, error code and message.
void dumpRefusal(const std::string& fixtureId, const std::exception& e) {
    auto dir = dumpDir();
    if (!dir) return;
    std::ofstream out(dir.value() / (fixtureId + ".txt"));
    auto* typed = dynamic_cast<const OpenMagneticsException*>(&e);
    out << "# " << fixtureId << "\n"
        << "refusal\ttype=" << typeName(e) << "\tcode=" << (typed ? to_string(typed->code()) : std::string("-"))
        << "\tmessage=" << oneLine(e.what()) << "\n";
}

// <MKF_THERMAL_DUMP_DIR>/<fixtureId>.txt: one line per node and per resistor, as the network holds them
// now, every value at 17 significant digits. Fields without "=" key the line (a node by its name; a
// resistor by its ends, faces and type); fields with "=" are its values. Nothing is written when
// MKF_THERMAL_DUMP_DIR is unset.
void dumpNetwork(const Temperature& temperature, const std::string& fixtureId) {
    auto dir = dumpDir();
    if (!dir) return;
    std::ofstream out(dir.value() / (fixtureId + ".txt"));
    out << std::setprecision(17);
    out << "# " << fixtureId << "\n";
    const auto& nodes = temperature.getNodes();
    for (const auto& node : nodes) {
        out << "node\t" << node.name << "\tpart=" << magic_enum::enum_name(node.part) << "\tT=" << node.temperature
            << "\tP=" << node.powerDissipation;
        for (size_t axis = 0; axis < node.physicalCoordinates.size(); ++axis) {
            out << "\tc" << axis << "=" << node.physicalCoordinates[axis];
        }
        out << "\tshape=" << magic_enum::enum_name(node.crossSectionalShape) << "\tw=" << node.dimensions.width
            << "\th=" << node.dimensions.height << "\td=" << node.dimensions.depth << "\tdiameter=" << node.dimensions.diameter
            << "\tangle=" << node.angle << "\twinding=" << optionalText(node.windingIndex)
            << "\tturn=" << optionalText(node.turnDescriptionIndex) << "\tsegment=" << optionalText(node.coreSegmentIndex)
            << "\tlayer=" << optionalText(node.insulationLayerIndex) << "\tleg=" << optionalText(node.woundColumnIndex)
            << "\tinner=" << node.isInnerTurn << "\tfixed=" << node.isFixedTemperature << "\tC=" << node.thermalCapacitance;
        for (size_t q = 0; q < node.quadrants.size(); ++q) {
            const auto& quadrant = node.quadrants[q];
            out << "\tq" << q << "face=" << magic_enum::enum_name(quadrant.face) << "\tq" << q << "A=" << quadrant.surfaceArea
                << "\tq" << q << "L=" << quadrant.length << "\tq" << q << "k=" << quadrant.thermalConductivity
                << "\tq" << q << "cover=" << quadrant.surfaceCoverage;
            for (size_t axis = 0; axis < 3; ++axis) {
                out << "\tq" << q << "lim" << axis << "=" << quadrant.limitCoordinates[axis];
            }
        }
        out << "\n";
    }
    for (const auto& r : temperature.getResistances()) {
        out << "res\t" << nodes.at(r.nodeFromId).name << "\t" << magic_enum::enum_name(r.quadrantFrom) << "\t"
            << nodes.at(r.nodeToId).name << "\t" << magic_enum::enum_name(r.quadrantTo) << "\t" << magic_enum::enum_name(r.type)
            << "\tR=" << r.resistance << "\tA=" << r.area << "\tL=" << r.length << "\tk=" << r.thermalConductivity
            << "\torientation=" << magic_enum::enum_name(r.orientation) << "\tcharL=" << optionalText(r.characteristicLength)
            << "\tview=" << optionalText(r.roomViewFactor) << "\temissivity=" << r.emissivity
            << "\tinsulationLayers=" << r.insulationLayers.size();
        for (size_t i = 0; i < r.insulationLayers.size(); ++i) {
            out << "\tins" << i << "t=" << r.insulationLayers[i].thickness << "\tins" << i << "k=" << r.insulationLayers[i].thermalConductivity;
        }
        out << "\n";
    }
}

// T0 for one fixture: the network as built (one iteration, convergence not asked) as <id>.txt, and the
// solved network as <id>.solved.txt; a refusal is dumped in place of either.
void dumpShell(const std::string& id) {
    ShellFixture fixture;
    try {
        fixture = shellFixture(id);
    }
    catch (const std::exception& e) {
        dumpRefusal(id, e);
        dumpRefusal(id + ".solved", e);
        return;
    }
    TemperatureConfig built;
    TemperatureConfig solved;
    try {
        built = lossConfig(fixture.magnetic, fixture.coreLoss, fixture.turnLosses, fixture.base);
        solved = built;
    }
    catch (const std::exception& e) {
        dumpRefusal(id, e);
        dumpRefusal(id + ".solved", e);
        return;
    }
    built.maxIterations = 1;
    built.requireConvergence = false;
    try {
        Temperature temperature(fixture.magnetic, built);
        temperature.calculateTemperatures();
        dumpNetwork(temperature, id);
    }
    catch (const std::exception& e) {
        dumpRefusal(id, e);
    }
    try {
        Temperature temperature(fixture.magnetic, solved);
        temperature.calculateTemperatures();
        dumpNetwork(temperature, id + ".solved");
    }
    catch (const std::exception& e) {
        dumpRefusal(id + ".solved", e);
    }
}

// ---------------------------------------------------------------------------------------------
// T19: the advisers' temperature verdicts
// ---------------------------------------------------------------------------------------------

// One core of the T19 list, at its own excitation: a 100 kHz triangular current of `peakToPeak` amperes
// in `turns` turns, 25 C ambient, 3C95 with a 1 mm ground gap. Calibrated once (2026-12-06, a scan of
// 1-16 A on this tree): at 4 A every core but the UI ones rises 12-20 K at the core stage and 13-30 K at
// the coil stage; the UI cores, solved core-only at the core stage, take 6 A for the same. Three ring
// cores also run hot (8 A: hot spots of 75-108 C), within reach of the 130 C limit, so a ring change can
// flip their verdict.
struct AdviserCase {
    std::string shape;
    int64_t turns;
    double peakToPeak;
};

const std::vector<AdviserCase> kAdviserCases = {
    {"U 93/76/30", 20, 4.0}, {"U 81/39/20", 20, 4.0}, {"U 79/129/31", 20, 4.0}, {"U 79/129/31", 20, 8.0}, {"U 15/11/6", 20, 4.0},
    {"UI 93/76/16", 20, 6.0}, {"UI 93/76/30", 20, 6.0},
    {"UR 64/40/20", 20, 4.0}, {"UR 64/40/20", 20, 8.0}, {"UR 39/35/15", 20, 4.0}, {"UR 35/27.5/13", 20, 4.0}, {"UR 35/27.5/13", 20, 8.0},
    {"C 8", 20, 4.0},
    {"E 42/21/15", 20, 4.0}, {"E 42/21/20", 20, 4.0},
    {"ETD 39/20/13", 20, 4.0}, {"ETD 49/25/16", 20, 4.0},
    {"PQ 26/25", 20, 4.0}, {"PQ 50/50", 20, 4.0},
};

OpenMagnetics::Inputs adviserInputs(const AdviserCase& adviserCase) {
    OpenMagneticsTesting::QuickInputsConfig config;
    config.frequency = 100000;
    config.temperature = 25;
    config.peakToPeak = adviserCase.peakToPeak;
    return OpenMagneticsTesting::create_quick_test_inputs(config);
}

void nameCandidate(OpenMagnetics::Magnetic& magnetic, const std::string& reference) {
    // The candidate's name, as the adviser's dataset gives it: the filters memoise their verdicts under a
    // key that starts with the magnetic's reference, so unnamed candidates on different cores would read
    // the first one's temperature.
    MagneticManufacturerInfo manufacturerInfo;
    manufacturerInfo.set_reference(reference);
    magnetic.set_manufacturer_info(manufacturerInfo);
}

// The core adviser's candidate: the core and a one-winding stand-in coil, as CoreAdviserDataset builds it.
OpenMagnetics::Magnetic adviserStandIn(const AdviserCase& adviserCase) {
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core(adviserCase.shape, OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C95"));
    OpenMagnetics::Coil coil;
    coil.set_bobbin(DUMMY_SENTINEL_NAME);
    OpenMagnetics::Winding winding;
    winding.set_name("Primary");
    winding.set_number_turns(adviserCase.turns);
    winding.set_number_parallels(1);
    winding.set_isolation_side(IsolationSide::PRIMARY);
    winding.set_wire(OpenMagnetics::Wire::get_wire_for_frequency(100000, 25, true));
    coil.set_functional_description({winding});
    magnetic.set_coil(coil);
    nameCandidate(magnetic, adviserCase.shape);
    return magnetic;
}

// The temperature gate of the core adviser, with its stand-in completion opened to the test.
class CoreStageGate : public MagneticFilterTemperature {
  public:
    using MagneticFilterTemperature::MagneticFilterTemperature;
    using MagneticFilterCoreLossesBased::complete_stand_in;
};

// The losses MagneticFilterTemperature::evaluate_magnetic solves the stand-in at, computed as it computes
// them (MagneticFilterAdvanced.cpp): the core's at the ambient, from the flux of the magnetizing model; the
// copper's on the stand-in completed and sized to its current, fast-wound, at the saturation derating
// temperature, each winding's scaled by its original over its sized parallels. Neither depends on the
// thermal network. A UI core is solved core-only, so it has no copper.
std::pair<double, double> coreStageLosses(CoreStageGate& gate, const OpenMagnetics::Magnetic& magnetic, const OpenMagnetics::Inputs& inputs) {
    auto& settings = Settings::GetInstance();
    auto operatingPoint = inputs.get_operating_points().at(0);
    const double ambient = operatingPoint.get_conditions().get_ambient_temperature();
    auto excitation = operatingPoint.get_excitations_per_winding()[0];
    MagnetizingInductance magnetizingInductance;
    magnetizingInductance.set_topology(magnetizing_model_topology(inputs));
    magnetizingInductance.set_required_turns_ratios(magnetizing_model_turns_ratios(inputs));
    auto operatingPointCopy = operatingPoint;
    auto fluxDensity = magnetizingInductance.calculate_inductance_and_magnetic_flux_density(magnetic.get_core(), magnetic.get_coil(),
                                                                                             &operatingPointCopy).second;
    excitation.set_magnetic_flux_density(fluxDensity);
    const double coreLoss = CoreLosses().calculate_core_losses(magnetic.get_core(), excitation, ambient).get_core_losses();
    if (magnetic.get_core().get_shape_family() == CoreShapeFamily::UI) {
        return {coreLoss, 0.0};
    }

    SettingsGuard<bool> delimitGuard(settings, &Settings::get_coil_delimit_and_compact, &Settings::set_coil_delimit_and_compact, false);
    OpenMagnetics::Magnetic lossesMagnetic = gate.complete_stand_in(magnetic, inputs);
    auto sized = MagneticFilter::with_copper_sized_to_current(lossesMagnetic, inputs, Defaults().maximumEffectiveCurrentDensity);
    const auto originalWindings = lossesMagnetic.get_coil().get_functional_description();
    auto lossWindings = sized.get_coil().get_functional_description();
    std::vector<double> parallelsFactor(lossWindings.size(), 1.0);
    for (size_t w = 0; w < lossWindings.size(); ++w) {
        parallelsFactor[w] = static_cast<double>(originalWindings[w].get_number_parallels()) / static_cast<double>(lossWindings[w].get_number_parallels());
        lossWindings[w].set_number_parallels(originalWindings[w].get_number_parallels());
    }
    lossesMagnetic = sized;
    lossesMagnetic.get_mutable_coil().set_functional_description(lossWindings);
    if (std::holds_alternative<std::string>(lossesMagnetic.get_coil().get_bobbin())) {
        lossesMagnetic.get_mutable_coil().set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(lossesMagnetic.get_core()));
    }
    lossesMagnetic.get_mutable_coil().fast_wind();
    const double windingTemperature = std::max(ambient, settings.get_core_adviser_saturation_derating_temperature());
    auto windingLosses = WindingOhmicLosses::calculate_ohmic_losses(lossesMagnetic.get_coil(), operatingPoint, windingTemperature);
    windingLosses = WindingSkinEffectLosses::calculate_skin_effect_losses(lossesMagnetic.get_coil(), windingTemperature, windingLosses,
                                                                         settings.get_harmonic_amplitude_threshold());
    const auto turns = lossesMagnetic.get_coil().get_turns_description().value();
    const auto perTurn = windingLosses.get_winding_losses_per_turn().value();
    double copperLoss = 0;
    for (size_t t = 0; t < turns.size(); ++t) {
        double losses = perTurn[t].get_ohmic_losses() ? perTurn[t].get_ohmic_losses()->get_losses() : 0.0;
        for (const auto& harmonics : {perTurn[t].get_skin_effect_losses(), perTurn[t].get_proximity_effect_losses()}) {
            if (harmonics) {
                for (double harmonicLosses : harmonics->get_losses_per_harmonic()) losses += harmonicLosses;
            }
        }
        copperLoss += losses * parallelsFactor[lossesMagnetic.get_mutable_coil().get_winding_index_by_name(turns[t].get_winding())];
    }
    return {coreLoss, copperLoss};
}

std::string refusalFields(const std::exception& e) {
    auto* typed = dynamic_cast<const OpenMagneticsException*>(&e);
    return "\trefusal=" + typeName(e) + "\tcode=" + (typed ? to_string(typed->code()) : std::string("-")) + "\tmessage=" + oneLine(e.what());
}

std::string number(double value) {
    std::ostringstream text;
    text << std::setprecision(17) << value;
    return text.str();
}

// The core adviser's verdict (MagneticCoreFilterTemperature): the stand-in, its copper sized to its
// current, against the adviser's own limit, and the losses the gate solved it at.
std::string coreStageLine(const AdviserCase& adviserCase) {
    auto inputs = adviserInputs(adviserCase);
    auto magnetic = adviserStandIn(adviserCase);
    const double ambient = inputs.get_operating_points()[0].get_conditions().get_ambient_temperature();
    const double limit = resolve_maximum_design_temperature(inputs);
    CoreStageGate gate(inputs, limit);
    gate.set_application(MAS::MagneticApplication::POWER);
    gate.set_size_stand_in_copper(true);
    auto [valid, score] = gate.evaluate_magnetic(&magnetic, &inputs);
    auto [coreLoss, copperLoss] = coreStageLosses(gate, magnetic, inputs);
    if (magnetic.get_core().get_shape_family() == CoreShapeFamily::UI) {
        // Solved core-only: the same network at the same loss gives the gate's score to the bit, which
        // shows the core loss above is the one the gate used.
        TemperatureConfig config;
        config.coreLosses = coreLoss;
        config.coreOnly = true;
        config.ambientTemperature = ambient;
        config.plotSchematic = false;
        CHECK(Temperature(magnetic, config).calculateTemperatures().maximumTemperature == score);
    }
    return "\tfamily=" + std::string(magic_enum::enum_name(magnetic.get_core().get_shape_family())) + "\tturns=" + std::to_string(adviserCase.turns) +
           "\tpeakToPeak=" + number(adviserCase.peakToPeak) + "\tlimit=" + number(limit) + "\tvalid=" + std::to_string(valid) +
           "\tscore=" + number(score) + "\trise=" + number(score - ambient) + "\tcoreLoss=" + number(coreLoss) +
           "\tcopperLoss=" + number(copperLoss);
}

// The coil adviser's verdict (CoilAdviser::reject_coils_above_temperature_limit): a wound coil's losses
// solved at the temperature they heat it to (MagneticFilterLosses), then the hottest point against the
// limit (MagneticFilterTemperature::evaluate_solved_outputs). The wound coil is the quick coil of Round
// 0.475 wire, wound overlapping on the quick bobbin.
std::string coilStageLine(const AdviserCase& adviserCase) {
    auto inputs = adviserInputs(adviserCase);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core(adviserCase.shape, OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C95"));
    magnetic.set_coil(OpenMagneticsTesting::get_quick_coil({adviserCase.turns}, {1}, adviserCase.shape, 1));
    nameCandidate(magnetic, adviserCase.shape + " wound");
    const double ambient = inputs.get_operating_points()[0].get_conditions().get_ambient_temperature();
    const double limit = resolve_maximum_design_temperature(inputs);
    MagneticFilterLosses lossesFilter;
    std::vector<OpenMagnetics::Outputs> outputs;
    auto [lossesValid, losses] = lossesFilter.evaluate_magnetic(&magnetic, &inputs, &outputs);
    std::string line = "\tlimit=" + number(limit) + "\tlossesValid=" + std::to_string(lossesValid) + "\tlosses=" + number(losses);
    if (!outputs.empty() && outputs[0].get_core_losses()) {
        line += "\tcoreLoss=" + number(outputs[0].get_core_losses()->get_core_losses()) +
                "\tcoreTemperature=" + number(outputs[0].get_core_losses()->get_temperature()) +
                "\tcopperLoss=" + number(outputs[0].get_winding_losses() ? outputs[0].get_winding_losses()->get_winding_losses() : std::nan(""));
    }
    if (!lossesValid) {
        return line;
    }
    MagneticFilterTemperature gate(inputs, limit);
    auto [valid, hotSpot] = gate.evaluate_solved_outputs(outputs);
    return line + "\tvalid=" + std::to_string(valid) + "\tscore=" + number(hotSpot) + "\trise=" + number(hotSpot - ambient);
}

}  // namespace

// ---------------------------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------------------------

TEST_CASE("Ring fixtures build", "[temperature][ring-network][multi-column]") {
    // Every two-leg fixture builds, with the geometry D8.1 states for it: two columns, its number of
    // bobbin records, and each winding on the leg its sections name; a mirrored fixture also holds its
    // own symmetry, second crossings and bobbin windows included. This case only proves the fixtures
    // are what later cases take them to be.
    auto& settings = Settings::GetInstance();
    constexpr size_t kMain = std::numeric_limits<size_t>::max();   // the core's main column
    struct Expected {
        std::string id;
        size_t bobbinRecords;                         // 0: the "Dummy" sentinel
        std::map<std::string, size_t> legOfWinding;   // leg 0 = lower x; kMain: the main column's leg
        bool sectionless = false;
        bool mirrored = false;                        // the second half of the turns mirrors the first
    };
    const std::vector<Expected> fixtures = {
        {"F-U1", 1, {{"winding 0", kMain}}},
        {"F-U1-NOSEC", 1, {{"winding 0", kMain}}, true},
        {"F-UR", 1, {{"winding 0", kMain}}},
        {"F-UT", 1, {{"winding 0", kMain}}},
        {"F-C", 1, {{"winding 0", kMain}}},
        {"F-UI-A", 1, {{"Primary", 0}}},
        {"F-UI-B", 1, {{"Primary", 1}}},
        {"F-UI-AB", 1, {{"Primary", 0}, {"Primary B", 1}}, false, true},
        {"F-UI-LIST", 2, {{"Primary", 0}, {"Primary B", 1}}, false, true},
        {"F-UI-CUT", 1, {{"Primary", 0}, {"Primary B", 1}}, false, true},
        {"F-UI-CUT-LIST", 2, {{"Primary", 0}, {"Primary B", 1}}, false, true},
        {"F-UI-TUBE", 2, {{"Primary", 0}, {"Primary B", 1}}, false, true},
        {"F-UI-TAPE", 1, {{"Primary", 0}, {"Secondary", 0}, {"Primary B", 1}, {"Secondary B", 1}}, false, true},
        {"F-UI-TAPE-B", 1, {{"Primary", 0}, {"Secondary", 0}, {"Primary B", 1}, {"Secondary B", 1}}},
        {"F-UI-UNEQUAL", 2, {{"Primary", 0}, {"Primary B", 1}}},
        {"F-UI-CONTIG", 1, {{"Primary", 0}, {"Secondary", 0}, {"Tertiary", 1}, {"Quaternary", 1}, {"Quinary", 1}}},
        {"F-UI-GAP", 1, {{"Primary", 0}}},
        {"F-UI-SPACER", 1, {{"Primary", 0}}},
        {"F-UI-SPACER-ELEMENT", 1, {{"Primary", 0}}},
        {"F-UI-B-NOSEC", 1, {{"Primary", 1}}, true},
        {"F-UI-SENTINEL", 0, {}},
        {"F-BIG", 1, {{"Primary", 0}, {"Primary B", 1}}, false, true},
    };
    std::map<std::string, size_t> secondCrossings;   // mirrored second crossings checked, per fixture
    for (const auto& expected : fixtures) {
        CAPTURE(expected.id);
        settings.reset();
        OpenMagnetics::Magnetic magnetic;
        REQUIRE_NOTHROW(magnetic = ringFixture(expected.id));
        auto core = magnetic.get_core();
        auto columns = core.get_processed_description()->get_columns();
        REQUIRE(columns.size() == 2);
        const std::set<CoreShapeFamily> ringFamilies = {CoreShapeFamily::U, CoreShapeFamily::UI, CoreShapeFamily::UR,
                                                        CoreShapeFamily::UT, CoreShapeFamily::C};
        CHECK(ringFamilies.count(core.get_shape_family()) == 1);
        const auto& coil = magnetic.get_coil();
        if (expected.bobbinRecords == 0) {
            REQUIRE(std::holds_alternative<std::string>(coil.get_bobbin()));
            CHECK(std::get<std::string>(coil.get_bobbin()) == DUMMY_SENTINEL_NAME);
            CHECK(!coil.get_sections_description());
            continue;
        }
        size_t records = coil.get_per_column_bobbins() ? coil.get_per_column_bobbins()->size() : 1;
        CHECK(records == expected.bobbinRecords);
        REQUIRE(coil.get_sections_description());
        REQUIRE(coil.get_layers_description());
        REQUIRE(coil.get_turns_description());

        // The leg each winding is on, read through its sections' windows.
        auto legs = legOfColumn(core);
        auto sectionColumns = columnOfSection(magnetic);
        std::map<std::string, std::set<size_t>> windingLegs;
        const auto coilSections = coil.get_sections_description().value();
        for (const auto& section : coilSections) {
            for (const auto& partial : section.get_partial_windings()) {
                windingLegs[partial.get_winding()].insert(legs[sectionColumns.at(section.get_name())]);
            }
        }
        std::map<std::string, std::set<size_t>> expectedLegs;
        for (const auto& [winding, leg] : expected.legOfWinding) {
            expectedLegs[winding] = {leg == kMain ? legs[core.get_main_column_index()] : leg};
        }
        CHECK(windingLegs == expectedLegs);
        // Every turn on its winding's leg, as the thermal model will read it.
        auto turnLegs = legOfTurns(magnetic);
        auto turns = coil.get_turns_description().value();
        for (size_t t = 0; t < turns.size(); ++t) {
            CAPTURE(turns[t].get_name());
            REQUIRE(expectedLegs.count(turns[t].get_winding()));
            CHECK(expectedLegs.at(turns[t].get_winding()).count(turnLegs[t]) == 1);
        }

        bool anySectionNamed = false;
        for (const auto& turn : turns) anySectionNamed |= turn.get_section().has_value();
        const auto layersDescription = coil.get_layers_description().value();
        for (const auto& layer : layersDescription) anySectionNamed |= layer.get_section().has_value();
        CHECK(anySectionNamed == !expected.sectionless);

        if (expected.mirrored) {
            // Each symmetric fixture first holds its own symmetry: the second half of the turns is the
            // first half reflected about the midline between the legs' axes.
            const double axisSum = columns[0].get_coordinates()[0] + columns[1].get_coordinates()[0];
            REQUIRE(turns.size() % 2 == 0);
            const size_t half = turns.size() / 2;
            for (size_t t = 0; t < half; ++t) {
                const auto& near = turns[t];
                const auto& far = turns[half + t];
                CAPTURE(near.get_name(), far.get_name());
                CHECK_THAT(far.get_coordinates()[0], Catch::Matchers::WithinAbs(axisSum - near.get_coordinates()[0], 1e-12));
                CHECK(far.get_coordinates()[1] == near.get_coordinates()[1]);
                CHECK(far.get_length() == near.get_length());
                CHECK(far.get_dimensions() == near.get_dimensions());
                CHECK(legs[sectionColumns.at(far.get_section().value())] != legs[sectionColumns.at(near.get_section().value())]);
                // A turn's second crossing, its image on the far side of its own leg, mirrors with it.
                REQUIRE(far.get_additional_coordinates().has_value() == near.get_additional_coordinates().has_value());
                if (near.get_additional_coordinates()) {
                    const auto nearCrossings = near.get_additional_coordinates().value();
                    const auto farCrossings = far.get_additional_coordinates().value();
                    REQUIRE(farCrossings.size() == nearCrossings.size());
                    for (size_t c = 0; c < nearCrossings.size(); ++c) {
                        CHECK_THAT(farCrossings[c][0], Catch::Matchers::WithinAbs(axisSum - nearCrossings[c][0], 1e-12));
                        CHECK(farCrossings[c][1] == nearCrossings[c][1]);
                        ++secondCrossings[expected.id];
                    }
                }
            }
            // The bobbin window each coil sits in mirrors too, where the test builds the record: the window on the second
            // leg is the first's reflected about the midline, as tall and as wide (a list's element 1, or the cut
            // record's window 1). The engine's quick bobbin (F-UI-AB, F-UI-TAPE, F-BIG) states its window 1 at window
            // 0's x, so it is not checked here; the ring takes that leg's former as the leg plus the wall, which gives
            // the record's own numbers on these fixtures.
            const bool isBuiltRecord = expected.bobbinRecords == 2 || expected.id.rfind("F-UI-CUT", 0) == 0;
            if (!isBuiltRecord) continue;
            auto windowOfLeg = [&](size_t leg) {
                auto windows = OpenMagnetics::Coil(coil).resolve_bobbin().get_processed_description()->get_winding_windows();
                const auto allSections = coil.get_sections_description().value();
                for (const auto& section : allSections) {
                    if (section.get_type() != ElectricalType::CONDUCTION || legs[sectionColumns.at(section.get_name())] != leg) continue;
                    return windows.at(coil.resolve_section_winding_window_index(section));
                }
                FAIL("no conduction section on leg " << leg);
                return windows.at(0);
            };
            const auto nearWindow = windowOfLeg(0), farWindow = windowOfLeg(1);
            CAPTURE(nearWindow.get_coordinates().value()[0], farWindow.get_coordinates().value()[0]);
            CHECK_THAT(farWindow.get_coordinates().value()[0], Catch::Matchers::WithinAbs(axisSum - nearWindow.get_coordinates().value()[0], 1e-12));
            CHECK_THAT(farWindow.get_coordinates().value()[1], Catch::Matchers::WithinAbs(nearWindow.get_coordinates().value()[1], 1e-12));
            CHECK_THAT(farWindow.get_width().value(), Catch::Matchers::WithinAbs(nearWindow.get_width().value(), 1e-12));
            CHECK_THAT(farWindow.get_height().value(), Catch::Matchers::WithinAbs(nearWindow.get_height().value(), 1e-12));
            if (coil.get_per_column_bobbins()) {
                // each element of a list is a record of its own: element 1 is element 0 reflected
                const auto& records = coil.get_per_column_bobbins().value();
                REQUIRE(records.size() == 2);
                auto recordWindow = [](const OpenMagnetics::BobbinDataOrNameUnion& record) {
                    return std::get<OpenMagnetics::Bobbin>(record).get_processed_description()->get_winding_windows().at(0);
                };
                CHECK_THAT(recordWindow(records[1]).get_coordinates().value()[0],
                           Catch::Matchers::WithinAbs(axisSum - recordWindow(records[0]).get_coordinates().value()[0], 1e-12));
                CHECK_THAT(recordWindow(records[1]).get_width().value(), Catch::Matchers::WithinAbs(recordWindow(records[0]).get_width().value(), 1e-12));
                CHECK_THAT(recordWindow(records[1]).get_height().value(), Catch::Matchers::WithinAbs(recordWindow(records[0]).get_height().value(), 1e-12));
            }
        }
    }
    // The engine gives the fixtures' round turns a second crossing: the check above is not empty.
    for (const std::string id : {"F-UI-AB", "F-UI-LIST", "F-UI-CUT", "F-UI-CUT-LIST"}) {
        CAPTURE(id);
        CHECK(secondCrossings[id] > 0);
    }

    // The facts each special fixture is there for.
    {
        settings.reset();
        auto tape = ringFixture("F-UI-TAPE");
        size_t tapes = 0;
        const auto layers = tape.get_coil().get_layers_description().value();
        for (const auto& layer : layers) tapes += layer.get_type() == ElectricalType::INSULATION;
        CHECK(tapes >= 2);
        CHECK(tapes % 2 == 0);

        // Unequal fronts: the first leg ends on a foil, the second on a tape.
        settings.reset();
        auto unequalFronts = ringFixture("F-UI-TAPE-B");
        auto columns = unequalFronts.get_core().get_processed_description()->get_columns();
        auto sectionColumns = columnOfSection(unequalFronts);
        std::array<std::optional<Section>, 2> outermost;
        const auto sectionsDescription = unequalFronts.get_coil().get_sections_description().value();
        for (const auto& section : sectionsDescription) {
            size_t column = sectionColumns.at(section.get_name());
            double distance = std::abs(section.get_coordinates()[0] - columns[column].get_coordinates()[0]);
            size_t leg = legOfColumn(unequalFronts.get_core())[column];
            if (!outermost[leg] || distance > std::abs(outermost[leg]->get_coordinates()[0] - columns[column].get_coordinates()[0])) {
                outermost[leg] = section;
            }
        }
        REQUIRE(outermost[0]);
        REQUIRE(outermost[1]);
        CHECK(outermost[0]->get_type() == ElectricalType::CONDUCTION);
        CHECK(outermost[0]->get_partial_windings()[0].get_winding() == "Secondary");
        CHECK(outermost[1]->get_type() == ElectricalType::INSULATION);

        // The second record's window is a third as tall, and its coil shorter and thinner.
        settings.reset();
        auto unequal = ringFixture("F-UI-UNEQUAL");
        auto records = unequal.get_coil().get_per_column_bobbins().value();
        auto recordWindow = [](const OpenMagnetics::BobbinDataOrNameUnion& record) {
            return std::get<OpenMagnetics::Bobbin>(record).get_processed_description()->get_winding_windows()[0];
        };
        CHECK_THAT(recordWindow(records[1]).get_height().value(), Catch::Matchers::WithinRel(recordWindow(records[0]).get_height().value() / 3, 1e-12));
        size_t firstTurns = 0, secondTurns = 0;
        const auto turnsDescription = unequal.get_coil().get_turns_description().value();
        for (const auto& turn : turnsDescription) {
            (turn.get_winding() == "Primary" ? firstTurns : secondTurns)++;
        }
        CHECK(secondTurns > 0);
        CHECK(secondTurns < firstTurns);

        // A list of formers with no flange.
        settings.reset();
        auto tube = ringFixture("F-UI-TUBE");
        for (const auto& record : tube.get_coil().get_per_column_bobbins().value()) {
            CHECK(std::get<OpenMagnetics::Bobbin>(record).get_processed_description()->get_wall_thickness() == 0);
        }

        // One coil on the second leg, on a one-window record that wraps that leg.
        settings.reset();
        auto lone = ringFixture("F-UI-B-NOSEC");
        auto loneWindows = std::get<OpenMagnetics::Bobbin>(lone.get_coil().get_bobbin()).get_processed_description()->get_winding_windows();
        REQUIRE(loneWindows.size() == 1);
        REQUIRE(loneWindows[0].get_column());
        CHECK(legOfColumn(lone.get_core())[static_cast<size_t>(loneWindows[0].get_column().value())] == 1);

        // The gapped and spaced cores carry one gap on each leg. A SUBTRACTIVE or RESIDUAL gap sits at its
        // leg's end against the plate (|y_gap - y_leg| > h / 4), where D5.1 puts it in that leg's link to
        // the plate: one in the middle half of a leg is left out of the network. F-UI-GAP's 1 mm gap is on
        // the first leg. An ADDITIVE gap is placed by its type, not its y: MKF states the spacer's at y = 0
        // (mid-leg), and on a PIECE_AND_PLATE core D5.1 puts it between each leg's tip and the plate.
        for (const auto& [id, types, lengths] : std::vector<std::tuple<std::string, std::array<GapType, 2>, std::array<double, 2>>>{
                 {"F-UI-GAP", {GapType::SUBTRACTIVE, GapType::RESIDUAL}, {0.001, Constants().residualGap}},
                 {"F-UI-SPACER", {GapType::ADDITIVE, GapType::ADDITIVE}, {0.00025, 0.00025}},
                 {"F-UI-SPACER-ELEMENT", {GapType::ADDITIVE, GapType::ADDITIVE}, {0.00025, 0.00025}}}) {
            CAPTURE(id);
            settings.reset();
            auto gapped = ringFixture(id);
            auto core = gapped.get_core();
            auto columns = core.get_processed_description()->get_columns();
            auto legs = legOfColumn(core);
            auto gaps = core.get_functional_description().get_gapping();
            REQUIRE(gaps.size() == 2);
            CHECK(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);
            std::set<size_t> gappedLegs;
            for (const auto& gap : gaps) {
                CAPTURE(magic_enum::enum_name(gap.get_type()), gap.get_length());
                REQUIRE(gap.get_coordinates());
                const auto coordinates = gap.get_coordinates().value();
                size_t nearest = 0;
                for (size_t c = 1; c < columns.size(); ++c) {
                    if (std::abs(coordinates[0] - columns[c].get_coordinates()[0]) < std::abs(coordinates[0] - columns[nearest].get_coordinates()[0])) {
                        nearest = c;
                    }
                }
                const size_t leg = legs[nearest];
                gappedLegs.insert(leg);
                CHECK(gap.get_type() == types[leg]);
                CHECK_THAT(gap.get_length(), Catch::Matchers::WithinRel(lengths[leg], 1e-12));
                if (gap.get_type() != GapType::ADDITIVE) {
                    CHECK(std::abs(coordinates[1] - columns[nearest].get_coordinates()[1]) > columns[nearest].get_height() / 4);
                }
            }
            CHECK(gappedLegs == std::set<size_t>{0, 1});
        }
        settings.reset();
        auto spaced = ringFixture("F-UI-SPACER-ELEMENT");
        size_t spacers = 0;
        const auto elements = spaced.get_core().get_geometrical_description().value();
        for (const auto& element : elements) {
            spacers += element.get_type() == CoreGeometricalDescriptionElementType::SPACER;
        }
        CHECK(spacers == 2);
    }
    settings.reset();
}

TEST_CASE("Ring: network dumps of the three-leg and EP cores", "[.ring-network-dump]") {
    // T0. For each F-SHELL fixture: the network as built (one iteration, convergence not asked) and the
    // network solved to 1e-9 K, to MKF_THERMAL_DUMP_DIR. Two builds are compared with thermaldiff.py.
    auto& settings = Settings::GetInstance();
    if (!dumpDir()) {
        SUCCEED("MKF_THERMAL_DUMP_DIR is unset: nothing to write");
        return;
    }
    for (const auto& id : shellFixtureIds()) {
        settings.reset();
        dumpShell(id);
    }
    settings.reset();
}

TEST_CASE("Ring: adviser temperature scores", "[.ring-adviser-dump]") {
    // T19. Two lines per case of a fixed list, to <MKF_THERMAL_DUMP_DIR>/adviser.txt: the core adviser's
    // temperature gate on its stand-in, and the coil adviser's loss-temperature solve on a wound coil, each
    // against the adviser's own limit, with the rise and the losses it solved at. U 79/129/31 and UR
    // 35/27.5/13 are the cores of two coil-adviser cases a ring change moves (Random_9 and Random_14).
    auto& settings = Settings::GetInstance();
    auto dir = dumpDir();
    if (!dir) {
        SUCCEED("MKF_THERMAL_DUMP_DIR is unset: nothing to write");
        return;
    }
    std::ofstream out(dir.value() / "adviser.txt");
    out << "# adviser\n";
    for (const auto& adviserCase : kAdviserCases) {
        for (const std::string stage : {"core-stage", "coil-stage"}) {
            settings.reset();
            out << "core\t" << adviserCase.shape << "\t" << stage << "\t" << number(adviserCase.peakToPeak) << " A";
            try {
                out << (stage == "core-stage" ? coreStageLine(adviserCase) : coilStageLine(adviserCase));
            }
            catch (const std::exception& e) {
                out << refusalFields(e);
            }
            out << "\n";
        }
    }
    settings.reset();
}

// ---------------------------------------------------------------------------------------------
// The ring core (spec D3, D4, D5.1, D5.8): closed forms the tests compute themselves
// ---------------------------------------------------------------------------------------------

namespace {

using Catch::Matchers::WithinRel;

// The ring's core as spec D2 describes it, read from the processed core: legs by x (0 = lower x).
struct RingCoreExpected {
    std::array<size_t, 2> column{};
    std::array<double, 2> axisX{}, width{}, depth{}, height{}, area{};
    std::array<bool, 2> isRound{};
    double coreWidth = 0, coreDepth = 0, coreHeight = 0, windowHeight = 0;
    double topYoke = 0, bottomYoke = 0, topYokeY = 0, bottomYokeY = 0, xMid = 0;
};

RingCoreExpected ringCoreExpected(const OpenMagnetics::Core& core) {
    RingCoreExpected e;
    auto processed = core.get_processed_description().value();
    auto columns = processed.get_columns();
    REQUIRE(columns.size() == 2);
    const size_t lower = columns[0].get_coordinates()[0] <= columns[1].get_coordinates()[0] ? 0 : 1;
    for (size_t rank = 0; rank < 2; ++rank) {
        const size_t index = rank == 0 ? lower : 1 - lower;
        const auto& column = columns[index];
        e.column[rank] = index;
        e.axisX[rank] = column.get_coordinates()[0];
        e.width[rank] = column.get_width();
        e.depth[rank] = column.get_depth();
        e.height[rank] = column.get_height();
        e.area[rank] = column.get_area();
        e.isRound[rank] = column.get_shape() == ColumnShape::ROUND;
    }
    e.coreWidth = processed.get_width();
    e.coreDepth = processed.get_depth();
    e.coreHeight = processed.get_height();
    e.windowHeight = processed.get_winding_windows()[0].get_height().value();
    const double yokes = e.coreHeight - e.height[0];
    e.topYoke = e.bottomYoke = yokes / 2.0;
    if (core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE) {
        auto dimensions = OpenMagnetics::flatten_dimensions(core.resolve_shape().get_dimensions().value());
        if (dimensions.contains("B2")) {
            e.topYoke = dimensions["B2"];
            e.bottomYoke = yokes - dimensions["B2"];
        }
    }
    e.topYokeY = (e.windowHeight + e.topYoke) / 2.0;
    e.bottomYokeY = -(e.windowHeight + e.bottomYoke) / 2.0;
    e.xMid = (e.axisX[0] - e.width[0] / 2.0 + e.axisX[1] + e.width[1] / 2.0) / 2.0;
    return e;
}

// D4: each node's share of the core loss, by area x path x (Ae / area)^2.5. Order: leg 0, leg 1, top, bottom.
std::array<double, 4> ringLossShares(const OpenMagnetics::Core& core, const RingCoreExpected& e) {
    auto effective = core.get_processed_description()->get_effective_parameters();
    const double ae = effective.get_effective_area();
    double yokePath = (effective.get_effective_length() - e.height[0] - e.height[1]) / 2.0;
    if (!(yokePath > 0)) yokePath = e.coreWidth;
    auto w = [&](double area, double path) { return area * path * std::pow(ae / area, 2.5); };
    std::array<double, 4> weights = {w(e.area[0], e.height[0]), w(e.area[1], e.height[1]),
                                     w(e.topYoke * e.coreDepth, yokePath), w(e.bottomYoke * e.coreDepth, yokePath)};
    const double total = weights[0] + weights[1] + weights[2] + weights[3];
    for (auto& weight : weights) weight /= total;
    return weights;
}

// D5.1: the gap terms in series with each leg-to-yoke link, [leg][0 = top, 1 = bottom].
std::array<std::array<double, 2>, 2> ringGapTerms(const OpenMagnetics::Core& core, const RingCoreExpected& e, double ambient) {
    const double kAir = FluidProperties::getAirProperties(ambient + ThermalDefaults::kConvection_InitialDeltaT / 2.0).thermalConductivity;
    std::array<std::array<double, 2>, 2> terms{};
    for (const auto& gap : core.get_functional_description().get_gapping()) {
        REQUIRE(gap.get_coordinates());
        const auto c = gap.get_coordinates().value();
        const size_t leg = std::abs(c[0] - e.axisX[0]) <= std::abs(c[0] - e.axisX[1]) ? 0 : 1;
        const bool isPlateSpacer = gap.get_type() == GapType::ADDITIVE && core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE;
        if (!isPlateSpacer && (gap.get_type() == GapType::ADDITIVE || std::abs(c[1]) <= e.height[leg] / 4.0)) continue;
        const size_t side = isPlateSpacer || c[1] > 0 ? 0 : 1;
        double k = kAir;
        if (isPlateSpacer) {
            std::string material = OpenMagnetics::Defaults().defaultSpacerMaterial;
            if (auto elements = core.get_geometrical_description()) {
                double best = std::numeric_limits<double>::max();
                for (const auto& element : *elements) {
                    if (element.get_type() != CoreGeometricalDescriptionElementType::SPACER || !element.get_insulation_material()) continue;
                    if (std::abs(element.get_coordinates()[0] - e.axisX[leg]) < best) {
                        best = std::abs(element.get_coordinates()[0] - e.axisX[leg]);
                        material = std::get<std::string>(element.get_insulation_material().value());
                    }
                }
            }
            k = OpenMagnetics::resolve_bobbin_material_thermal_conductivity(OpenMagnetics::find_insulation_material_by_name(material)).value;
        }
        terms[leg][side] += gap.get_length() / (k * e.area[leg]);
    }
    return terms;
}

size_t nodeNamed(const std::vector<ThermalNetworkNode>& nodes, const std::string& name) {
    for (size_t i = 0; i < nodes.size(); ++i) {
        if (nodes[i].name == name) return i;
    }
    FAIL("no node named " << name);
    return nodes.size();
}

bool isCoreNode(const ThermalNetworkNode& node) {
    return node.part == ThermalNodePartType::CORE_LATERAL_COLUMN || node.part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
           node.part == ThermalNodePartType::CORE_TOP_YOKE || node.part == ThermalNodePartType::CORE_BOTTOM_YOKE;
}

bool isConvection(const ThermalResistanceElement& r) {
    return r.type == HeatTransferType::NATURAL_CONVECTION || r.type == HeatTransferType::FORCED_CONVECTION;
}

TemperatureConfig coreOnlyConfig() {
    TemperatureConfig config;
    config.coreOnly = true;
    return config;
}

// T1 on a bare ring: nodes, powers, links and exterior of the solved network against the closed forms.
void checkBareRingCore(const std::string& id, double coreLoss) {
    INFO(id);
    auto magnetic = ringFixture(id);
    const auto core = magnetic.get_core();
    const auto e = ringCoreExpected(core);
    const auto base = coreOnlyConfig();
    auto solved = ringSolve(magnetic, coreLoss, 0, base);
    const auto& nodes = solved.nodes;

    // D3: column 0, top yoke, bottom yoke, the other leg, then the ambient; both legs lateral, full depth.
    REQUIRE(nodes.size() == 5);
    const size_t first = e.column[0] == 0 ? 0 : 1;
    CHECK(nodes[0].name == "Core_Column_" + std::to_string(e.column[first]));
    CHECK(nodes[1].name == "Core_Top_Yoke");
    CHECK(nodes[2].name == "Core_Bottom_Yoke");
    CHECK(nodes[3].name == "Core_Column_" + std::to_string(e.column[1 - first]));
    CHECK(nodes[4].part == ThermalNodePartType::AMBIENT);
    CHECK(nodes[1].part == ThermalNodePartType::CORE_TOP_YOKE);
    CHECK(nodes[2].part == ThermalNodePartType::CORE_BOTTOM_YOKE);
    std::array<size_t, 2> legIdx{};
    for (size_t leg = 0; leg < 2; ++leg) {
        legIdx[leg] = nodeNamed(nodes, "Core_Column_" + std::to_string(e.column[leg]));
        const auto& node = nodes[legIdx[leg]];
        CHECK(node.part == ThermalNodePartType::CORE_LATERAL_COLUMN);
        CHECK(node.physicalCoordinates[0] == e.axisX[leg]);
        CHECK(node.physicalCoordinates[1] == 0.0);
        CHECK_THAT(node.dimensions.depth, WithinRel(e.depth[leg], 1e-12));
    }
    const size_t top = 1, bottom = 2;
    CHECK_THAT(nodes[top].physicalCoordinates[0], WithinRel(e.xMid, 1e-12));
    CHECK_THAT(nodes[top].physicalCoordinates[1], WithinRel(e.topYokeY, 1e-12));
    CHECK_THAT(nodes[bottom].physicalCoordinates[1], WithinRel(e.bottomYokeY, 1e-12));
    CHECK_THAT(nodes[top].dimensions.depth, WithinRel(e.coreDepth, 1e-12));

    // D4: the loss split.
    const auto shares = ringLossShares(core, e);
    CHECK_THAT(nodes[legIdx[0]].powerDissipation, WithinRel(coreLoss * shares[0], 1e-12));
    CHECK_THAT(nodes[legIdx[1]].powerDissipation, WithinRel(coreLoss * shares[1], 1e-12));
    CHECK_THAT(nodes[top].powerDissipation, WithinRel(coreLoss * shares[2], 1e-12));
    CHECK_THAT(nodes[bottom].powerDissipation, WithinRel(coreLoss * shares[3], 1e-12));

    // D5.1: four leg-to-yoke links, with the gaps and spacers in series.
    const double k = OpenMagnetics::resolve_core_material_heat_conductivity(OpenMagnetics::Core(core).resolve_material()).value;
    const auto gaps = ringGapTerms(core, e, base.ambientTemperature);
    if (id == "F-UI-GAP" || id == "F-UI-SPACER" || id == "F-UI-SPACER-ELEMENT") {
        CHECK(gaps[0][0] > 0);   // the gap under test sits at the plate, in series with the top link
    }
    size_t conductionLinks = 0;
    for (const auto& r : solved.resistances) {
        if (r.type == HeatTransferType::CONDUCTION) ++conductionLinks;
    }
    CHECK(conductionLinks == 4);
    for (size_t leg = 0; leg < 2; ++leg) {
        for (size_t side = 0; side < 2; ++side) {
            const double thickness = side == 0 ? e.topYoke : e.bottomYoke;
            const double expected = (e.height[leg] / 2.0 + thickness / 2.0) / (k * e.area[leg]) +
                                    std::abs(e.axisX[leg] - e.xMid) / (k * thickness * e.coreDepth) + gaps[leg][side];
            size_t found = 0;
            for (const auto& r : solved.resistances) {
                if (r.type != HeatTransferType::CONDUCTION || r.nodeFromId != legIdx[leg] || r.nodeToId != (side == 0 ? top : bottom)) continue;
                ++found;
                CHECK(r.quadrantFrom == (side == 0 ? ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT));
                CHECK(r.quadrantTo == (side == 0 ? ThermalNodeFace::TANGENTIAL_RIGHT : ThermalNodeFace::TANGENTIAL_LEFT));
                CHECK_THAT(r.resistance, WithinRel(expected, 1e-12));
            }
            CHECK(found == 1);
        }
    }

    // D5.8: the exterior areas; after the solve each film is the solver's own at the node's temperature.
    std::map<std::pair<size_t, ThermalNodeFace>, double> expectedAreas;
    expectedAreas[{top, ThermalNodeFace::TANGENTIAL_LEFT}] = e.coreWidth * e.coreDepth;
    expectedAreas[{top, ThermalNodeFace::RADIAL_OUTER}] = 2.0 * (e.coreWidth + e.coreDepth) * e.topYoke;
    expectedAreas[{bottom, ThermalNodeFace::TANGENTIAL_RIGHT}] = e.coreWidth * e.coreDepth;
    expectedAreas[{bottom, ThermalNodeFace::RADIAL_OUTER}] = 2.0 * (e.coreWidth + e.coreDepth) * e.bottomYoke;
    for (size_t leg = 0; leg < 2; ++leg) {
        const double roomRim = e.isRound[leg] ? std::numbers::pi * e.width[leg] / 2.0 : e.depth[leg] + 2.0 * e.width[leg];
        expectedAreas[{legIdx[leg], ThermalNodeFace::RADIAL_OUTER}] = roomRim * e.windowHeight;
    }
    const size_t ambientIdx = nodes.size() - 1;
    size_t convections = 0, radiations = 0;
    for (const auto& r : solved.resistances) {
        if (r.type == HeatTransferType::CONDUCTION) continue;
        REQUIRE(r.nodeToId == ambientIdx);
        REQUIRE(isCoreNode(nodes[r.nodeFromId]));
        const double tNode = nodes[r.nodeFromId].temperature;
        if (isConvection(r)) {
            ++convections;
            auto expectedArea = expectedAreas.find({r.nodeFromId, r.quadrantFrom});
            REQUIRE(expectedArea != expectedAreas.end());
            CHECK_THAT(r.area, WithinRel(expectedArea->second, 1e-12));
            const double h = ThermalResistance::calculateNaturalConvectionCoefficient(tNode, base.ambientTemperature, e.coreHeight,
                                                                                      SurfaceOrientation::VERTICAL);
            CHECK_THAT(r.resistance * r.area, WithinRel(1.0 / h, 1e-9));
        } else {
            REQUIRE(r.type == HeatTransferType::RADIATION);
            ++radiations;
            const double h = ThermalResistance::calculateRadiationCoefficient(tNode, base.ambientTemperature, base.surfaceEmissivity);
            CHECK_THAT(r.resistance * r.area, WithinRel(1.0 / h, 1e-9));
        }
    }
    CHECK(convections == expectedAreas.size());
    CHECK(radiations == expectedAreas.size());
    CHECK_THAT(solved.heatToAmbient, WithinRel(solved.injected, 0.02));
}

}  // namespace

TEST_CASE("Ring: bare core parts", "[temperature][ring-network]") {
    // T1 (bare), T8 (names on a bare ring): a core-only ring of every two-leg family.
    auto& settings = Settings::GetInstance();
    for (const std::string id : {"F-UI-A", "F-U1", "F-UR", "F-UT", "F-C", "F-UI-GAP", "F-UI-SPACER", "F-UI-SPACER-ELEMENT"}) {
        settings.reset();
        checkBareRingCore(id, 2.0);
    }
    settings.reset();
}

TEST_CASE("Ring: an E core keeps its concentric nodes", "[temperature][ring-network]") {
    // T8: the ring network runs on the two-leg families only; a core-only E core keeps its centre column.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto fixture = shellFixture("F-SHELL-E");
    auto solved = ringSolve(fixture.magnetic, 1.0, 0, coreOnlyConfig());
    CHECK(solved.nodes[nodeNamed(solved.nodes, "Core_Column_0")].part == ThermalNodePartType::CORE_CENTRAL_COLUMN);
    settings.reset();
}

TEST_CASE("Ring: heatsink and cold plate on a bare ring", "[temperature][ring-network]") {
    // T11: the heatsink sits on the top yoke's plate, the cold plate under the bottom yoke's, each over
    // coreWidth x coreDepth; the heat still balances.
    auto& settings = Settings::GetInstance();
    for (const bool isHeatsink : {true, false}) {
        settings.reset();
        auto magnetic = ringFixture("F-UI-A");
        const auto e = ringCoreExpected(magnetic.get_core());
        MAS::Cooling cooling;
        if (isHeatsink) {
            cooling.set_thermal_resistance(2.5);
        } else {
            cooling.set_maximum_temperature(40.0);
        }
        cooling.set_interface_thermal_resistance(3.0);
        cooling.set_interface_thickness(0.0001);
        MAS::Dimensions dimensions;
        dimensions.set_width(0.1);
        dimensions.set_height(0.1);
        dimensions.set_depth(0.02);
        cooling.set_dimensions(dimensions);
        auto base = coreOnlyConfig();
        base.masCooling = cooling;
        auto solved = ringSolve(magnetic, 2.0, 0, base);
        const size_t sink = nodeNamed(solved.nodes, isHeatsink ? "Heatsink" : "ColdPlate");
        const size_t yoke = nodeNamed(solved.nodes, isHeatsink ? "Core_Top_Yoke" : "Core_Bottom_Yoke");
        size_t contacts = 0;
        for (const auto& r : solved.resistances) {
            if (!((r.nodeFromId == sink && r.nodeToId == yoke) || (r.nodeFromId == yoke && r.nodeToId == sink))) continue;
            ++contacts;
            CHECK_THAT(r.area, WithinRel(e.coreWidth * e.coreDepth, 1e-12));
        }
        CHECK(contacts == 1);
        CHECK_THAT(solved.heatToAmbient, WithinRel(solved.injected, 0.02));
    }
    settings.reset();
}

TEST_CASE("Ring: a core-only sentinel ring", "[temperature][ring-network]") {
    // T17: the cross-referencer's stand-in (no bobbin, no wire, no layout) solves core-only on the ring network.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-SENTINEL");
    RingSolved solved;
    REQUIRE_NOTHROW(solved = ringSolve(magnetic, 2.0, 0, coreOnlyConfig()));
    CHECK(solved.nodes[nodeNamed(solved.nodes, "Core_Column_0")].part == ThermalNodePartType::CORE_LATERAL_COLUMN);
    CHECK(solved.nodes[nodeNamed(solved.nodes, "Core_Column_1")].part == ThermalNodePartType::CORE_LATERAL_COLUMN);
    CHECK_THAT(solved.heatToAmbient, WithinRel(solved.injected, 0.02));
    settings.reset();
}

TEST_CASE("Ring: radiation off on a bare ring", "[temperature][ring-network]") {
    // T18: with includeRadiation off, the ring network holds no radiation resistor.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-A");
    auto base = coreOnlyConfig();
    base.includeRadiation = false;
    auto solved = ringSolve(magnetic, 2.0, 0, base);
    for (const auto& r : solved.resistances) {
        CHECK(r.type != HeatTransferType::RADIATION);
    }
    CHECK_THAT(solved.heatToAmbient, WithinRel(solved.injected, 0.02));
    settings.reset();
}

// ---------------------------------------------------------------------------------------------
// One wound coil (spec D2 coil side, D5.2-D5.8)
// ---------------------------------------------------------------------------------------------

namespace {

// Spec D2, C8: the former the ring takes for a wound leg, computed here from the bobbin record.
struct FormerExpected {
    double halfWidth = 0, halfDepth = 0, wall = 0, flange = 0, bottomY = 0, topY = 0;
    double conductivity = 0;
};

FormerExpected formerExpected(const OpenMagnetics::Magnetic& magnetic, const RingCoreExpected& e, size_t leg) {
    const auto& coil = magnetic.get_coil();
    auto bobbin = std::get<OpenMagnetics::Bobbin>(coil.get_bobbin());
    auto processed = bobbin.get_processed_description().value();
    // the merged window of the leg's sections
    size_t window = 0;
    const auto sectionsDescription = coil.get_sections_description().value();
    for (const auto& section : sectionsDescription) {
        const auto w = coil.resolve_section_winding_window_index(section);
        const auto edge = processed.get_winding_windows()[w].get_column();
        if (static_cast<size_t>(edge.value_or(magnetic.get_core().get_main_column_index())) == e.column[leg]) window = w;
    }
    const auto merged = processed.get_winding_windows()[window];
    FormerExpected f;
    const double columnWidth = processed.get_column_width().value_or(processed.get_column_depth());
    const double t = processed.get_column_thickness();
    if (std::abs(std::abs(merged.get_coordinates().value()[0] - e.axisX[leg]) - merged.get_width().value() / 2.0 - columnWidth) <= 1e-6) {
        f.halfWidth = columnWidth;
        f.halfDepth = processed.get_column_depth();
    } else {
        f.halfWidth = e.width[leg] / 2.0 + t;
        f.halfDepth = e.depth[leg] / 2.0 + t;
    }
    f.wall = t;
    f.flange = processed.get_wall_thickness();
    f.bottomY = merged.get_coordinates().value()[1] - merged.get_height().value() / 2.0;
    f.topY = merged.get_coordinates().value()[1] + merged.get_height().value() / 2.0;
    std::string material = OpenMagnetics::Defaults().defaultBobbinMaterial;
    if (bobbin.get_functional_description() && bobbin.get_functional_description()->get_material()) {
        material = std::get<std::string>(bobbin.get_functional_description()->get_material().value());
    }
    f.conductivity = OpenMagnetics::resolve_bobbin_material_thermal_conductivity(OpenMagnetics::find_insulation_material_by_name(material)).value;
    return f;
}

// D5.8: the frozen film of a former's wall, at the solver's first guess.
// The air speed MAS cooling states, as its magnitude (spec D5.8: the velocity's magnitude); nullopt in still air.
std::optional<double> forcedAirSpeed(const TemperatureConfig& config) {
    if (!config.masCooling || !config.masCooling->get_velocity()) return std::nullopt;
    double sum = 0;
    const auto components = config.masCooling->get_velocity().value();
    for (double component : components) sum += component * component;
    return std::sqrt(sum);
}

// The convection film of a surface at `t` (spec D5.8): natural at the core height, mixed with forced air by
// h = (h_natural^3 + h_forced^3)^(1/3) when MAS cooling states a velocity.
double filmExpected(double t, const RingCoreExpected& e, const TemperatureConfig& config) {
    const double natural = ThermalResistance::calculateNaturalConvectionCoefficient(t, config.ambientTemperature, e.coreHeight, SurfaceOrientation::VERTICAL);
    const auto speed = forcedAirSpeed(config);
    if (!speed) return natural;
    const double forced = ThermalResistance::calculateForcedConvectionCoefficient(speed.value(), e.coreHeight, t);
    return std::cbrt(natural * natural * natural + forced * forced * forced);
}

double frozenFilmExpected(const RingCoreExpected& e, const FormerExpected& f, const TemperatureConfig& config) {
    const double t0 = config.ambientTemperature + ThermalDefaults::kConvection_InitialDeltaT;
    double h0 = filmExpected(t0, e, config);
    if (config.includeRadiation) {
        h0 += ThermalResistance::calculateRadiationCoefficient(t0, config.ambientTemperature, config.surfaceEmissivity);
    }
    return 1.0 / (1.0 + h0 * f.wall / f.conductivity);
}

bool isCoilNode(const ThermalNetworkNode& node) {
    return node.part == ThermalNodePartType::TURN || node.part == ThermalNodePartType::INSULATION_LAYER;
}

// T1 wound and T2e: the core parts of a ring with one coil; the wound leg's surface in bands.
RingSolved checkWoundRingCore(const std::string& id, size_t woundLeg, const TemperatureConfig& base = {}) {
    INFO(id);
    auto magnetic = ringFixture(id);
    const auto core = magnetic.get_core();
    const auto e = ringCoreExpected(core);
    auto solved = ringSolve(magnetic, 2.0, 0.01, base);
    const auto& nodes = solved.nodes;
    // T2a: the power the network holds is the config's, core plus every turn's.
    const double configured = 2.0 + 0.01 * static_cast<double>(magnetic.get_coil().get_turns_description()->size());
    CHECK_THAT(solved.injected, WithinRel(configured, 1e-9));
    const size_t first = e.column[0] == 0 ? 0 : 1;
    CHECK(nodes[0].name == "Core_Column_" + std::to_string(e.column[first]));
    CHECK(nodes[1].name == "Core_Top_Yoke");
    CHECK(nodes[2].name == "Core_Bottom_Yoke");
    CHECK(nodes[3].name == "Core_Column_" + std::to_string(e.column[1 - first]));
    CHECK(nodes.back().part == ThermalNodePartType::AMBIENT);
    std::array<size_t, 2> legIdx{};
    for (size_t leg = 0; leg < 2; ++leg) legIdx[leg] = nodeNamed(nodes, "Core_Column_" + std::to_string(e.column[leg]));
    const auto shares = ringLossShares(core, e);
    CHECK_THAT(nodes[legIdx[0]].powerDissipation, WithinRel(2.0 * shares[0], 1e-12));
    CHECK_THAT(nodes[legIdx[1]].powerDissipation, WithinRel(2.0 * shares[1], 1e-12));
    CHECK_THAT(nodes[1].powerDissipation, WithinRel(2.0 * shares[2], 1e-12));
    CHECK_THAT(nodes[2].powerDissipation, WithinRel(2.0 * shares[3], 1e-12));
    for (const auto& node : nodes) {
        CHECK(node.name.rfind("Bobbin_", 0) == std::string::npos);
        CHECK(node.part != ThermalNodePartType::CORE_CENTRAL_COLUMN);
        if (isCoilNode(node)) {
            REQUIRE(node.woundColumnIndex);
            CHECK(node.woundColumnIndex.value() == e.column[woundLeg]);
        }
    }
    // D5.1 links between core nodes: as on the bare ring.
    const double k = OpenMagnetics::resolve_core_material_heat_conductivity(OpenMagnetics::Core(core).resolve_material()).value;
    const auto gaps = ringGapTerms(core, e, base.ambientTemperature);
    for (size_t leg = 0; leg < 2; ++leg) {
        for (size_t side = 0; side < 2; ++side) {
            const double thickness = side == 0 ? e.topYoke : e.bottomYoke;
            const double expected = (e.height[leg] / 2.0 + thickness / 2.0) / (k * e.area[leg]) +
                                    std::abs(e.axisX[leg] - e.xMid) / (k * thickness * e.coreDepth) + gaps[leg][side];
            size_t found = 0;
            for (const auto& r : solved.resistances) {
                if (r.type != HeatTransferType::CONDUCTION || r.nodeFromId != legIdx[leg] || r.nodeToId != (side == 0 ? 1u : 2u)) continue;
                ++found;
                CHECK_THAT(r.resistance, WithinRel(expected, 1e-12));
            }
            CHECK(found == 1);
        }
    }
    // D5.8: yokes as on the bare ring; the bare leg roomRim x windowHeight; the wound leg in bands.
    const auto former = formerExpected(magnetic, e, woundLeg);
    double coilLow = std::numeric_limits<double>::max(), coilHigh = -coilLow;
    for (const auto& node : nodes) {
        if (!isCoilNode(node)) continue;
        coilLow = std::min(coilLow, node.physicalCoordinates[1] - node.dimensions.height / 2.0);
        coilHigh = std::max(coilHigh, node.physicalCoordinates[1] + node.dimensions.height / 2.0);
    }
    const double formerSpan = std::min(former.topY - former.bottomY + 2.0 * former.flange, e.windowHeight);
    const double coilSpan = std::min(coilHigh - coilLow, formerSpan);
    const double f = frozenFilmExpected(e, former, base);
    std::vector<double> legAreas[2], foundLegAreas[2];
    for (size_t leg = 0; leg < 2; ++leg) {
        const double roomRim = e.isRound[leg] ? std::numbers::pi * e.width[leg] / 2.0 : e.depth[leg] + 2.0 * e.width[leg];
        if (leg != woundLeg) {
            legAreas[leg].push_back(roomRim * e.windowHeight);
        } else {
            for (double area : {(formerSpan - coilSpan) * roomRim * f, (e.windowHeight - formerSpan) * roomRim}) {
                if (area > 0) legAreas[leg].push_back(area);
            }
        }
    }
    const size_t ambientIdx = nodes.size() - 1;
    for (const auto& r : solved.resistances) {
        if (!isCoreNode(nodes[r.nodeFromId]) || r.nodeToId != ambientIdx || !isConvection(r)) continue;
        CHECK(r.type == (forcedAirSpeed(base) ? HeatTransferType::FORCED_CONVECTION : HeatTransferType::NATURAL_CONVECTION));
        CHECK_THAT(r.resistance * r.area, WithinRel(1.0 / filmExpected(nodes[r.nodeFromId].temperature, e, base), 1e-9));
        for (size_t leg = 0; leg < 2; ++leg) {
            if (r.nodeFromId == legIdx[leg]) foundLegAreas[leg].push_back(r.area);
        }
    }
    for (size_t leg = 0; leg < 2; ++leg) {
        std::sort(legAreas[leg].begin(), legAreas[leg].end());
        std::sort(foundLegAreas[leg].begin(), foundLegAreas[leg].end());
        REQUIRE(foundLegAreas[leg].size() == legAreas[leg].size());
        for (size_t i = 0; i < legAreas[leg].size(); ++i) CHECK_THAT(foundLegAreas[leg][i], WithinRel(legAreas[leg][i], 1e-9));
    }
    // T2a: heat to ambient.
    CHECK_THAT(solved.heatToAmbient, WithinRel(solved.injected, 0.02));
    return solved;
}

double hottestCoil(const RingSolved& solved) {
    double t = -1e9;
    for (const auto& node : solved.nodes) {
        if (isCoilNode(node)) t = std::max(t, node.temperature);
    }
    return t;
}

}  // namespace

TEST_CASE("Ring: one coil, core parts and leg bands", "[temperature][ring-network]") {
    // T1 (wound), T2a, T2e, T8: one coil on either leg of every family.
    auto& settings = Settings::GetInstance();
    for (const auto& [id, leg] : std::vector<std::pair<std::string, size_t>>{
             {"F-UI-A", 0}, {"F-UI-B", 1}, {"F-U1", 0}, {"F-UR", 0}, {"F-UT", 0}, {"F-C", 0}, {"F-UI-GAP", 0}, {"F-UI-SPACER", 0}}) {
        settings.reset();
        checkWoundRingCore(id, leg);
    }
    settings.reset();
}

TEST_CASE("Ring: one coil, tags, wraps and order", "[temperature][ring-network]") {
    // T2b, T2c, T2f on F-UI-A: every turn and tape carries its leg, turn nodes follow turnsDescription, each wrap
    // is the copper's length; the wound leg is hotter than the bare one and the coldest turn is above ambient.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-A");
    auto solved = ringSolve(magnetic, 2.0, 0.01);
    const auto turns = magnetic.get_coil().get_turns_description().value();
    size_t t = 0;
    double coldestTurn = std::numeric_limits<double>::max();
    for (const auto& node : solved.nodes) {
        if (node.part != ThermalNodePartType::TURN) continue;
        REQUIRE(t < turns.size());
        CHECK(node.name == turns[t].get_name());
        CHECK(node.woundColumnIndex.value() == 0);
        CHECK_THAT(node.getQuadrant(ThermalNodeFace::TANGENTIAL_LEFT)->length, WithinRel(turns[t].get_length(), 1e-6));
        coldestTurn = std::min(coldestTurn, node.temperature);
        ++t;
    }
    CHECK(t == turns.size());
    const double leg0 = solved.nodes[nodeNamed(solved.nodes, "Core_Column_0")].temperature;
    const double leg1 = solved.nodes[nodeNamed(solved.nodes, "Core_Column_1")].temperature;
    CHECK(leg0 > leg1);
    CHECK(coldestTurn > 25.0);
    settings.reset();
}

TEST_CASE("Ring: one coil mirrored onto the other leg", "[temperature][ring-network]") {
    // T2g: F-UI-B is F-UI-A on leg 1. The legs and the hottest turn swap; each yoke equals itself.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto a = ringSolve(ringFixture("F-UI-A"), 2.0, 0.01);
    settings.reset();
    auto b = ringSolve(ringFixture("F-UI-B"), 2.0, 0.01);
    auto temperatureOf = [](const RingSolved& s, const std::string& name) { return s.nodes[nodeNamed(s.nodes, name)].temperature; };
    CHECK_THAT(temperatureOf(a, "Core_Column_0"), WithinRel(temperatureOf(b, "Core_Column_1"), 1e-6));
    CHECK_THAT(temperatureOf(a, "Core_Column_1"), WithinRel(temperatureOf(b, "Core_Column_0"), 1e-6));
    CHECK_THAT(temperatureOf(a, "Core_Top_Yoke"), WithinRel(temperatureOf(b, "Core_Top_Yoke"), 1e-6));
    CHECK_THAT(temperatureOf(a, "Core_Bottom_Yoke"), WithinRel(temperatureOf(b, "Core_Bottom_Yoke"), 1e-6));
    CHECK_THAT(hottestCoil(a), WithinRel(hottestCoil(b), 1e-6));
    settings.reset();
}

TEST_CASE("Ring: one coil without sections", "[temperature][ring-network]") {
    // T2h: F-U1-NOSEC builds F-U1's network; F-UI-B-NOSEC tags every turn and tape to leg 1.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto withSections = ringSolve(ringFixture("F-U1"), 2.0, 0.01);
    settings.reset();
    auto without = ringSolve(ringFixture("F-U1-NOSEC"), 2.0, 0.01);
    REQUIRE(withSections.nodes.size() == without.nodes.size());
    CHECK(withSections.resistances.size() == without.resistances.size());
    for (size_t i = 0; i < without.nodes.size(); ++i) {
        CHECK(without.nodes[i].name == withSections.nodes[i].name);
        CHECK_THAT(without.nodes[i].temperature, WithinRel(withSections.nodes[i].temperature, 1e-9));
    }
    settings.reset();
    auto lone = ringSolve(ringFixture("F-UI-B-NOSEC"), 2.0, 0.01);
    size_t coilNodes = 0;
    for (const auto& node : lone.nodes) {
        if (!isCoilNode(node)) continue;
        ++coilNodes;
        CHECK(node.woundColumnIndex.value() == 1);
    }
    CHECK(coilNodes > 0);
    CHECK_THAT(lone.heatToAmbient, WithinRel(lone.injected, 0.02));
    settings.reset();
}

TEST_CASE("Ring: list with leg 1 bare", "[temperature][ring-network]") {
    // A bobbin list whose second element carries no winding: the heat balances, nothing links to a leg-1 coil, and
    // the network equals F-UI-A's, whose scalar record gives leg 0 the same former.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto scalar = ringFixture("F-UI-A");
    const auto core = scalar.get_core();
    json quick = uiQuickBobbin(core);
    json firstRecord = bobbinWithOneWindow(quick, 0);
    json secondRecord = mirroredBobbin(firstRecord, sumOfLegAxes(core), secondLegColumn(quick));
    json coil = toJson(scalar.get_coil());
    coil["bobbin"] = json::array({firstRecord, secondRecord});
    auto listed = assemble(core, coil);
    auto onList = ringSolve(listed, 2.0, 0.01);
    CHECK_THAT(onList.heatToAmbient, WithinRel(onList.injected, 0.02));
    for (const auto& node : onList.nodes) {
        if (isCoilNode(node)) CHECK(node.woundColumnIndex.value() == 0);
    }
    settings.reset();
    auto onScalar = ringSolve(scalar, 2.0, 0.01);
    REQUIRE(onList.nodes.size() == onScalar.nodes.size());
    for (size_t i = 0; i < onList.nodes.size(); ++i) {
        CHECK_THAT(onList.nodes[i].temperature, WithinRel(onScalar.nodes[i].temperature, 1e-9));
    }
    settings.reset();
}

TEST_CASE("Ring: repeat solve is bit-equal", "[temperature][ring-network]") {
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-A");
    auto first = ringSolve(magnetic, 2.0, 0.01);
    auto second = ringSolve(magnetic, 2.0, 0.01);
    REQUIRE(first.nodes.size() == second.nodes.size());
    for (size_t i = 0; i < first.nodes.size(); ++i) {
        CHECK(first.nodes[i].temperature == second.nodes[i].temperature);
    }
    settings.reset();
}

TEST_CASE("Ring: formers and coil ends", "[temperature][ring-network]") {
    // T5, T6: each coil-to-leg link carries the former's wall in series; each coil-end link lands on a yoke node, with
    // the flange in series on a flanged former. No Bobbin_ node.
    auto& settings = Settings::GetInstance();
    for (const std::string id : {"F-UI-A", "F-U1", "F-UR"}) {
        INFO(id);
        settings.reset();
        auto magnetic = ringFixture(id);
        const auto e = ringCoreExpected(magnetic.get_core());
        const auto former = formerExpected(magnetic, e, 0);
        auto solved = ringSolve(magnetic, 2.0, 0.01);
        const size_t leg0 = nodeNamed(solved.nodes, "Core_Column_" + std::to_string(e.column[0]));
        size_t toLeg = 0, toYokes = 0;
        for (const auto& r : solved.resistances) {
            if (r.type != HeatTransferType::CONDUCTION || !isCoilNode(solved.nodes[r.nodeFromId])) continue;
            const auto& to = solved.nodes[r.nodeToId];
            if (r.nodeToId == leg0) {
                ++toLeg;
                CHECK(r.quadrantFrom == ThermalNodeFace::RADIAL_INNER);
                CHECK(r.resistance > former.wall / (former.conductivity * r.area));
            }
            if (to.part == ThermalNodePartType::CORE_TOP_YOKE || to.part == ThermalNodePartType::CORE_BOTTOM_YOKE) {
                ++toYokes;
                CHECK(r.resistance > former.flange / (former.conductivity * r.area));
                CHECK(r.quadrantFrom == (to.part == ThermalNodePartType::CORE_TOP_YOKE ? ThermalNodeFace::TANGENTIAL_LEFT
                                                                                       : ThermalNodeFace::TANGENTIAL_RIGHT));
            }
        }
        CHECK(toLeg > 0);
        CHECK(toYokes > 0);
    }
    settings.reset();
}

TEST_CASE("Ring: refusals", "[temperature][ring-network]") {
    // T7: a coil with no sections description is refused (R1). A coil on each leg kept today's refusal only between
    // S3 and S4 (C52); since S4 it solves.
    auto& settings = Settings::GetInstance();
    settings.reset();
    REQUIRE_NOTHROW(ringSolve(ringFixture("F-UI-AB"), 2.0, 0.01));
    settings.reset();
    auto magnetic = ringFixture("F-UI-A");
    json coil = toJson(magnetic.get_coil());
    coil.erase("sectionsDescription");
    auto noSections = assemble(magnetic.get_core(), coil);
    TemperatureConfig config = lossConfig(noSections, 2.0, {}, {});
    try {
        Temperature(noSections, config).calculateTemperatures();
        FAIL("a coil with no sections description was solved");
    }
    catch (const InvalidInputException& e) {
        CHECK(e.code() == ErrorCode::INVALID_COIL_CONFIGURATION);
    }
    settings.reset();
}

TEST_CASE("Ring: radiation off on a wound ring", "[temperature][ring-network]") {
    // T18 wound: no radiation resistor, and the wound leg's film computed without radiation.
    auto& settings = Settings::GetInstance();
    settings.reset();
    TemperatureConfig base;
    base.includeRadiation = false;
    auto solved = checkWoundRingCore("F-UI-A", 0, base);
    for (const auto& r : solved.resistances) {
        CHECK(r.type != HeatTransferType::RADIATION);
    }
    settings.reset();
}

// ---------------------------------------------------------------------------------------------
// The ring's coil links in closed form (spec D8.2 T2d, T5, T6) and its guards (T7)
// ---------------------------------------------------------------------------------------------

namespace {

double gapAir(double ambient) {
    return FluidProperties::getAirProperties(ambient + ThermalDefaults::kConvection_InitialDeltaT / 2.0).thermalConductivity;
}

double wrapAt(double radius, const FormerExpected& f, bool isRound) {
    return ThermalNetworkNode::computeTurnLengthAtRadius(radius, isRound ? ColumnShape::ROUND : ColumnShape::RECTANGULAR, f.halfWidth, f.halfDepth);
}

// The film of a turn as the air thickness with its resistance (Temperature::surfaceFilm for a solid wire).
double enamelAsAir(OpenMagnetics::Magnetic& magnetic, size_t windingIndex, double kAir) {
    auto wire = magnetic.get_mutable_coil().resolve_wire(windingIndex);
    auto coating = wire.resolve_coating();
    if (!coating || (coating->get_type() && coating->get_type().value() == InsulationWireCoatingType::BARE)) return 0.0;
    return OpenMagnetics::Wire::get_coating_thickness(coating.value()) * kAir /
           OpenMagnetics::Wire::get_coating_thermal_conductivity(coating.value());
}

// Rface of a round turn (D5 symbols): a cylinder of outer radius r facing a plane across `gap`, over `length` of wrap.
double roundFaceResistance(double r, double gap, double filmAsAir, double kAir, double length, double share) {
    const double a = r + gap + filmAsAir;
    const double integral = -std::numbers::pi + 4.0 * a / std::sqrt(a * a - r * r) * std::atan(std::sqrt((a + r) / (a - r)));
    return 1.0 / (kAir * length * share * integral);
}

// D5.4's end-face clip, in closed form for the fixtures' formers: the share of the wrap of radius r about leg `leg` that
// lies inside the plan rectangle planMinX..planMaxX x |z| <= coreDepth / 2.
double endClip(const RingCoreExpected& e, size_t leg, const FormerExpected& f, bool isRound, double r) {
    const double sign = leg == 0 ? 1.0 : -1.0;
    const double planMinX = e.axisX[0] - e.width[0] / 2.0, planMaxX = e.axisX[1] + e.width[1] / 2.0;
    // in the leg's own frame, x measured toward the window
    const double toWindow = sign > 0 ? planMaxX - e.axisX[leg] : e.axisX[leg] - planMinX;
    const double toRoom = sign > 0 ? e.axisX[leg] - planMinX : planMaxX - e.axisX[leg];
    const double halfDepth = e.coreDepth / 2.0;
    if (isRound) {
        REQUIRE(r <= toWindow);
        const double alpha = std::asin(std::min(1.0, halfDepth / r));
        const double beta = std::acos(std::min(1.0, toRoom / r));
        return r * (2.0 * alpha + 2.0 * std::max(0.0, alpha - beta)) / wrapAt(r, f, true);
    }
    // A rectangular former at least as deep as the core: only the two straight runs along z can lie inside, each over
    // the whole core depth; corners and end runs sit at |z| >= halfDepth.
    REQUIRE(f.halfDepth >= halfDepth);
    const double runX = f.halfWidth + (r - f.halfWidth);
    double inside = 0.0;
    if (runX <= toWindow) inside += e.coreDepth;
    if (runX <= toRoom) inside += e.coreDepth;
    return inside / wrapAt(r, f, false);
}

struct CoilItem {
    size_t nodeIdx;
    double x0, x1, y0, y1;
};

std::vector<CoilItem> coilItems(const std::vector<ThermalNetworkNode>& nodes) {
    std::vector<CoilItem> items;
    for (size_t i = 0; i < nodes.size(); ++i) {
        const auto& n = nodes[i];
        if (n.part != ThermalNodePartType::TURN && n.part != ThermalNodePartType::INSULATION_LAYER) continue;
        items.push_back({i, n.physicalCoordinates[0] - n.dimensions.width / 2.0, n.physicalCoordinates[0] + n.dimensions.width / 2.0,
                         n.physicalCoordinates[1] - n.dimensions.height / 2.0, n.physicalCoordinates[1] + n.dimensions.height / 2.0});
    }
    return items;
}

// The share of an item's top (isTop) or bottom face that no item beyond it along y covers.
double unshadowedEnd(const std::vector<CoilItem>& items, size_t k, bool isTop) {
    const auto& item = items[k];
    std::vector<std::pair<double, double>> cover;
    for (size_t j = 0; j < items.size(); ++j) {
        if (j == k) continue;
        const bool isBeyond = isTop ? (items[j].y1 > item.y1 || (items[j].y1 == item.y1 && j < k))
                                    : (items[j].y0 < item.y0 || (items[j].y0 == item.y0 && j < k));
        if (!isBeyond) continue;
        const double lo = std::max(items[j].x0, item.x0), hi = std::min(items[j].x1, item.x1);
        if (hi > lo) cover.push_back({lo, hi});
    }
    std::sort(cover.begin(), cover.end());
    double covered = 0, end = item.x0;
    for (const auto& [lo, hi] : cover) {
        if (hi <= end) continue;
        covered += hi - std::max(lo, end);
        end = hi;
    }
    return 1.0 - covered / (item.x1 - item.x0);
}

// Before the conducted area left it, a face's convection resistor covered convection + conducted: its exposure.
double exposureOf(const RingSolved& s, size_t nodeIdx, ThermalNodeFace face, double faceArea) {
    const size_t ambientIdx = s.nodes.size() - 1;
    double area = 0;
    for (const auto& r : s.resistances) {
        if (r.nodeFromId != nodeIdx || r.quadrantFrom != face) continue;
        if ((isConvection(r) && r.nodeToId == ambientIdx) || (r.type == HeatTransferType::CONDUCTION && isCoreNode(s.nodes[r.nodeToId]))) {
            area += r.area;
        }
    }
    return area / faceArea;
}

template <typename E>
std::string refusal(const OpenMagnetics::Magnetic& magnetic, std::optional<ErrorCode> code) {
    try {
        Temperature temperature(magnetic, lossConfig(magnetic, 2.0, {}, {}));
        temperature.calculateTemperatures();
    }
    catch (const E& e) {
        if (code) CHECK(e.code() == code.value());
        return e.what();
    }
    catch (const std::exception& e) {
        FAIL("refused with another type: " << typeName(e) << ": " << e.what());
    }
    FAIL("not refused");
    return "";
}

std::pair<OpenMagnetics::Core, json> coilOf(const std::string& id) {
    auto magnetic = ringFixture(id);
    return {magnetic.get_core(), toJson(magnetic.get_coil())};
}

json& sectionOnLeg0(json& coil, const std::string& type) {
    for (auto& section : coil["sectionsDescription"]) {
        if (section.at("type") == type && section.at("coordinates")[0].get<double>() < 0.0465) return section;
    }
    throw std::invalid_argument("no " + type + " section on leg 0");
}

// F-UI-A's coil on a two-record list whose leg-1 record holds no winding: each leg's former is its own record.
json uiListOfOne(const OpenMagnetics::Core& core, double flange) {
    json quick = uiQuickBobbin(core);
    json firstRecord = bobbinWithOneWindow(quick, 0);
    json secondRecord = mirroredBobbin(firstRecord, sumOfLegAxes(core), secondLegColumn(quick));
    firstRecord["processedDescription"]["wallThickness"] = flange;
    secondRecord["processedDescription"]["wallThickness"] = flange;
    json coil = toJson(ringFixture("F-UI-A").get_coil());
    coil["bobbin"] = json::array({firstRecord, secondRecord});
    return coil;
}

}  // namespace

TEST_CASE("Ring: window share of a single front", "[temperature][ring-network]") {
    // T2d: across the window, each front's conducted area equals D5.4's share over its runs: min(2 hd, coreDepth) x
    // the run's height on a rectangular former, 0.25 of the face on a round one (F-UR), scaled by min(1, exposed /
    // covered) as D5.5 states; on a fully exposed front exactly min(2 hd, coreDepth) x the run's height.
    auto& settings = Settings::GetInstance();
    for (const std::string id : {"F-UI-A", "F-U1", "F-UR", "F-C"}) {
        INFO(id);
        settings.reset();
        auto magnetic = ringFixture(id);
        const auto e = ringCoreExpected(magnetic.get_core());
        const auto f = formerExpected(magnetic, e, 0);
        const bool isRound = std::get<OpenMagnetics::Bobbin>(magnetic.get_coil().get_bobbin()).get_processed_description()->get_column_shape() == ColumnShape::ROUND;
        auto s = ringSolve(magnetic, 2.0, 0.01);
        const auto items = coilItems(s.nodes);
        const size_t farLeg = nodeNamed(s.nodes, "Core_Column_" + std::to_string(e.column[1]));
        // strips and runs (D5.5): the front is the item reaching furthest into the window
        std::vector<double> ys;
        for (const auto& it : items) { ys.push_back(it.y0); ys.push_back(it.y1); }
        std::sort(ys.begin(), ys.end());
        std::map<size_t, std::vector<double>> runsOf;   // front -> its runs' heights
        size_t lastFront = items.size();
        for (size_t b = 0; b + 1 < ys.size(); ++b) {
            if (ys[b + 1] - ys[b] <= 1e-7) continue;
            const double ym = (ys[b] + ys[b + 1]) / 2.0;
            size_t front = items.size();
            for (size_t k = 0; k < items.size(); ++k) {
                if (items[k].y0 < ym && ym < items[k].y1 && (front == items.size() || items[k].x1 > items[front].x1)) front = k;
            }
            if (front == items.size()) { lastFront = items.size(); continue; }
            if (front == lastFront) runsOf[front].back() += ys[b + 1] - ys[b];
            else runsOf[front].push_back(ys[b + 1] - ys[b]);
            lastFront = front;
        }
        size_t fullyExposed = 0;
        for (const auto& [k, runs] : runsOf) {
            const auto& node = s.nodes[items[k].nodeIdx];
            const double r = node.physicalCoordinates[0] - e.axisX[0];
            const double faceArea = node.dimensions.height * wrapAt(r + node.dimensions.width / 2.0, f, isRound);
            const double exposed = exposureOf(s, items[k].nodeIdx, ThermalNodeFace::RADIAL_OUTER, faceArea);
            double cover = 0;
            for (double h : runs) cover += h / node.dimensions.height;
            double expected = 0;
            for (double h : runs) {
                const double perRun = isRound ? 0.25 * faceArea * h / node.dimensions.height : std::min(2.0 * f.halfDepth, e.coreDepth) * h;
                expected += perRun * std::min(1.0, exposed / cover);
            }
            if (exposed >= 1.0 - 1e-12 && cover <= 1.0 + 1e-12) {
                ++fullyExposed;
                double plain = 0;   // the spec's own words for a fully exposed front
                for (double h : runs) plain += isRound ? 0.25 * faceArea * h / node.dimensions.height : std::min(2.0 * f.halfDepth, e.coreDepth) * h;
                CHECK_THAT(expected, WithinRel(plain, 1e-12));
            }
            double conducted = 0;
            for (const auto& link : s.resistances) {
                if (link.type == HeatTransferType::CONDUCTION && link.nodeFromId == items[k].nodeIdx && link.nodeToId == farLeg) conducted += link.area;
            }
            if (!(exposed > 0)) {
                CHECK(conducted == 0);
                continue;
            }
            CHECK_THAT(conducted, WithinRel(expected, 1e-9));
        }
        CHECK(fullyExposed > 0);
    }
    settings.reset();
}

TEST_CASE("Ring: former links in closed form", "[temperature][ring-network]") {
    // T5: each first-layer coil-to-leg link equals Rface + wall / (kp x footprint) and nothing else; a leg's own record
    // (a bobbin list) gives the same links as the scalar record's window.
    auto& settings = Settings::GetInstance();
    std::map<std::string, std::vector<double>> linksOf;
    for (const std::string id : {"F-UI-A", "F-UI-LIST-OF-ONE", "F-U1", "F-UR", "F-UT", "F-C"}) {
        INFO(id);
        settings.reset();
        auto magnetic = id == "F-UI-LIST-OF-ONE" ? [] {
            auto a = ringFixture("F-UI-A");
            return assemble(a.get_core(), uiListOfOne(a.get_core(), std::get<OpenMagnetics::Bobbin>(a.get_coil().get_bobbin()).get_processed_description()->get_wall_thickness()));
        }() : ringFixture(id);
        const auto e = ringCoreExpected(magnetic.get_core());
        const auto f = formerExpected(magnetic, e, 0);
        const bool isRound = std::get<OpenMagnetics::Bobbin>(magnetic.get_coil().get_bobbin()).get_processed_description()->get_column_shape() == ColumnShape::ROUND;
        const TemperatureConfig base;
        const double kAir = gapAir(base.ambientTemperature);
        auto s = ringSolve(magnetic, 2.0, 0.01, base);
        const size_t legIdx = nodeNamed(s.nodes, "Core_Column_" + std::to_string(e.column[0]));
        const auto items = coilItems(s.nodes);
        double firstX0 = std::numeric_limits<double>::max();
        for (const auto& it : items) firstX0 = std::min(firstX0, it.x0);
        size_t firstLayer = 0, checked = 0;
        for (const auto& it : items) {
            if (std::abs(it.x0 - firstX0) > 1e-12) continue;
            ++firstLayer;
            const auto& node = s.nodes[it.nodeIdx];
            REQUIRE(node.part == ThermalNodePartType::TURN);
            REQUIRE(node.crossSectionalShape == TurnCrossSectionalShape::ROUND);
            const double rc = node.physicalCoordinates[0] - e.axisX[0];
            const double length = wrapAt(rc - node.dimensions.width / 2.0, f, isRound);
            const double footprint = node.dimensions.height * length;
            const double gap = (it.x0 - e.axisX[0]) - f.halfWidth;
            const double expected = roundFaceResistance(node.dimensions.width / 2.0, std::max(gap, 0.0),
                                                        enamelAsAir(magnetic, node.windingIndex.value(), kAir), kAir, length, 1.0) +
                                    (f.wall > 0 ? f.wall / (f.conductivity * footprint) : 0.0);
            for (const auto& link : s.resistances) {
                if (link.type != HeatTransferType::CONDUCTION || link.nodeFromId != it.nodeIdx || link.nodeToId != legIdx) continue;
                ++checked;
                CHECK(link.quadrantFrom == ThermalNodeFace::RADIAL_INNER);
                CHECK_THAT(link.area, WithinRel(footprint, 1e-9));
                CHECK_THAT(link.resistance, WithinRel(expected, 1e-9));
                linksOf[id].push_back(link.resistance);
            }
        }
        CHECK(firstLayer > 0);
        CHECK(checked == firstLayer);
    }
    REQUIRE(linksOf["F-UI-A"].size() == linksOf["F-UI-LIST-OF-ONE"].size());
    for (size_t i = 0; i < linksOf["F-UI-A"].size(); ++i) {
        CHECK_THAT(linksOf["F-UI-LIST-OF-ONE"][i], WithinRel(linksOf["F-UI-A"][i], 1e-12));
    }
    settings.reset();
}

TEST_CASE("Ring: coil ends in closed form", "[temperature][ring-network]") {
    // T6: each coil-end link equals D5.6: Rface at the end gap over share = clip x min(unshadowed, exposed), plus the
    // flange when there is one. A bare tube's ends land at +/- windowHeight / 2 and radiate to the yoke over the same
    // area; on F-UR the end link takes the plan clip and path 1's room radiation the rest of the exposed face.
    auto& settings = Settings::GetInstance();
    for (const std::string id : {"F-U1", "F-UI-TUBE-OF-ONE", "F-UR", "F-UI-A"}) {
        INFO(id);
        settings.reset();
        const bool isTube = id == "F-UI-TUBE-OF-ONE";
        auto magnetic = isTube ? [] {
            auto a = ringFixture("F-UI-A");
            return assemble(a.get_core(), uiListOfOne(a.get_core(), 0.0));
        }() : ringFixture(id);
        const auto e = ringCoreExpected(magnetic.get_core());
        const auto f = formerExpected(magnetic, e, 0);
        if (isTube) REQUIRE(f.flange == 0.0);
        const bool isRound = std::get<OpenMagnetics::Bobbin>(magnetic.get_coil().get_bobbin()).get_processed_description()->get_column_shape() == ColumnShape::ROUND;
        const TemperatureConfig base;
        const double kAir = gapAir(base.ambientTemperature);
        auto s = ringSolve(magnetic, 2.0, 0.01, base);
        const size_t ambientIdx = s.nodes.size() - 1;
        const size_t topIdx = nodeNamed(s.nodes, "Core_Top_Yoke"), bottomIdx = nodeNamed(s.nodes, "Core_Bottom_Yoke");
        const auto items = coilItems(s.nodes);
        size_t links = 0, expectedLinks = 0, roomChecked = 0;
        for (size_t k = 0; k < items.size(); ++k) {
            const auto& node = s.nodes[items[k].nodeIdx];
            if (node.part != ThermalNodePartType::TURN) continue;
            const double r = node.physicalCoordinates[0] - e.axisX[0];
            const double length = wrapAt(r, f, isRound);
            const double faceArea = node.dimensions.width * length;
            const double clip = endClip(e, 0, f, isRound, r);
            for (const bool isTop : {true, false}) {
                const ThermalNodeFace face = isTop ? ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT;
                const size_t yoke = isTop ? topIdx : bottomIdx;
                const double unshadowed = unshadowedEnd(items, k, isTop);
                const double exposed = exposureOf(s, items[k].nodeIdx, face, faceArea);
                const double share = clip * std::min(unshadowed, std::min(1.0, exposed));
                const double surfaceY = f.flange > 0 ? (isTop ? f.topY : f.bottomY) : (isTop ? e.windowHeight / 2.0 : -e.windowHeight / 2.0);
                const double gap = isTop ? surfaceY - items[k].y1 : items[k].y0 - surfaceY;
                const ThermalResistanceElement* link = nullptr;
                const ThermalResistanceElement* toYoke = nullptr;
                const ThermalResistanceElement* toRoom = nullptr;
                for (const auto& res : s.resistances) {
                    if (res.nodeFromId != items[k].nodeIdx || res.quadrantFrom != face) continue;
                    if (res.type == HeatTransferType::CONDUCTION && res.nodeToId == yoke) link = &res;
                    if (res.type == HeatTransferType::RADIATION && res.nodeToId == yoke) toYoke = &res;
                    if (res.type == HeatTransferType::RADIATION && res.nodeToId == ambientIdx) toRoom = &res;
                }
                if (!(unshadowed > 1e-12) || !(exposed > 0) || !(share > 0)) {
                    CHECK(link == nullptr);
                    continue;
                }
                ++expectedLinks;
                REQUIRE(link != nullptr);
                ++links;
                const double area = share * faceArea;
                const double expected = roundFaceResistance(node.dimensions.width / 2.0, std::max(gap, 0.0),
                                                            enamelAsAir(magnetic, node.windingIndex.value(), kAir), kAir, length, share) +
                                        (f.flange > 0 ? f.flange / (f.conductivity * area) : 0.0);
                CHECK_THAT(link->area, WithinRel(area, 1e-9));
                CHECK_THAT(link->resistance, WithinRel(expected, 1e-9));
                if (isTube) {
                    CHECK_THAT(link->length, WithinRel(std::max(gap, 0.0), 1e-9));
                    REQUIRE(toYoke != nullptr);
                    CHECK_THAT(toYoke->area, WithinRel(area, 1e-9));
                } else {
                    CHECK(toYoke == nullptr);
                }
                if (id == "F-UR" && toRoom) {
                    ++roomChecked;
                    CHECK_THAT(toRoom->area, WithinRel((1.0 - clip) * exposed * faceArea, 1e-9));
                }
            }
        }
        CHECK(links == expectedLinks);
        CHECK(links > 0);
        if (id == "F-UR") CHECK(roomChecked > 0);
    }
    settings.reset();
}

TEST_CASE("Ring: guards", "[temperature][ring-network]") {
    // T7: R1 to R11 and the coil-fit checks of C37, each on an input that trips it and nothing before it. The spec
    // names each guard's type and code, not its words; the words checked are the ones TemperatureRing.cpp states.
    auto& settings = Settings::GetInstance();
    const auto invalidCoil = std::optional<ErrorCode>(ErrorCode::INVALID_COIL_CONFIGURATION);

    SECTION("R1: a turn names a section the coil does not describe") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        coil["turnsDescription"][0]["section"] = "no such section";
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("which the coil does not describe"));
    }
    SECTION("R1: a section names a window the bobbin does not have") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        coil["sectionsDescription"][0]["windingWindow"] = 5;
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("names bobbin window 5 of 2"));
    }
    SECTION("R1: sectionless turns on a two-window bobbin") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        clearSectionNames(coil);
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil),
                   Catch::Matchers::ContainsSubstring("names no section, and the bobbin has more than one window"));
    }
    SECTION("R2: a conduction section on the far side of its leg") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        sectionOnLeg0(coil, "conduction")["coordinates"][0] = -0.005;
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("is drawn on the far side of its leg"));
    }
    SECTION("R2: an insulation section on the far side of its leg") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-TAPE");
        sectionOnLeg0(coil, "insulation")["coordinates"][0] = -0.005;
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("is drawn on the far side of its leg"));
    }
    SECTION("R3: a conduction section outside its window") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        sectionOnLeg0(coil, "conduction")["coordinates"][0] = 0.06;
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("lies outside the bobbin window it names"));
    }
    SECTION("R3: an insulation section outside its window") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-TAPE");
        sectionOnLeg0(coil, "insulation")["coordinates"][0] = 0.06;
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("lies outside the bobbin window it names"));
    }
    SECTION("R4: one leg wound from two bobbin windows") {
        settings.reset();
        auto [core, coil] = coilOf("F-U1");
        auto& windows = coil["bobbin"]["processedDescription"]["windingWindows"];
        windows = json::array({windows.at(0), windows.at(0)});
        json chamber = coil["sectionsDescription"][0];
        chamber["name"] = "second chamber";
        chamber["windingWindow"] = 1;
        coil["sectionsDescription"].push_back(chamber);
        CHECK_THAT(refusal<NotImplementedException>(assemble(core, coil), ErrorCode::NOT_IMPLEMENTED),
                   Catch::Matchers::ContainsSubstring("a leg wound from two bobbin windows (chambers)"));
    }
    SECTION("R5: the wound leg's window has no height") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        coil["bobbin"]["processedDescription"]["windingWindows"][0].erase("height");
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), std::nullopt), Catch::Matchers::ContainsSubstring("has no coordinates, width or height"));
    }
    SECTION("R6: a bobbin window on another column than the core's window") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        auto& windows = coil["bobbin"]["processedDescription"]["windingWindows"];
        windows[0]["column"] = 1;
        windows[1]["column"] = 0;
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("sits in core window 0 but is wound on column 1"));
    }
    SECTION("R7: a former whose bore is smaller than its leg") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        auto& processed = coil["bobbin"]["processedDescription"];
        auto& window = processed["windingWindows"][0];
        processed["columnWidth"] = 0.0135;   // bore 12.5 mm against a 14 mm half leg
        window["coordinates"][0] = 0.0135 + window.at("width").get<double>() / 2.0;
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), ErrorCode::INVALID_BOBBIN_DATA),
                   Catch::Matchers::ContainsSubstring("has a bore smaller than its leg"));
    }
    SECTION("R8: one section name on both legs") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-AB");
        auto& sections = coil["sectionsDescription"];
        REQUIRE(sections.size() >= 2);
        sections[sections.size() - 1]["name"] = sections[0].at("name");
        CHECK_THAT(refusal<InvalidInputException>(assemble(core, coil), invalidCoil), Catch::Matchers::ContainsSubstring("is named on both legs"));
    }
    SECTION("R9: bobbin windows of different orientation") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-AB");
        auto& windows = coil["bobbin"]["processedDescription"]["windingWindows"];
        windows[1]["sectionsOrientation"] = windows[0].value("sectionsOrientation", "overlapping") == "contiguous" ? "overlapping" : "contiguous";
        CHECK_THAT(refusal<NotImplementedException>(assemble(core, coil), ErrorCode::NOT_IMPLEMENTED),
                   Catch::Matchers::ContainsSubstring("bobbin windows of different orientation or shape"));
    }
    SECTION("R10: two formers of different plastics") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-LIST");
        coil["bobbin"][1]["functionalDescription"] = {{"dimensions", json::object()}, {"family", "u"}, {"shape", "custom"},
                                                      {"type", "custom"}, {"material", "PBT"}};
        CHECK_THAT(refusal<NotImplementedException>(assemble(core, coil), ErrorCode::NOT_IMPLEMENTED),
                   Catch::Matchers::ContainsSubstring("two formers of different plastics"));
    }
    SECTION("R10: PET named on one former and nothing on the other passes") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-LIST");
        coil["bobbin"][1]["functionalDescription"] = {{"dimensions", json::object()}, {"family", "u"}, {"shape", "custom"},
                                                      {"type", "custom"}, {"material", OpenMagnetics::Defaults().defaultBobbinMaterial}};
        // past R10 the coil on each leg solves (S4; until then it met today's refusal, C52)
        RingSolved solved;
        REQUIRE_NOTHROW(solved = ringSolve(assemble(core, coil), 2.0, 0.01));
        CHECK_THAT(solved.heatToAmbient, WithinRel(solved.injected, 0.02));
    }
    SECTION("R11: an oblong former") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        coil["bobbin"]["processedDescription"]["columnShape"] = "oblong";
        CHECK_THAT(refusal<NotImplementedException>(assemble(core, coil), ErrorCode::NOT_IMPLEMENTED),
                   Catch::Matchers::ContainsSubstring("an oblong former on a two-leg core"));
    }
    SECTION("C37: a coil that does not fit its leg") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        auto& processed = coil["bobbin"]["processedDescription"];
        auto& window = processed["windingWindows"][0];
        processed["columnWidth"] = 0.017;   // a former 2 mm thicker than the one the coil was wound on
        window["coordinates"][0] = 0.017 + window.at("width").get<double>() / 2.0;
        sectionOnLeg0(coil, "conduction")["coordinates"][0] = window["coordinates"][0];   // past R3
        CHECK_THAT(refusal<OpenMagnetics::CoilException>(assemble(core, coil), ErrorCode::COIL_WINDING_ERROR),
                   Catch::Matchers::ContainsSubstring("mm into the former on leg 0"));
    }
    SECTION("C37: a coil end that overlaps its flange") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-A");
        auto& window = coil["bobbin"]["processedDescription"]["windingWindows"][0];
        window["height"] = 0.020;   // the coil spans +/- 12.7 mm, the flanges now stand at +/- 10 mm
        CHECK_THAT(refusal<OpenMagnetics::CoilException>(assemble(core, coil), ErrorCode::COIL_WINDING_ERROR),
                   Catch::Matchers::ContainsSubstring("mm into the flange of its former"));
    }
    SECTION("C37: a coil end on a bare tube that overlaps the yoke") {
        settings.reset();
        auto a = ringFixture("F-UI-A");
        const auto core = a.get_core();
        json coil = uiListOfOne(core, 0.0);
        for (const char* key : {"turnsDescription", "layersDescription", "sectionsDescription"}) {
            // the coil spans +/- 12.7 mm; 13 mm up, its top runs past the yoke at 24 mm
            for (auto& item : coil[key]) item["coordinates"][1] = item["coordinates"][1].get<double>() + 0.013;
        }
        CHECK_THAT(refusal<OpenMagnetics::CoilException>(assemble(core, coil), ErrorCode::COIL_WINDING_ERROR),
                   Catch::Matchers::ContainsSubstring("mm into the yoke"));
    }
    SECTION("C37: two coils that overlap across the window") {
        settings.reset();
        auto [core, coil] = coilOf("F-UI-AB");
        // The second leg's coil moved toward the first until its front runs 1 mm past the first coil's front. Its bobbin
        // window widens by the move on each side, so its sections still lie inside it (past R3).
        std::set<std::string> farSections;
        for (const auto& section : coil["sectionsDescription"]) {
            if (section.at("windingWindow") == 1) farSections.insert(section.at("name").get<std::string>());
        }
        REQUIRE(!farSections.empty());
        auto isFar = [&](const json& item) { return farSections.count(item.value("section", std::string())) > 0; };
        double nearFront = -1.0, farFront = 1.0;
        for (const auto& turn : coil["turnsDescription"]) {
            const double x = turn.at("coordinates")[0].get<double>(), halfWidth = turn.at("dimensions")[0].get<double>() / 2.0;
            if (isFar(turn)) farFront = std::min(farFront, x - halfWidth);
            else nearFront = std::max(nearFront, x + halfWidth);
        }
        REQUIRE(farFront > nearFront);
        const double shift = farFront - nearFront + 0.001;
        auto move = [&](json& item) {
            item["coordinates"][0] = item["coordinates"][0].get<double>() - shift;
            if (item.contains("additionalCoordinates") && item.at("additionalCoordinates").is_array()) {
                for (auto& point : item["additionalCoordinates"]) point[0] = point[0].get<double>() - shift;
            }
        };
        for (auto& section : coil["sectionsDescription"]) if (farSections.count(section.at("name").get<std::string>())) move(section);
        for (auto& layer : coil["layersDescription"]) if (isFar(layer)) move(layer);
        for (auto& turn : coil["turnsDescription"]) if (isFar(turn)) move(turn);
        auto& window = coil["bobbin"]["processedDescription"]["windingWindows"][1];
        window["width"] = window.at("width").get<double>() + 2.0 * shift;
        CHECK_THAT(refusal<OpenMagnetics::CoilException>(assemble(core, coil), ErrorCode::COIL_WINDING_ERROR),
                   Catch::Matchers::ContainsSubstring("mm into the coil on leg"));
    }
    settings.reset();
}

// ---------------------------------------------------------------------------------------------
// Fix round 1: the former's own plastic, forced air, and the window's radiation in closed form
// ---------------------------------------------------------------------------------------------

TEST_CASE("Ring: a lone coil on leg 1 takes its own former's plastic", "[temperature][ring-network]") {
    // R10 and kp: F-UI-B's coil on a two-record list whose element 0 (leg 0, no winding) names PBT and element 1 names
    // nothing (PET). The merged bobbin carries element 0, so kp read from it would be PBT's: the wall and the frozen
    // film must use leg 1's own PET, so the network equals the one where element 0 names nothing too.
    auto& settings = Settings::GetInstance();
    auto onList = [&](const std::optional<std::string>& firstMaterial) {
        settings.reset();
        auto b = ringFixture("F-UI-B");
        const auto core = b.get_core();
        json quick = uiQuickBobbin(core);
        json firstRecord = bobbinWithOneWindow(quick, 0);
        json secondRecord = mirroredBobbin(firstRecord, sumOfLegAxes(core), secondLegColumn(quick));
        if (firstMaterial) {
            firstRecord["functionalDescription"] = {{"dimensions", json::object()}, {"family", "u"}, {"shape", "custom"},
                                                    {"type", "custom"}, {"material", firstMaterial.value()}};
        }
        json coil = toJson(b.get_coil());
        coil["bobbin"] = json::array({firstRecord, secondRecord});
        return ringSolve(assemble(core, coil), 2.0, 0.01);
    };
    auto pbt = onList("PBT");
    auto none = onList(std::nullopt);
    REQUIRE(pbt.nodes.size() == none.nodes.size());
    for (size_t i = 0; i < pbt.nodes.size(); ++i) {
        INFO(pbt.nodes[i].name);
        CHECK_THAT(pbt.nodes[i].temperature, WithinRel(none.nodes[i].temperature, 1e-9));
    }
    for (const auto& node : pbt.nodes) {
        if (isCoilNode(node)) CHECK(node.woundColumnIndex.value() == 1);
    }
    settings.reset();
}

TEST_CASE("Ring: one coil in forced air", "[temperature][ring-network]") {
    // T2e under forced air given as MAS cooling (C58): the wound leg's bands with f worked from the velocity's
    // magnitude and the mixed law, every exterior film the mixed one at the solved temperature.
    auto& settings = Settings::GetInstance();
    for (const auto& [id, leg] : std::vector<std::pair<std::string, size_t>>{{"F-UI-A", 0}, {"F-UI-B", 1}, {"F-U1", 0}, {"F-UR", 0}}) {
        settings.reset();
        TemperatureConfig base;
        MAS::Cooling cooling;
        cooling.set_velocity(std::vector<double>{1.2, 0.0, 1.6});   // 2 m/s
        base.masCooling = cooling;
        checkWoundRingCore(id, leg, base);
    }
    settings.reset();
}

TEST_CASE("Ring: aligned rectangles view factor", "[temperature][ring-network]") {
    // Incropera, Table 13.2 / Fig. 13.4: two aligned 1 x 1 squares 1 apart see each other with F = 0.1998; the factor
    // falls to 0 as the gap grows and rises toward 1 as it closes.
    CHECK_THAT(alignedRectanglesViewFactor(1.0, 1.0, 1.0), WithinRel(0.1998, 5e-4));
    CHECK(alignedRectanglesViewFactor(1.0, 1.0, 100.0) < 1e-4);
    CHECK(alignedRectanglesViewFactor(1.0, 1.0, 1e-3) > 0.99);
    CHECK_THAT(alignedRectanglesViewFactor(2.0, 0.5, 1.0), WithinRel(alignedRectanglesViewFactor(0.5, 2.0, 1.0), 1e-12));
}

TEST_CASE("Ring: window radiation in closed form", "[temperature][ring-network]") {
    // D5.5, C55: each single-front run radiates to the bare leg across the window with the two-surface exchange
    // emissivity of the aligned-rectangle F, over the run's conducted area, and to the room through the window's open
    // ends with the face's own emissivity over (1 - F) of it. Envelope F (ruled 2026-12-06): one F for every run that
    // faces the bare leg, the rectangle s x A / h deep, as tall as the span from the lowest to the highest of those runs,
    // at their area-weighted mean gap. After the solve each resistor is 1 / (h_rad(T_from, T_to, emissivity) x area).
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-A");
    const auto e = ringCoreExpected(magnetic.get_core());
    const auto f = formerExpected(magnetic, e, 0);
    const TemperatureConfig base;
    auto s = ringSolve(magnetic, 2.0, 0.01, base);
    const size_t farLeg = nodeNamed(s.nodes, "Core_Column_" + std::to_string(e.column[1]));
    const size_t ambientIdx = s.nodes.size() - 1;
    const double farFaceX = e.axisX[1] - e.width[1] / 2.0;
    static const OpenMagnetics::Constants constants;
    auto hRad = [&](double t1, double t2, double emissivity) {
        const double a = t1 + constants.kelvinOffset, b = t2 + constants.kelvinOffset;
        return emissivity * constants.stefanBoltzmannConstant * (a * a + b * b) * (a + b);
    };
    auto viewFactor = [](double width, double height, double gap) {   // Incropera, Table 13.2
        const double x = width / gap, y = height / gap, x2 = 1.0 + x * x, y2 = 1.0 + y * y;
        return 2.0 / (std::numbers::pi * x * y) *
               (std::log(std::sqrt(x2 * y2 / (x2 + y2 - 1.0))) + x * std::sqrt(y2) * std::atan(x / std::sqrt(y2)) +
                y * std::sqrt(x2) * std::atan(y / std::sqrt(x2)) - x * std::atan(x) - y * std::atan(y));
    };
    // The winding is enamelled: its faces take the default emissivity (ABT #838), as the far leg does.
    auto wire = magnetic.get_mutable_coil().resolve_wire(0);
    REQUIRE(wire.resolve_coating());
    REQUIRE(wire.resolve_coating()->get_type().value() != InsulationWireCoatingType::BARE);
    const double e1 = base.surfaceEmissivity, e2 = base.surfaceEmissivity;

    const auto items = coilItems(s.nodes);
    std::vector<double> ys;
    for (const auto& it : items) { ys.push_back(it.y0); ys.push_back(it.y1); }
    std::sort(ys.begin(), ys.end());
    std::map<size_t, std::vector<std::array<double, 3>>> runsOf;   // front -> its runs' (height, y0, y1)
    size_t lastFront = items.size();
    for (size_t b = 0; b + 1 < ys.size(); ++b) {
        if (ys[b + 1] - ys[b] <= 1e-7) continue;
        const double ym = (ys[b] + ys[b + 1]) / 2.0;
        size_t front = items.size();
        for (size_t k = 0; k < items.size(); ++k) {
            if (items[k].y0 < ym && ym < items[k].y1 && (front == items.size() || items[k].x1 > items[front].x1)) front = k;
        }
        if (front == items.size()) { lastFront = items.size(); continue; }
        if (front == lastFront) {
            runsOf[front].back()[0] += ys[b + 1] - ys[b];
            runsOf[front].back()[2] = ys[b + 1];
        }
        else {
            runsOf[front].push_back({ys[b + 1] - ys[b], ys[b], ys[b + 1]});
        }
        lastFront = front;
    }
    const double depth = std::min(2.0 * f.halfDepth, e.coreDepth);
    // The envelope: every exposed front's runs, their span and their area-weighted mean gap.
    double low = std::numeric_limits<double>::max(), high = -low, gapArea = 0, runArea = 0;
    auto exposedOf = [&](size_t k) {
        const auto& node = s.nodes[items[k].nodeIdx];
        const double faceArea = node.dimensions.height * wrapAt(node.physicalCoordinates[0] - e.axisX[0] + node.dimensions.width / 2.0, f, false);
        return exposureOf(s, items[k].nodeIdx, ThermalNodeFace::RADIAL_OUTER, faceArea);
    };
    auto runAreaOf = [&](size_t k, double h, const std::vector<std::array<double, 3>>& runs) {
        double cover = 0;
        for (const auto& run : runs) cover += run[0] / s.nodes[items[k].nodeIdx].dimensions.height;
        return depth * h * std::min(1.0, exposedOf(k) / cover);
    };
    for (const auto& [k, runs] : runsOf) {
        if (!(exposedOf(k) > 0)) continue;
        for (const auto& run : runs) {
            low = std::min(low, run[1]);
            high = std::max(high, run[2]);
            gapArea += (farFaceX - items[k].x1) * runAreaOf(k, run[0], runs);
            runArea += runAreaOf(k, run[0], runs);
        }
    }
    REQUIRE(runArea > 0);
    const double F = viewFactor(depth, high - low, gapArea / runArea);
    std::cout << std::setprecision(6) << "F-UI-A: envelope " << high - low << " m tall, mean gap " << gapArea / runArea << " m: F " << F << std::endl;
    size_t checkedAcross = 0, checkedOpen = 0;
    for (const auto& [k, runs] : runsOf) {
        const size_t nodeIdx = items[k].nodeIdx;
        const auto& node = s.nodes[nodeIdx];
        if (!(exposedOf(k) > 0)) continue;
        const double gap = farFaceX - items[k].x1;
        REQUIRE(gap > 0);
        std::vector<std::pair<double, double>> across, open;   // expected (area, emissivity)
        for (const auto& run : runs) {
            const double area = runAreaOf(k, run[0], runs);
            across.push_back({area, 1.0 / ((1.0 - e1) / e1 + 1.0 / F + (1.0 - e2) / e2)});
            open.push_back({(1.0 - F) * area, e1});
        }
        std::vector<const ThermalResistanceElement*> foundAcross, foundAmbient;
        for (const auto& r : s.resistances) {
            if (r.type != HeatTransferType::RADIATION || r.nodeFromId != nodeIdx || r.quadrantFrom != ThermalNodeFace::RADIAL_OUTER) continue;
            if (r.nodeToId == farLeg) foundAcross.push_back(&r);
            if (r.nodeToId == ambientIdx) foundAmbient.push_back(&r);
        }
        REQUIRE(foundAcross.size() == across.size());
        auto byArea = [](const auto& a, const auto& b) { return a.first < b.first; };
        std::sort(across.begin(), across.end(), byArea);
        std::sort(foundAcross.begin(), foundAcross.end(), [](auto a, auto b) { return a->area < b->area; });
        for (size_t i = 0; i < across.size(); ++i) {
            CHECK_THAT(foundAcross[i]->area, WithinRel(across[i].first, 1e-9));
            CHECK_THAT(foundAcross[i]->emissivity, WithinRel(across[i].second, 1e-9));
            CHECK_THAT(foundAcross[i]->resistance * foundAcross[i]->area,
                       WithinRel(1.0 / hRad(node.temperature, s.nodes[farLeg].temperature, across[i].second), 1e-9));
            ++checkedAcross;
        }
        // The open ends: one resistor per run among the face's radiation to the room (path 1's room share is another).
        for (const auto& [area, emissivity] : open) {
            const ThermalResistanceElement* match = nullptr;
            for (const auto* r : foundAmbient) {
                if (std::abs(r->area - area) <= 1e-9 * area) match = r;
            }
            REQUIRE(match != nullptr);
            CHECK_THAT(match->emissivity, WithinRel(emissivity, 1e-12));
            CHECK_THAT(match->resistance * match->area, WithinRel(1.0 / hRad(node.temperature, base.ambientTemperature, emissivity), 1e-9));
            ++checkedOpen;
        }
    }
    CHECK(checkedAcross > 0);
    CHECK(checkedOpen == checkedAcross);
    settings.reset();
}

// ---------------------------------------------------------------------------------------------
// A coil on each leg (spec D5.5's coil-to-coil row; D8.2 T3a-T3e, T5, T6, T12, T13, T15, T22, T23)
// ---------------------------------------------------------------------------------------------

namespace {

constexpr size_t kNoItem = std::numeric_limits<size_t>::max();

size_t legRankOf(const ThermalNetworkNode& node, const RingCoreExpected& e) {
    REQUIRE(node.woundColumnIndex);
    return node.woundColumnIndex.value() == e.column[0] ? 0 : 1;
}

// The radial face of a coil item that looks across the window, and the one that looks at its own leg: the node
// builders swap the two on the higher-x leg.
ThermalNodeFace windowFaceOf(size_t leg) {
    return leg == 0 ? ThermalNodeFace::RADIAL_OUTER : ThermalNodeFace::RADIAL_INNER;
}
ThermalNodeFace ownLegFaceOf(size_t leg) {
    return leg == 0 ? ThermalNodeFace::RADIAL_INNER : ThermalNodeFace::RADIAL_OUTER;
}

double nodeTemperature(const RingSolved& s, const std::string& name) {
    return s.nodes[nodeNamed(s.nodes, name)].temperature;
}

std::string legName(const RingCoreExpected& e, size_t leg) {
    return "Core_Column_" + std::to_string(e.column[leg]);
}

struct LegTurns {
    double hottest = -std::numeric_limits<double>::max();
    double mean = 0;
    size_t count = 0;
};

std::array<LegTurns, 2> turnsPerLeg(const RingSolved& s, const RingCoreExpected& e) {
    std::array<LegTurns, 2> legs;
    for (const auto& node : s.nodes) {
        if (node.part != ThermalNodePartType::TURN) continue;
        auto& leg = legs[legRankOf(node, e)];
        leg.hottest = std::max(leg.hottest, node.temperature);
        leg.mean += node.temperature;
        ++leg.count;
    }
    for (auto& leg : legs) {
        if (leg.count) leg.mean /= static_cast<double>(leg.count);
    }
    return legs;
}

bool isCrossCoil(const RingSolved& s, const ThermalResistanceElement& r) {
    const auto& a = s.nodes[r.nodeFromId];
    const auto& b = s.nodes[r.nodeToId];
    return isCoilNode(a) && isCoilNode(b) && a.woundColumnIndex.value() != b.woundColumnIndex.value();
}

// The heat the coil-to-coil resistors carry from leg 0's coil to leg 1's, at the solved temperatures.
double heatAcrossTheWindow(const RingSolved& s, const RingCoreExpected& e) {
    double heat = 0;
    for (const auto& r : s.resistances) {
        if (!isCrossCoil(s, r)) continue;
        const double flow = (s.nodes[r.nodeFromId].temperature - s.nodes[r.nodeToId].temperature) / r.resistance;
        heat += legRankOf(s.nodes[r.nodeFromId], e) == 0 ? flow : -flow;
    }
    return heat;
}

// The share of a coil face exposed before the window links took their part: what still convects, plus what it conducts
// to a core node or across the window to the other coil. A coil-to-coil link holds the smaller of its two fronts' areas,
// so counting it for both ends is exact for fronts of equal area, as every mirrored fixture has.
double exposureAcross(const RingSolved& s, size_t nodeIdx, ThermalNodeFace face, double faceArea) {
    const size_t ambientIdx = s.nodes.size() - 1;
    double area = 0;
    for (const auto& r : s.resistances) {
        const bool isFrom = r.nodeFromId == nodeIdx && r.quadrantFrom == face;
        const bool isTo = r.nodeToId == nodeIdx && r.quadrantTo == face;
        if (!isFrom && !isTo) continue;
        if (isFrom && isConvection(r) && r.nodeToId == ambientIdx) {
            area += r.area;
        } else if (isFrom && r.type == HeatTransferType::CONDUCTION && isCoreNode(s.nodes[r.nodeToId])) {
            area += r.area;
        } else if (r.type == HeatTransferType::CONDUCTION && isCrossCoil(s, r)) {
            area += r.area;
        }
    }
    return area / faceArea;
}

// The ring read back by the test: each wound leg's former, and the window's two faces.
struct TwoCoilRing {
    RingCoreExpected e;
    std::array<std::optional<FormerExpected>, 2> formers;
    std::array<bool, 2> isRoundFormer{};
    double nearFaceX = 0, farFaceX = 0;
};

TwoCoilRing twoCoilRing(const OpenMagnetics::Magnetic& magnetic, const RingSolved& s) {
    TwoCoilRing ring;
    ring.e = ringCoreExpected(magnetic.get_core());
    std::array<bool, 2> isWound{};
    for (const auto& node : s.nodes) {
        if (isCoilNode(node)) isWound[legRankOf(node, ring.e)] = true;
    }
    const auto columnShape = std::get<OpenMagnetics::Bobbin>(magnetic.get_coil().get_bobbin()).get_processed_description()->get_column_shape();
    for (size_t leg = 0; leg < 2; ++leg) {
        if (isWound[leg]) ring.formers[leg] = formerExpected(magnetic, ring.e, leg);
        ring.isRoundFormer[leg] = columnShape == ColumnShape::ROUND;
    }
    ring.nearFaceX = ring.e.axisX[0] + ring.e.width[0] / 2.0;
    ring.farFaceX = ring.nearFaceX + magnetic.get_core().get_processed_description()->get_winding_windows()[0].get_width().value();
    return ring;
}

// A coil node's radius from its own leg's axis, and the length of the wrap of its window face.
double radiusOf(const ThermalNetworkNode& node, const RingCoreExpected& e, size_t leg) {
    return std::abs(node.physicalCoordinates[0] - e.axisX[leg]);
}
double windowFaceLength(const ThermalNetworkNode& node, const TwoCoilRing& ring, size_t leg) {
    return wrapAt(radiusOf(node, ring.e, leg) + node.dimensions.width / 2.0, ring.formers[leg].value(), ring.isRoundFormer[leg]);
}

// D5.4 x D5.5: a front's area facing the window over a run of `height`, before the exposure scale.
double windowAreaOver(const ThermalNetworkNode& node, const TwoCoilRing& ring, size_t leg, double height) {
    if (ring.isRoundFormer[leg]) {
        return 0.25 * windowFaceLength(node, ring, leg) * height;
    }
    return std::min(2.0 * ring.formers[leg]->halfDepth, ring.e.coreDepth) * height;
}

// D5.5's runs as the test reads them: strips cut at every item edge of both coils; per strip the near front (leg 0's
// item reaching furthest into the window) and the far front (leg 1's item starting first). A strip whose lone front, or
// either front of a pair, shows no window face is skipped and ends the run. A lone front faces the other leg's former
// within its span (through its wall), else that leg's window face. Consecutive strips with the same fronts and the same
// far surface form one run.
struct WindowRun {
    size_t near = kNoItem, far = kNoItem;   // indices into the items
    double height = 0;
    double surface = 0;
    bool throughWall = false;
    double y0 = 0, y1 = 0;
};

std::vector<WindowRun> windowRuns(const RingSolved& s, const TwoCoilRing& ring, const std::vector<CoilItem>& items,
                                  const std::function<double(size_t, ThermalNodeFace)>& exposure) {
    std::vector<double> ys;
    for (const auto& it : items) {
        ys.push_back(it.y0);
        ys.push_back(it.y1);
    }
    std::sort(ys.begin(), ys.end());
    std::vector<WindowRun> runs;
    bool isOpen = false;
    for (size_t b = 0; b + 1 < ys.size(); ++b) {
        if (ys[b + 1] - ys[b] <= 1e-7) continue;
        const bool continues = isOpen;
        isOpen = false;
        const double ym = (ys[b] + ys[b + 1]) / 2.0;
        WindowRun strip;
        for (size_t k = 0; k < items.size(); ++k) {
            if (!(items[k].y0 < ym && ym < items[k].y1)) continue;
            if (legRankOf(s.nodes[items[k].nodeIdx], ring.e) == 0) {
                if (strip.near == kNoItem || items[k].x1 > items[strip.near].x1) strip.near = k;
            } else if (strip.far == kNoItem || items[k].x0 < items[strip.far].x0) {
                strip.far = k;
            }
        }
        if (strip.near == kNoItem && strip.far == kNoItem) continue;
        if (strip.near != kNoItem && strip.far != kNoItem) {
            if (!(exposure(items[strip.near].nodeIdx, windowFaceOf(0)) > 0) || !(exposure(items[strip.far].nodeIdx, windowFaceOf(1)) > 0)) continue;
        } else {
            const size_t rank = strip.near != kNoItem ? 0 : 1;
            if (!(exposure(items[rank == 0 ? strip.near : strip.far].nodeIdx, windowFaceOf(rank)) > 0)) continue;
            const auto& other = ring.formers[1 - rank];
            if (other && ym > other->bottomY - other->flange && ym < other->topY + other->flange) {
                strip.throughWall = true;
                strip.surface = rank == 0 ? ring.e.axisX[1] - other->halfWidth : ring.e.axisX[0] + other->halfWidth;
            } else {
                strip.surface = rank == 0 ? ring.farFaceX : ring.nearFaceX;
            }
        }
        strip.height = ys[b + 1] - ys[b];
        strip.y0 = ys[b];
        strip.y1 = ys[b + 1];
        isOpen = true;
        if (continues && runs.back().near == strip.near && runs.back().far == strip.far && runs.back().surface == strip.surface &&
            runs.back().throughWall == strip.throughWall) {
            runs.back().height += strip.height;
            runs.back().y1 = strip.y1;
        } else {
            runs.push_back(strip);
        }
    }
    return runs;
}

// Every coil item that is a window front somewhere, exposed or not.
std::set<size_t> windowFronts(const RingSolved& s, const TwoCoilRing& ring) {
    const auto items = coilItems(s.nodes);
    std::set<size_t> fronts;
    for (const auto& run : windowRuns(s, ring, items, [](size_t, ThermalNodeFace) { return 1.0; })) {
        if (run.near != kNoItem) fronts.insert(items[run.near].nodeIdx);
        if (run.far != kNoItem) fronts.insert(items[run.far].nodeIdx);
    }
    return fronts;
}

// T3b: a turn or tape of leg L joins only nodes of its own coil, Core_Column_L, a yoke or ambient, or, from its window
// face, the other coil's front or the other leg; no RADIATION resistor joins a winding node to its own leg.
void checkCoilLinks(const RingSolved& s, const TwoCoilRing& ring) {
    const auto fronts = windowFronts(s, ring);
    const size_t ambientIdx = s.nodes.size() - 1;
    size_t checked = 0;
    for (const auto& r : s.resistances) {
        for (const bool isFromSide : {true, false}) {
            const size_t a = isFromSide ? r.nodeFromId : r.nodeToId;
            const size_t b = isFromSide ? r.nodeToId : r.nodeFromId;
            const ThermalNodeFace aFace = isFromSide ? r.quadrantFrom : r.quadrantTo;
            const ThermalNodeFace bFace = isFromSide ? r.quadrantTo : r.quadrantFrom;
            const auto& nodeA = s.nodes[a];
            const auto& nodeB = s.nodes[b];
            if (!isCoilNode(nodeA)) continue;
            ++checked;
            INFO(nodeA.name << " -> " << nodeB.name << " " << magic_enum::enum_name(r.type) << " from " << magic_enum::enum_name(aFace));
            const size_t leg = legRankOf(nodeA, ring.e);
            if (isCoilNode(nodeB)) {
                if (legRankOf(nodeB, ring.e) == leg) continue;
                CHECK(aFace == windowFaceOf(leg));
                CHECK(bFace == windowFaceOf(1 - leg));
                CHECK(fronts.count(a) == 1);
                CHECK(fronts.count(b) == 1);
            } else if (nodeB.name == legName(ring.e, leg)) {
                CHECK(r.type != HeatTransferType::RADIATION);
            } else if (nodeB.name == legName(ring.e, 1 - leg)) {
                CHECK(aFace == windowFaceOf(leg));
            } else {
                CHECK((b == ambientIdx || nodeB.part == ThermalNodePartType::CORE_TOP_YOKE || nodeB.part == ThermalNodePartType::CORE_BOTTOM_YOKE));
            }
        }
    }
    CHECK(checked > 0);
}

double hRadExpected(double t1, double t2, double emissivity) {
    static const OpenMagnetics::Constants constants;
    const double a = t1 + constants.kelvinOffset, b = t2 + constants.kelvinOffset;
    return emissivity * constants.stefanBoltzmannConstant * (a * a + b * b) * (a + b);
}

double viewFactorExpected(double width, double height, double gap) {   // Incropera, Table 13.2, written here
    const double x = width / gap, y = height / gap, x2 = 1.0 + x * x, y2 = 1.0 + y * y;
    return 2.0 / (std::numbers::pi * x * y) *
           (std::log(std::sqrt(x2 * y2 / (x2 + y2 - 1.0))) + x * std::sqrt(y2) * std::atan(x / std::sqrt(y2)) +
            y * std::sqrt(x2) * std::atan(y / std::sqrt(x2)) - x * std::atan(x) - y * std::atan(y));
}

// D5's Rface of a round turn's window face across `gap`, over `share` of the face.
double roundWindowFaceResistance(OpenMagnetics::Magnetic& magnetic, const ThermalNetworkNode& node, const TwoCoilRing& ring, size_t leg,
                                 double gap, double share, double kAir) {
    REQUIRE(node.part == ThermalNodePartType::TURN);
    REQUIRE(node.crossSectionalShape == TurnCrossSectionalShape::ROUND);
    return roundFaceResistance(node.dimensions.width / 2.0, gap, enamelAsAir(magnetic, node.windingIndex.value(), kAir), kAir,
                               windowFaceLength(node, ring, leg), share);
}

bool isClose(double a, double b, double tolerance) {
    return std::abs(a - b) <= tolerance * std::max(std::abs(a), std::abs(b));
}

// T3d: two networks hold the same nodes and the same resistors (a multiset keyed by ends, faces and type), with the
// same values and temperatures.
void checkSameNetwork(const RingSolved& a, const RingSolved& b, double tolerance) {
    REQUIRE(a.nodes.size() == b.nodes.size());
    for (size_t i = 0; i < a.nodes.size(); ++i) {
        INFO(a.nodes[i].name);
        REQUIRE(a.nodes[i].name == b.nodes[i].name);
        CHECK(isClose(a.nodes[i].temperature, b.nodes[i].temperature, tolerance));
        CHECK(isClose(a.nodes[i].powerDissipation, b.nodes[i].powerDissipation, tolerance));
    }
    using Key = std::tuple<std::string, std::string, std::string, std::string, std::string>;
    auto keyed = [](const RingSolved& s) {
        std::map<Key, std::vector<std::pair<double, double>>> resistors;
        for (const auto& r : s.resistances) {
            resistors[{s.nodes[r.nodeFromId].name, std::string(magic_enum::enum_name(r.quadrantFrom)), s.nodes[r.nodeToId].name,
                       std::string(magic_enum::enum_name(r.quadrantTo)), std::string(magic_enum::enum_name(r.type))}]
                .push_back({r.resistance, r.area});
        }
        for (auto& [key, values] : resistors) std::sort(values.begin(), values.end());
        return resistors;
    };
    const auto ka = keyed(a), kb = keyed(b);
    CHECK(ka.size() == kb.size());
    for (const auto& [key, values] : ka) {
        INFO(std::get<0>(key) << " " << std::get<1>(key) << " -> " << std::get<2>(key) << " " << std::get<3>(key) << " " << std::get<4>(key));
        REQUIRE(kb.count(key) == 1);
        const auto& other = kb.at(key);
        REQUIRE(other.size() == values.size());
        for (size_t i = 0; i < values.size(); ++i) {
            CHECK(isClose(values[i].first, other[i].first, tolerance));
            CHECK(isClose(values[i].second, other[i].second, tolerance));
        }
    }
}

// T5 on leg `leg`: each first-layer coil-to-leg link equals Rface + wall / (kp x footprint) and leaves the face toward
// the leg; returns the links' resistances, in node order.
std::vector<double> checkFormerLinks(OpenMagnetics::Magnetic& magnetic, const RingSolved& s, const TwoCoilRing& ring, size_t leg, double kAir) {
    const auto& f = ring.formers[leg].value();
    const size_t legIdx = nodeNamed(s.nodes, legName(ring.e, leg));
    std::vector<CoilItem> items;
    for (const auto& it : coilItems(s.nodes)) {
        if (legRankOf(s.nodes[it.nodeIdx], ring.e) == leg) items.push_back(it);
    }
    auto innerEdge = [&](const CoilItem& it) { return leg == 0 ? it.x0 - ring.e.axisX[0] : ring.e.axisX[1] - it.x1; };
    double first = std::numeric_limits<double>::max();
    for (const auto& it : items) first = std::min(first, innerEdge(it));
    std::vector<double> links;
    size_t firstLayer = 0;
    for (const auto& it : items) {
        if (std::abs(innerEdge(it) - first) > 1e-12) continue;
        ++firstLayer;
        const auto& node = s.nodes[it.nodeIdx];
        INFO(node.name);
        REQUIRE(node.part == ThermalNodePartType::TURN);
        const double length = wrapAt(radiusOf(node, ring.e, leg) - node.dimensions.width / 2.0, f, ring.isRoundFormer[leg]);
        const double footprint = node.dimensions.height * length;
        const double gap = innerEdge(it) - f.halfWidth;
        const double expected = roundFaceResistance(node.dimensions.width / 2.0, std::max(gap, 0.0),
                                                    enamelAsAir(magnetic, node.windingIndex.value(), kAir), kAir, length, 1.0) +
                                (f.wall > 0 ? f.wall / (f.conductivity * footprint) : 0.0);
        size_t found = 0;
        for (const auto& link : s.resistances) {
            if (link.type != HeatTransferType::CONDUCTION || link.nodeFromId != it.nodeIdx || link.nodeToId != legIdx) continue;
            ++found;
            CHECK(link.quadrantFrom == ownLegFaceOf(leg));
            CHECK_THAT(link.area, WithinRel(footprint, 1e-9));
            CHECK_THAT(link.resistance, WithinRel(expected, 1e-9));
            links.push_back(link.resistance);
        }
        CHECK(found == 1);
    }
    CHECK(firstLayer > 0);
    return links;
}

// T6 on leg `leg`: each coil-end link equals D5.6, with the flange in series when there is one; a bare tube's ends
// land at +/- windowHeight / 2 and radiate to the yoke over the same area. Returns the number of links checked.
size_t checkCoilEnds(OpenMagnetics::Magnetic& magnetic, const RingSolved& s, const TwoCoilRing& ring, size_t leg, double kAir) {
    const auto& f = ring.formers[leg].value();
    const auto& e = ring.e;
    const size_t topIdx = nodeNamed(s.nodes, "Core_Top_Yoke"), bottomIdx = nodeNamed(s.nodes, "Core_Bottom_Yoke");
    std::vector<CoilItem> items;
    for (const auto& it : coilItems(s.nodes)) {
        if (legRankOf(s.nodes[it.nodeIdx], e) == leg) items.push_back(it);
    }
    size_t links = 0, expectedLinks = 0;
    for (size_t k = 0; k < items.size(); ++k) {
        const auto& node = s.nodes[items[k].nodeIdx];
        if (node.part != ThermalNodePartType::TURN) continue;
        const double r = radiusOf(node, e, leg);
        const double length = wrapAt(r, f, ring.isRoundFormer[leg]);
        const double faceArea = node.dimensions.width * length;
        const double clip = endClip(e, leg, f, ring.isRoundFormer[leg], r);
        for (const bool isTop : {true, false}) {
            const ThermalNodeFace face = isTop ? ThermalNodeFace::TANGENTIAL_LEFT : ThermalNodeFace::TANGENTIAL_RIGHT;
            const size_t yoke = isTop ? topIdx : bottomIdx;
            const double unshadowed = unshadowedEnd(items, k, isTop);
            const double exposed = exposureOf(s, items[k].nodeIdx, face, faceArea);
            const double share = clip * std::min(unshadowed, std::min(1.0, exposed));
            const double surfaceY = f.flange > 0 ? (isTop ? f.topY : f.bottomY) : (isTop ? e.windowHeight / 2.0 : -e.windowHeight / 2.0);
            const double gap = isTop ? surfaceY - items[k].y1 : items[k].y0 - surfaceY;
            const ThermalResistanceElement* link = nullptr;
            const ThermalResistanceElement* toYoke = nullptr;
            for (const auto& res : s.resistances) {
                if (res.nodeFromId != items[k].nodeIdx || res.quadrantFrom != face || res.nodeToId != yoke) continue;
                if (res.type == HeatTransferType::CONDUCTION) link = &res;
                if (res.type == HeatTransferType::RADIATION) toYoke = &res;
            }
            INFO(node.name << (isTop ? " top" : " bottom"));
            if (!(unshadowed > 1e-12) || !(exposed > 0) || !(share > 0)) {
                CHECK(link == nullptr);
                continue;
            }
            ++expectedLinks;
            REQUIRE(link != nullptr);
            ++links;
            const double area = share * faceArea;
            const double expected = roundFaceResistance(node.dimensions.width / 2.0, std::max(gap, 0.0),
                                                        enamelAsAir(magnetic, node.windingIndex.value(), kAir), kAir, length, share) +
                                    (f.flange > 0 ? f.flange / (f.conductivity * area) : 0.0);
            CHECK_THAT(link->area, WithinRel(area, 1e-9));
            CHECK_THAT(link->resistance, WithinRel(expected, 1e-9));
            if (f.flange == 0) {
                CHECK_THAT(link->length, WithinRel(std::max(gap, 0.0), 1e-9));
                REQUIRE(toYoke != nullptr);
                CHECK_THAT(toYoke->area, WithinRel(area, 1e-9));
            } else {
                CHECK(toYoke == nullptr);
            }
        }
    }
    CHECK(links == expectedLinks);
    return links;
}

std::vector<std::string> twoCoilFixtureIds() {
    return {"F-UI-AB", "F-UI-LIST", "F-UI-CUT", "F-UI-CUT-LIST", "F-UI-TUBE", "F-UI-TAPE", "F-UI-TAPE-B", "F-UI-UNEQUAL", "F-UI-CONTIG"};
}

}  // namespace

TEST_CASE("Ring: a coil on each leg reads the same on both legs", "[temperature][ring-network]") {
    // T3a, with T13's F-UI-TAPE and T6's bare tubes: equal coils on equal legs. Core_Column_0 equals Core_Column_1, and
    // the hottest and mean turn of each leg are equal (1e-6); the heat balances (2 %).
    auto& settings = Settings::GetInstance();
    for (const std::string id : {"F-UI-AB", "F-UI-LIST", "F-UI-CUT", "F-UI-CUT-LIST", "F-UI-TUBE", "F-UI-TAPE"}) {
        INFO(id);
        settings.reset();
        auto magnetic = ringFixture(id);
        auto s = ringSolve(magnetic, 2.0, 0.01);
        const auto e = ringCoreExpected(magnetic.get_core());
        CHECK_THAT(nodeTemperature(s, legName(e, 0)), WithinRel(nodeTemperature(s, legName(e, 1)), 1e-6));
        const auto legs = turnsPerLeg(s, e);
        REQUIRE(legs[0].count > 0);
        CHECK(legs[0].count == legs[1].count);
        CHECK_THAT(legs[0].hottest, WithinRel(legs[1].hottest, 1e-6));
        CHECK_THAT(legs[0].mean, WithinRel(legs[1].mean, 1e-6));
        CHECK_THAT(s.heatToAmbient, WithinRel(s.injected, 0.02));
    }
    settings.reset();
}

TEST_CASE("Ring: no other cross-coil link", "[temperature][ring-network]") {
    // T3b (also T13 and T23's): on every two-coil fixture a coil node joins only its own coil, its own leg (never by
    // radiation), a yoke or ambient, or, from its window face, the other coil's front or the other leg.
    auto& settings = Settings::GetInstance();
    for (const auto& id : twoCoilFixtureIds()) {
        INFO(id);
        settings.reset();
        auto magnetic = ringFixture(id);
        auto s = ringSolve(magnetic, 2.0, 0.01);
        checkCoilLinks(s, twoCoilRing(magnetic, s));
        CHECK_THAT(s.heatToAmbient, WithinRel(s.injected, 0.02));
    }
    settings.reset();
}

TEST_CASE("Ring: swapped losses swap the legs", "[temperature][ring-network]") {
    // T3c: unequal losses on F-UI-AB, then swapped: the legs, and each leg's hottest and mean turn, swap; each yoke
    // equals itself (1e-6).
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-AB");
    const auto e = ringCoreExpected(magnetic.get_core());
    auto a = ringSolvePerLeg(magnetic, 2.0, {0.02, 0.005});
    auto b = ringSolvePerLeg(magnetic, 2.0, {0.005, 0.02});
    CHECK_THAT(nodeTemperature(a, legName(e, 0)), WithinRel(nodeTemperature(b, legName(e, 1)), 1e-6));
    CHECK_THAT(nodeTemperature(a, legName(e, 1)), WithinRel(nodeTemperature(b, legName(e, 0)), 1e-6));
    CHECK_THAT(nodeTemperature(a, "Core_Top_Yoke"), WithinRel(nodeTemperature(b, "Core_Top_Yoke"), 1e-6));
    CHECK_THAT(nodeTemperature(a, "Core_Bottom_Yoke"), WithinRel(nodeTemperature(b, "Core_Bottom_Yoke"), 1e-6));
    const auto legsA = turnsPerLeg(a, e), legsB = turnsPerLeg(b, e);
    for (size_t leg = 0; leg < 2; ++leg) {
        CHECK_THAT(legsA[leg].hottest, WithinRel(legsB[1 - leg].hottest, 1e-6));
        CHECK_THAT(legsA[leg].mean, WithinRel(legsB[1 - leg].mean, 1e-6));
    }
    CHECK(legsA[0].mean > legsA[1].mean);
    settings.reset();
}

TEST_CASE("Ring: a bobbin list gives the scalar record's network", "[temperature][ring-network]") {
    // T3d: F-UI-LIST against F-UI-AB, and F-UI-CUT-LIST against F-UI-CUT: the same nodes, resistors and temperatures (1e-9).
    auto& settings = Settings::GetInstance();
    for (const auto& [listId, scalarId] : std::vector<std::pair<std::string, std::string>>{{"F-UI-LIST", "F-UI-AB"}, {"F-UI-CUT-LIST", "F-UI-CUT"}}) {
        INFO(listId << " against " << scalarId);
        settings.reset();
        auto listed = ringSolve(ringFixture(listId), 2.0, 0.01);
        settings.reset();
        auto scalar = ringSolve(ringFixture(scalarId), 2.0, 0.01);
        checkSameNetwork(listed, scalar, 1e-9);
    }
    settings.reset();
}

TEST_CASE("Ring: the coil-to-coil link in closed form", "[temperature][ring-network]") {
    // T3e on F-UI-AB. Per run with both fronts exposed: one CONDUCTION resistor between the fronts, Rface(near, g / 2, sN)
    // + Rface(far, g / 2, sF) over the smaller front area, and one RADIATION resistor between them over the same area
    // (each 1e-9). Envelope F (ruled 2026-12-06): every one of those runs takes the same F, the aligned rectangles as
    // deep as the shorter front's window depth, as tall as the span from the lowest to the highest of the runs, at
    // their area-weighted mean gap; the RADIATION resistor's exchange emissivity uses it, and each front radiates to
    // ambient over (1 - F) of its own run area. Nothing else joins the coils. With equal coils the heat through the
    // pairs sums to 0 (1e-9 W). F-UI-AB's fronts are round turns, so it has one run per facing pair of turns.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-AB");
    const TemperatureConfig base;
    const double kAir = gapAir(base.ambientTemperature);
    auto s = ringSolve(magnetic, 2.0, 0.01, base);
    const auto ring = twoCoilRing(magnetic, s);
    const size_t ambientIdx = s.nodes.size() - 1;
    for (size_t windingIndex = 0; windingIndex < 2; ++windingIndex) {
        // the windings are enamelled: their faces take the default emissivity (ABT #838)
        auto wire = magnetic.get_mutable_coil().resolve_wire(windingIndex);
        REQUIRE(wire.resolve_coating());
        REQUIRE(wire.resolve_coating()->get_type().value() != InsulationWireCoatingType::BARE);
    }
    const double eNear = base.surfaceEmissivity, eFar = base.surfaceEmissivity;
    const auto items = coilItems(s.nodes);
    auto faceArea = [&](size_t nodeIdx) {
        const auto& node = s.nodes[nodeIdx];
        return node.dimensions.height * windowFaceLength(node, ring, legRankOf(node, ring.e));
    };
    auto exposure = [&](size_t nodeIdx, ThermalNodeFace face) { return exposureAcross(s, nodeIdx, face, faceArea(nodeIdx)); };
    const auto runs = windowRuns(s, ring, items, exposure);
    std::map<size_t, double> cover;   // node -> the share of its window face the runs cover
    for (const auto& run : runs) {
        for (size_t k : {run.near, run.far}) {
            if (k != kNoItem) cover[items[k].nodeIdx] += run.height / s.nodes[items[k].nodeIdx].dimensions.height;
        }
    }
    size_t crossConduction = 0, crossRadiation = 0;
    std::set<double> crossEmissivities;
    for (const auto& r : s.resistances) {
        if (!isCrossCoil(s, r)) continue;
        crossConduction += r.type == HeatTransferType::CONDUCTION;
        crossRadiation += r.type == HeatTransferType::RADIATION;
        CHECK((r.type == HeatTransferType::CONDUCTION || r.type == HeatTransferType::RADIATION));
        if (r.type == HeatTransferType::RADIATION) crossEmissivities.insert(r.emissivity);
    }
    struct PairRun {
        size_t nearIdx, farIdx;
        double areaNear, areaFar, gap;
    };
    std::vector<PairRun> pairs;
    double low = std::numeric_limits<double>::max(), high = -low, gapArea = 0, linkArea = 0;
    const double depth = std::min(std::min(2.0 * ring.formers[0]->halfDepth, ring.e.coreDepth), std::min(2.0 * ring.formers[1]->halfDepth, ring.e.coreDepth));
    for (const auto& run : runs) {
        if (run.near == kNoItem || run.far == kNoItem) continue;
        const size_t nearIdx = items[run.near].nodeIdx, farIdx = items[run.far].nodeIdx;
        const double areaNear = windowAreaOver(s.nodes[nearIdx], ring, 0, run.height) * std::min(1.0, exposure(nearIdx, windowFaceOf(0)) / cover.at(nearIdx));
        const double areaFar = windowAreaOver(s.nodes[farIdx], ring, 1, run.height) * std::min(1.0, exposure(farIdx, windowFaceOf(1)) / cover.at(farIdx));
        const double gap = items[run.far].x0 - items[run.near].x1;
        REQUIRE(gap > 0);
        pairs.push_back({nearIdx, farIdx, areaNear, areaFar, gap});
        low = std::min(low, run.y0);
        high = std::max(high, run.y1);
        gapArea += gap * std::min(areaNear, areaFar);
        linkArea += std::min(areaNear, areaFar);
    }
    REQUIRE(!pairs.empty());
    const double F = viewFactorExpected(depth, high - low, gapArea / linkArea);
    const double exchange = 1.0 / ((1.0 - eNear) / eNear + 1.0 / F + (1.0 - eFar) / eFar);
    std::cout << std::setprecision(6) << "F-UI-AB: " << pairs.size() << " run(s) with both fronts exposed; envelope " << depth << " m deep, "
              << high - low << " m tall, mean gap " << gapArea / linkArea << " m: F " << F << " (one run's own rectangle gave "
              << viewFactorExpected(depth, (high - low) / static_cast<double>(pairs.size()), gapArea / linkArea) << ")" << std::endl;
    for (const auto& [nearIdx, farIdx, areaNear, areaFar, gap] : pairs) {
        const auto& nearNode = s.nodes[nearIdx];
        const auto& farNode = s.nodes[farIdx];
        INFO(nearNode.name << " faces " << farNode.name);
        const double expectedR = roundWindowFaceResistance(magnetic, nearNode, ring, 0, gap / 2.0, areaNear / faceArea(nearIdx), kAir) +
                                 roundWindowFaceResistance(magnetic, farNode, ring, 1, gap / 2.0, areaFar / faceArea(farIdx), kAir);
        const ThermalResistanceElement* conduction = nullptr;
        const ThermalResistanceElement* radiation = nullptr;
        for (const auto& r : s.resistances) {
            const bool isPair = (r.nodeFromId == nearIdx && r.nodeToId == farIdx) || (r.nodeFromId == farIdx && r.nodeToId == nearIdx);
            if (!isPair || !isClose(r.area, std::min(areaNear, areaFar), 1e-9)) continue;
            if (r.type == HeatTransferType::CONDUCTION) conduction = &r;
            if (r.type == HeatTransferType::RADIATION) radiation = &r;
        }
        REQUIRE(conduction != nullptr);
        CHECK_THAT(conduction->resistance, WithinRel(expectedR, 1e-9));
        CHECK_THAT(conduction->length, WithinRel(gap, 1e-9));
        REQUIRE(radiation != nullptr);
        CHECK_THAT(radiation->emissivity, WithinRel(exchange, 1e-9));
        CHECK_THAT(radiation->resistance * radiation->area, WithinRel(1.0 / hRadExpected(nearNode.temperature, farNode.temperature, exchange), 1e-9));
        for (const auto& [idx, face, area, emissivity] : std::vector<std::tuple<size_t, ThermalNodeFace, double, double>>{
                 {nearIdx, windowFaceOf(0), (1.0 - F) * areaNear, eNear}, {farIdx, windowFaceOf(1), (1.0 - F) * areaFar, eFar}}) {
            const ThermalResistanceElement* open = nullptr;
            for (const auto& r : s.resistances) {
                if (r.type == HeatTransferType::RADIATION && r.nodeFromId == idx && r.quadrantFrom == face && r.nodeToId == ambientIdx &&
                    isClose(r.area, area, 1e-9)) {
                    open = &r;
                }
            }
            INFO("open end of " << s.nodes[idx].name);
            REQUIRE(open != nullptr);
            CHECK_THAT(open->emissivity, WithinRel(emissivity, 1e-12));
            CHECK_THAT(open->resistance * open->area, WithinRel(1.0 / hRadExpected(s.nodes[idx].temperature, base.ambientTemperature, emissivity), 1e-9));
        }
    }
    // every run between the two coils carries the same F: one exchange emissivity
    CHECK(crossEmissivities.size() == 1);
    CHECK(crossConduction == pairs.size());
    CHECK(crossRadiation == pairs.size());
    CHECK(std::abs(heatAcrossTheWindow(s, ring.e)) < 1e-9);
    settings.reset();
}

TEST_CASE("Ring: taped fronts share one run", "[temperature][ring-network]") {
    // T3e on F-UI-TAPE, whose coils each end on a tape the engine lays over the foil: the facing fronts are single
    // nodes, so the two coils meet in exactly one run, with one CONDUCTION and one RADIATION resistor between the two
    // tapes. Its F is the run's own rectangle (the envelope of one run): the exchange emissivity uses it, and each tape
    // radiates to ambient over (1 - F) of the link's area (1e-9).
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-TAPE");
    auto s = ringSolve(magnetic, 2.0, 0.01);
    const auto ring = twoCoilRing(magnetic, s);
    const size_t ambientIdx = s.nodes.size() - 1;
    const auto items = coilItems(s.nodes);
    auto exposure = [&](size_t nodeIdx, ThermalNodeFace face) {
        const auto& node = s.nodes[nodeIdx];
        return exposureAcross(s, nodeIdx, face, node.dimensions.height * windowFaceLength(node, ring, legRankOf(node, ring.e)));
    };
    std::vector<WindowRun> pairRuns;
    for (const auto& run : windowRuns(s, ring, items, exposure)) {
        if (run.near != kNoItem && run.far != kNoItem) pairRuns.push_back(run);
    }
    REQUIRE(pairRuns.size() == 1);
    const auto& run = pairRuns[0];
    const size_t nearIdx = items[run.near].nodeIdx, farIdx = items[run.far].nodeIdx;
    CHECK(s.nodes[nearIdx].part == ThermalNodePartType::INSULATION_LAYER);
    CHECK(s.nodes[farIdx].part == ThermalNodePartType::INSULATION_LAYER);
    std::vector<const ThermalResistanceElement*> conductions, radiations;
    for (const auto& r : s.resistances) {
        if (!isCrossCoil(s, r)) continue;
        (r.type == HeatTransferType::CONDUCTION ? conductions : radiations).push_back(&r);
    }
    REQUIRE(conductions.size() == 1);
    REQUIRE(radiations.size() == 1);
    const double gap = items[run.far].x0 - items[run.near].x1;
    REQUIRE(gap > 0);
    const double depth = std::min(std::min(2.0 * ring.formers[0]->halfDepth, ring.e.coreDepth), std::min(2.0 * ring.formers[1]->halfDepth, ring.e.coreDepth));
    const double F = viewFactorExpected(depth, run.y1 - run.y0, gap);
    std::cout << std::setprecision(6) << "F-UI-TAPE: one run " << run.y1 - run.y0 << " m tall at " << gap << " m: F " << F << std::endl;
    const double area = conductions[0]->area;   // equal coils: the two fronts' run areas are equal
    CHECK_THAT(radiations[0]->area, WithinRel(area, 1e-9));
    std::array<double, 2> emissivities{};
    for (size_t side = 0; side < 2; ++side) {
        const size_t idx = side == 0 ? nearIdx : farIdx;
        const ThermalResistanceElement* open = nullptr;
        for (const auto& r : s.resistances) {
            if (r.type == HeatTransferType::RADIATION && r.nodeFromId == idx && r.quadrantFrom == windowFaceOf(side) && r.nodeToId == ambientIdx &&
                isClose(r.area, (1.0 - F) * area, 1e-9)) {
                open = &r;
            }
        }
        INFO("open end of " << s.nodes[idx].name);
        REQUIRE(open != nullptr);
        emissivities[side] = open->emissivity;
    }
    const double exchange = 1.0 / ((1.0 - emissivities[0]) / emissivities[0] + 1.0 / F + (1.0 - emissivities[1]) / emissivities[1]);
    CHECK_THAT(radiations[0]->emissivity, WithinRel(exchange, 1e-9));
    settings.reset();
}

TEST_CASE("Ring: formers of two coils in closed form", "[temperature][ring-network]") {
    // T5 on two coils: on each leg every first-layer link equals Rface + wall / (kp x footprint) and nothing else (1e-9).
    // F-UI-LIST gives F-UI-AB's formers, and F-UI-CUT-LIST (each leg its own record) F-UI-CUT's (both legs from the
    // scalar record), to 1e-12; the two legs of each give the same links (1e-9).
    auto& settings = Settings::GetInstance();
    std::map<std::string, std::array<std::vector<double>, 2>> linksOf;
    const TemperatureConfig base;
    const double kAir = gapAir(base.ambientTemperature);
    for (const std::string id : {"F-UI-AB", "F-UI-LIST", "F-UI-CUT", "F-UI-CUT-LIST"}) {
        INFO(id);
        settings.reset();
        auto magnetic = ringFixture(id);
        auto s = ringSolve(magnetic, 2.0, 0.01, base);
        const auto ring = twoCoilRing(magnetic, s);
        for (size_t leg = 0; leg < 2; ++leg) {
            REQUIRE(ring.formers[leg]);
            linksOf[id][leg] = checkFormerLinks(magnetic, s, ring, leg, kAir);
        }
        REQUIRE(linksOf[id][0].size() == linksOf[id][1].size());
        for (size_t i = 0; i < linksOf[id][0].size(); ++i) CHECK_THAT(linksOf[id][1][i], WithinRel(linksOf[id][0][i], 1e-9));
    }
    for (const auto& [listId, scalarId] : std::vector<std::pair<std::string, std::string>>{{"F-UI-LIST", "F-UI-AB"}, {"F-UI-CUT-LIST", "F-UI-CUT"}}) {
        for (size_t leg = 0; leg < 2; ++leg) {
            INFO(listId << " against " << scalarId << ", leg " << leg);
            REQUIRE(linksOf[listId][leg].size() == linksOf[scalarId][leg].size());
            for (size_t i = 0; i < linksOf[listId][leg].size(); ++i) {
                CHECK_THAT(linksOf[listId][leg][i], WithinRel(linksOf[scalarId][leg][i], 1e-12));
            }
        }
    }
    settings.reset();
}

TEST_CASE("Ring: two bare tubes' coil ends in closed form", "[temperature][ring-network]") {
    // T6 on F-UI-TUBE: no Bobbin_ node; on each leg every coil-end link equals D5.6 (1e-9), lands at +/- windowHeight / 2
    // and has its radiation half to the yoke over the same area.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-TUBE");
    const TemperatureConfig base;
    auto s = ringSolve(magnetic, 2.0, 0.01, base);
    const auto ring = twoCoilRing(magnetic, s);
    for (const auto& node : s.nodes) CHECK(node.name.rfind("Bobbin_", 0) == std::string::npos);
    for (size_t leg = 0; leg < 2; ++leg) {
        INFO("leg " << leg);
        REQUIRE(ring.formers[leg]);
        REQUIRE(ring.formers[leg]->flange == 0.0);
        CHECK(checkCoilEnds(magnetic, s, ring, leg, gapAir(base.ambientTemperature)) > 0);
    }
    settings.reset();
}

TEST_CASE("Ring: one coil unpowered", "[temperature][ring-network]") {
    // T12 on F-UI-AB with leg 1's coil unpowered: coil 1 above ambient and below coil 0; the heat through the coil-to-coil
    // link positive, from coil 0 to coil 1; no node hotter than with both coils powered.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-AB");
    const auto e = ringCoreExpected(magnetic.get_core());
    auto unpowered = ringSolvePerLeg(magnetic, 2.0, {0.01, 0.0});
    auto equal = ringSolvePerLeg(magnetic, 2.0, {0.01, 0.01});
    const auto legs = turnsPerLeg(unpowered, e);
    CHECK(legs[1].mean > 25.0);
    CHECK(legs[1].hottest < legs[0].hottest);
    CHECK(legs[1].mean < legs[0].mean);
    CHECK(heatAcrossTheWindow(unpowered, e) > 0);
    REQUIRE(unpowered.nodes.size() == equal.nodes.size());
    for (size_t i = 0; i < unpowered.nodes.size(); ++i) {
        INFO(unpowered.nodes[i].name);
        CHECK(unpowered.nodes[i].temperature <= equal.nodes[i].temperature);
    }
    CHECK_THAT(unpowered.heatToAmbient, WithinRel(unpowered.injected, 0.02));
    settings.reset();
}

TEST_CASE("Ring: a foil front meets a tape front", "[temperature][ring-network]") {
    // T13 on F-UI-TAPE-B: the first coil ends on a foil with no tape over it, the second on a tape. No turn-to-turn or
    // turn-to-tape link joins the coils: every resistor between them joins the two fronts of a run, one CONDUCTION per
    // run with both fronts exposed.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-TAPE-B");
    auto s = ringSolve(magnetic, 2.0, 0.01);
    const auto ring = twoCoilRing(magnetic, s);
    const auto items = coilItems(s.nodes);
    auto exposure = [&](size_t nodeIdx, ThermalNodeFace face) {
        const auto& node = s.nodes[nodeIdx];
        return exposureAcross(s, nodeIdx, face, node.dimensions.height * windowFaceLength(node, ring, legRankOf(node, ring.e)));
    };
    std::map<std::pair<size_t, size_t>, size_t> pairRuns;
    for (const auto& run : windowRuns(s, ring, items, exposure)) {
        if (run.near != kNoItem && run.far != kNoItem) ++pairRuns[{items[run.near].nodeIdx, items[run.far].nodeIdx}];
    }
    REQUIRE(!pairRuns.empty());
    std::map<std::pair<size_t, size_t>, size_t> conductions;
    for (const auto& r : s.resistances) {
        if (!isCrossCoil(s, r)) continue;
        INFO(s.nodes[r.nodeFromId].name << " -> " << s.nodes[r.nodeToId].name << " " << magic_enum::enum_name(r.type));
        const bool isNearFirst = legRankOf(s.nodes[r.nodeFromId], ring.e) == 0;
        const std::pair<size_t, size_t> pair = isNearFirst ? std::make_pair(r.nodeFromId, r.nodeToId) : std::make_pair(r.nodeToId, r.nodeFromId);
        CHECK(pairRuns.count(pair) == 1);
        if (r.type == HeatTransferType::CONDUCTION) ++conductions[pair];
    }
    CHECK(conductions == pairRuns);
    checkCoilLinks(s, ring);
    CHECK_THAT(s.heatToAmbient, WithinRel(s.injected, 0.02));
    settings.reset();
}

TEST_CASE("Ring: each coil's tapes stay in its coil", "[temperature][ring-network]") {
    // T22 on F-UI-CONTIG (C56): coil A's turn-turn and turn-tape resistors, a multiset keyed by node names, faces and type,
    // equal those of coil A alone on the same core with leg 1 bare (1e-12). Coil B's tapes stand at heights between coil
    // A's turns; read by a y-only test they would cut coil A's links.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto both = ringFixture("F-UI-CONTIG");
    const auto e = ringCoreExpected(both.get_core());
    json coil = toJson(both.get_coil());
    std::set<std::string> secondLeg;
    for (const auto& section : coil["sectionsDescription"]) {
        if (section.at("windingWindow") == 1) secondLeg.insert(section.at("name").get<std::string>());
    }
    REQUIRE(!secondLeg.empty());
    auto alone = assemble(both.get_core(), dropSections(coil, secondLeg));
    auto withB = ringSolve(both, 2.0, 0.01);
    settings.reset();
    auto withoutB = ringSolve(alone, 2.0, 0.01);
    using Key = std::tuple<std::string, std::string, std::string, std::string, std::string>;
    auto coilALinks = [&](const RingSolved& s) {
        std::map<Key, std::vector<double>> links;
        for (const auto& r : s.resistances) {
            const auto& a = s.nodes[r.nodeFromId];
            const auto& b = s.nodes[r.nodeToId];
            if (r.type != HeatTransferType::CONDUCTION || !isCoilNode(a) || !isCoilNode(b)) continue;
            if (legRankOf(a, e) != 0 || legRankOf(b, e) != 0) continue;
            links[{a.name, std::string(magic_enum::enum_name(r.quadrantFrom)), b.name, std::string(magic_enum::enum_name(r.quadrantTo)),
                   std::string(magic_enum::enum_name(r.type))}].push_back(r.resistance);
        }
        for (auto& [key, values] : links) std::sort(values.begin(), values.end());
        return links;
    };
    const auto linksWithB = coilALinks(withB), linksWithoutB = coilALinks(withoutB);
    size_t turnToTape = 0;
    for (const auto& [key, values] : linksWithoutB) {
        const auto& from = withoutB.nodes[nodeNamed(withoutB.nodes, std::get<0>(key))];
        const auto& to = withoutB.nodes[nodeNamed(withoutB.nodes, std::get<2>(key))];
        turnToTape += from.part == ThermalNodePartType::INSULATION_LAYER || to.part == ThermalNodePartType::INSULATION_LAYER;
    }
    CHECK(turnToTape > 0);
    CHECK(linksWithB.size() == linksWithoutB.size());
    for (const auto& [key, values] : linksWithoutB) {
        INFO(std::get<0>(key) << " " << std::get<1>(key) << " -> " << std::get<2>(key) << " " << std::get<3>(key));
        REQUIRE(linksWithB.count(key) == 1);
        REQUIRE(linksWithB.at(key).size() == values.size());
        for (size_t i = 0; i < values.size(); ++i) CHECK_THAT(linksWithB.at(key)[i], WithinRel(values[i], 1e-12));
    }
    settings.reset();
}

TEST_CASE("Ring: coils of different shape", "[temperature][ring-network]") {
    // T23 on F-UI-UNEQUAL: the second coil is shorter and thinner. Where the first coil's front faces no coil, its link
    // to leg 1 runs through leg 1's former wall within that former's span, and to the window face (farFaceX) with no
    // wall outside it, each equal to its closed form (1e-9); the heat balances (2 %); T3b holds.
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-UNEQUAL");
    const TemperatureConfig base;
    const double kAir = gapAir(base.ambientTemperature);
    auto s = ringSolve(magnetic, 2.0, 0.01, base);
    const auto ring = twoCoilRing(magnetic, s);
    REQUIRE(ring.formers[0]);
    REQUIRE(ring.formers[1]);
    const size_t farLeg = nodeNamed(s.nodes, legName(ring.e, 1));
    const auto items = coilItems(s.nodes);
    auto faceArea = [&](size_t nodeIdx) {
        const auto& node = s.nodes[nodeIdx];
        return node.dimensions.height * windowFaceLength(node, ring, legRankOf(node, ring.e));
    };
    auto exposure = [&](size_t nodeIdx, ThermalNodeFace face) { return exposureAcross(s, nodeIdx, face, faceArea(nodeIdx)); };
    const auto runs = windowRuns(s, ring, items, exposure);
    std::map<size_t, double> cover;
    std::set<size_t> inPair;   // fronts that also face the other coil: their exposure holds a link of another area
    for (const auto& run : runs) {
        for (size_t k : {run.near, run.far}) {
            if (k != kNoItem) cover[items[k].nodeIdx] += run.height / s.nodes[items[k].nodeIdx].dimensions.height;
        }
        if (run.near != kNoItem && run.far != kNoItem) {
            inPair.insert(items[run.near].nodeIdx);
            inPair.insert(items[run.far].nodeIdx);
        }
    }
    size_t throughWall = 0, outsideSpan = 0;
    for (const auto& run : runs) {
        if (run.near == kNoItem || run.far != kNoItem) continue;
        const size_t nearIdx = items[run.near].nodeIdx;
        if (inPair.count(nearIdx)) continue;
        const auto& node = s.nodes[nearIdx];
        INFO(node.name << (run.throughWall ? " through the wall" : " to the window face") << " over " << run.height);
        const double area = windowAreaOver(node, ring, 0, run.height) * std::min(1.0, exposure(nearIdx, windowFaceOf(0)) / cover.at(nearIdx));
        const double gap = run.surface - items[run.near].x1;
        REQUIRE(gap > 0);
        const double expected = roundWindowFaceResistance(magnetic, node, ring, 0, gap, area / faceArea(nearIdx), kAir) +
                                (run.throughWall && ring.formers[1]->wall > 0 ? ring.formers[1]->wall / (ring.formers[1]->conductivity * area) : 0.0);
        const ThermalResistanceElement* link = nullptr;
        for (const auto& r : s.resistances) {
            if (r.type == HeatTransferType::CONDUCTION && r.nodeFromId == nearIdx && r.nodeToId == farLeg && isClose(r.area, area, 1e-9)) link = &r;
        }
        REQUIRE(link != nullptr);
        CHECK_THAT(link->resistance, WithinRel(expected, 1e-9));
        CHECK_THAT(link->length, WithinRel(gap, 1e-9));
        (run.throughWall ? throughWall : outsideSpan)++;
    }
    double coilLow = std::numeric_limits<double>::max(), coilHigh = -coilLow;
    for (const auto& it : items) {
        if (legRankOf(s.nodes[it.nodeIdx], ring.e) != 0) continue;
        coilLow = std::min(coilLow, it.y0);
        coilHigh = std::max(coilHigh, it.y1);
    }
    std::cout << "F-UI-UNEQUAL: " << throughWall << " lone-front run(s) through leg 1's former wall, " << outsideSpan
              << " to the window face outside its span (leg 1 former with its flanges spans " << ring.formers[1]->bottomY - ring.formers[1]->flange
              << " to " << ring.formers[1]->topY + ring.formers[1]->flange << " m; the first coil " << coilLow << " to " << coilHigh << " m)" << std::endl;
    CHECK(throughWall > 0);
    CHECK(outsideSpan > 0);
    checkCoilLinks(s, ring);
    CHECK_THAT(s.heatToAmbient, WithinRel(s.injected, 0.02));
    settings.reset();
}

TEST_CASE("Ring: simulate converges on two coils", "[temperature][ring-network]") {
    // Review focus 1: MagneticSimulator's loss-temperature loop builds the network many times; with a coil on each leg
    // it must converge, at a 25 kHz sine. The two windings take the same current (ratio 1), so their ampere-turns add:
    // 0.12 A peak to peak drives the ungapped core to about 0.19 T, warm enough that the loop takes more than one
    // iterate (0.05 A gave 0.08 T, a 1.6 K rise, done in one; 2 A gave 3.1 T and 11 kW of core loss, and the loop
    // found no steady temperature, as it should).
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-UI-AB");
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(25000, 1e-3, 25, WaveformLabel::SINUSOIDAL, 0.12, 0.5, 0.0, {1.0});
    OpenMagnetics::Mas simulated;
    REQUIRE_NOTHROW(simulated = MagneticSimulator().simulate(inputs, magnetic));
    REQUIRE(simulated.get_outputs().size() == 1);
    // A point with no thermal operating point carries the reason in its core losses (ABT #2075).
    const std::string reason = simulated.get_outputs()[0].get_core_losses() ? simulated.get_outputs()[0].get_core_losses()->get_method_used() : std::string("no core losses");
    INFO(reason);
    REQUIRE(simulated.get_outputs()[0].get_temperature());
    const double hottest = simulated.get_outputs()[0].get_temperature()->get_maximum_temperature();
    std::cout << std::setprecision(10) << "F-UI-AB simulated at 25 kHz: maximum temperature " << hottest << " C";
    if (simulated.get_outputs()[0].get_core_losses()) {
        const auto coreLosses = simulated.get_outputs()[0].get_core_losses().value();
        std::cout << ", core losses " << coreLosses.get_core_losses() << " W at " << coreLosses.get_temperature() << " C";
        if (coreLosses.get_magnetic_flux_density() && coreLosses.get_magnetic_flux_density()->get_processed() &&
            coreLosses.get_magnetic_flux_density()->get_processed()->get_peak()) {
            std::cout << " (Bpk " << coreLosses.get_magnetic_flux_density()->get_processed()->get_peak().value() << " T)";
        }
    }
    if (simulated.get_outputs()[0].get_winding_losses()) {
        std::cout << ", winding losses " << simulated.get_outputs()[0].get_winding_losses()->get_winding_losses() << " W";
    }
    std::cout << std::endl;
    CHECK(std::isfinite(hottest));
    CHECK(hottest > 25.0);
    settings.reset();
}

TEST_CASE("Ring: size of a big two-coil network", "[.ring-network-time]") {
    // T15 on F-BIG: node count, resistor count and seconds, printed; no limit (decision 5).
    auto& settings = Settings::GetInstance();
    settings.reset();
    auto magnetic = ringFixture("F-BIG");
    const auto start = std::chrono::steady_clock::now();
    auto s = ringSolve(magnetic, 2.0, 0.001);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout << "F-BIG: " << s.nodes.size() << " nodes, " << s.resistances.size() << " resistors, " << s.result.iterationsToConverge
              << " iterations, " << seconds << " s" << std::endl;
    settings.reset();
}

TEST_CASE("Ring: two-coil numbers", "[.ring-two-coil-print]") {
    // The numbers the S4 report quotes, printed: F-UI-AB with equal coils and with leg 1 unpowered, F-UI-A alone,
    // F-UI-UNEQUAL.
    auto& settings = Settings::GetInstance();
    auto print = [&](const std::string& label, const OpenMagnetics::Magnetic& magnetic, const RingSolved& s) {
        const auto e = ringCoreExpected(magnetic.get_core());
        size_t hottest = 0;
        for (size_t i = 0; i < s.nodes.size(); ++i) {
            if (s.nodes[i].temperature > s.nodes[hottest].temperature) hottest = i;
        }
        const auto legs = turnsPerLeg(s, e);
        double conduction = 0, radiation = 0;   // the coil-to-coil resistors in parallel, as conductances
        size_t pairs = 0;
        for (const auto& r : s.resistances) {
            if (!isCrossCoil(s, r)) continue;
            (r.type == HeatTransferType::CONDUCTION ? conduction : radiation) += 1.0 / r.resistance;
            pairs += r.type == HeatTransferType::CONDUCTION;
        }
        std::cout << std::setprecision(6) << label << ": hottest " << s.nodes[hottest].name << " " << s.nodes[hottest].temperature
                  << " C; mean turn leg 0 " << legs[0].mean << " C, leg 1 " << legs[1].mean << " C; hottest turn leg 0 "
                  << legs[0].hottest << " C, leg 1 " << legs[1].hottest << " C; legs " << nodeTemperature(s, legName(e, 0)) << " / "
                  << nodeTemperature(s, legName(e, 1)) << " C; yokes " << nodeTemperature(s, "Core_Top_Yoke") << " / "
                  << nodeTemperature(s, "Core_Bottom_Yoke") << " C; injected " << s.injected << " W, to ambient " << s.heatToAmbient
                  << " W; " << pairs << " coil-to-coil runs, conduction " << (conduction > 0 ? 1.0 / conduction : 0.0)
                  << " K/W, radiation " << (radiation > 0 ? 1.0 / radiation : 0.0) << " K/W in parallel; heat across "
                  << heatAcrossTheWindow(s, e) << " W; " << s.nodes.size() << " nodes, " << s.resistances.size() << " resistors, "
                  << s.result.iterationsToConverge << " iterations" << std::endl;
    };
    settings.reset();
    auto ab = ringFixture("F-UI-AB");
    print("F-UI-AB equal", ab, ringSolvePerLeg(ab, 2.0, {0.01, 0.01}));
    print("F-UI-AB leg 1 unpowered", ab, ringSolvePerLeg(ab, 2.0, {0.01, 0.0}));
    print("F-UI-AB unequal 0.02/0.005", ab, ringSolvePerLeg(ab, 2.0, {0.02, 0.005}));
    settings.reset();
    auto a = ringFixture("F-UI-A");
    print("F-UI-A alone", a, ringSolve(a, 2.0, 0.01));
    settings.reset();
    auto unequal = ringFixture("F-UI-UNEQUAL");
    print("F-UI-UNEQUAL", unequal, ringSolve(unequal, 2.0, 0.01));
    settings.reset();
}

// ---------------------------------------------------------------------------------------------
// T14: the temperature field of a two-leg core, read from the SVG's own coordinates
// ---------------------------------------------------------------------------------------------

namespace {

// One drawn shape, in metres (the painter's scale undone; y up).
struct SvgShape {
    std::string kind;    // "polygon" or "circle"
    std::string label;   // the <title>, empty for the background and the colour bar
    double minX, maxX, minY, maxY;
    double centreX() const { return (minX + maxX) / 2.0; }
    double centreY() const { return (minY + maxY) / 2.0; }
};

std::vector<SvgShape> readSvgShapes(const std::string& svg) {
    const double scale = Constants().coilPainterScale;
    std::vector<SvgShape> shapes;
    std::regex element(R"(<(polygon|circle)\b([^>]*)>\s*(?:<title>([^<]*)</title>)?)");
    std::regex number(R"([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)");
    auto attribute = [](const std::string& attributes, const std::string& name) {
        std::smatch found;
        std::regex pattern(" " + name + "=\"([^\"]*)\"");
        std::string padded = " " + attributes;
        return std::regex_search(padded, found, pattern) ? found[1].str() : std::string();
    };
    for (std::sregex_iterator it(svg.begin(), svg.end(), element), end; it != end; ++it) {
        SvgShape shape;
        shape.kind = (*it)[1].str();
        shape.label = (*it)[3].matched ? (*it)[3].str() : "";
        const std::string attributes = (*it)[2].str();
        if (shape.kind == "circle") {
            const double cx = std::stod(attribute(attributes, "cx")) / scale;
            const double cy = -std::stod(attribute(attributes, "cy")) / scale;
            const double r = std::stod(attribute(attributes, "r")) / scale;
            shape = {shape.kind, shape.label, cx - r, cx + r, cy - r, cy + r};
        } else {
            const std::string points = attribute(attributes, "points");
            std::vector<double> values;
            for (std::sregex_iterator n(points.begin(), points.end(), number); n != std::sregex_iterator(); ++n) {
                values.push_back(std::stod(n->str()));
            }
            REQUIRE(values.size() >= 6);
            shape.minX = shape.minY = std::numeric_limits<double>::max();
            shape.maxX = shape.maxY = std::numeric_limits<double>::lowest();
            for (size_t i = 0; i + 1 < values.size(); i += 2) {
                shape.minX = std::min(shape.minX, values[i] / scale);
                shape.maxX = std::max(shape.maxX, values[i] / scale);
                shape.minY = std::min(shape.minY, -values[i + 1] / scale);
                shape.maxY = std::max(shape.maxY, -values[i + 1] / scale);
            }
        }
        shapes.push_back(shape);
    }
    return shapes;
}

// The node a title names: the text before the colon that starts its temperature.
std::string nodeOfLabel(const std::string& label) {
    return label.substr(0, label.find(':'));
}

const SvgShape* findShape(const std::vector<SvgShape>& shapes, const std::string& node) {
    for (const auto& shape : shapes) {
        if (nodeOfLabel(shape.label) == node) return &shape;
    }
    return nullptr;
}

// The leg the network winds each turn and tape on (its woundColumnIndex, which the network reads from the item's
// section), by node name. The painter tests take an item's leg from here, not from the painter's rule or its code.
std::map<std::string, size_t> networkLegs(const RingSolved& solved) {
    std::map<std::string, size_t> legs;
    for (const auto& node : solved.nodes) {
        if ((node.part == ThermalNodePartType::TURN || node.part == ThermalNodePartType::INSULATION_LAYER) && node.woundColumnIndex) {
            legs[node.name] = node.woundColumnIndex.value();
        }
    }
    return legs;
}

size_t networkLeg(const std::map<std::string, size_t>& legs, const std::string& node) {
    const auto found = legs.find(node);
    if (found == legs.end()) {
        throw std::runtime_error("the network has no turn or tape node named " + node + ", or puts it on no leg");
    }
    return found->second;
}

}  // namespace

TEST_CASE("Ring: the temperature field draws both legs where they stand", "[temperature][ring-network][painter]") {
    // The field is read from the SVG's element coordinates. The first leg's axis stands at x = 0, so its
    // far-side crossings (x < 0) and its own left edge lie on what used to be bare canvas.
    const char* dirName = std::getenv("MKF_THERMAL_SVG_DIR");
    const auto outDir = dirName != nullptr && std::string(dirName) != "" ? std::filesystem::path(dirName)
                                                                         : std::filesystem::temp_directory_path();
    std::filesystem::create_directories(outDir);
    const double tolerance = 5e-6;   // m: the SVG keeps one decimal of its 30000 units per metre

    for (const std::string id : {"F-UI-AB", "F-UI-B", "F-UI-SPACER", "F-UI-TAPE", "F-UI-TAPE-B",
                                 "F-UR-AB-TAPE", "F-UI-PAST-MIDLINE", "F-UI-PAST-MIDLINE-B-UNCROSSED"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        auto magnetic = ringFixture(id);
        auto solved = ringSolve(magnetic, 2.0, 0.01);
        std::map<std::string, double> temperatures;
        for (const auto& node : solved.nodes) temperatures[node.name] = node.temperature;

        OpenMagnetics::Painter painter(outDir / ("thermal_ring_" + id + ".svg"));
        painter.paint_temperature_field(magnetic, temperatures, true);
        const auto shapes = readSvgShapes(painter.export_svg());

        auto core = magnetic.get_core();
        auto processed = core.get_processed_description().value();
        auto columns = processed.get_columns();
        REQUIRE(columns.size() == 2);

        // The background is the first shape drawn; the colour bar is the untitled rest.
        std::vector<SvgShape> untitled;
        for (const auto& shape : shapes) if (shape.label.empty()) untitled.push_back(shape);
        REQUIRE(untitled.size() > 2);
        const SvgShape background = untitled.front();
        double barLeft = std::numeric_limits<double>::max();
        for (size_t i = 1; i < untitled.size(); ++i) barLeft = std::min(barLeft, untitled[i].minX);

        // Everything drawn with a name lies inside the background, left of the colour bar.
        for (const auto& shape : shapes) {
            if (shape.label.empty()) continue;
            CAPTURE(shape.label);
            CHECK(shape.minX >= background.minX - tolerance);
            CHECK(shape.maxX <= background.maxX + tolerance);
            CHECK(shape.minY >= background.minY - tolerance);
            CHECK(shape.maxY <= background.maxY + tolerance);
            CHECK(shape.maxX <= barLeft + tolerance);
        }

        // Each leg at its own x, full width and height; the first leg from its left edge.
        for (size_t i = 0; i < 2; ++i) {
            const auto* leg = findShape(shapes, "Core_Column_" + std::to_string(i));
            REQUIRE(leg != nullptr);
            CAPTURE(i);
            CHECK_THAT(leg->centreX(), Catch::Matchers::WithinAbs(columns[i].get_coordinates()[0], tolerance));
            CHECK_THAT(leg->maxX - leg->minX, Catch::Matchers::WithinAbs(columns[i].get_width(), tolerance));
            CHECK_THAT(leg->maxY - leg->minY, Catch::Matchers::WithinAbs(columns[i].get_height(), tolerance));
        }
        const size_t lower = columns[0].get_coordinates()[0] <= columns[1].get_coordinates()[0] ? 0 : 1;
        const auto* firstLeg = findShape(shapes, "Core_Column_" + std::to_string(lower));
        CHECK_THAT(firstLeg->minX, Catch::Matchers::WithinAbs(columns[lower].get_coordinates()[0] - columns[lower].get_width() / 2.0, tolerance));
        CHECK(firstLeg->minX < 0);

        // Each yoke at its own thickness, over both legs. The plate of a piece-and-plate core is the top yoke.
        const double yokes = processed.get_height() - columns[0].get_height();
        double top = yokes / 2.0, bottom = yokes / 2.0;
        if (core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE) {
            auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
            if (dimensions.contains("B2")) {
                top = dimensions["B2"];
                bottom = yokes - top;
            }
        }
        const double planMinX = columns[lower].get_coordinates()[0] - columns[lower].get_width() / 2.0;
        const double planMaxX = columns[1 - lower].get_coordinates()[0] + columns[1 - lower].get_width() / 2.0;
        for (const auto& [name, thickness] : std::vector<std::pair<std::string, double>>{{"Core_Top_Yoke", top}, {"Core_Bottom_Yoke", bottom}}) {
            const auto* yoke = findShape(shapes, name);
            REQUIRE(yoke != nullptr);
            CAPTURE(name, thickness);
            CHECK_THAT(yoke->maxY - yoke->minY, Catch::Matchers::WithinAbs(thickness, tolerance));
            CHECK_THAT(yoke->minX, Catch::Matchers::WithinAbs(planMinX, tolerance));
            CHECK_THAT(yoke->maxX, Catch::Matchers::WithinAbs(planMaxX, tolerance));
        }

        // Every second crossing is drawn at its own x, and a leg with crossings gets each tape's far side
        // mirrored about the leg's axis. A turn's or tape's leg is the one the network winds it on.
        const auto legOfNode = networkLegs(solved);
        std::set<size_t> legsWithCrossings;
        size_t crossings = 0, leftOfFirstLeg = 0;
        const auto turns = magnetic.get_coil().get_turns_description().value();
        for (const auto& turn : turns) {
            if (!turn.get_additional_coordinates()) continue;
            legsWithCrossings.insert(networkLeg(legOfNode, turn.get_name()));
            const auto additionalCoordinates = turn.get_additional_coordinates().value();
            for (const auto& crossing : additionalCoordinates) {
                ++crossings;
                if (crossing[0] < columns[lower].get_coordinates()[0]) ++leftOfFirstLeg;
                // One crossing per turn here, titled "<turn>_outer".
                const auto* drawn = findShape(shapes, turn.get_name() + "_outer");
                REQUIRE(drawn != nullptr);
                CHECK_THAT(drawn->centreX(), Catch::Matchers::WithinAbs(crossing[0], tolerance));
            }
        }
        CHECK(crossings > 0);
        // The room-side crossings of the first leg stand at x < its axis; a coil on the second leg alone has none there.
        if (id != "F-UI-B" && id != "F-UI-TAPE-B") CHECK(leftOfFirstLeg > 0);
        size_t tapes = 0;
        for (const auto& shape : shapes) {
            const std::string node = nodeOfLabel(shape.label);
            if (node.rfind("L_", 0) != 0 || node.find("far side") != std::string::npos) continue;
            ++tapes;
            const size_t leg = networkLeg(legOfNode, node);
            const double axis = columns[leg].get_coordinates()[0];
            const auto* far = findShape(shapes, node + " (far side)");
            CAPTURE(node);
            if (legsWithCrossings.count(leg)) {
                REQUIRE(far != nullptr);
                CHECK_THAT(far->centreX(), Catch::Matchers::WithinAbs(2.0 * axis - shape.centreX(), tolerance));
                CHECK_THAT(far->maxX - far->minX, Catch::Matchers::WithinAbs(shape.maxX - shape.minX, tolerance));
                CHECK_THAT(far->centreY(), Catch::Matchers::WithinAbs(shape.centreY(), tolerance));
            } else {
                CHECK(far == nullptr);
            }
        }
        if (id.rfind("F-UI-TAPE", 0) == 0) CHECK(tapes > 0);
    }
}

// ---------------------------------------------------------------------------------------------
// T14, the former: each wound leg's wall on the temperature field
// ---------------------------------------------------------------------------------------------

namespace {

// The middle of a wall's title: the wall has no node, and the title says so.
const std::string kWallTitle = " (between leg and first layer): ";

// A drawn polygon's corners in metres (the painter's scale undone; y up), with its title.
struct SvgPolygon {
    std::string label;
    std::vector<std::array<double, 2>> corners;
    double centreX() const {
        double sum = 0;
        for (const auto& corner : corners) sum += corner[0];
        return sum / static_cast<double>(corners.size());
    }
    double minX() const {
        double x = std::numeric_limits<double>::max();
        for (const auto& corner : corners) x = std::min(x, corner[0]);
        return x;
    }
};

std::vector<SvgPolygon> readSvgPolygons(const std::string& svg) {
    const double scale = Constants().coilPainterScale;
    std::vector<SvgPolygon> polygons;
    std::regex element(R"(<polygon\b([^>]*)>\s*(?:<title>([^<]*)</title>)?)");
    std::regex pointsAttribute(R"( points="([^"]*)\")");
    std::regex number(R"([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)");
    for (std::sregex_iterator it(svg.begin(), svg.end(), element), end; it != end; ++it) {
        SvgPolygon polygon;
        polygon.label = (*it)[2].matched ? (*it)[2].str() : "";
        const std::string attributes = " " + (*it)[1].str();
        std::smatch points;
        REQUIRE(std::regex_search(attributes, points, pointsAttribute));
        const std::string text = points[1].str();
        std::vector<double> values;
        for (std::sregex_iterator n(text.begin(), text.end(), number); n != std::sregex_iterator(); ++n) {
            values.push_back(std::stod(n->str()));
        }
        REQUIRE(values.size() >= 6);
        REQUIRE(values.size() % 2 == 0);
        for (size_t i = 0; i + 1 < values.size(); i += 2) {
            polygon.corners.push_back({values[i] / scale, -values[i + 1] / scale});
        }
        polygons.push_back(polygon);
    }
    return polygons;
}

std::string wallTitleStart(size_t column) {
    return "Bobbin_Column_" + std::to_string(column) + kWallTitle;
}

std::vector<SvgPolygon> wallsOfColumn(const std::vector<SvgPolygon>& polygons, size_t column) {
    std::vector<SvgPolygon> walls;
    for (const auto& polygon : polygons) {
        if (polygon.label.rfind(wallTitleStart(column), 0) == 0) walls.push_back(polygon);
    }
    return walls;
}

// The temperature a title prints, after its last ": ".
double titleTemperature(const std::string& label) {
    return std::stod(label.substr(label.rfind(": ") + 2));
}

std::string oneDecimal(double value) {
    std::stringstream stream;
    stream << std::fixed << std::setprecision(1) << value;
    return stream.str();
}

bool isLegWound(const RingSolved& s, const RingCoreExpected& e, size_t leg) {
    for (const auto& node : s.nodes) {
        if (node.part == ThermalNodePartType::TURN && legRankOf(node, e) == leg) return true;
    }
    return false;
}

// The items the network joins to `leg` through its former's wall, turns and tapes alike: the conduction links from an
// item of that leg's own coil, on its face toward the leg, to the leg's node (createRingCoilToLegConnections). The
// painter picks its items from the coil's description, so the test reads them from the network instead.
std::set<size_t> firstLayerNodes(const RingSolved& s, const RingCoreExpected& e, size_t leg) {
    const size_t legIdx = nodeNamed(s.nodes, legName(e, leg));
    std::set<size_t> items;
    for (const auto& r : s.resistances) {
        if (r.type != HeatTransferType::CONDUCTION || r.nodeToId != legIdx || r.quadrantFrom != ownLegFaceOf(leg)) continue;
        const auto& node = s.nodes[r.nodeFromId];
        if ((node.part == ThermalNodePartType::TURN || node.part == ThermalNodePartType::INSULATION_LAYER) && legRankOf(node, e) == leg) {
            items.insert(r.nodeFromId);
        }
    }
    return items;
}

// The mean temperature of those items.
std::optional<double> firstLayerMean(const RingSolved& s, const RingCoreExpected& e, size_t leg) {
    const auto items = firstLayerNodes(s, e, leg);
    if (items.empty()) return std::nullopt;
    double sum = 0;
    for (size_t idx : items) sum += s.nodes[idx].temperature;
    return sum / static_cast<double>(items.size());
}

// Every node temperature of a solve, as the painter takes them.
std::map<std::string, double> temperaturesOf(const RingSolved& s) {
    std::map<std::string, double> temperatures;
    for (const auto& node : s.nodes) temperatures[node.name] = node.temperature;
    return temperatures;
}

// One leg's wall as the network's record states it. The record is the one that owns the leg's bobbin window
// (TemperatureRing.cpp, formerRecord): with a bobbin list, the element whose windows hold the merged window; else the
// bobbin. The tube's outer face is the record's column width when the record's window starts there, else the leg plus
// the record's wall (ringFormer). The flanges reach the record window's width past the tube, as the coil plot draws
// them, and stop at the window's midline when both legs are wound.
struct RecordWall {
    double bore = 0, outerFace = 0, flange = 0, bottomY = 0, topY = 0, reach = 0;
};

RecordWall recordWall(const OpenMagnetics::Magnetic& magnetic, const RingCoreExpected& e, size_t leg) {
    const auto& coil = magnetic.get_coil();
    const auto merged = std::get<OpenMagnetics::Bobbin>(coil.get_bobbin()).get_processed_description().value();
    const size_t mainColumn = magnetic.get_core().get_main_column_index();
    std::optional<size_t> mergedWindow;
    std::set<size_t> woundColumns;
    const auto sections = coil.get_sections_description().value();
    for (const auto& section : sections) {
        if (section.get_type() != ElectricalType::CONDUCTION) continue;
        const size_t window = coil.resolve_section_winding_window_index(section);
        const auto edge = merged.get_winding_windows().at(window).get_column();
        const size_t column = edge ? static_cast<size_t>(edge.value()) : mainColumn;
        woundColumns.insert(column);
        if (column == e.column[leg]) mergedWindow = window;
    }
    REQUIRE(mergedWindow);
    auto record = std::get<OpenMagnetics::Bobbin>(coil.get_bobbin());
    size_t localWindow = mergedWindow.value();
    const auto& list = coil.get_per_column_bobbins();
    if (list && !list->empty()) {
        bool isFound = false;
        size_t start = 0;
        for (const auto& element : list.value()) {
            REQUIRE(std::holds_alternative<OpenMagnetics::Bobbin>(element));
            const auto& candidate = std::get<OpenMagnetics::Bobbin>(element);
            const size_t count = candidate.get_processed_description().value().get_winding_windows().size();
            if (mergedWindow.value() < start + count) {
                record = candidate;
                localWindow = mergedWindow.value() - start;
                isFound = true;
                break;
            }
            start += count;
        }
        REQUIRE(isFound);
    }
    const auto processed = record.get_processed_description().value();
    const auto window = processed.get_winding_windows().at(localWindow);
    const double columnWidth = processed.get_column_width().value_or(processed.get_column_depth());
    const double t = processed.get_column_thickness();
    RecordWall wall;
    const bool isRecordFormer =
        std::abs(std::abs(window.get_coordinates().value()[0] - e.axisX[leg]) - window.get_width().value() / 2.0 - columnWidth) <= 1e-6;
    wall.outerFace = isRecordFormer ? columnWidth : e.width[leg] / 2.0 + t;
    wall.bore = wall.outerFace - t;
    wall.flange = processed.get_wall_thickness();
    const auto mergedOfLeg = merged.get_winding_windows().at(mergedWindow.value());
    wall.bottomY = mergedOfLeg.get_coordinates().value()[1] - mergedOfLeg.get_height().value() / 2.0;
    wall.topY = mergedOfLeg.get_coordinates().value()[1] + mergedOfLeg.get_height().value() / 2.0;
    wall.reach = wall.flange > 0 ? wall.outerFace + window.get_width().value() : wall.outerFace;
    if (woundColumns.size() == 2) {
        const double midline = (e.axisX[0] + e.width[0] / 2.0 + e.axisX[1] - e.width[1] / 2.0) / 2.0;
        wall.reach = std::max(wall.outerFace, std::min(wall.reach, std::abs(midline - e.axisX[leg])));
    }
    return wall;
}

std::vector<SvgPolygon> paintedPolygons(const OpenMagnetics::Magnetic& magnetic, const std::map<std::string, double>& temperatures,
                                        const std::filesystem::path& file) {
    OpenMagnetics::Painter painter(file);
    painter.paint_temperature_field(magnetic, temperatures, true);
    return readSvgPolygons(painter.export_svg());
}

std::filesystem::path thermalSvgDir() {
    const char* dirName = std::getenv("MKF_THERMAL_SVG_DIR");
    const auto outDir = dirName != nullptr && std::string(dirName) != "" ? std::filesystem::path(dirName)
                                                                         : std::filesystem::temp_directory_path();
    std::filesystem::create_directories(outDir);
    return outDir;
}

// The coil of `magnetic` on the same record with the tube's wall taken out.
OpenMagnetics::Magnetic withoutTubeWall(const OpenMagnetics::Magnetic& magnetic) {
    json coil = toJson(magnetic.get_coil());
    REQUIRE(coil.at("bobbin").is_object());
    coil["bobbin"]["processedDescription"]["columnThickness"] = 0.0;
    return assemble(magnetic.get_core(), coil);
}

}  // namespace

TEST_CASE("Ring: the temperature field draws each former's wall between its leg and its first layer", "[temperature][ring-network][painter]") {
    // A former has no node: the ring network charges its wall in series between the leg and the items nearest it,
    // turns and tapes. The field draws the wall on both sides of each wound leg, where the bobbin record puts it, at
    // the midpoint of the leg's temperature and the mean of those items' temperatures. The clearance between the bore
    // and the leg is left as background. Shapes are read from the SVG's coordinates and titles, never through a CSS
    // class. F-UI-TAPE-MARKER, F-UI-TAPE-UNDER and F-UR-AB are built for the painter's choice of items: a marker that
    // hides nothing, a tape that hides the turns, and turns that stand nearer the other leg's axis.
    const auto outDir = thermalSvgDir();
    const double tolerance = 5e-6;   // m: the SVG keeps one decimal of its 30000 units per metre

    for (const std::string id : {"F-UI-A", "F-UI-B", "F-UI-AB", "F-UI-SPACER", "F-UI-TAPE", "F-UI-TAPE-B", "F-UI-LIST",
                                 "F-UI-TUBE", "F-UI-CUT", "F-UI-CUT-LIST", "F-UI-UNEQUAL", "F-UI-CONTIG", "F-UI-B-NOSEC",
                                 "F-UI-TAPE-MARKER", "F-UI-TAPE-UNDER", "F-U1", "F-UR", "F-UR-AB", "F-UT", "F-C"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        auto magnetic = ringFixture(id);
        auto solved = ringSolve(magnetic, 2.0, 0.01);
        const auto e = ringCoreExpected(magnetic.get_core());
        std::map<std::string, double> temperatures;
        for (const auto& node : solved.nodes) temperatures[node.name] = node.temperature;
        const auto polygons = paintedPolygons(magnetic, temperatures, outDir / ("thermal_ring_wall_" + id + ".svg"));

        // The same field from every temperature times 1e9: the title's one decimal then holds the painted value to
        // about 1e-12 of itself.
        std::map<std::string, double> scaled;
        for (const auto& [name, temperature] : temperatures) scaled[name] = temperature * 1e9;
        const auto scaledPolygons = paintedPolygons(magnetic, scaled, outDir / ("thermal_ring_wall_" + id + "_scaled.svg"));

        // No turn or tape has a temperature: the network solved no first layer, so no wall is drawn.
        std::map<std::string, double> withoutCoil;
        for (const auto& node : solved.nodes) {
            if (node.part != ThermalNodePartType::TURN && node.part != ThermalNodePartType::INSULATION_LAYER) {
                withoutCoil[node.name] = node.temperature;
            }
        }
        const auto bareCoilPolygons = paintedPolygons(magnetic, withoutCoil, outDir / ("thermal_ring_wall_" + id + "_nocoil.svg"));

        size_t woundLegs = 0;
        for (size_t leg = 0; leg < 2; ++leg) {
            CAPTURE(leg);
            const size_t column = e.column[leg];
            const auto walls = wallsOfColumn(polygons, column);
            CHECK(wallsOfColumn(bareCoilPolygons, column).empty());
            if (!isLegWound(solved, e, leg)) {
                CHECK(walls.empty());
                continue;
            }
            ++woundLegs;
            REQUIRE(walls.size() == 2);

            // One wall on each side of the leg: its inner face at the bore, its outer face at the former's half width
            // over the leg's bobbin window, and its flanges, if any, at the window's ends.
            const auto former = formerExpected(magnetic, e, leg);
            const double bore = former.halfWidth - former.wall;
            std::set<int> sides;
            for (const auto& wall : walls) {
                const int side = wall.centreX() > e.axisX[leg] ? 1 : -1;
                sides.insert(side);
                double innerFace = std::numeric_limits<double>::max();
                double minY = std::numeric_limits<double>::max(), maxY = std::numeric_limits<double>::lowest();
                std::vector<double> outerFaceY;
                for (const auto& corner : wall.corners) {
                    const double fromAxis = side * (corner[0] - e.axisX[leg]);
                    innerFace = std::min(innerFace, fromAxis);
                    minY = std::min(minY, corner[1]);
                    maxY = std::max(maxY, corner[1]);
                    if (std::abs(fromAxis - former.halfWidth) <= tolerance) outerFaceY.push_back(corner[1]);
                }
                CAPTURE(side, wall.label);
                CHECK_THAT(innerFace, Catch::Matchers::WithinAbs(bore, tolerance));
                REQUIRE(outerFaceY.size() == 2);
                CHECK_THAT(std::min(outerFaceY[0], outerFaceY[1]), Catch::Matchers::WithinAbs(former.bottomY, tolerance));
                CHECK_THAT(std::max(outerFaceY[0], outerFaceY[1]), Catch::Matchers::WithinAbs(former.topY, tolerance));
                CHECK_THAT(minY, Catch::Matchers::WithinAbs(former.bottomY - former.flange, tolerance));
                CHECK_THAT(maxY, Catch::Matchers::WithinAbs(former.topY + former.flange, tolerance));
            }
            CHECK(sides.size() == 2);

            // Its temperature: the midpoint of the leg's and the mean of the items the network joins to the leg.
            const double legTemperature = temperatures.at(legName(e, leg));
            const auto firstLayer = firstLayerMean(solved, e, leg);
            REQUIRE(firstLayer);
            const double expected = (legTemperature + firstLayer.value()) / 2.0;
            for (const auto& wall : walls) {
                CHECK(wall.label.rfind(wallTitleStart(column) + oneDecimal(expected) + " ", 0) == 0);
            }
            const auto scaledWalls = wallsOfColumn(scaledPolygons, column);
            REQUIRE(scaledWalls.size() == 2);
            for (const auto& wall : scaledWalls) {
                CHECK_THAT(titleTemperature(wall.label), Catch::Matchers::WithinRel(expected * 1e9, 1e-9));
            }
        }
        CHECK(woundLegs > 0);
    }
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: a former with no wall draws no wall on the temperature field", "[temperature][ring-network][painter]") {
    // F-UI-A's field painted on the same record with the tube's wall taken out; its bare leg 1 draws none either.
    Settings::GetInstance().reset();
    auto magnetic = ringFixture("F-UI-A");
    auto solved = ringSolve(magnetic, 2.0, 0.01);
    std::map<std::string, double> temperatures;
    for (const auto& node : solved.nodes) temperatures[node.name] = node.temperature;
    const auto polygons = paintedPolygons(withoutTubeWall(magnetic), temperatures, thermalSvgDir() / "thermal_ring_wall_F-UI-A_no_wall.svg");
    size_t legs = 0;
    for (const auto& polygon : polygons) {
        CAPTURE(polygon.label);
        CHECK(polygon.label.find(kWallTitle) == std::string::npos);
        if (polygon.label.rfind("Core_Column_", 0) == 0) ++legs;
    }
    // The field is still there, without the wall.
    CHECK(legs == 2);
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: the temperature field draws no wall where the network solved no first layer", "[temperature][ring-network][painter]") {
    // A core-only solve of a wound two-leg core gives its legs and yokes temperatures and its coil none. The network
    // solved no first layer, so the field draws no wall, rather than one coloured at the leg's temperature. The full
    // solve of the same magnetic draws the wound leg's two.
    Settings::GetInstance().reset();
    auto magnetic = ringFixture("F-UI-A");
    const auto e = ringCoreExpected(magnetic.get_core());
    const auto coreOnly = temperaturesOf(ringSolve(magnetic, 2.0, 0, coreOnlyConfig()));
    REQUIRE(coreOnly.count(legName(e, 0)) == 1);
    size_t legs = 0;
    for (const auto& polygon : paintedPolygons(magnetic, coreOnly, thermalSvgDir() / "thermal_ring_wall_F-UI-A_core_only.svg")) {
        CAPTURE(polygon.label);
        CHECK(polygon.label.find(kWallTitle) == std::string::npos);
        if (polygon.label.rfind("Core_Column_", 0) == 0) ++legs;
    }
    CHECK(legs == 2);
    const auto polygons = paintedPolygons(magnetic, temperaturesOf(ringSolve(magnetic, 2.0, 0.01)),
                                          thermalSvgDir() / "thermal_ring_wall_F-UI-A_solved.svg");
    CHECK(wallsOfColumn(polygons, e.column[0]).size() == 2);
    CHECK(wallsOfColumn(polygons, e.column[1]).empty());
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: the wall test's first-layer fixtures hold the cases they are built for", "[temperature][ring-network][painter]") {
    // The wall test checks F-UI-TAPE-MARKER, F-UI-TAPE-UNDER and F-UR-AB against the network's own links. This checks
    // that each fixture still holds the case it was built for, so a change to the winder cannot quietly empty that check.
    auto hasNode = [](const RingSolved& s, const std::set<size_t>& nodes, const std::function<bool(const ThermalNetworkNode&)>& is) {
        return std::any_of(nodes.begin(), nodes.end(), [&](size_t idx) { return is(s.nodes[idx]); });
    };
    {
        // The tape between the first leg's primary and foil has no thickness: the network makes no node of it, so the
        // foil faces the leg where the primary does not cover it. The dropped tape keeps its number: the second leg's
        // first tape is still L_2.
        Settings::GetInstance().reset();
        auto magnetic = ringFixture("F-UI-TAPE-MARKER");
        const auto solved = ringSolve(magnetic, 2.0, 0.01);
        const auto e = ringCoreExpected(magnetic.get_core());
        CHECK(std::none_of(solved.nodes.begin(), solved.nodes.end(), [](const ThermalNetworkNode& n) { return n.name == "L_0"; }));
        CHECK(hasNode(solved, firstLayerNodes(solved, e, 0), [](const ThermalNetworkNode& n) {
            return n.part == ThermalNodePartType::TURN && n.name.rfind("Secondary ", 0) == 0;
        }));
        CHECK(hasNode(solved, firstLayerNodes(solved, e, 1), [](const ThermalNetworkNode& n) { return n.name == "L_2"; }));
    }
    {
        // The tape on the first leg's former hides every turn of that leg from it.
        Settings::GetInstance().reset();
        auto magnetic = ringFixture("F-UI-TAPE-UNDER");
        const auto solved = ringSolve(magnetic, 2.0, 0.01);
        const auto e = ringCoreExpected(magnetic.get_core());
        const auto firstLayer = firstLayerNodes(solved, e, 0);
        CHECK(!firstLayer.empty());
        CHECK(!hasNode(solved, firstLayer, [](const ThermalNetworkNode& n) { return n.part != ThermalNodePartType::INSULATION_LAYER; }));
    }
    {
        // A turn wound on the wide leg stands between the midpoint of the axes and the window's midline, so it is
        // nearer the narrow leg's axis, and part of its height passes the narrow leg's coil.
        Settings::GetInstance().reset();
        auto magnetic = ringFixture("F-UR-AB");
        const auto solved = ringSolve(magnetic, 2.0, 0.01);
        const auto e = ringCoreExpected(magnetic.get_core());
        REQUIRE(e.width[0] > e.width[1]);
        const double axisMidpoint = (e.axisX[0] + e.axisX[1]) / 2.0;
        const double midline = (e.axisX[0] + e.width[0] / 2.0 + e.axisX[1] - e.width[1] / 2.0) / 2.0;
        double narrowLow = std::numeric_limits<double>::max(), narrowHigh = std::numeric_limits<double>::lowest();
        for (const auto& node : solved.nodes) {
            if (node.part != ThermalNodePartType::TURN || legRankOf(node, e) != 1) continue;
            narrowLow = std::min(narrowLow, node.physicalCoordinates[1] - node.dimensions.height / 2.0);
            narrowHigh = std::max(narrowHigh, node.physicalCoordinates[1] + node.dimensions.height / 2.0);
        }
        REQUIRE(narrowLow < narrowHigh);
        CHECK(std::any_of(solved.nodes.begin(), solved.nodes.end(), [&](const ThermalNetworkNode& n) {
            if (n.part != ThermalNodePartType::TURN || legRankOf(n, e) != 0) return false;
            const double x = n.physicalCoordinates[0];
            const bool isPastNarrowCoil = n.physicalCoordinates[1] + n.dimensions.height / 2.0 > narrowHigh ||
                                          n.physicalCoordinates[1] - n.dimensions.height / 2.0 < narrowLow;
            return x > axisMidpoint && x < midline && isPastNarrowCoil;
        }));
    }
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: each leg's wall on the temperature field comes from its own bobbin record", "[temperature][ring-network][painter]") {
    // The record that owns a leg's bobbin window gives that leg's wall: its bore, its outer face, and its flanges'
    // thickness and reach. F-UI-CUT-LIST-THICK's two records differ in their tube's wall, F-UI-UNEQUAL's in their
    // window's height; F-UI-B-NOSEC has one record, on the second leg.
    const double tolerance = 5e-6;   // m: the SVG keeps one decimal of its 30000 units per metre
    for (const std::string id : {"F-UI-CUT-LIST-THICK", "F-UI-UNEQUAL", "F-UI-B-NOSEC", "F-UI-LIST", "F-UI-CUT-LIST"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        auto magnetic = ringFixture(id);
        const auto solved = ringSolve(magnetic, 2.0, 0.01);
        const auto e = ringCoreExpected(magnetic.get_core());
        const auto polygons = paintedPolygons(magnetic, temperaturesOf(solved), thermalSvgDir() / ("thermal_ring_record_" + id + ".svg"));
        std::array<std::optional<RecordWall>, 2> records;
        for (size_t leg = 0; leg < 2; ++leg) {
            CAPTURE(leg);
            const auto walls = wallsOfColumn(polygons, e.column[leg]);
            if (!isLegWound(solved, e, leg)) {
                CHECK(walls.empty());
                continue;
            }
            REQUIRE(walls.size() == 2);
            const auto record = recordWall(magnetic, e, leg);
            records[leg] = record;
            for (const auto& wall : walls) {
                const int side = wall.centreX() > e.axisX[leg] ? 1 : -1;
                double innerFace = std::numeric_limits<double>::max(), reach = std::numeric_limits<double>::lowest();
                double minY = std::numeric_limits<double>::max(), maxY = std::numeric_limits<double>::lowest();
                std::vector<double> outerFaceY;
                for (const auto& corner : wall.corners) {
                    const double fromAxis = side * (corner[0] - e.axisX[leg]);
                    innerFace = std::min(innerFace, fromAxis);
                    reach = std::max(reach, fromAxis);
                    minY = std::min(minY, corner[1]);
                    maxY = std::max(maxY, corner[1]);
                    if (std::abs(fromAxis - record.outerFace) <= tolerance) outerFaceY.push_back(corner[1]);
                }
                CAPTURE(side, wall.label);
                CHECK_THAT(innerFace, Catch::Matchers::WithinAbs(record.bore, tolerance));
                CHECK_THAT(reach, Catch::Matchers::WithinAbs(record.reach, tolerance));
                REQUIRE(outerFaceY.size() == 2);
                CHECK_THAT(std::min(outerFaceY[0], outerFaceY[1]), Catch::Matchers::WithinAbs(record.bottomY, tolerance));
                CHECK_THAT(std::max(outerFaceY[0], outerFaceY[1]), Catch::Matchers::WithinAbs(record.topY, tolerance));
                CHECK_THAT(minY, Catch::Matchers::WithinAbs(record.bottomY - record.flange, tolerance));
                CHECK_THAT(maxY, Catch::Matchers::WithinAbs(record.topY + record.flange, tolerance));
            }
        }
        if (id == "F-UI-CUT-LIST-THICK") {
            // The two legs' walls differ, each its own record's.
            REQUIRE(records[0]);
            REQUIRE(records[1]);
            CHECK(std::abs(records[0]->bore - records[1]->bore) > 4e-4);
        }
    }
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: the former's wall on the temperature field has the coil plot's outline", "[temperature][ring-network][painter]") {
    // The coil plot draws each wound leg's former as its own record states it, so the two plots show the same
    // outline: F-UI-B-NOSEC's one former on the second leg, F-UI-UNEQUAL's second former, a third as tall as the
    // first, and on the UR core's legs of unequal width F-UR-AB-LIST's narrow-leg record, F-UR-AB-LIST-BORE's, whose
    // bore clears that leg by 0.5 mm on each side, and F-UR-B-ONE's lone one. Not compared: F-UI-TUBE, whose zero
    // flange the coil plot draws one SVG unit thick, so that a wall of an old file thinner than that still shows.
    const auto outDir = thermalSvgDir();
    const double tolerance = 5e-6;
    auto byLeftEdge = [](const SvgPolygon& a, const SvgPolygon& b) { return a.minX() < b.minX(); };
    for (const std::string id : {"F-UI-A", "F-UI-B", "F-UI-AB", "F-UI-TAPE", "F-UI-LIST", "F-UI-CUT", "F-UI-CUT-LIST", "F-U1", "F-UR",
                                 "F-UT", "F-C", "F-UI-B-NOSEC", "F-UI-UNEQUAL", "F-UR-AB-LIST", "F-UR-B-ONE", "F-UR-AB-LIST-BORE"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        auto magnetic = ringFixture(id);
        auto solved = ringSolve(magnetic, 2.0, 0.01);
        std::map<std::string, double> temperatures;
        for (const auto& node : solved.nodes) temperatures[node.name] = node.temperature;
        std::vector<SvgPolygon> walls;
        for (const auto& polygon : paintedPolygons(magnetic, temperatures, outDir / ("thermal_ring_wall_" + id + ".svg"))) {
            if (polygon.label.find(kWallTitle) != std::string::npos) walls.push_back(polygon);
        }

        OpenMagnetics::Painter coilPlot(outDir / ("ring_bobbin_" + id + ".svg"));
        coilPlot.paint_bobbin(magnetic);
        auto outlines = readSvgPolygons(coilPlot.export_svg());
        REQUIRE(!walls.empty());
        REQUIRE(outlines.size() == walls.size());
        std::sort(walls.begin(), walls.end(), byLeftEdge);
        std::sort(outlines.begin(), outlines.end(), byLeftEdge);
        for (size_t k = 0; k < walls.size(); ++k) {
            CAPTURE(k, walls[k].label);
            auto wallCorners = walls[k].corners;
            auto outlineCorners = outlines[k].corners;
            std::sort(wallCorners.begin(), wallCorners.end());
            std::sort(outlineCorners.begin(), outlineCorners.end());
            REQUIRE(wallCorners.size() == outlineCorners.size());
            for (size_t c = 0; c < wallCorners.size(); ++c) {
                CHECK_THAT(wallCorners[c][0], Catch::Matchers::WithinAbs(outlineCorners[c][0], tolerance));
                CHECK_THAT(wallCorners[c][1], Catch::Matchers::WithinAbs(outlineCorners[c][1], tolerance));
            }
        }
    }
    Settings::GetInstance().reset();
}

// One half of a wound leg's former as its record states it (recordWall), corner for corner: on one side of the leg
// (side +1: +x, -1: -x), the tube from the bore to its outer face over the leg's window, and a flange at each end of
// the window reaching past the tube. This is the section the coil plot draws.
std::vector<std::array<double, 2>> recordFormerHalf(const RecordWall& wall, double axisX, int side) {
    auto at = [&](double fromAxis, double y) { return std::array<double, 2>{axisX + side * fromAxis, y}; };
    return {at(wall.bore, wall.topY + wall.flange), at(wall.reach, wall.topY + wall.flange), at(wall.reach, wall.topY),
            at(wall.outerFace, wall.topY),          at(wall.outerFace, wall.bottomY),        at(wall.reach, wall.bottomY),
            at(wall.reach, wall.bottomY - wall.flange), at(wall.bore, wall.bottomY - wall.flange)};
}

// The coil plot's formers against the records: paint_bobbin draws both halves of every wound leg's former, each at
// the corners its record gives, and nothing else. A leg is wound when the network puts a turn on it.
void checkCoilPlotFormers(const OpenMagnetics::Magnetic& magnetic, const std::filesystem::path& file) {
    const double tolerance = 5e-6;   // m: the SVG keeps one decimal of its 30000 units per metre
    const auto solved = ringSolve(magnetic, 2.0, 0.01);
    const auto e = ringCoreExpected(magnetic.get_core());
    std::vector<std::vector<std::array<double, 2>>> expected;
    for (size_t leg = 0; leg < 2; ++leg) {
        if (!isLegWound(solved, e, leg)) continue;
        const auto wall = recordWall(magnetic, e, leg);
        for (int side : {-1, 1}) expected.push_back(recordFormerHalf(wall, e.axisX[leg], side));
    }
    OpenMagnetics::Painter coilPlot(file);
    coilPlot.paint_bobbin(magnetic);
    std::vector<std::vector<std::array<double, 2>>> drawn;
    for (const auto& polygon : readSvgPolygons(coilPlot.export_svg())) drawn.push_back(polygon.corners);
    REQUIRE(!expected.empty());
    REQUIRE(drawn.size() == expected.size());
    auto leftEdge = [](const std::vector<std::array<double, 2>>& corners) {
        double x = std::numeric_limits<double>::max();
        for (const auto& corner : corners) x = std::min(x, corner[0]);
        return x;
    };
    auto byLeftEdge = [&](const auto& a, const auto& b) { return leftEdge(a) < leftEdge(b); };
    std::sort(expected.begin(), expected.end(), byLeftEdge);
    std::sort(drawn.begin(), drawn.end(), byLeftEdge);
    for (size_t k = 0; k < drawn.size(); ++k) {
        CAPTURE(k);
        auto expectedCorners = expected[k];
        auto drawnCorners = drawn[k];
        std::sort(expectedCorners.begin(), expectedCorners.end());
        std::sort(drawnCorners.begin(), drawnCorners.end());
        REQUIRE(drawnCorners.size() == expectedCorners.size());
        for (size_t c = 0; c < drawnCorners.size(); ++c) {
            CAPTURE(c, expectedCorners[c][0], expectedCorners[c][1]);
            CHECK_THAT(drawnCorners[c][0], Catch::Matchers::WithinAbs(expectedCorners[c][0], tolerance));
            CHECK_THAT(drawnCorners[c][1], Catch::Matchers::WithinAbs(expectedCorners[c][1], tolerance));
        }
    }
}

TEST_CASE("Ring: the coil plot draws a one-window former on the leg its window names", "[temperature][ring-network][painter]") {
    // A bobbin with one window wraps the leg that window names. F-UI-B-NOSEC's one record names the second leg, where
    // its coil is wound; F-U1-NOSEC's wraps the first. F-UR-B-ONE's names the narrow leg of a UR core, whose legs differ
    // in width, and fits that leg. The coil plot draws each former on that leg, as its record states it.
    const auto outDir = thermalSvgDir();
    for (const std::string id : {"F-UI-B-NOSEC", "F-U1-NOSEC", "F-UR-B-ONE"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        checkCoilPlotFormers(ringFixture(id), outDir / ("ring_bobbin_one_window_" + id + ".svg"));
    }
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: the coil plot draws each leg's former from its own record", "[temperature][ring-network][painter]") {
    // With a window per leg, each leg's former is the record that owns its window: its height and flange reach come
    // from that window, its tube and flange thickness from that record. F-UI-UNEQUAL's second window is a third as tall
    // as the first; F-UI-CUT-LIST-THICK's second record has a tube half as thick. F-UI-LIST, F-UI-AB and F-UR-AB have two
    // equal formers, the last on legs of unequal width. On those legs F-UR-AB-LIST's second record fits the narrow leg,
    // with its column width measured from that leg's axis; F-UR-B-LIST winds that leg alone, so its flanges reach the
    // window's full width. F-UI-LIST-FLANGE's second record has flanges half as thick as the first's. F-UR-AB-LIST-BORE's
    // second record has a bore that clears its leg by 0.5 mm on each side and a window that starts at its column width,
    // so its tube stands at that record's column width, not at the leg's half width plus the tube.
    const auto outDir = thermalSvgDir();
    for (const std::string id : {"F-UI-UNEQUAL", "F-UI-CUT-LIST-THICK", "F-UI-LIST", "F-UI-AB", "F-UR-AB", "F-UR-AB-LIST", "F-UR-B-LIST",
                                 "F-UI-LIST-FLANGE", "F-UR-AB-LIST-BORE"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        checkCoilPlotFormers(ringFixture(id), outDir / ("ring_bobbin_own_record_" + id + ".svg"));
    }
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: a shell core's temperature field draws no former wall", "[temperature][ring-network][painter]") {
    // The wall belongs to the two-leg families only; a three-leg core keeps its own bobbin nodes and drawing.
    for (const std::string id : {"F-SHELL-E", "F-SHELL-EP17"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        auto fixture = shellFixture(id);
        auto solved = solveWithTurnLosses(fixture.magnetic, fixture.coreLoss, fixture.turnLosses, fixture.base);
        std::map<std::string, double> temperatures;
        for (const auto& node : solved.nodes) temperatures[node.name] = node.temperature;
        const auto polygons = paintedPolygons(fixture.magnetic, temperatures, thermalSvgDir() / ("thermal_shell_wall_" + id + ".svg"));
        REQUIRE(!polygons.empty());
        for (const auto& polygon : polygons) {
            CAPTURE(polygon.label);
            CHECK(polygon.label.find(kWallTitle) == std::string::npos);
            CHECK(polygon.label.rfind("Bobbin_Column_", 0) != 0);
        }
    }
    Settings::GetInstance().reset();
}

// ---------------------------------------------------------------------------------------------
// A tape's far side and a leg's second crossings follow the coil's leg, not the nearest axis
// ---------------------------------------------------------------------------------------------

TEST_CASE("Ring: the far-side fixtures hold the cases they are built for", "[temperature][ring-network][painter]") {
    // Each fixture is solved by the network, which winds a tape on the first leg though it stands nearer the second
    // leg's axis. F-UR-AB-TAPE: legs of unequal width, both wound, the tape between the axes' midpoint and the
    // window's midline. F-UI-PAST-MIDLINE: equal legs, the second bare, the first leg's coil running past the midline
    // with turns that show their second crossings there. F-UI-PAST-MIDLINE-B-UNCROSSED: the same, and a coil with
    // tapes on the second leg whose turns show no second crossing. The legs are read from the network's nodes.
    for (const std::string id : {"F-UR-AB-TAPE", "F-UI-PAST-MIDLINE", "F-UI-PAST-MIDLINE-B-UNCROSSED"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        const auto magnetic = ringFixture(id);
        RingSolved solved;
        REQUIRE_NOTHROW(solved = ringSolve(magnetic, 2.0, 0.01));
        const auto columns = magnetic.get_core().get_processed_description()->get_columns();
        REQUIRE(columns.size() == 2);
        REQUIRE(columns[0].get_coordinates()[0] < columns[1].get_coordinates()[0]);
        const double midpoint = (columns[0].get_coordinates()[0] + columns[1].get_coordinates()[0]) / 2.0;
        const double midline = (columns[0].get_coordinates()[0] + columns[0].get_width() / 2.0 +
                                columns[1].get_coordinates()[0] - columns[1].get_width() / 2.0) / 2.0;
        CAPTURE(midpoint, midline);

        std::map<std::string, bool> isCrossed;
        const auto turnsDescription = magnetic.get_coil().get_turns_description().value();
        for (const auto& turn : turnsDescription) {
            isCrossed[turn.get_name()] = turn.get_additional_coordinates().has_value();
        }
        std::array<size_t, 2> tapes{}, turns{}, crossedTurns{};
        size_t tapesBetween = 0, tapesPastMidline = 0, crossedPastMidline = 0;
        for (const auto& node : solved.nodes) {
            if (node.part != ThermalNodePartType::TURN && node.part != ThermalNodePartType::INSULATION_LAYER) continue;
            CAPTURE(node.name);
            REQUIRE(node.woundColumnIndex);
            const size_t leg = node.woundColumnIndex.value();
            REQUIRE(leg < 2);
            const double x = node.physicalCoordinates[0];
            if (node.part == ThermalNodePartType::INSULATION_LAYER) {
                ++tapes[leg];
                if (leg == 0 && x > midpoint) {
                    // A tape counts as between the midpoint and the midline only when its outer face is inside the
                    // midline: the far-side case's extent check needs that margin. It counts as past the midline when
                    // its centre is past it. A tape that straddles the midline counts as neither.
                    const double outerFace = x + node.dimensions.width / 2.0;
                    UNSCOPED_INFO(node.name << " on the first leg at x = " << x << ", its outer face at " << outerFace);
                    if (outerFace < midline) {
                        ++tapesBetween;
                    } else if (x >= midline) {
                        ++tapesPastMidline;
                    }
                }
                continue;
            }
            ++turns[leg];
            REQUIRE(isCrossed.count(node.name) == 1);
            if (isCrossed.at(node.name)) {
                ++crossedTurns[leg];
                if (leg == 0 && x > midline) ++crossedPastMidline;
            }
        }
        CAPTURE(tapes, turns, crossedTurns, tapesBetween, tapesPastMidline, crossedPastMidline);
        CHECK(turns[0] > 0);
        CHECK(crossedTurns[0] > 0);
        if (id == "F-UR-AB-TAPE") {
            CHECK(columns[0].get_width() > columns[1].get_width());
            CHECK(midpoint < midline);
            {
                INFO("the case needs a first-leg tape past the axes' midpoint whose outer face is inside the window's midline");
                CHECK(tapesBetween > 0);
                CHECK(tapesPastMidline == 0);
            }
            CHECK(turns[1] > 0);
            CHECK(crossedTurns[1] > 0);
            continue;
        }
        CHECK_THAT(columns[0].get_width(), Catch::Matchers::WithinAbs(columns[1].get_width(), 1e-12));
        CHECK(tapesPastMidline > 0);
        CHECK(crossedPastMidline > 0);
        if (id == "F-UI-PAST-MIDLINE") {
            CHECK(turns[1] == 0);
            CHECK(tapes[1] == 0);
        } else {
            CHECK(turns[1] > 0);
            CHECK(tapes[1] > 0);
            CHECK(crossedTurns[1] == 0);
        }
    }
    Settings::GetInstance().reset();
}

TEST_CASE("Ring: a tape's far side on the temperature field stands about its own coil's leg", "[temperature][ring-network][painter]") {
    // A tape wraps the leg the network winds it on. Its far side is drawn only when that leg's turns show their second
    // crossings, at the mirror image of its near side about that leg's axis: never about the other leg's axis, even
    // where the tape stands nearer it. The picture's extent follows what is drawn, so it stops short of that wrong
    // place where nothing else stands there: in F-UR-AB-TAPE, whose tapes stop short of the midline that bounds the
    // narrow leg's former, and in F-UI-PAST-MIDLINE, whose second leg is bare. In F-UI-PAST-MIDLINE-B-UNCROSSED the
    // second leg's former reaches past it.
    const auto outDir = thermalSvgDir();
    const double tolerance = 5e-6;   // m: the SVG keeps one decimal of its 30000 units per metre
    for (const std::string id : {"F-UR-AB-TAPE", "F-UI-PAST-MIDLINE", "F-UI-PAST-MIDLINE-B-UNCROSSED"}) {
        CAPTURE(id);
        Settings::GetInstance().reset();
        const auto magnetic = ringFixture(id);
        const auto solved = ringSolve(magnetic, 2.0, 0.01);
        OpenMagnetics::Painter painter(outDir / ("thermal_ring_far_side_" + id + ".svg"));
        painter.paint_temperature_field(magnetic, temperaturesOf(solved), true);
        const auto shapes = readSvgShapes(painter.export_svg());
        const auto columns = magnetic.get_core().get_processed_description()->get_columns();
        REQUIRE(columns.size() == 2);
        const std::array<double, 2> axis{columns[0].get_coordinates()[0], columns[1].get_coordinates()[0]};
        REQUIRE(axis[0] < axis[1]);

        const auto legOfNode = networkLegs(solved);
        std::set<size_t> legsWithCrossings;
        const auto turnsDescription = magnetic.get_coil().get_turns_description().value();
        for (const auto& turn : turnsDescription) {
            if (turn.get_additional_coordinates()) legsWithCrossings.insert(networkLeg(legOfNode, turn.get_name()));
        }
        const SvgShape* background = nullptr;
        for (const auto& shape : shapes) {
            if (shape.label.empty()) {
                background = &shape;
                break;
            }
        }
        REQUIRE(background != nullptr);

        size_t tapesNearerTheOtherAxis = 0;
        for (const auto& shape : shapes) {
            const std::string node = nodeOfLabel(shape.label);
            if (node.rfind("L_", 0) != 0 || node.find("(far side)") != std::string::npos) continue;
            const size_t own = networkLeg(legOfNode, node);
            const size_t other = 1 - own;
            const double x = shape.centreX();
            const double halfWidth = (shape.maxX - shape.minX) / 2.0;
            const double wrongMirror = 2.0 * axis[other] - x;
            CAPTURE(node, own, x, wrongMirror, background->minX, background->maxX);
            if (std::abs(x - axis[other]) < std::abs(x - axis[own])) ++tapesNearerTheOtherAxis;
            std::vector<const SvgShape*> drawn;
            for (const auto& candidate : shapes) {
                const std::string title = nodeOfLabel(candidate.label);
                if (title == node || title == node + " (far side)") drawn.push_back(&candidate);
            }
            const auto* far = findShape(shapes, node + " (far side)");
            if (legsWithCrossings.count(own)) {
                REQUIRE(far != nullptr);
                CHECK_THAT(far->centreX(), Catch::Matchers::WithinAbs(2.0 * axis[own] - x, tolerance));
                CHECK_THAT(far->centreY(), Catch::Matchers::WithinAbs(shape.centreY(), tolerance));
                CHECK(drawn.size() == 2);
            } else {
                CHECK(far == nullptr);
                CHECK(drawn.size() == 1);
            }
            for (const auto* item : drawn) {
                CHECK(std::abs(item->centreX() - wrongMirror) > tolerance);
            }
            if (id != "F-UI-PAST-MIDLINE-B-UNCROSSED") {
                CHECK((wrongMirror - halfWidth > background->maxX + tolerance || wrongMirror + halfWidth < background->minX - tolerance));
            }
        }
        CHECK(tapesNearerTheOtherAxis > 0);

        if (id == "F-UR-AB-TAPE") continue;
        // Only the first leg's turns show second crossings, so every far side stands on its room side.
        for (const auto& shape : shapes) {
            if (shape.label.find("(far side)") == std::string::npos) continue;
            CAPTURE(shape.label);
            CHECK(shape.maxX < axis[0]);
        }
        if (id == "F-UI-PAST-MIDLINE") {
            // The second leg is bare: nothing is drawn on its room side, and the picture ends at its outer face.
            const double outerFace = axis[1] + columns[1].get_width() / 2.0;
            for (const auto& shape : shapes) {
                if (shape.label.empty()) continue;
                CAPTURE(shape.label);
                CHECK(shape.maxX <= outerFace + tolerance);
            }
            CHECK_THAT(background->maxX, Catch::Matchers::WithinAbs(outerFace, tolerance));
        }
    }
    Settings::GetInstance().reset();
}
