#pragma once

// The ring description: a two-leg core (U, UI, UR, UT, C) whose legs, yokes and formers the thermal network
// reads in place of the concentric core nodes. Private to the thermal model: included only by Temperature.cpp,
// TemperatureRing.cpp and the ring tests. Temperature.h forward-declares RingTopology and holds it through a shared pointer,
// which keeps Temperature copyable with the type incomplete there.

#include <MAS.hpp>

#include <array>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <vector>

using namespace MAS;

namespace OpenMagnetics {

inline constexpr size_t kNoMainColumn = std::numeric_limits<size_t>::max();   // _lateralPlacement->mainColumnIndex on a ring

// The five two-leg families the ring network runs on (TemperatureRing.cpp). A family, not a column count: an EP
// or small EPX core also has two columns, one behind the other, and stays on the concentric network.
bool isTwoLegRingFamily(MAS::CoreShapeFamily family);

// The view factor between two aligned parallel rectangles, width x height, `gap` apart (Incropera, Table 13.2).
double alignedRectanglesViewFactor(double width, double height, double gap);

struct RingFormer {                         // what ONE leg's coil is wound on
    enum class Source { OWN_RECORD, SCALAR_RECORD, LEG_PLUS_WALL };
    Source source = Source::LEG_PLUS_WALL;
    ColumnShape shape = ColumnShape::RECTANGULAR;
    double halfWidth = 0, halfDepth = 0;    // the former's outer surface from the leg axis, where layer 1 rests [m]
    double wallThickness = 0;               // columnThickness: the whole former-to-leg path (decision 4) [m]
    double flangeThickness = 0;             // the record's wallThickness; 0 = a bare tube [m]
    double bottomY = 0, topY = 0;           // the ends of the leg's merged bobbin window [m]
};

struct RingLeg {
    size_t columnIndex = 0;                 // node "Core_Column_<columnIndex>"
    double axisX = 0, width = 0, depth = 0, height = 0, area = 0;
    ColumnShape shape = ColumnShape::RECTANGULAR;
    double sign = 1;                        // +1: window on the leg's +x side; -1: on its -x side
    std::optional<size_t> bobbinWindow;     // merged bobbin window of its coil; set = wound
    std::optional<RingFormer> former;       // set exactly when wound
};

struct RingTopology {
    bool coilRead = false;                  // false on a core-only ring
    std::array<RingLeg, 2> legs;            // [0] = lower x
    double nearFaceX = 0, farFaceX = 0;     // the window's two leg faces [m]
    double planMinX = 0, planMaxX = 0;      // the yokes' footprint: leg 0's outer face to leg 1's outer face [m]
    double windowHeight = 0;                // core window 0
    double topYoke = 0, bottomYoke = 0;     // thicknesses [m]
    double topYokeY = 0, bottomYokeY = 0, xMid = 0;   // yoke node positions [m]
    double coreWidth = 0, coreDepth = 0;    // processed width and depth [m]
    double plasticConductivity = 0;         // one plastic for both formers (R10) [W/(m K)]
    std::optional<size_t> sectionlessColumn;   // the leg of a turn or layer that names no section (C32)
    std::map<size_t, std::vector<Layer>> insulationLayersOfColumn;   // each coil's own tapes (C56)
};

}  // namespace OpenMagnetics
