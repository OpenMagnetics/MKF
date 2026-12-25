#include "physical_models/StrayCapacitance.h"
#include "physical_models/Impedance.h"
#include <algorithm>
#include <array>
#include "support/Settings.h"
#include "Defaults.h"
#include "Constants.h"
#include "Models.h"
#include "MAS.hpp"
#include "support/Utils.h"
#include "support/TurnOutline.h"
#include "json.hpp"
#include <cfloat>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <map>
#include <tuple>
#include "support/EigenPrivate.h"
#include "support/Exceptions.h"
#include <magic_enum.hpp>

namespace OpenMagnetics {

// Helper function to get all coordinate positions for a turn (main + additional for toroidal)
static std::vector<std::vector<double>> get_all_turn_coordinates(const Turn& turn) {
    std::vector<std::vector<double>> coords;
    coords.push_back(turn.get_coordinates());
    if (turn.get_additional_coordinates()) {
        auto additionalCoords = turn.get_additional_coordinates().value();
        for (const auto& addCoord : additionalCoords) {
            if (addCoord.size() >= 2) {
                coords.push_back(addCoord);
            }
        }
    }
    return coords;
}

// ABT #2522: neighbours and turn-pair gaps are measured between the turns' real cross-sections, with the outlines the
// copper overlap judge uses (support/TurnOutline.h: a round turn a circle, an oval turn a stadium, a rectangular turn
// its rectangle, each turned by the turn's rotation, at its coordinates and a toroid's outer crossings). The gap used
// to treat every turn as a circle of its LARGEST dimension: a 1.6 x 9.7 mm foil turn became a 9.7 mm circle, so foil
// layers that touch (gap ~1e-16 m) read as overlapping by ~8 mm, and edge-wound toroid turns that touch at the inner
// edge read as overlapping by millimetres.
namespace {
// The cross-section the turn stores (the stray capacitance reads the turns' own shape and dimensions).
TurnSection stored_turn_section(const Turn& turn) {
    if (!turn.get_dimensions() || turn.get_dimensions()->size() < 2) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Turn '" + turn.get_name() + "' has no dimensions, so its cross-section cannot be placed");
    }
    if (!turn.get_cross_sectional_shape()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Turn '" + turn.get_name() + "' has no cross-sectional shape, so its outline cannot be placed");
    }
    const auto dimensions = turn.get_dimensions().value();
    return TurnSection{turn.get_cross_sectional_shape().value(), dimensions[0], dimensions[1]};
}

// A turn's stations: their centres and outlines, in the same order.
struct TurnStations {
    std::vector<std::vector<double>> centres;
    std::vector<ConvexOutline> outlines;
};

TurnStations turn_stations(const Turn& turn) {
    return {turn_station_centres(turn), turn_station_outlines(turn, stored_turn_section(turn))};
}

// A lower bound of the gap of two outlines, from their bounding boxes (0 when the boxes meet).
double bounding_box_gap(const ConvexOutline& a, const ConvexOutline& b) {
    const double dx = std::max({0.0, a.xMin - b.xMax, b.xMin - a.xMax});
    const double dy = std::max({0.0, a.yMin - b.yMax, b.yMin - a.yMax});
    return std::hypot(dx, dy);
}

// The smallest signed gap between two turns over their stations (a toroid's inner and outer crossings), skipping
// station pairs at the same centre (the same turn). Station pairs whose bounding boxes are already `bound` or more
// apart cannot lower it below `bound` and are not measured (max() when every pair is that far).
double minimum_turn_gap(const TurnStations& first, const TurnStations& second, double bound) {
    double gap = std::numeric_limits<double>::max();
    for (size_t i = 0; i < first.centres.size(); ++i) {
        for (size_t j = 0; j < second.centres.size(); ++j) {
            if (first.centres[i][0] == second.centres[j][0] && first.centres[i][1] == second.centres[j][1]) {
                continue;
            }
            if (bounding_box_gap(first.outlines[i], second.outlines[j]) >= std::min(bound, gap)) {
                continue;
            }
            gap = std::min(gap, signed_gap(first.outlines[i], second.outlines[j]));
        }
    }
    return gap;
}
}  // namespace

// The smallest non-negative surface gap between any two turns, which sets the adaptive
// neighbour threshold of get_surrounding_turns. A coil of fewer than two turns has no pair and no
// gap: that is std::nullopt, not a number. A coil whose every pair overlaps is broken geometry and
// is refused by name. Both cases used to return 1e-6 m, a gap that exists in neither. The gaps are
// between the turns' real cross-sections (support/TurnOutline.h, ABT #2522).
static std::optional<double> compute_global_minimum_gap(const std::vector<Turn>& turnsDescription) {
    if (turnsDescription.size() < 2) {
        return std::nullopt;
    }
    double globalMinGap = DBL_MAX;
    double leastOverlap = -DBL_MAX;
    std::pair<size_t, size_t> leastOverlappingPair{0, 1};
    std::vector<TurnStations> stations;
    stations.reserve(turnsDescription.size());
    for (const auto& turn : turnsDescription) {
        stations.push_back(turn_stations(turn));
    }

    for (size_t i = 0; i < turnsDescription.size(); ++i) {
        for (size_t j = i + 1; j < turnsDescription.size(); ++j) {
            // Pairs farther apart than the smallest gap found so far cannot lower it; an overlapping pair's boxes
            // meet, so every overlap is still measured.
            double surfaceGap = minimum_turn_gap(stations[i], stations[j], globalMinGap);
            // Only consider positive gaps (non-overlapping turns)
            if (surfaceGap >= 0 && surfaceGap < globalMinGap) {
                globalMinGap = surfaceGap;
            }
            if (surfaceGap < 0 && surfaceGap > leastOverlap) {
                leastOverlap = surfaceGap;
                leastOverlappingPair = {i, j};
            }
        }
    }

    if (globalMinGap == DBL_MAX) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "Every pair of turns overlaps, so the coil has no turn-to-turn gap to find neighbours by. The least "
            "overlapping pair, turns '" + turnsDescription[leastOverlappingPair.first].get_name() + "' and '" +
            turnsDescription[leastOverlappingPair.second].get_name() + "', overlap by " +
            std::to_string(-leastOverlap) + " m");
    }

    return globalMinGap;
}

// The core "coating" that sits in the winding-to-core dielectric path is the insulating JACKET
// over the ferrite surface the turns rest on (parylene / epoxy / nylon / glass). A
// MAGNETIC_EPOXY coating is a different thing: the powder-loaded shield cap moulded over the
// winding of a semishielded drum. It is not between a turn and the core surface, and its
// material is a powder core material, not an insulation (looking it up as one threw
// MISSING_DATA "Insulation material not found: Kool Mµ 26" and made every semishielded drum
// uncomputable under the full model). So it contributes no jacket layer here: thickness 0,
// relative permittivity 1; the wire enamel alone bounds the element, as on a bare core.
static std::pair<double, double> resolve_core_jacket(const Core& core) {
    auto coating = core.get_functional_description().get_coating();
    if (coating && std::holds_alternative<CoreCoating>(coating.value())) {
        auto type = std::get<CoreCoating>(coating.value()).get_type();
        if (type && type.value() == CoatingType::MAGNETIC_EPOXY) {
            return {0.0, 1.0};
        }
    }
    double thickness = core.get_coating_thickness();
    // A bare (uncoated) ferrite has no coating layer; the wire enamel alone then bounds the
    // element. get_coating_relative_permittivity() throws when there is no coating, so only
    // resolve it when a coating actually exists.
    double relativePermittivity = thickness > 0 ? core.get_coating_relative_permittivity() : 1.0;
    return {thickness, relativePermittivity};
}

std::vector<std::pair<Turn, size_t>> StrayCapacitance::get_surrounding_turns(Turn currentTurn, std::vector<Turn> turnsDescription, double globalMinimumGap) {
    std::vector<std::pair<Turn, size_t>> surroundingTurns;
    auto factor = Defaults().overlappingFactorSurroundingTurns;

    auto dx1 = currentTurn.get_dimensions().value()[0];
    auto dy1 = currentTurn.get_dimensions().value()[1];

    // The current turn's stations (its coordinates and a toroid's additional ones) and their outlines.
    auto currentStations = turn_stations(currentTurn);

    for (size_t turnIndex = 0; turnIndex < turnsDescription.size(); ++turnIndex) {
        auto potentiallySurroundingTurn = turnsDescription[turnIndex];

        // Skip if this is the same turn as currentTurn
        if (potentiallySurroundingTurn.get_coordinates()[0] == currentTurn.get_coordinates()[0] &&
            potentiallySurroundingTurn.get_coordinates()[1] == currentTurn.get_coordinates()[1]) {
            continue;
        }

        auto dx2 = potentiallySurroundingTurn.get_dimensions().value()[0];
        auto dy2 = potentiallySurroundingTurn.get_dimensions().value()[1];

        double minimumDimension = std::min(std::max(dx1, dy1), std::max(dx2, dy2));
        double maximumDim1 = std::max(dx1, dy1);
        double maximumDim2 = std::max(dx2, dy2);

        // The candidate's stations and their outlines.
        auto potentialStations = turn_stations(potentiallySurroundingTurn);

        // Dual threshold logic:
        // threshold1: 1x minimumDimension (wire diameter) - for tightly wound coils
        // threshold2: 1.5x globalMinimumGap - adaptive based on actual geometry
        // Use the maximum of the two thresholds to ensure we capture adjacent turns
        // while not including too many distant turns
        double threshold1 = minimumDimension;  // 1x wire diameter
        double threshold2 = (globalMinimumGap > 0) ? globalMinimumGap * 1.5 : 0;
        double distanceThreshold = std::max(threshold1, threshold2);

        // Find minimum distance across all station combinations for threshold check
        double minDistance = DBL_MAX;
        double bestX1 = 0, bestY1 = 0, bestX2 = 0, bestY2 = 0;
        bool foundValidPair = false;

        for (size_t i = 0; i < currentStations.centres.size(); ++i) {
            double x1 = currentStations.centres[i][0], y1 = currentStations.centres[i][1];
            for (size_t j = 0; j < potentialStations.centres.size(); ++j) {
                double x2 = potentialStations.centres[j][0], y2 = potentialStations.centres[j][1];

                // Skip if same position
                if (x1 == x2 && y1 == y2) {
                    continue;
                }

                // ABT #2522: the gap between the real cross-sections (support/TurnOutline.h), not between circles of
                // the turns' largest dimensions.
                // A station pair whose bounding boxes are already farther apart than the neighbour threshold (below)
                // cannot make the candidate a neighbour, so it is not measured.
                if (bounding_box_gap(currentStations.outlines[i], potentialStations.outlines[j]) > distanceThreshold) {
                    continue;
                }
                double distance = signed_gap(currentStations.outlines[i], potentialStations.outlines[j]);
                if (distance < minDistance) {
                    minDistance = distance;
                    bestX1 = x1; bestY1 = y1;
                    bestX2 = x2; bestY2 = y2;
                    foundValidPair = true;
                }
            }
        }

        // Skip if no valid coordinate pair found
        if (!foundValidPair) {
            continue;
        }

        if (minDistance > distanceThreshold) {
            continue;
        }

        double maximumDimensionOf12 = (maximumDim1 + maximumDim2) / 2;

        // Use the closest coordinate pair for the "turn between" check
        double x1 = bestX1, y1 = bestY1;
        double x2 = bestX2, y2 = bestY2;

        bool thereIsTurnBetween12 = false;
        for (auto potentiallyCollidingTurn : turnsDescription) {
            auto dx0 = potentiallyCollidingTurn.get_dimensions().value()[0];
            auto dy0 = potentiallyCollidingTurn.get_dimensions().value()[1];

            // Check all coordinates of the potentially colliding turn
            auto collidingCoords = get_all_turn_coordinates(potentiallyCollidingTurn);
            for (const auto& c0 : collidingCoords) {
                double x0 = c0[0], y0 = c0[1];

                if ((x1 == x0 && y1 == y0) || (x2 == x0 && y2 == y0)) {
                    continue;
                }

                if ((x0 + dx0 / 2 * factor) < std::min(x1, x2)) {
                    continue;
                }
                if ((x0 - dx0 / 2 * factor) > std::max(x1, x2)) {
                    continue;
                }
                if ((y0 + dy0 / 2 * factor) < std::min(y1, y2)) {
                    continue;
                }
                if ((y0 - dy0 / 2 * factor) > std::max(y1, y2)) {
                    continue;
                }

                double maximumDimensionOf0 = std::max(dx0, dy0);
                auto distanceFrom0toLine12 = fabs((y2 - y1) * x0 - (x2 - x1) * y0 + x2 * y1 - y2 * x1) / sqrt(pow(y2 - y1, 2) + pow(x2 - x1, 2));
                if (maximumDimensionOf12 / 2 + maximumDimensionOf0 / 2 * factor > distanceFrom0toLine12) {
                    thereIsTurnBetween12 = true;
                    break;
                }
            }
            if (thereIsTurnBetween12) break;
        }

        if (thereIsTurnBetween12) {
            continue;
        }
        else {
            surroundingTurns.push_back({potentiallySurroundingTurn, turnIndex});
        }
    }
    return surroundingTurns;
}

double StrayCapacitance::calculate_area_between_two_turns(Turn firstTurn, Turn secondTurn) {
    return std::max(calculate_area_between_two_turns_using_diagonals(firstTurn, secondTurn), calculate_area_between_two_turns_using_vecticals_and_horizontals(firstTurn, secondTurn));
}
double StrayCapacitance::calculate_area_between_two_turns_using_diagonals(Turn firstTurn, Turn secondTurn) {

    double x1 = 0;
    double y1 = 0;
    double x2 = 0;
    double y2 = 0;
    double x3 = 0;
    double y3 = 0;
    double x4 = 0;
    double y4 = 0;
    double sqrt2 = sqrt(2);

    double angleBetweenTurns = atan2(secondTurn.get_coordinates()[1] - firstTurn.get_coordinates()[1], secondTurn.get_coordinates()[0] - firstTurn.get_coordinates()[0]);
    if ((angleBetweenTurns > 0 && angleBetweenTurns < std::numbers::pi / 2) || (angleBetweenTurns < 0 && angleBetweenTurns < -std::numbers::pi / 2)) {
        // Top right quadrant

        if (firstTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::RECTANGULAR) {
            x1 = firstTurn.get_coordinates()[0] - firstTurn.get_dimensions().value()[0] / 2;
            y1 = firstTurn.get_coordinates()[1] + firstTurn.get_dimensions().value()[1] / 2;
            x2 = firstTurn.get_coordinates()[0] + firstTurn.get_dimensions().value()[0] / 2;
            y2 = firstTurn.get_coordinates()[1] - firstTurn.get_dimensions().value()[1] / 2;
        }
        else {
            x1 = firstTurn.get_coordinates()[0] - firstTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y1 = firstTurn.get_coordinates()[1] + firstTurn.get_dimensions().value()[1] / 2 / sqrt2;
            x2 = firstTurn.get_coordinates()[0] + firstTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y2 = firstTurn.get_coordinates()[1] - firstTurn.get_dimensions().value()[1] / 2 / sqrt2;
        }
        if (secondTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::RECTANGULAR) {
            x3 = secondTurn.get_coordinates()[0] - secondTurn.get_dimensions().value()[0] / 2;
            y3 = secondTurn.get_coordinates()[1] + secondTurn.get_dimensions().value()[1] / 2;
            x4 = secondTurn.get_coordinates()[0] + secondTurn.get_dimensions().value()[0] / 2;
            y4 = secondTurn.get_coordinates()[1] - secondTurn.get_dimensions().value()[1] / 2;
        }
        else {
            x3 = secondTurn.get_coordinates()[0] - secondTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y3 = secondTurn.get_coordinates()[1] + secondTurn.get_dimensions().value()[1] / 2 / sqrt2;
            x4 = secondTurn.get_coordinates()[0] + secondTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y4 = secondTurn.get_coordinates()[1] - secondTurn.get_dimensions().value()[1] / 2 / sqrt2;
        }
    }
    else {
        // Top left quadrant
        if (firstTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::RECTANGULAR) {
            x1 = firstTurn.get_coordinates()[0] + firstTurn.get_dimensions().value()[0] / 2;
            y1 = firstTurn.get_coordinates()[1] + firstTurn.get_dimensions().value()[1] / 2;
            x2 = firstTurn.get_coordinates()[0] - firstTurn.get_dimensions().value()[0] / 2;
            y2 = firstTurn.get_coordinates()[1] - firstTurn.get_dimensions().value()[1] / 2;
        }
        else {
            x1 = firstTurn.get_coordinates()[0] + firstTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y1 = firstTurn.get_coordinates()[1] + firstTurn.get_dimensions().value()[1] / 2 / sqrt2;
            x2 = firstTurn.get_coordinates()[0] - firstTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y2 = firstTurn.get_coordinates()[1] - firstTurn.get_dimensions().value()[1] / 2 / sqrt2;
        }
        if (secondTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::RECTANGULAR) {
            x3 = secondTurn.get_coordinates()[0] + secondTurn.get_dimensions().value()[0] / 2;
            y3 = secondTurn.get_coordinates()[1] + secondTurn.get_dimensions().value()[1] / 2;
            x4 = secondTurn.get_coordinates()[0] - secondTurn.get_dimensions().value()[0] / 2;
            y4 = secondTurn.get_coordinates()[1] - secondTurn.get_dimensions().value()[1] / 2;
        }
        else {
            x3 = secondTurn.get_coordinates()[0] + secondTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y3 = secondTurn.get_coordinates()[1] + secondTurn.get_dimensions().value()[1] / 2 / sqrt2;
            x4 = secondTurn.get_coordinates()[0] - secondTurn.get_dimensions().value()[0] / 2 / sqrt2;
            y4 = secondTurn.get_coordinates()[1] - secondTurn.get_dimensions().value()[1] / 2 / sqrt2;
        }
    }


    // Helper: Cross product (p2-p1) × (p3-p1)
    auto cross = [](double x1, double y1, double x2, double y2, 
                    double x3, double y3) -> double {
        return (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1);
    };
    
    // Store points
    double x[4] = {x1, x2, x3, x4};
    double y[4] = {y1, y2, y3, y4};
    
    // Find leftmost point (for convex hull start)
    int start = 0;
    for (int i = 1; i < 4; i++) {
        if (x[i] < x[start] || (x[i] == x[start] && y[i] < y[start])) {
            start = i;
        }
    }
    
    // Build convex hull (Graham scan for 4 points)
    int hull[5];
    int hullSize = 0;
    int p = start, q;
    
    do {
        hull[hullSize++] = p;
        
        // Find next point that makes the largest left turn
        q = (p + 1) % 4;
        for (int i = 0; i < 4; i++) {
            if (i == p || i == q) continue;
            
            double orient = cross(x[p], y[p], x[q], y[q], x[i], y[i]);
            if (orient < 0) {
                q = i;
            }
        }
        p = q;
    } while (p != start && hullSize < 5);
    
    // Close the polygon
    hull[hullSize] = hull[0];
    
    // Shoelace formula on convex hull
    double area = 0.0;
    for (int i = 0; i < hullSize; i++) {
        area += x[hull[i]] * y[hull[i+1]];
        area -= y[hull[i]] * x[hull[i+1]];
    }

    double areaWithoutWires = 0.5 * std::abs(area);


    if (firstTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND) {
        double halfCircleArea = std::numbers::pi * pow(firstTurn.get_dimensions().value()[0], 2) / 8;
        areaWithoutWires -= halfCircleArea;
    }
    else {
        double halfRectangularArea = firstTurn.get_dimensions().value()[0] * firstTurn.get_dimensions().value()[1] / 2;
        areaWithoutWires -= halfRectangularArea;
    }

    if (secondTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND) {
        double halfCircleArea = std::numbers::pi * pow(secondTurn.get_dimensions().value()[0], 2) / 8;
        areaWithoutWires -= halfCircleArea;
    }
    else {
        double halfRectangularArea = secondTurn.get_dimensions().value()[0] * secondTurn.get_dimensions().value()[1] / 2;
        areaWithoutWires -= halfRectangularArea;
    }

    return areaWithoutWires;
}
double StrayCapacitance::calculate_area_between_two_turns_using_vecticals_and_horizontals(Turn firstTurn, Turn secondTurn) {

    double x1 = 0;
    double y1 = 0;
    double x2 = 0;
    double y2 = 0;
    double x3 = 0;
    double y3 = 0;
    double x4 = 0;
    double y4 = 0;

    double angleBetweenTurns = atan2(secondTurn.get_coordinates()[1] - firstTurn.get_coordinates()[1], secondTurn.get_coordinates()[0] - firstTurn.get_coordinates()[0]);
    if ((angleBetweenTurns > std::numbers::pi / 4 && angleBetweenTurns < 3 * std::numbers::pi / 4) || (angleBetweenTurns < -std::numbers::pi / 4 && angleBetweenTurns > -3 * std::numbers::pi / 4)) {
        // Top right quadrant

        x1 = firstTurn.get_coordinates()[0] - firstTurn.get_dimensions().value()[0] / 2;
        y1 = firstTurn.get_coordinates()[1];
        x2 = firstTurn.get_coordinates()[0] + firstTurn.get_dimensions().value()[0] / 2;
        y2 = firstTurn.get_coordinates()[1];

        x3 = secondTurn.get_coordinates()[0] - secondTurn.get_dimensions().value()[0] / 2;
        y3 = secondTurn.get_coordinates()[1];
        x4 = secondTurn.get_coordinates()[0] + secondTurn.get_dimensions().value()[0] / 2;
        y4 = secondTurn.get_coordinates()[1];
    }
    else {
        x1 = firstTurn.get_coordinates()[0];
        y1 = firstTurn.get_coordinates()[1] + firstTurn.get_dimensions().value()[1] / 2;
        x2 = firstTurn.get_coordinates()[0];
        y2 = firstTurn.get_coordinates()[1] - firstTurn.get_dimensions().value()[1] / 2;

        x3 = secondTurn.get_coordinates()[0];
        y3 = secondTurn.get_coordinates()[1] + secondTurn.get_dimensions().value()[1] / 2;
        x4 = secondTurn.get_coordinates()[0];
        y4 = secondTurn.get_coordinates()[1] - secondTurn.get_dimensions().value()[1] / 2;
    }

    // Helper: Cross product (p2-p1) × (p3-p1)
    auto cross = [](double x1, double y1, double x2, double y2, 
                    double x3, double y3) -> double {
        return (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1);
    };
    
    // Store points
    double x[4] = {x1, x2, x3, x4};
    double y[4] = {y1, y2, y3, y4};
    
    // Find leftmost point (for convex hull start)
    int start = 0;
    for (int i = 1; i < 4; i++) {
        if (x[i] < x[start] || (x[i] == x[start] && y[i] < y[start])) {
            start = i;
        }
    }
    
    // Build convex hull (Graham scan for 4 points)
    int hull[5];
    int hullSize = 0;
    int p = start, q;
    
    do {
        hull[hullSize++] = p;
        
        // Find next point that makes the largest left turn
        q = (p + 1) % 4;
        for (int i = 0; i < 4; i++) {
            if (i == p || i == q) continue;
            
            double orient = cross(x[p], y[p], x[q], y[q], x[i], y[i]);
            if (orient < 0) {
                q = i;
            }
        }
        p = q;
    } while (p != start && hullSize < 5);
    
    // Close the polygon
    hull[hullSize] = hull[0];
    
    // Shoelace formula on convex hull
    double area = 0.0;
    for (int i = 0; i < hullSize; i++) {
        area += x[hull[i]] * y[hull[i+1]];
        area -= y[hull[i]] * x[hull[i+1]];
    }

    double areaWithoutWires = 0.5 * std::abs(area);


    if (firstTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND) {
        double halfCircleArea = std::numbers::pi * pow(firstTurn.get_dimensions().value()[0], 2) / 8;
        areaWithoutWires -= halfCircleArea;
    }
    else {
        double halfRectangularArea = firstTurn.get_dimensions().value()[0] * firstTurn.get_dimensions().value()[1] / 2;
        areaWithoutWires -= halfRectangularArea;
    }

    if (secondTurn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND) {
        double halfCircleArea = std::numbers::pi * pow(secondTurn.get_dimensions().value()[0], 2) / 8;
        areaWithoutWires -= halfCircleArea;
    }
    else {
        double halfRectangularArea = secondTurn.get_dimensions().value()[0] * secondTurn.get_dimensions().value()[1] / 2;
        areaWithoutWires -= halfRectangularArea;
    }

    return areaWithoutWires;
}

std::vector<Layer> StrayCapacitance::get_insulation_layers_between_two_turns(Turn firstTurn, Turn secondTurn, Coil coil) {
    return get_insulation_layers_between_two_turns_in_place(firstTurn, secondTurn, coil);
}

std::vector<Layer> StrayCapacitance::get_insulation_layers_between_two_turns_in_place(const Turn& firstTurn, const Turn& secondTurn, Coil& coil) {
    if (!coil.get_sections_description()) {
        throw std::invalid_argument("Missing sections description");
    }
    if (!coil.get_layers_description()) {
        throw std::invalid_argument("Missing layers description");
    }
    return get_insulation_layers_between_two_turns_in_place(firstTurn, secondTurn, coil, coil.get_layers_description_insulation());
}

std::vector<Layer> StrayCapacitance::get_insulation_layers_between_two_turns_in_place(const Turn& firstTurn, const Turn& secondTurn, Coil& coil,
                                                                                      const std::vector<Layer>& layers) {
    std::vector<Layer> layersInBetween;

    auto bobbin = coil.resolve_bobbin();
    auto layerOrientation = bobbin.get_winding_window_sections_orientation(0);
    auto windingWindowShape = bobbin.get_winding_window_shape(0);
    if (layerOrientation == WindingOrientation::OVERLAPPING) {
        double x1 = firstTurn.get_coordinates()[0];
        double x2 = secondTurn.get_coordinates()[0];

        if (windingWindowShape == WindingWindowShape::ROUND) {
            x1 = coil.cartesian_to_polar(firstTurn.get_coordinates())[0];
            x2 = coil.cartesian_to_polar(secondTurn.get_coordinates())[0];
        }

        for (const auto& layer : layers) {
            if (layer.get_dimensions()[0] > 0 && layer.get_coordinates()[0] > std::min(x1, x2) && layer.get_coordinates()[0] < std::max(x1, x2)) {
                layersInBetween.push_back(layer);
            }
        }
    }
    else {

        if (windingWindowShape == WindingWindowShape::ROUND) {
            double y1 = coil.cartesian_to_polar(firstTurn.get_coordinates())[1];
            double y2 = coil.cartesian_to_polar(secondTurn.get_coordinates())[1];
            if (y1 < 90 && y2 > 270) {
                for (const auto& layer : layers) {
                    if (layer.get_dimensions()[1] > 0 && layer.get_coordinates()[1] > y2) {
                        layersInBetween.push_back(layer);
                    }
                }
            }
            else if (y2 < 90 && y1 > 270) {
                for (const auto& layer : layers) {
                    if (layer.get_dimensions()[1] > 0 && layer.get_coordinates()[1] > y1) {
                        layersInBetween.push_back(layer);
                    }
                }
            }
            else {
                for (const auto& layer : layers) {
                    if (layer.get_dimensions()[1] > 0 && layer.get_coordinates()[1] > std::min(y1, y2) && layer.get_coordinates()[1] < std::max(y1, y2)) {
                        layersInBetween.push_back(layer);
                    }
                }
            }
        }
        else {
            double y1 = firstTurn.get_coordinates()[1];
            double y2 = secondTurn.get_coordinates()[1];
            for (const auto& layer : layers) {
                if (layer.get_dimensions()[1] > 0 && layer.get_coordinates()[1] > std::min(y1, y2) && layer.get_coordinates()[1] < std::max(y1, y2)) {
                    layersInBetween.push_back(layer);
                }
            }
        }

    }

    return layersInBetween;
}

StrayCapacitanceOutput StrayCapacitance::calculate_voltages_per_turn(Coil coil, OperatingPoint operatingPoint) {
    std::map<std::string, double> voltageRmsPerWinding;
    for (size_t windingIndex = 0; windingIndex <  coil.get_functional_description().size(); ++windingIndex) {
        if (windingIndex >= operatingPoint.get_excitations_per_winding().size()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing excitation for windingIndex: " + std::to_string(windingIndex));
        }
        auto excitation = operatingPoint.get_excitations_per_winding()[windingIndex];
        if (!excitation.get_voltage()) {
            throw std::invalid_argument("Missing voltage");
        }
        if (!excitation.get_voltage()->get_processed()) {
            throw std::invalid_argument("Voltage is not processed");
        }
        voltageRmsPerWinding[coil.get_functional_description()[windingIndex].get_name()] = excitation.get_voltage()->get_processed()->get_rms().value();
    }
    return StrayCapacitance::calculate_voltages_per_turn(coil, voltageRmsPerWinding);
}

StrayCapacitanceOutput StrayCapacitance::calculate_voltages_per_turn(Coil coil, std::map<std::string, double> voltageRmsPerWinding) {
    if (!coil.get_turns_description()) {
        throw std::invalid_argument("Missing turns description");
    }
    auto turns = coil.get_turns_description().value();
    std::map<std::string, int64_t> numberTurnsPerWinding;
    for (size_t windingIndex = 0; windingIndex <  coil.get_functional_description().size(); ++windingIndex) {
        numberTurnsPerWinding[coil.get_functional_description()[windingIndex].get_name()] = coil.get_functional_description()[windingIndex].get_number_turns();
    }

    std::map<std::string, std::map<size_t, size_t>> turnIndexPerWindingPerParallel;
        for (auto winding : coil.get_functional_description()) {
            for (int64_t parallelIndex = 0; parallelIndex < winding.get_number_parallels(); ++parallelIndex) {
                turnIndexPerWindingPerParallel[winding.get_name()][parallelIndex] = 0;
            }
        }

    std::vector<double> voltageDividerStartPerTurn;
    std::vector<double> voltageDividerEndPerTurn;
    std::vector<double> voltagePerTurn;
    StrayCapacitanceOutput strayCapacitanceOutput;
    const bool hasOpeningCrossings = coil.has_opening_crossings();
    for (auto turn : turns) {
        auto turnWinding = turn.get_winding();
        auto turnParallel = turn.get_parallel();

        // ABT #3574: the turns of a coil with opening crossings are points of the wire, the crossings of one plane, and n
        // turns have n + 1 of them: each is at the potential the wire has after the turns wound before it. The turn it ends
        // (none for an opening crossing) runs from one turn's voltage above to it.
        if (hasOpeningCrossings) {
            const double numberTurns = static_cast<double>(numberTurnsPerWinding[turnWinding]);
            auto& turnsWound = turnIndexPerWindingPerParallel[turnWinding][turnParallel];
            const double dividerBefore = (numberTurns - static_cast<double>(turnsWound)) / numberTurns;
            if (turn.get_length() != 0) {
                ++turnsWound;
            }
            const double divider = (numberTurns - static_cast<double>(turnsWound)) / numberTurns;
            voltageDividerStartPerTurn.push_back(dividerBefore);
            voltageDividerEndPerTurn.push_back(divider);
            voltagePerTurn.push_back(voltageRmsPerWinding[turnWinding] * divider);
            continue;
        }

        // The potential is linear along the wire: turn k of N runs from (N-k)/N of the winding voltage at its start to
        // (N-k-1)/N at its end, and its centre is the mean of the two, (N-k-1/2)/N. ABT #3675: the centre used to be
        // (N-1-k)/(N-1), which put the first and last turns' centres AT the terminals; with the energy reduced by the
        // terminal voltage that stretched every potential difference by N/(N-1) and every self-capacitance by
        // (N/(N-1))^2 (toroid buck, N = 8: 1.31x) against a 3D FEM whose potential is linear along the real wire.
        double voltageDividerStartThisTurn;
        double voltageDividerEndThisTurn;
        if (numberTurnsPerWinding[turnWinding] > 1) {
            voltageDividerStartThisTurn = (double(numberTurnsPerWinding[turnWinding]) - turnIndexPerWindingPerParallel[turnWinding][turnParallel]) / numberTurnsPerWinding[turnWinding];
            voltageDividerEndThisTurn = (double(numberTurnsPerWinding[turnWinding]) - turnIndexPerWindingPerParallel[turnWinding][turnParallel] - 1) / numberTurnsPerWinding[turnWinding];
        }
        else  {
            voltageDividerStartThisTurn = 1;
            voltageDividerEndThisTurn = 0;
        }
        const double voltageDividerCenterThisTurn = (voltageDividerStartThisTurn + voltageDividerEndThisTurn) / 2;
        voltageDividerStartPerTurn.push_back(voltageDividerStartThisTurn);
        voltageDividerEndPerTurn.push_back(voltageDividerEndThisTurn);
        double voltage = voltageRmsPerWinding[turnWinding] * voltageDividerCenterThisTurn;
        if (std::isnan(voltage)) {
            throw NaNResultException("voltage cannot be nan");
        }
        if (std::isinf(voltage)) {
            throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT, "voltage cannot be inf");
        }
        voltagePerTurn.push_back(voltageRmsPerWinding[turnWinding] * voltageDividerCenterThisTurn);
        turnIndexPerWindingPerParallel[turnWinding][turnParallel]++;
    }

    strayCapacitanceOutput.set_voltage_divider_start_per_turn(voltageDividerStartPerTurn);
    strayCapacitanceOutput.set_voltage_divider_end_per_turn(voltageDividerEndPerTurn);
    strayCapacitanceOutput.set_voltage_per_turn(voltagePerTurn);

    return strayCapacitanceOutput;
}

double get_effective_relative_permittivity(double firstThickness, double firstRelativePermittivity, double secondThickness, double secondRelativePermittivity) {
    // Handle edge case where distances are DBL_MAX (turns overlapping)
    // In this case, return the larger permittivity as a safe fallback
    if (std::isinf(firstThickness) || std::isinf(secondThickness)) {
        return std::max(firstRelativePermittivity, secondRelativePermittivity);
    }
    
    // Handle edge case where one thickness is zero
    if (firstThickness == 0) {
        return secondRelativePermittivity;
    }
    if (secondThickness == 0) {
        return firstRelativePermittivity;
    }
    
    return firstRelativePermittivity * secondRelativePermittivity * (firstThickness + secondThickness) / (firstThickness * secondRelativePermittivity + secondThickness * firstRelativePermittivity);
}

// An unserved litz bundle: its MAS coating type is BARE, or it has no coating at all.
static bool litz_bundle_is_bare(const Wire& wire) {
    const auto coating = Wire::resolve_coating(wire);
    return !coating || (coating->get_type() && coating->get_type().value() == InsulationWireCoatingType::BARE);
}

/**
 * @brief Returns the effective relative permittivity of a wire's insulation coating.
 *
 * For ROUND wires: Uses empirical formula from Albach Chapter 3.
 * For LITZ wires: Uses serving material permittivity (fallback to strand enamel formula).
 * For FOIL/RECTANGULAR: Uses coating material permittivity (fallback to typical film value).
 * For PLANAR: Returns typical FR4 permittivity.
 *
 * @param wire The wire to get the insulation permittivity for
 * @return Effective relative permittivity of the wire insulation
 */
double get_wire_insulation_relative_permittivity(Wire wire) {
    if (wire.get_type() == WireType::ROUND) {
        // Empirical formula for enamelled round wire coating permittivity
        // Based on Albach, "Induktivitaeten in der Leistungselektronik", Chapter 3
        auto conductingRadius = resolve_dimensional_values(wire.get_conducting_diameter().value()) / 2;
        return 2.5 + 0.7 / sqrt(2 * conductingRadius * 1000);
    }
    else if (wire.get_type() == WireType::LITZ) {
        // For litz wire, the relevant insulation for turn-to-turn capacitance is the serving
        // (outer insulation of the bundle). Use the serving material's permittivity if available,
        // otherwise fall back to the strand enamel empirical formula.
        // Reference: Albach "Induktivitaeten in der Leistungselektronik", Chapter 3
        // Reference: Biela/Kolar "Using Transformer Parasitics for Resonant Converters"
        if (litz_bundle_is_bare(wire)) {   // no serving: the strand enamel, as for an enamelled round wire
            auto strand = wire.resolve_strand();
            return 2.5 + 0.7 / sqrt(resolve_dimensional_values(strand.get_conducting_diameter()) * 1000);
        }
        try {
            return wire.get_coating_relative_permittivity();
        }
        catch (...) {
            // Fallback: use strand enamel empirical formula with strand radius
            auto strand = wire.resolve_strand();
            auto strandConductingRadius = resolve_dimensional_values(strand.get_conducting_diameter()) / 2;
            return 2.5 + 0.7 / sqrt(2 * strandConductingRadius * 1000);
        }
    }
    else if (wire.get_type() == WireType::FOIL || wire.get_type() == WireType::RECTANGULAR) {
        // For foil and rectangular wires, use the coating material's permittivity.
        // These wires normally use parallel plate model, but permittivity may still be needed
        // for mixed-type turn pairs.
        try {
            return wire.get_coating_relative_permittivity();
        }
        catch (const InvalidInputException&) {
            // Only missing coating/permittivity DATA falls back to the typical
            // film value; any other failure must propagate.
            return 3.5; // Default: typical polyester/polyimide film
        }
    }
    else {
        // PLANAR or unknown: FR4 or similar substrate material
        return 4.5;
    }
}


std::shared_ptr<StrayCapacitanceModel> StrayCapacitanceModel::factory(StrayCapacitanceModels modelName) {
    if (modelName == StrayCapacitanceModels::KOCH) {
        return std::make_shared<StrayCapacitanceKochModel>();
    }
    else if (modelName == StrayCapacitanceModels::ALBACH) {
        return std::make_shared<StrayCapacitanceAlbachModel>();
    }
    else if (modelName == StrayCapacitanceModels::DUERDOTH) {
        return std::make_shared<StrayCapacitanceDuerdothModel>();
    }
    else if (modelName == StrayCapacitanceModels::MASSARINI) {
        return std::make_shared<StrayCapacitanceMassariniModel>();
    }

    else
        throw ModelNotAvailableException("Unknown Stray capacitance model, available options are: {KOCH, ALBACH, DUERDOTH, MASSARINI}");
}

// ABT #2522: OVAL turns (flattened litz) in the round-wire pair model.
static bool is_oval_turn(const Turn& turn) {
    return turn.get_cross_sectional_shape() && turn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::OVAL;
}

static std::vector<double> oval_dimensions(const Turn& turn) {
    if (!turn.get_dimensions() || turn.get_dimensions()->size() < 2) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "OVAL turn '" + turn.get_name() + "' has no width and height, so its stadium cannot be placed");
    }
    return turn.get_dimensions().value();
}

static double oval_shorter_dimension(const Turn& turn) {
    auto dimensions = oval_dimensions(turn);
    return std::min(dimensions[0], dimensions[1]);
}

// The outer surface of a turn at one of its stations (support/TurnOutline.h): the stadium of an OVAL turn's stored
// dimensions, turned by its rotation; otherwise the circle of the wire's outer diameter.
static Capsule turn_station_capsule(const Turn& turn, const std::vector<double>& centre, double outerDiameter) {
    if (is_oval_turn(turn)) {
        auto dimensions = oval_dimensions(turn);
        return oval_capsule(centre[0], centre[1], dimensions[0], dimensions[1], turn.get_rotation().value_or(0));
    }
    return round_capsule(centre[0], centre[1], outerDiameter / 2);
}

std::vector<double> StrayCapacitanceModel::preprocess_data_for_round_wires(Turn firstTurn, Wire firstWire, Turn secondTurn, Wire secondWire, std::optional<Coil> coil, std::optional<std::vector<Layer>> insulationLayersInBetween) {
    // Accept ROUND and LITZ wire types. For LITZ, we treat the bundle as an equivalent
    // round conductor with the outer bundle diameter as the "conducting" surface and
    // the serving/insulation as the "coating".
    // Reference: Albach "Induktivitaeten in der Leistungselektronik", Chapter 3
    // Reference: Biela/Kolar "Using Transformer Parasitics for Resonant Converters"
    
    auto isRoundLike = [](WireType type) {
        return type == WireType::ROUND || type == WireType::LITZ;
    };
    
    if (!isRoundLike(firstWire.get_type()) || !isRoundLike(secondWire.get_type())) {
        throw NotImplementedException("preprocess_data_for_round_wires only supports ROUND and LITZ wires, got: " + std::string(magic_enum::enum_name(firstWire.get_type())) + " and " + std::string(magic_enum::enum_name(secondWire.get_type())));
    }

    InsulationMaterial insulationMaterial = find_insulation_material_by_name(Defaults().defaultInsulationMaterial);

    auto relativePermittivityWireCoatingFirstWire = get_wire_insulation_relative_permittivity(firstWire);
    auto relativePermittivityWireCoatingSecondWire = get_wire_insulation_relative_permittivity(secondWire);
    auto relativePermittivityWireCoating = (relativePermittivityWireCoatingFirstWire + relativePermittivityWireCoatingSecondWire) / 2;

    // For LITZ: The "conducting diameter" for capacitance purposes is the bare bundle diameter
    //           (without serving). The bare bundle surface acts as the effective conductor
    //           boundary for inter-turn capacitance. We must compute this correctly using
    //           get_outer_diameter_bare_litz() rather than relying on get_coating_thickness()
    //           which includes strand packing space and gives incorrect results.
    // For ROUND: The conducting diameter is simply the bare wire diameter.
    double conductingDiameterFirstWire;
    double conductingDiameterSecondWire;
    double outerDiameterFirstWire;
    double outerDiameterSecondWire;
    double wireCoatingThicknessFirstWire;
    double wireCoatingThicknessSecondWire;
    
    if (firstWire.get_type() == WireType::LITZ) {
        // Overall outer diameter (includes serving/insulation): the outline the winder places the turn with
        // (Wire::get_maximum_outer_width: the stated outerDiameter, else the bundle formula, or the wound footprint),
        // the one the turns' stored dimensions carry. ABT #2522 (ups-pmp23338-pfc HF60 / Mix 26 / Mix 52): this used
        // calculate_outer_diameter(), the strand formula, even for a bundle that STATES its outer diameter
        // (Elektrisola 90 x 0.2 served: stated 2.624-2.784 mm, resolved 2.704 mm; formula 2.722 mm), so turns the
        // winder laid touching at their stated 2.704 mm read as overlapping by 18 um here and the export refused them.
        outerDiameterFirstWire = firstWire.get_maximum_outer_width();
        
        // Compute bare bundle diameter directly from strand geometry
        // This is the effective "conductor surface" for capacitance
        auto strand = firstWire.resolve_strand();
        auto strandCoating = Wire::resolve_coating(strand);
        auto standard = WireStandard::IEC_60317;
        if (firstWire.get_standard()) {
            standard = firstWire.get_standard().value();
        }
        int grade = 1;
        if (strandCoating && strandCoating->get_grade()) {
            grade = strandCoating->get_grade().value();
        }
        int64_t numConductors = firstWire.get_number_conductors().value();
        double strandConductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
        
        double bareBundleDiameter = Wire::get_outer_diameter_bare_litz(
            strandConductingDiameter, numConductors, grade, standard);
        
        // The "conducting diameter" for capacitance is the bare bundle surface
        conductingDiameterFirstWire = bareBundleDiameter;
        
        // The "coating thickness" is only the serving/outer insulation
        wireCoatingThicknessFirstWire = (outerDiameterFirstWire - bareBundleDiameter) / 2;
        if (litz_bundle_is_bare(firstWire) || wireCoatingThicknessFirstWire <= 0) {
            // AN UNSERVED BUNDLE IS NOT A BARE CONDUCTOR. With no serving the outer diameter IS
            // the bare bundle diameter, so this came out zero and two adjacent turns were treated
            // as touching with no dielectric between them -- an infinite turn-to-turn capacitance,
            // which the guard downstream then correctly refused, taking the whole SPICE export
            // with it. But the surface of a bare litz bundle is made of ENAMELLED STRANDS, so what
            // separates two touching bundles is two strand enamels, not nothing.
            //
            // This is the same reasoning get_wire_insulation_relative_permittivity already applies
            // to the litz PERMITTIVITY, which falls back to the strand enamel; only the THICKNESS
            // was missing it. Decided by the coating TYPE (ABT #4085): the stated outer diameter of an
            // unserved bundle and the bundle formula differ by rounding, and a positive difference
            // (0.02-0.04 um for Litz 20x0.1 and 60x0.1) passed as the insulation of a 6.25 um enamel.
            wireCoatingThicknessFirstWire =
                (Wire::get_outer_diameter_round(strandConductingDiameter, grade, standard)
                 - strandConductingDiameter) / 2;
            // the surface strands touch the stated outline: their copper lies one enamel inside it
            conductingDiameterFirstWire = outerDiameterFirstWire - 2 * wireCoatingThicknessFirstWire;
        }
    } else {
        // ROUND wire
        conductingDiameterFirstWire = firstWire.get_maximum_conducting_width();
        outerDiameterFirstWire = firstWire.get_maximum_outer_width();
        wireCoatingThicknessFirstWire = firstWire.get_coating_thickness();
    }
    
    if (secondWire.get_type() == WireType::LITZ) {
        // The winder's outline, as for the first wire.
        outerDiameterSecondWire = secondWire.get_maximum_outer_width();
        
        auto strand = secondWire.resolve_strand();
        auto strandCoating = Wire::resolve_coating(strand);
        auto standard = WireStandard::IEC_60317;
        if (secondWire.get_standard()) {
            standard = secondWire.get_standard().value();
        }
        int grade = 1;
        if (strandCoating && strandCoating->get_grade()) {
            grade = strandCoating->get_grade().value();
        }
        int64_t numConductors = secondWire.get_number_conductors().value();
        double strandConductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
        
        double bareBundleDiameter = Wire::get_outer_diameter_bare_litz(
            strandConductingDiameter, numConductors, grade, standard);
        
        conductingDiameterSecondWire = bareBundleDiameter;
        
        wireCoatingThicknessSecondWire = (outerDiameterSecondWire - bareBundleDiameter) / 2;
        if (litz_bundle_is_bare(secondWire) || wireCoatingThicknessSecondWire <= 0) {
            // Unserved bundle: the strand enamel is the surface insulation -- see the first wire.
            wireCoatingThicknessSecondWire =
                (Wire::get_outer_diameter_round(strandConductingDiameter, grade, standard)
                 - strandConductingDiameter) / 2;
            // the surface strands touch the stated outline: their copper lies one enamel inside it
            conductingDiameterSecondWire = outerDiameterSecondWire - 2 * wireCoatingThicknessSecondWire;
        }
    } else {
        // ROUND wire
        conductingDiameterSecondWire = secondWire.get_maximum_conducting_width();
        outerDiameterSecondWire = secondWire.get_maximum_outer_width();
        wireCoatingThicknessSecondWire = secondWire.get_coating_thickness();
    }
    
    // ABT #2522: an OVAL turn (a flattened litz bundle) is the stadium its winding-window section draws, of its stored
    // width x height, not a circle of the wire's round outer diameter (its larger dimension, roughly): turns pitched at
    // their real height read as overlapping by up to a millimetre. What faces a neighbour round its ends is a half
    // cylinder of HALF ITS SHORTER DIMENSION, so that is the radius the pair model is given (its conducting radius
    // that less the coating); the flats between the ends are added as a plate by the caller
    // (oval_facing_flat_length), and the gap is the exact stadium-to-stadium distance (capsule_gap below).
    if (is_oval_turn(firstTurn)) {
        conductingDiameterFirstWire = oval_shorter_dimension(firstTurn) - 2 * wireCoatingThicknessFirstWire;
    }
    if (is_oval_turn(secondTurn)) {
        conductingDiameterSecondWire = oval_shorter_dimension(secondTurn) - 2 * wireCoatingThicknessSecondWire;
    }
    if (!(conductingDiameterFirstWire > 0) || !(conductingDiameterSecondWire > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "Turns '" + firstTurn.get_name() + "' and '" + secondTurn.get_name() + "': a conductor is no thicker than its coating (conducting diameters " +
            std::to_string(conductingDiameterFirstWire) + " m and " + std::to_string(conductingDiameterSecondWire) + " m)");
    }

    // Now average the coating thickness (after per-wire computation)
    auto wireCoatingThickness = (wireCoatingThicknessFirstWire + wireCoatingThicknessSecondWire) / 2;
    // ABT #851: this is the average conducting RADIUS. It used to be written as
    // (diameter1 + diameter2) / 2 — the average DIAMETER — and every round-wire pair model
    // downstream consumed that as the radius, i.e. 2x the real value for equal wires.
    auto conductingRadius = (conductingDiameterFirstWire + conductingDiameterSecondWire) / 4;

    // For toroidal cores, check distance between all coordinate combinations (inner/outer halves)
    auto coords1 = get_all_turn_coordinates(firstTurn);
    auto coords2 = get_all_turn_coordinates(secondTurn);
    
    // ABT #851: the separation that sets a turn pair's capacitance is their CLOSEST
    // APPROACH. A toroidal turn carries inner and outer crossing coordinates, so the
    // combinations of two ADJACENT turns mix the true near-zero gap (inner-inner) with
    // across-the-core distances of 10-20 mm (inner-outer). This used to AVERAGE them,
    // telling every pair model that touching turns sit millimetres apart: the plate-family
    // statics (Albach/Koch/Duerdoth) collapsed to ~0.07 pF per pair where the near-contact
    // value is ~3-4 pF, and only Massarini's logarithmic form survived — which is why the
    // choice of static model appeared to matter enormously on toroids. Adjacency detection
    // (get_surrounding_turns) already uses the minimum over the same combinations; the
    // capacitance must see the same geometry it was selected on. Off toroids each turn has
    // a single coordinate, so min == mean and nothing changes there.
    double minDistance = std::numeric_limits<double>::max();
    int validDistancesCount = 0;
    for (const auto& c1 : coords1) {
        for (const auto& c2 : coords2) {
            // Skip if same position (same turn)
            if (c1[0] == c2[0] && c1[1] == c2[1]) {
                continue;
            }
            // The outer surfaces' gap: circles of the outer diameters for round turns (hypot - r1 - r2), the
            // stadiums of their stored dimensions for OVAL turns (ABT #2522).
            double dist = capsule_gap(turn_station_capsule(firstTurn, c1, outerDiameterFirstWire),
                                      turn_station_capsule(secondTurn, c2, outerDiameterSecondWire));
            minDistance = std::min(minDistance, dist);
            validDistancesCount++;
        }
    }
    
    double distanceBetweenTurns;
    if (validDistancesCount > 0) {
        distanceBetweenTurns = minDistance;
    } else {
        // Fallback to single coordinate calculation
        double x1 = firstTurn.get_coordinates()[0];
        double y1 = firstTurn.get_coordinates()[1];
        double x2 = secondTurn.get_coordinates()[0];
        double y2 = secondTurn.get_coordinates()[1];
        distanceBetweenTurns = hypot(x2 - x1, y2 - y1) - outerDiameterFirstWire / 2 - outerDiameterSecondWire / 2;
    }
    distanceBetweenTurns = roundFloat(distanceBetweenTurns, 6);
    
    double distanceThroughLayers = 0;
    std::vector<double> distancesThroughLayers;
    std::vector<double> relativePermittivityLayers;
    double effectiveRelativePermittivityLayers = 1;
    
    if (coil && !insulationLayersInBetween) {
        insulationLayersInBetween = StrayCapacitance::get_insulation_layers_between_two_turns(firstTurn, secondTurn, coil.value());
    }
    if (coil) {
        for (auto layer : insulationLayersInBetween.value()) {
            auto distance = coil->get_insulation_layer_thickness(layer);
            auto relativePermittivity = coil->get_insulation_layer_relative_permittivity(layer);
            distanceThroughLayers += distance;
            distancesThroughLayers.push_back(distance);
            relativePermittivityLayers.push_back(relativePermittivity);
        }
    }

    // Series stack: the layers folded so far act as ONE dielectric of their accumulated thickness, so
    // each next layer combines with that thickness, not with the previous layer's alone.
    double accumulatedThickness = 0;
    for (size_t index = 0; index < distancesThroughLayers.size(); ++index) {
        if (index == 0) {
            effectiveRelativePermittivityLayers = relativePermittivityLayers[index];
        }
        else {
            effectiveRelativePermittivityLayers = get_effective_relative_permittivity(accumulatedThickness, effectiveRelativePermittivityLayers, distancesThroughLayers[index], relativePermittivityLayers[index]);
        }
        accumulatedThickness += distancesThroughLayers[index];
    }
    // The insulation layers are collected along the winding path, not the turns'
    // closest approach, so their summed thickness can exceed the actual
    // surface-to-surface separation (seen on the boundary turns of a
    // separated-winding toroidal CMC: 4.7 mm of layers across a 2.8 mm gap).
    // The dielectric between two turns cannot be thicker than their gap — cap it,
    // or distanceThroughAir goes negative and corrupts every downstream formula
    // (ABT #173: negative static capacitance).
    // ABT #2522: turns whose outer surfaces overlap (beyond the micrometre the distance is rounded to) are a layout
    // that puts insulation inside insulation; there is no separation to give the pair model. This used to substitute
    // 1 nm and carry on ("turns overlap in 2D projection but are actually at different radial positions", which the
    // cartesian section coordinates do not allow), so the capacitance of an overlapping pair was a made-up number.
    if (distanceBetweenTurns < 0) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "Turns '" + firstTurn.get_name() + "' and '" + secondTurn.get_name() + "' overlap: their outer surfaces are " +
            std::to_string(distanceBetweenTurns) + " m apart, so no turn-to-turn capacitance can be computed for them");
    }
    if (distanceThroughLayers > distanceBetweenTurns) {
        distanceThroughLayers = distanceBetweenTurns;
    }
    double distanceThroughAir = distanceBetweenTurns - distanceThroughLayers;
    auto averageTurnLength = (firstTurn.get_length() + secondTurn.get_length()) / 2;

    return {wireCoatingThickness, averageTurnLength, conductingRadius, distanceThroughLayers, distanceThroughAir, relativePermittivityWireCoating, effectiveRelativePermittivityLayers};
}

// ABT #2522: two turns' centres in the frame of the first turn (its rotation, degrees counter-clockwise, about its
// centre): {x1, y1, x2, y2}. A turn without a rotation, or with rotation 0, keeps the global coordinates exactly.
static std::array<double, 4> turn_pair_in_first_turn_frame(const Turn& firstTurn, const Turn& secondTurn) {
    const double x1 = firstTurn.get_coordinates()[0], y1 = firstTurn.get_coordinates()[1];
    const double x2 = secondTurn.get_coordinates()[0], y2 = secondTurn.get_coordinates()[1];
    if (!firstTurn.get_rotation() || firstTurn.get_rotation().value() == 0) {
        return {x1, y1, x2, y2};
    }
    const double angle = firstTurn.get_rotation().value() * std::numbers::pi / 180;
    const double c = std::cos(angle), s = std::sin(angle);
    return {0, 0, c * (x2 - x1) + s * (y2 - y1), -s * (x2 - x1) + c * (y2 - y1)};
}

std::vector<double> StrayCapacitanceParallelPlateModel::preprocess_data_for_planar_wires(Turn firstTurn, Wire firstWire, Turn secondTurn, Wire secondWire) {

    InsulationMaterial insulationMaterial = find_insulation_material_by_name(Defaults().defaultInsulationMaterial);

    double conductingDimensionFirstWire = 0;
    double conductingDimensionSecondWire = 0;
    double conductingDimension = 0;

    double distanceBetweenTurns = 0;
    double overlappingDimension = 0;
    // ABT #2522: the rows and stacks are those of the FIRST turn's own frame. A turned turn (a toroid's, whose rotation
    // is its azimuth, with its width radial and its height tangential) faces its neighbour across its height along its
    // own tangent, not along the global y: read in global axes, two edge-wound toroid turns that touch at the inner
    // edge came out millimetres "inside" each other (a negative gap, an infinite or negative plate capacitance).
    // Unturned turns keep their global coordinates exactly.
    auto [firstX, firstY, secondX, secondY] = turn_pair_in_first_turn_frame(firstTurn, secondTurn);
    // ABT #2522: side by side or stacked is decided by the axis that really separates the two conductors
    // (support/TurnOutline.h rectangle_axis_separation: the larger of the gaps across x and across y). It used to be
    // "the same row when the centres' y agree to 1e-3 of the conductor height": two rectangular turns of adjacent
    // layers lying side by side, whose layer pitches differ by 33 um, missed that 1 um tolerance, were read as
    // stacked, and came out a millimetre "inside" each other (|dy| - h < 0).
    const double firstConductingWidth = firstWire.get_maximum_conducting_width();
    const double firstConductingHeight = firstWire.get_maximum_conducting_height();
    const double secondConductingWidth = secondWire.get_maximum_conducting_width();
    const double secondConductingHeight = secondWire.get_maximum_conducting_height();
    auto separation = rectangle_axis_separation(secondX - firstX, secondY - firstY, firstConductingWidth, firstConductingHeight,
                                                secondConductingWidth, secondConductingHeight);
    distanceBetweenTurns = separation.gap;
    if (separation.alongX) {
        // Facing across x: the plates are the conducting heights, over the part of them the two turns share (their
        // average height less the offset of their centres across y; exactly the average for turns in one row).
        conductingDimensionFirstWire = firstConductingHeight;
        conductingDimensionSecondWire = secondConductingHeight;
        conductingDimension = (conductingDimensionFirstWire + conductingDimensionSecondWire) / 2;
        overlappingDimension = conductingDimension - std::abs(secondY - firstY);
        if (overlappingDimension <= 0) {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                "Turns '" + firstTurn.get_name() + "' and '" + secondTurn.get_name() + "' face each other across neither axis (their "
                "conducting heights do not overlap), so the parallel-plate model has no plate area for them");
        }
    }
    else {
        conductingDimensionFirstWire = firstConductingWidth;
        conductingDimensionSecondWire = secondConductingWidth;
        double firstWireLeftCoordinate = firstX - firstTurn.get_dimensions().value()[0] / 2;
        double firstWireRightCoordinate = firstX + firstTurn.get_dimensions().value()[0] / 2;
        double secondWireLeftCoordinate = secondX - secondTurn.get_dimensions().value()[0] / 2;
        double secondWireRightCoordinate = secondX + secondTurn.get_dimensions().value()[0] / 2;
        conductingDimension = std::min(conductingDimensionFirstWire, conductingDimensionSecondWire);
        overlappingDimension = fabs(std::min(firstWireRightCoordinate, secondWireRightCoordinate) - std::max(firstWireLeftCoordinate, secondWireLeftCoordinate));
    }

    distanceBetweenTurns = roundFloat(distanceBetweenTurns, 6);
    if (distanceBetweenTurns < 0) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "Turns '" + firstTurn.get_name() + "' and '" + secondTurn.get_name() + "' overlap: their conducting surfaces are " +
            std::to_string(distanceBetweenTurns) + " m apart, so no turn-to-turn capacitance can be computed for them");
    }

    // ABT #948: the dielectric between the two CONDUCTING surfaces is a SERIES STACK, and
    // what fills the middle of it is not the same substance for every flat conductor.
    //
    // distanceBetweenTurns above is measured conductor-surface to conductor-surface, so it
    // already contains both wires' coatings plus whatever separates them. This function used to
    // hand that whole distance to the parallel-plate formula with the permittivity of FR4 —
    // i.e. it asserted that the entire conductor-to-conductor gap of every flat winding is
    // board laminate. For a PCB trace that is true, and nothing below changes it. For a WOUND
    // rectangular or foil conductor it is not: the stack is the wire's own enamel, then air,
    // then the other wire's enamel, and calling the air FR4 multiplies the pair capacitance by
    // up to eps_FR4 (~4.4x when the turns are spaced, ~1.3x when they are close-wound). That is
    // the sign and the size of the error the flat-wire families show against measurement
    // (IndHCF 3.2x, IndHCFT 9.3x, IndHCI 1.9x HIGH, where every round-wire family is LOW).
    //
    // The stack is series, so it reduces exactly: with t_i of relative permittivity eps_i,
    //     C = eps0 * A / sum(t_i / eps_i),
    // which the parallel-plate call below reproduces as eps0 * eps_eff * A / d with the same d
    // and eps_eff = d / sum(t_i / eps_i). get_effective_relative_permittivity is that reduction
    // for two layers at a time, the same idiom the round-wire preprocess uses.
    //
    // Assumptions, stated: (1) the field crosses the layers normally (exact in the
    // parallel-plate limit the model is already committed to); (2) an inter-turn space that no
    // coating and no insulation layer accounts for is AIR for a wound conductor and BOARD
    // DIELECTRIC for a planar one — a PCB trace is embedded in laminate, a wound wire is not.
    auto coatingInsulationMaterial = find_insulation_material_by_name(defaults.defaultPcbInsulationMaterial);
    if (!coatingInsulationMaterial.get_relative_permittivity())
        throw InvalidInputException(ErrorCode::INVALID_INSULATION_DATA, "FR4 insulation material is missing dielectric constant");
    double boardRelativePermittivity = coatingInsulationMaterial.get_relative_permittivity().value();

    bool eitherWireIsPlanar = firstWire.get_type() == WireType::PLANAR || secondWire.get_type() == WireType::PLANAR;
    double fillRelativePermittivity = eitherWireIsPlanar ? boardRelativePermittivity : 1.0;

    double firstCoatingThickness = firstWire.get_coating_thickness();
    double secondCoatingThickness = secondWire.get_coating_thickness();
    double firstCoatingRelativePermittivity = get_wire_insulation_relative_permittivity(firstWire);
    double secondCoatingRelativePermittivity = get_wire_insulation_relative_permittivity(secondWire);
    // The coatings cannot be thicker than the gap they sit in (a turn pair whose separation the
    // winder rounded below the sum of the two coatings); scale them down together rather than
    // letting the fill thickness go negative.
    double totalCoatingThickness = firstCoatingThickness + secondCoatingThickness;
    if (distanceBetweenTurns > 0 && totalCoatingThickness > distanceBetweenTurns && totalCoatingThickness > 0) {
        double shrink = distanceBetweenTurns / totalCoatingThickness;
        firstCoatingThickness *= shrink;
        secondCoatingThickness *= shrink;
        totalCoatingThickness = distanceBetweenTurns;
    }
    double fillThickness = std::max(0.0, distanceBetweenTurns - totalCoatingThickness);

    double effectiveRelativePermittivityLayers = get_effective_relative_permittivity(
        firstCoatingThickness, firstCoatingRelativePermittivity,
        secondCoatingThickness, secondCoatingRelativePermittivity);
    effectiveRelativePermittivityLayers = get_effective_relative_permittivity(
        totalCoatingThickness, effectiveRelativePermittivityLayers,
        fillThickness, fillRelativePermittivity);

    double distanceThroughLayers = distanceBetweenTurns;

    auto averageTurnLength = (firstTurn.get_length() + secondTurn.get_length()) / 2;

    return {averageTurnLength, overlappingDimension, distanceThroughLayers, effectiveRelativePermittivityLayers};
}

/**
 * @brief Calculates static capacitance between two turns using the Massarini model.
 * 
 * Based on: "Self-Capacitance of Inductors" by Antonio Massarini and Marian K. Kazimierczuk
 * IEEE Transactions on Power Electronics, Vol. 12, No. 4, July 1997
 * https://ieeexplore.ieee.org/document/602562
 * 
 * The model derives turn-to-turn capacitance for round conductors with insulation coating.
 * 
 * Key equations implemented:
 * - Equation (9): Effective permittivity calculation for multi-layer dielectrics
 *   ε_eff = (d1 + d2) / (d1/ε1 + d2/ε2)
 * 
 * - Equation (14): Capacitance per unit length between adjacent conductors
 *   The formula accounts for the geometry of round wires using the conductor diameter (Dc)
 *   and outer diameter (D0) including insulation.
 * 
 * - Equation (15): Simplified form using arctangent function
 *   C0 = ε0 * lt * 2εr * arctan(((-1+√3)(2εr + ln(D0/Dc))) / ((1+√3)√(ln(D0/Dc)(2εr + ln(D0/Dc))))) 
 *        / √(2εr*ln(D0/Dc) + ln²(D0/Dc))
 *   where:
 *   - lt = average turn length
 *   - Dc = conductor diameter (conducting radius × 2)
 *   - D0 = outer diameter including insulation
 *   - εr = effective relative permittivity
 * 
 * - Equation (20): Self-capacitance of single-layer coil from sum of turn-to-turn capacitances
 *   Cs = (1/n) * Σ Ctt
 * 
 * @param wireCoatingThickness Thickness of wire insulation coating [m]
 * @param averageTurnLength Average length of a single turn [m]
 * @param conductingRadius Radius of the conducting wire core [m]
 * @param distanceThroughLayers Distance through insulation layers between turns [m]
 * @param distanceThroughAir Distance through air gap between turns [m]
 * @param relativePermittivityWireCoating Relative permittivity of wire insulation
 * @param relativePermittivityInsulationLayers Relative permittivity of layer insulation
 * @return Static capacitance between turns [F]
 */
double StrayCapacitanceMassariniModel::calculate_static_capacitance_between_two_turns(double wireCoatingThickness, double averageTurnLength, double conductingRadius, double distanceThroughLayers, double distanceThroughAir, double relativePermittivityWireCoating, double relativePermittivityInsulationLayers) {
    auto vacuumPermittivity = Constants().vacuumPermittivity;

    // Dc: Conductor diameter (bare wire)
    double Dc = conductingRadius * 2;
    // D0: Outer diameter including insulation
    double D0;
    // εr: Effective relative permittivity
    double epsilonR;
    if (wireCoatingThickness > 0) {
        // Wire has insulation coating - use coating as outer boundary
        D0 = (conductingRadius + wireCoatingThickness) * 2;
        // Calculate effective permittivity using Eq. (9) for series dielectric layers
        epsilonR = get_effective_relative_permittivity(wireCoatingThickness, relativePermittivityWireCoating, distanceThroughAir + distanceThroughLayers, relativePermittivityInsulationLayers);
    }
    else {
        // Bare wire - use half the air gap as effective outer boundary
        D0 = (conductingRadius + distanceThroughAir / 2) * 2;
        epsilonR = get_effective_relative_permittivity(distanceThroughAir / 2, 1.0, distanceThroughAir + distanceThroughLayers, relativePermittivityInsulationLayers);
    }
    
    // Implementation of Eq. (15) from Massarini paper
    // Intermediate terms for the arctangent-based capacitance formula
    double aux0 = 2 * epsilonR + log(D0 / Dc);
    double aux1 = sqrt(log(D0 / Dc) * (2 * epsilonR + log(D0 / Dc)));
    double aux2 = sqrt(2 * epsilonR * log(D0 / Dc) + pow(log(D0 / Dc), 2));
    
    // C0 = ε0 * lt * 2εr * arctan(...) / √(...)
    double C0 = vacuumPermittivity * averageTurnLength * 2 * epsilonR * atan(((-1 + sqrt(3)) * aux0) / ((1 + sqrt(3)) * aux1)) / aux2;

    return C0;
}

/**
 * @brief Calculates static capacitance between two turns using the Duerdoth model.
 * 
 * Based on: "Equivalent Capacitances of Transformer Windings" by W. T. Duerdoth
 * Electronic Engineering, Vol. 18, 1946
 * 
 * The Duerdoth model is a simplified parallel-plate approximation for round wires
 * with empirical correction factors for the effective plate separation distance.
 * 
 * This model was one of the earliest analytical approaches and uses geometric
 * simplifications to approximate the capacitance between adjacent round conductors.
 * 
 * Key parameters:
 * - h: Total gap distance (air + insulation layers)
 * - δ: Wire insulation coating thickness
 * - r0: Conductor radius
 * - dtt: Total wire outer diameter = 2(r0 + δ)
 * - d': Center-to-center distance = 2(r0 + δ) + h
 * 
 * - deff: Effective parallel-plate distance (empirically corrected)
 *   deff = d' - 0.15 * 2(r0 + δ) + 0.26 * dtt
 *   The coefficients 0.15 and 0.26 are empirical corrections for round wire geometry
 * 
 * - εeff: Effective permittivity for series dielectric layers
 * 
 * - C0: Parallel-plate capacitance with effective distance
 *   C0 = ε0 * εeff * lt * 2r0 / deff
 * 
 * @note This model is less accurate than Koch/Massarini but useful for quick estimates
 * 
 * @param wireCoatingThickness Thickness of wire insulation coating [m]
 * @param averageTurnLength Average length of a single turn [m]
 * @param conductingRadius Radius of the conducting wire core [m]
 * @param distanceThroughLayers Distance through insulation layers between turns [m]
 * @param distanceThroughAir Distance through air gap between turns [m]
 * @param relativePermittivityWireCoating Relative permittivity of wire insulation
 * @param relativePermittivityInsulationLayers Relative permittivity of layer insulation
 * @return Static capacitance between turns [F]
 */
double StrayCapacitanceDuerdothModel::calculate_static_capacitance_between_two_turns(double wireCoatingThickness, double averageTurnLength, double conductingRadius, double distanceThroughLayers, double distanceThroughAir, double relativePermittivityWireCoating, double relativePermittivityInsulationLayers) {
    auto vacuumPermittivity = Constants().vacuumPermittivity;

    // h: Total gap distance between wire surfaces
    double h = distanceThroughAir + distanceThroughLayers;
    // δ: Insulation coating thickness
    double delta = wireCoatingThickness;
    // r0: Bare conductor radius
    double r0 = conductingRadius;
    // dtt: Total outer diameter of insulated wire
    double dtt = 2 * r0 + 2 * wireCoatingThickness;
    // d': Center-to-center distance between conductors
    double dPrima = 2 * (r0 + delta) + h;
    
    // deff: Effective parallel-plate distance with empirical corrections
    // Coefficients 0.15 and 0.26 correct for round wire geometry
    // double dEff = dPrima - 2.3 * (r0 + delta) + 0.26 * dtt;  // Alternative formulation
    double dEff = dPrima - 0.15 * 2 * (r0 + delta) + 0.26 * (dtt);
    
    // εeff: Effective relative permittivity for series dielectric layers
    double epsilonEff = get_effective_relative_permittivity(delta, relativePermittivityWireCoating, h, relativePermittivityInsulationLayers);
    if (std::isnan(epsilonEff)) {
        throw std::invalid_argument("epsilonEff is NAN");
    }

    // C0: Parallel-plate capacitance with effective distance
    // C = ε0 * εeff * A / d, where A = lt * 2r0 (projected area)
    double C0 = vacuumPermittivity * epsilonEff * averageTurnLength * 2 * r0 / dEff;

    return C0;
}

// The flux-line models (Albach, Koch) are written for two round conductors a finite distance
// apart. A separation that is not finite is not a pair they can describe.
static void throw_if_separation_is_not_finite(const std::string& model, double distanceThroughLayers,
                                              double distanceThroughAir) {
    if (std::isfinite(distanceThroughLayers) && std::isfinite(distanceThroughAir)) {
        return;
    }
    throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT,
        model + " turn-pair capacitance needs a finite separation, got " + std::to_string(distanceThroughLayers) +
        " m through insulation layers and " + std::to_string(distanceThroughAir) + " m through air");
}

// β = (1/ζ)(1 + h / (2 ε r)) with ζ < 1 for any coated conductor, so β > 1 whenever the
// conductors are separated (h >= 0 with a coating, h > 0 without). β <= 1 is a bare pair in
// contact, overlapping turns (h < 0), or a coating so thick that ζ <= 0 leaves the model's
// domain. None of these has a capacitance in the model, so none is approximated.
static void throw_if_beta_is_out_of_domain(const std::string& model, double beta, double wireCoatingThickness,
                                           double conductingRadius, double gap) {
    if (beta > 1) {
        return;
    }
    throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT,
        model + " turn-pair capacitance is defined for beta > 1 only, got beta = " + std::to_string(beta) +
        " (wire coating " + std::to_string(wireCoatingThickness) + " m on a " + std::to_string(conductingRadius) +
        " m conducting radius, gap " + std::to_string(gap) + " m): the conductors are not separated");
}

/**
 * @brief Calculates static capacitance between two turns using the Albach model.
 * 
 * Based on: "Induktivitäten in der Leistungselektronik: Spulen, Trafos und ihre 
 * parasitären Eigenschaften" by Manfred Albach
 * Springer Vieweg, 2017, ISBN 978-3-658-15081-5
 * Chapter 3: "Die Kapazität von Luftspulen", pages 45-68
 * 
 * This model calculates turn-to-turn capacitance for round conductors with insulation
 * by computing the electric field energy stored between wires.
 * 
 * Key equations from Chapter 3:
 * 
 * - Eq. (3.9): Parameter definitions
 *   θ = 1/(δ/(εD*r0))  where δ = coating thickness, εD = coating permittivity
 *   β = (1/θ) * (1 + h/(2*εF*(r0+δ)))  where h = gap distance, εF = layer permittivity
 * 
 * - Eq. (3.16): Y1 geometric factor for energy calculation
 *   Y1 = V/4 + (1/(2*εD)) * (δ/r0)² * Z
 *   where:
 *   V = (β/√(β²-1)) * arctan(√((β+1)/(β-1)))
 *   Z = ((β²-2)*V - β/2) / (β²-1) - π/4
 * 
 * - Eq. (3.14): Wges = ε0 * lw * U² * Y1, the energy stored between two turns of mean length
 *   lw whose potential difference U is CONSTANT along the turn (Albach states this explicitly
 *   right after Eq. (3.16)). The elementary static capacitance of the pair is therefore
 *       C0 = 2 * Wges / U² = 2 * ε0 * lt * Y1.
 *
 * WHY NOT (2/3): Albach's 2/3 appears only in Eq. (3.22), C_L12 = (2/3) ε0 z lw,1,2 Y1, the LUMPED
 * capacitance of a whole two-layer winding. It is 2 x (1/3), and the 1/3 is Eq. (3.21): integrating
 * Eq. (3.19), dW = ε0 U(l)² Y1 dl, over the LINEAR voltage ramp U(l) = (l/lmax) U0 between the two
 * layers, ∫ (l/lmax)² dl = lmax/3. That integral is the voltage distribution along the winding.
 * This function is the per-PAIR element of an energy method (StrayCapacitance::
 * calculate_capacitance_among_turns and its callers) that already assigns every turn its own
 * potential and sums 1/2 C0 dV² over the actual turn pairs, i.e. it performs the Eq. (3.21)
 * integration itself, turn by turn. Applying the 1/3 inside the pair element as well counted the
 * voltage distribution twice and made every pair 3x too small.
 *
 * Independent checks of the elementary factor 2 (see TestStrayCapacitance.cpp, [albach]):
 *  - Near contact, the exact solution for two parallel cylinders, C' = π ε0 / acosh(D / 2R),
 *    behaves as π ε0 / sqrt(2(β-1)); 2 ε0 Y1 has exactly the same singular term (the straight
 *    flux-line integral ∫ cos φ / (β - cos φ) dφ over |φ| < π/2), and differs from it only by the
 *    constant (1 + π/2) ε0 of the neglected fringe and flux-line bending. (2/3) ε0 Y1 misses the
 *    singular term by 3x.
 *  - 2-D finite differences of the orthogonal-winding cell of Biela & Kolar, IEEE TIA 44(1) 2008,
 *    Table I (r0 = 0.5 mm, δ = 100 µm, h = 0.15 mm, εD = εF = 3): ~40.4 pF/m; 2 ε0 Y1 = 38.8 pF/m,
 *    (2/3) ε0 Y1 = 12.9 pF/m.
 * 
 * @note The Albach model uses the OUTER conductor radius (r0 + δ) in the ζ and β
 *       parameters, unlike the Koch model which uses bare conductor radius r0.
 *       This provides improved accuracy for thick insulation coatings.
 * 
 * @param wireCoatingThickness Thickness of wire insulation coating δ [m]
 * @param averageTurnLength Average length of a single turn lt [m]
 * @param conductingRadius Radius of the conducting wire core r0 [m]
 * @param distanceThroughLayers Distance through insulation layers between turns [m]
 * @param distanceThroughAir Distance through air gap between turns [m]
 * @param relativePermittivityWireCoating Relative permittivity of wire insulation εD
 * @param relativePermittivityInsulationLayers Relative permittivity of layer insulation εF
 * @return Static capacitance between turns [F]
 */
double StrayCapacitanceAlbachModel::calculate_static_capacitance_between_two_turns(double wireCoatingThickness, double averageTurnLength, double conductingRadius, double distanceThroughLayers, double distanceThroughAir, double relativePermittivityWireCoating, double relativePermittivityInsulationLayers) {
    auto vacuumPermittivity = Constants().vacuumPermittivity;

    // Calculate effective relative permittivity for combined air and insulation layers
    double effectiveRelativePermittivity = relativePermittivityInsulationLayers;
    double distanceThroughLayersAndAir = distanceThroughAir + distanceThroughLayers;
    if (distanceThroughAir > 0 && distanceThroughLayers > 0) {
        effectiveRelativePermittivity = get_effective_relative_permittivity(distanceThroughLayers, relativePermittivityInsulationLayers, distanceThroughAir, 1);
    }
    else if (distanceThroughAir > 0 && distanceThroughLayers == 0) {
        effectiveRelativePermittivity = 1;
    }

    // A pair with no finite separation has no capacitance this model can give. It used to return
    // 1 µF as "effectively infinite", a number that then entered the network as if computed.
    // StrayCapacitance::calculate_static_capacitance_between_two_turns refuses such a pair by
    // name before it gets here; this guards the model's own entry point.
    throw_if_separation_is_not_finite("Albach", distanceThroughLayers, distanceThroughAir);

    // ζ: Modified insulation parameter using OUTER radius (r0 + δ)
    // This differs from Koch model which uses bare conductor radius
    double zeta = 1 - wireCoatingThickness / (relativePermittivityWireCoating * (conductingRadius + wireCoatingThickness));
    
    // β: Gap geometry parameter
    double beta = 1.0 / zeta * (1 + distanceThroughLayersAndAir / (2 * effectiveRelativePermittivity * (conductingRadius + wireCoatingThickness)));
    
    // β > 1 is the whole domain of Albach's Eq. (3.16), and the formula is exact on all of it,
    // including the near-contact limit β -> 1+, where it carries the true singular term
    // π ε0 / sqrt(2(β - 1)) of two touching cylinders (see the header). It used to switch to a
    // parallel-plate estimate below β = 1.001, an arbitrary threshold with a different formula
    // behind it. β <= 1 means the conductors are not separated at all (a bare pair in contact,
    // or overlapping turns), which no capacitance describes: refuse it.
    throw_if_beta_is_out_of_domain("Albach", beta, wireCoatingThickness, conductingRadius, distanceThroughLayersAndAir);
    
    // V: Arctangent auxiliary function
    double V = beta / sqrt(pow(beta, 2) - 1) * atan(sqrt((beta + 1) / (beta - 1)));
    
    // Z: Second-order correction term
    double Z = 1.0 / (pow(beta, 2) - 1)*((pow(beta, 2) - 2) * V - beta / 2) - std::numbers::pi / 4;
    
    // Y1: Combined auxiliary function with insulation thickness correction.
    // The second-order term is a perturbation in the WIRE COATING thickness δ
    // (cf. Koch eq. 7: (1/(8εr))·(2δ/r0)² — identical at leading order to
    // (1/(2εr))·(δ/(r0+δ))² used here). It previously plugged in
    // distanceThroughLayers (the inter-turn insulation stack): harmless for
    // adjacent same-layer turns (0), but with millimetre layer stacks the
    // "correction" dominated (Z < 0) and drove the capacitance NEGATIVE
    // (ABT #173: -0.57 pF on the boundary turns of a separated-winding CMC).
    double Y1 = 1.0 / zeta * (V - std::numbers::pi / 4 + 1.0 / (2 * relativePermittivityWireCoating) * pow(wireCoatingThickness / (conductingRadius + wireCoatingThickness), 2) * Z / zeta);
    
    // C0: elementary static capacitance of the pair at a constant voltage, 2 W / U² with
    // W = ε0 lt U² Y1 (Albach Eq. 3.14). NOT Albach's (2/3) of Eq. (3.22): that is the lumped
    // two-layer capacitance, which contains the 1/3 of the linear voltage ramp (Eq. 3.21) that the
    // per-turn energy method applies itself through the explicit turn potentials. See the header.
    double C0 = 2 * vacuumPermittivity * averageTurnLength * Y1;

    if (std::isnan(beta)) {
        throw std::invalid_argument("beta is NAN");
    }

    return C0;
}

/**
 * @brief Calculates static capacitance between two turns using the Koch model.
 * 
 * Based on: "Berechnung der Kapazität von Spulen, insbesondere in Schalenkernen" by K. Koch
 * Reproduced in: "Using Transformer Parasitics for Resonant Converters—A Review of the 
 * Calculation of the Stray Capacitance of Transformers" by Juergen Biela and Johann W. Kolar
 * IEEE Transactions on Industry Applications, Vol. 44, No. 1, January/February 2008
 * https://www.pes-publications.ee.ethz.ch/uploads/tx_ethpublications/biela_IEEETrans_ReviewStrayCap.pdf
 * 
 * The Koch model provides capacitance calculation for round conductors with insulation,
 * using an elliptic integral approach approximated with arctangent functions.
 * 
 * Key equations from Biela/Kolar review (Section III-A):
 * 
 * - Equation (3): Parameter α accounting for insulation coating
 *   α = 1 - δ/(εr_ins * r0)
 *   where δ = insulation thickness, r0 = conductor radius
 * 
 * - Equation (4): Parameter β for air/insulation gap geometry
 *   β = (1/α) * (1 + h/(2 * εr_layer * r0))
 *   where h = gap distance between wires
 * 
 * - Equation (5): Auxiliary function V (arctangent form of elliptic integral)
 *   V = (β/√(β²-1)) * arctan(√((β+1)/(β-1))) - π/4
 * 
 * - Equation (6): Auxiliary function Z (second-order correction)
 *   Z = β(β²-2)/((β²-1)^(3/2)) * arctan(√((β+1)/(β-1))) - β/(2(β²-1)) - π/4
 * 
 * - Equation (7): Final capacitance per unit length
 *   C = ε0 * lt / α * (V + (1/(8*εr_ins)) * (2δ/r0)² * Z/α)
 * 
 * @note This model is particularly accurate for tightly wound coils with thin insulation
 *       and is commonly used in shell-type core calculations.
 * 
 * @param wireCoatingThickness Thickness of wire insulation coating [m]
 * @param averageTurnLength Average length of a single turn [m]
 * @param conductingRadius Radius of the conducting wire core [m]
 * @param distanceThroughLayers Distance through insulation layers between turns [m]
 * @param distanceThroughAir Distance through air gap between turns [m]
 * @param relativePermittivityWireCoating Relative permittivity of wire insulation
 * @param relativePermittivityInsulationLayers Relative permittivity of layer insulation
 * @return Static capacitance between turns [F]
 */
double StrayCapacitanceKochModel::calculate_static_capacitance_between_two_turns(double wireCoatingThickness, double averageTurnLength, double conductingRadius, double distanceThroughLayers, double distanceThroughAir, double relativePermittivityWireCoating, double relativePermittivityInsulationLayers) {
    auto vacuumPermittivity = Constants().vacuumPermittivity;

    // See the Albach model: a separation that is not finite is refused, not given 1 µF.
    throw_if_separation_is_not_finite("Koch", distanceThroughLayers, distanceThroughAir);

    // α: Parameter accounting for insulation coating effect - Eq. (3)
    // α = 1 - δ/(εr * r0), where δ = coating thickness
    double alpha = 1 - wireCoatingThickness / (relativePermittivityWireCoating * conductingRadius);
    
    // β: Parameter for gap geometry - Eq. (4)
    // β = (1/α) * (1 + h/(2 * εr * r0))
    double beta;
    if (distanceThroughLayers > 0) {
        // Gap contains insulation layers
        beta = 1.0 / alpha * (1 + distanceThroughLayers / (2 * relativePermittivityInsulationLayers * conductingRadius));
    }
    else {
        // Gap is pure air (relative permittivity 1)
        beta = 1.0 / alpha * (1 + distanceThroughAir / (2 * 1.0 * conductingRadius));
    }
    
    // Eqs. (5)-(6) are exact for every β > 1, the near-contact limit included; β <= 1 is no
    // separation at all. No parallel-plate substitute below an arbitrary β = 1.001 (see Albach).
    throw_if_beta_is_out_of_domain("Koch", beta, wireCoatingThickness, conductingRadius,
                                   distanceThroughLayers > 0 ? distanceThroughLayers : distanceThroughAir);
    
    // V: Auxiliary function (arctangent approximation of elliptic integral) - Eq. (5)
    // V = (β/√(β²-1)) * arctan(√((β+1)/(β-1))) - π/4
    double V = beta / sqrt(pow(beta, 2) - 1) * atan(sqrt((beta + 1) / (beta - 1))) - std::numbers::pi / 4;
    
    // Z: Second-order correction term - Eq. (6)
    // Z = β(β²-2)/((β²-1)^(3/2)) * arctan(...) - β/(2(β²-1)) - π/4
    double Z = beta * (pow(beta, 2) - 2) / pow(pow(beta, 2) - 1, 1.5) * atan(sqrt((beta + 1) / (beta - 1))) - beta / (2 * (pow(beta, 2) - 1))  - std::numbers::pi / 4;
    
    // Final capacitance. Biela & Kolar print Koch's result (their Eq. 9, the STATIC layer
    // capacitance per turn pair, i.e. at a constant voltage -- the voltage distribution is only
    // introduced in their Sec. IV) as
    //     C = ε0 * lt / α * (V + (1/(8*εr)) * (2δ/r0)² * Z/α),
    // but that expression is half of what its own derivation gives. Their Sec. III-C builds it from
    // straight flux lines over ALL angles φ from 0 to 180° of the cell, and that integral is
    //     ε0 ∫_{-r0}^{r0} dx / (2α(β r0 - sqrt(r0² - x²))) = (2 ε0 / α) (V_Koch + ...),
    // identical term by term to Albach's 2 ε0 lt Y1 (Albach 2017, Eqs. 3.14/3.16; Koch's Z equals
    // Albach's Z, and (1/(8εr))(2δ/r0)² = (1/(2εr))(δ/r0)²). Three independent confirmations:
    //   * Biela & Kolar's own Table I lists 49.2 pF/m for Eq. (9) (FEA 51.8 pF/m), while Eq. (9) as
    //     printed evaluates to 19.4 pF/m on that geometry; with the factor 2 it is 38.8 pF/m, and a
    //     2-D finite-difference solution of the same cell gives ~40.4 pF/m.
    //   * Near contact the exact two-cylinder solution π ε0 / acosh(D/2R) -> π ε0 / sqrt(2(β-1));
    //     2 ε0 (V_Koch + π/4 - π/4) has exactly that singular term, ε0 V_Koch only half of it.
    //   * Koch and Albach describe the same flux-line model, so at zero coating they must agree.
    // Hence the factor 2 below.
    double C0 = 2 * vacuumPermittivity * averageTurnLength / (1 - wireCoatingThickness / (relativePermittivityWireCoating * conductingRadius)) * (V + 1.0 / (8 * relativePermittivityWireCoating) * pow(2 * wireCoatingThickness / conductingRadius, 2) * Z / (1 - wireCoatingThickness / (relativePermittivityWireCoating * conductingRadius)));

    if (std::isnan(beta)) {
        throw std::invalid_argument("beta is NAN");
    }

    return C0;
}

double StrayCapacitanceParallelPlateModel::calculate_static_capacitance_between_two_turns(double overlappingDimension, double averageTurnLength, double distanceThroughLayers, double relativePermittivityInsulationLayers) {
    auto vacuumPermittivity = Constants().vacuumPermittivity;
    return vacuumPermittivity * relativePermittivityInsulationLayers * overlappingDimension * averageTurnLength / distanceThroughLayers;
}

// ABT #395: a non-finite turn-to-turn capacitance used to escape this function silently and only
// surface much later as "Energy cannot be nan", naming neither the turns nor the cause. The
// arithmetic that converted it: the energy of a pair is 0.5*C*dV^2, and dV is EXACTLY zero between
// corresponding turns of two parallels (they are the same electrical node, so the per-turn voltage
// divider gives them identical potentials) -- so an infinite C became 0.5*inf*0 = NaN. That is why
// the failure separated perfectly on numberParallels: with a single parallel no turn pair is ever
// at identical potential, so the infinity stayed an infinity and never turned into a NaN.
//
// The infinity itself is real, not a rounding artefact: two BARE conductors whose surfaces are in
// contact have no dielectric and no separation between them, and every model here diverges. That
// is inconsistent input rather than something to approximate around, so report it where the
// geometry is still in hand instead of fabricating a minimum gap.
static void throw_if_capacitance_is_not_finite(double capacitance, Turn firstTurn, Wire firstWire,
                                               Turn secondTurn, Wire secondWire) {
    if (std::isfinite(capacitance)) {
        return;
    }
    auto describeTurn = [](Turn turn) {
        std::string description = turn.get_name();
        auto coordinates = turn.get_coordinates();
        return description + " at (" + std::to_string(coordinates[0]) + ", " + std::to_string(coordinates[1]) + ")";
    };
    double firstCoatingThickness = firstWire.get_coating_thickness();
    double secondCoatingThickness = secondWire.get_coating_thickness();
    double centerToCenterDistance = hypot(firstTurn.get_coordinates()[0] - secondTurn.get_coordinates()[0],
                                          firstTurn.get_coordinates()[1] - secondTurn.get_coordinates()[1]);
    // ABT #898: these two separations are NOT the same number, and saying so matters. This one
    // subtracts the OUTER radii, so it is the gap between the outer surfaces; the message used to
    // call it the conducting separation, and on a close-wound coil it therefore read "the
    // conducting surfaces are 0.000000 m apart" while the copper was in fact a full coating
    // thickness apart on each side. That sent the reader hunting for a winding-geometry fault when
    // the actual defect was a wire declaring no insulation. Report both, each by its own name.
    double outerSurfaceSeparation = centerToCenterDistance - firstWire.get_maximum_outer_width() / 2 -
                                    secondWire.get_maximum_outer_width() / 2;
    double conductingSurfaceSeparation = centerToCenterDistance - firstWire.get_maximum_conducting_width() / 2 -
                                         secondWire.get_maximum_conducting_width() / 2;
    std::string reason;
    if (firstCoatingThickness <= 0 || secondCoatingThickness <= 0) {
        reason = " The wires report zero coating thickness (" + std::to_string(firstCoatingThickness) + " m and " +
                 std::to_string(secondCoatingThickness) +
                 " m), so there is no dielectric between the conductors; give the wire its insulation"
                 " (a coating thickness, or an outer diameter larger than the conducting diameter).";
    }
    throw NaNResultException("Turn-to-turn capacitance is " + std::to_string(capacitance) + " between " +
                             describeTurn(firstTurn) + " and " + describeTurn(secondTurn) +
                             ", whose outer surfaces are " + std::to_string(outerSurfaceSeparation) +
                             " m apart and whose conducting surfaces are " +
                             std::to_string(conductingSurfaceSeparation) + " m apart." + reason);
}

// ABT #406: report the ELECTRICAL fault, from the geometry, before any capacitance model runs.
//
// The condition is that the two CONDUCTORS touch. Coating thickness is what normally keeps them
// apart: in a close-wound coil the OUTER surfaces are in contact by design, and the copper is
// still separated by t1 + t2, which is perfectly valid. Take the coating away and the outer
// surface IS the copper, so the same close-wound geometry puts bare metal against bare metal —
// shorted turns.
//
// Testing the geometry rather than the resulting number matters for one case in particular: with
// a single parallel the divergent capacitance never becomes a NaN (it takes two turns at
// identical potential to form 0.5*inf*0), so it used to travel all the way into the exported
// netlist without raising anything — a silently wrong answer rather than a crash. A geometric
// test fires there too, and does not depend on which capacitance formula happens to diverge.
//
// Deliberately conservative: it also requires a missing coating. Turns whose coated conductors
// merely overlap slightly through layout approximation are left to the existing non-finite guard,
// so this cannot start rejecting coils that model fine today.
static void throw_if_turns_are_shorted(Turn firstTurn, Wire firstWire, Turn secondTurn, Wire secondWire) {
    // Wire::get_coating_thickness() now answers this correctly for litz (it reads the
    // strand enamel, not the bundle serving), so the local special-case that used to live
    // here is gone — one definition of "what insulates this conductor", not two.
    double firstCoatingThickness = firstWire.get_coating_thickness();
    double secondCoatingThickness = secondWire.get_coating_thickness();
    if (firstCoatingThickness > 0 && secondCoatingThickness > 0) {
        return;
    }

    auto isRoundLike = [](WireType type) {
        return type == WireType::ROUND || type == WireType::LITZ;
    };
    // In the first turn's frame (ABT #2522): a turned flat turn's width and height lie along its own axes.
    auto [firstX, firstY, secondX, secondY] = turn_pair_in_first_turn_frame(firstTurn, secondTurn);
    double deltaX = firstX - secondX;
    double deltaY = firstY - secondY;

    // Gap between the CONDUCTING surfaces. Round-like pairs get the true centre-to-centre test;
    // anything involving a flat wire gets the bounding-box test, whose axes are the ones its
    // width and height are defined along (a circle test would be wrong for a strip).
    double conductingSurfaceGap;
    if (isRoundLike(firstWire.get_type()) && isRoundLike(secondWire.get_type())) {
        conductingSurfaceGap = hypot(deltaX, deltaY) - firstWire.get_maximum_conducting_width() / 2 -
                               secondWire.get_maximum_conducting_width() / 2;
    }
    else {
        double gapAlongWidth = fabs(deltaX) - firstWire.get_maximum_conducting_width() / 2 -
                               secondWire.get_maximum_conducting_width() / 2;
        double gapAlongHeight = fabs(deltaY) - firstWire.get_maximum_conducting_height() / 2 -
                                secondWire.get_maximum_conducting_height() / 2;
        // Separated along EITHER axis is enough to keep them apart.
        conductingSurfaceGap = std::max(gapAlongWidth, gapAlongHeight);
    }

    // Contact, not "gap > 0": turns laid exactly one conductor width apart come out of the
    // winder with a gap of a few 1e-19 m (0.010997 - 0.010797 - 0.0002 in doubles), and a
    // strict > 0 let that pair through to the models, which then diverged and surfaced as an
    // anonymous non-finite capacitance instead of this message (seen on a 3-turn bare foil
    // shield, ABT #853). One nanometre is far below any real dielectric and far above the
    // rounding of millimetre-scale coordinates, so anything closer than that is touching.
    constexpr double contactTolerance = 1e-9;
    if (conductingSurfaceGap > contactTolerance) {
        return;
    }

    auto describeTurn = [](Turn turn) {
        auto coordinates = turn.get_coordinates();
        return turn.get_name() + " at (" + std::to_string(coordinates[0]) + ", " +
               std::to_string(coordinates[1]) + ")";
    };
    throw ShortedTurnsException(
        "Turns " + describeTurn(firstTurn) + " and " + describeTurn(secondTurn) +
        " are in electrical contact: their conducting surfaces are " +
        std::to_string(conductingSurfaceGap) + " m apart and the wires report coating thicknesses of " +
        std::to_string(firstCoatingThickness) + " m and " + std::to_string(secondCoatingThickness) +
        " m, so there is no insulation between the conductors. This describes shorted turns, not a"
        " capacitance to compute; give the wire its insulation (a coating thickness, or an outer"
        " diameter larger than the conducting diameter).");
}

// A toroid pair: the coil sits in a ROUND winding window, or (no coil given) the turns carry the
// outer crossings only the toroidal winder records.
static bool is_toroidal_turn_pair(const Turn& firstTurn, const Turn& secondTurn, std::optional<Coil>& coil) {
    if (coil) {
        return coil->resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;
    }
    return firstTurn.get_additional_coordinates().has_value() || secondTurn.get_additional_coordinates().has_value();
}

static bool has_outer_crossing(const Turn& turn) {
    auto additional = turn.get_additional_coordinates();
    return additional && !additional->empty() && additional->at(0).size() >= 2;
}

// The last station of a conductor (the last turn of its winding and parallel, in turns order) is
// wound without an outer crossing by design (Coil::wind_toroidal_additional_turns, ABT #685: its
// exit terminal ascends axially). Any other toroid turn without one is missing data.
static bool is_last_station_of_its_conductor(const Turn& turn, const std::optional<Coil>& coil) {
    if (!coil || !coil->get_turns_description()) {
        return false;
    }
    auto turns = coil->get_turns_description().value();
    for (auto it = turns.rbegin(); it != turns.rend(); ++it) {
        if (it->get_winding() == turn.get_winding() && it->get_parallel() == turn.get_parallel()) {
            return it->get_name() == turn.get_name();
        }
    }
    return false;
}

// A toroid's outer crossings are part of its geometry, but the winder only records them when the
// include-additional-coordinates setting is on: Coil::fast_wind and the MagneticAdviser switch it
// off for speed, so the magnetics they return carry inner stations only. The capacitance needs the
// outer run of every turn (the toroid pair split and the turn-to-core outer faces), so when a
// round-window coil has a turn that is neither crossed outside nor the last station of its
// conductor, the crossings were not generated: generate them here, on this call's own copy, with
// the winder's own routine. If the winder still leaves such a turn, the pair split throws
// MISSING_DATA as before.
static void complete_toroidal_outer_crossings(Coil& coil) {
    if (!coil.get_turns_description() || !coil.get_layers_description()) {
        return;
    }
    if (coil.resolve_bobbin().get_winding_window_shape() != WindingWindowShape::ROUND) {
        return;
    }
    std::optional<Coil> coilView = coil;
    bool missing = false;
    auto turns = coil.get_turns_description().value();
    for (const auto& turn : turns) {
        if (!has_outer_crossing(turn) && !is_last_station_of_its_conductor(turn, coilView)) {
            missing = true;
            break;
        }
    }
    if (!missing) {
        return;
    }
    auto& settings = Settings::GetInstance();
    SettingsGuard<bool> includeAdditionalCoordinatesGuard(settings, &Settings::get_coil_include_additional_coordinates,
                                                          &Settings::set_coil_include_additional_coordinates, true);
    coil.generate_toroidal_additional_coordinates();
}

// A turn that stores no cross-sectional shape (or no dimensions) -- MAS makes both optional, and turns written before
// the winder stored them (e.g. the migrated designs of TestMasMigration) carry dimensions only -- takes them from its
// winding's wire, with the one resolver the copper overlap judge uses (resolve_turn_section, support/TurnOutline.h):
// real wire data, not a default. A turn whose wire does not give it either is MISSING_DATA, naming what is missing.
// Done on this call's own copy of the coil (ABT #2522).
static void complete_turn_cross_sections(Coil& coil) {
    if (!coil.get_turns_description()) {
        return;
    }
    auto turns = coil.get_turns_description().value();
    bool completed = false;
    std::optional<std::vector<Wire>> wires;
    for (auto& turn : turns) {
        if (turn.get_cross_sectional_shape() && turn.get_dimensions() && turn.get_dimensions()->size() >= 2) {
            continue;
        }
        if (!wires) {
            wires = coil.get_wires();
        }
        auto section = resolve_turn_section(turn, coil.get_functional_description(), wires.value());
        if (std::holds_alternative<std::string>(section)) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Stray capacitance: " + std::get<std::string>(section));
        }
        const auto& resolved = std::get<TurnSection>(section);
        turn.set_cross_sectional_shape(resolved.shape);
        turn.set_dimensions(std::vector<double>{resolved.width, resolved.height});
        completed = true;
    }
    if (completed) {
        coil.set_turns_description(turns);
    }
}

// The turn geometry the capacitance reads, completed on this call's copy: every turn's cross-section, and a toroid's
// outer crossings.
static void complete_turn_geometry(Coil& coil) {
    complete_turn_cross_sections(coil);
    complete_toroidal_outer_crossings(coil);
}

// TOROID TURN PAIR, split between the two crossings of the ring.
//
// A toroid turn encircles the ring cross-section: up the bore (length share C/P of the encircling
// path P = 2C + (A - B)), across the top and bottom faces ((A - B)/2P each) and down the outer
// surface (C/P). Two neighbouring turns follow each other along that whole path, but their
// separation is NOT the same everywhere: the bore is the crowded part of a toroid (its
// circumference is about half the outer one), so turns that touch at the bore are generally apart
// at the outer crossing, and layers stacked at the bore are usually single-row outside. The pair
// element used to be evaluated over the WHOLE length at the minimum separation over both
// crossings, i.e. at the bore contact.
//
// The same face shares as the turn-to-core model (turn_to_core_air_gaps, ROUND branch) apply: the
// bore run is at the inner crossing's separation, the outer run at the outer crossing's, and each
// flat run joins the two, so it is integrated by the trapezoid rule, half at each end. The inner
// share is therefore C/P + 2 * (A - B)/4P = (2C + A - B)/2P = 1/2 exactly, and the outer share
// 1/2, whatever the ring's dimensions: each half of the pair's length is evaluated with the
// model's own element at its own crossing's separation. The dielectric layers between the two
// turns wrap the whole ring, so both halves see the same insulation layers.
//
// A turn with no outer crossing is either the last station of its conductor, which has no outer
// run (see is_last_station_of_its_conductor), and then the pair has no outer half, or missing
// data, which throws.
template <typename ElementFunction>
static double calculate_toroidal_pair_capacitance(const Turn& firstTurn, const Turn& secondTurn,
                                                  const std::optional<Coil>& coil, ElementFunction elementCapacitance) {
    for (const Turn* turn : {&firstTurn, &secondTurn}) {
        if (!has_outer_crossing(*turn) && !is_last_station_of_its_conductor(*turn, coil)) {
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "Toroidal turn '" + turn->get_name() + "' has no recorded outer crossing and is not the last"
                " station of its conductor: its turn-to-turn capacitance cannot be split between the bore"
                " and the outer surface of the ring");
        }
    }
    std::optional<std::vector<Layer>> layers = std::nullopt;
    if (coil) {
        layers = StrayCapacitance::get_insulation_layers_between_two_turns(firstTurn, secondTurn, coil.value());
    }

    auto halfLength = [](Turn turn) {
        turn.set_length(turn.get_length() / 2);
        return turn;
    };
    Turn firstAtBore = halfLength(firstTurn);
    Turn secondAtBore = halfLength(secondTurn);
    firstAtBore.set_additional_coordinates(std::nullopt);
    secondAtBore.set_additional_coordinates(std::nullopt);
    double capacitance = elementCapacitance(firstAtBore, secondAtBore, layers);

    if (has_outer_crossing(firstTurn) && has_outer_crossing(secondTurn)) {
        Turn firstOutside = halfLength(firstTurn);
        Turn secondOutside = halfLength(secondTurn);
        firstOutside.set_coordinates(firstTurn.get_additional_coordinates()->at(0));
        secondOutside.set_coordinates(secondTurn.get_additional_coordinates()->at(0));
        firstOutside.set_additional_coordinates(std::nullopt);
        secondOutside.set_additional_coordinates(std::nullopt);
        capacitance += elementCapacitance(firstOutside, secondOutside, layers);
    }
    return capacitance;
}

// A plate element's rectangle, built in the first turn's frame (turn_pair_in_first_turn_frame), placed in the section:
// that frame is the section itself for an unturned turn, else centred on the turn and turned by its rotation.
static void place_plate_in_section(StrayCapacitance::ElectricEnergyElement& element, const Turn& firstTurn, const std::array<double, 2>& centre) {
    const double rotation = firstTurn.get_rotation().value_or(0);
    if (rotation == 0) {
        element.plateCentre = centre;
        return;
    }
    const double angle = rotation * std::numbers::pi / 180;
    const double c = std::cos(angle), s = std::sin(angle);
    element.plateCentre = {firstTurn.get_coordinates()[0] + c * centre[0] - s * centre[1],
                           firstTurn.get_coordinates()[1] + s * centre[0] + c * centre[1]};
    element.plateRotation = rotation;
}

// The parallel-plate pair element's gap rectangle, from the same geometry preprocess_data_for_planar_wires
// evaluates, in the first turn's frame and classed by the same separating axis (ABT #2522): two turns separated
// across x face each other across x (the gap between their conducting widths, over the conducting heights they
// share); otherwise across y (the gap between their conducting heights, over the overlap of their x extents).
static StrayCapacitance::ElectricEnergyElement plate_pair_energy_element(const Turn& firstTurn, Wire firstWire, const Turn& secondTurn, Wire secondWire,
                                                                         double capacitance, double length) {
    StrayCapacitance::ElectricEnergyElement element;
    element.kind = StrayCapacitance::ElectricEnergyElement::Kind::PLATE_PAIR;
    element.firstCentre = {firstTurn.get_coordinates()[0], firstTurn.get_coordinates()[1]};
    element.secondCentre = {secondTurn.get_coordinates()[0], secondTurn.get_coordinates()[1]};
    element.length = length;
    element.capacitance = capacitance;
    auto [x1, y1, x2, y2] = turn_pair_in_first_turn_frame(firstTurn, secondTurn);
    const double w1 = firstWire.get_maximum_conducting_width(), h1 = firstWire.get_maximum_conducting_height();
    const double w2 = secondWire.get_maximum_conducting_width(), h2 = secondWire.get_maximum_conducting_height();
    std::array<double, 2> centre;
    if (rectangle_axis_separation(x2 - x1, y2 - y1, w1, h1, w2, h2).alongX) {
        double firstEdge = x1 < x2 ? x1 + w1 / 2 : x1 - w1 / 2;
        double secondEdge = x1 < x2 ? x2 - w2 / 2 : x2 + w2 / 2;
        // The facing height preprocess_data_for_planar_wires gives the pair: the average conducting height less the
        // offset across y, about the middle of the two centres.
        double overlap = (h1 + h2) / 2 - std::abs(y2 - y1);
        centre = {(firstEdge + secondEdge) / 2, y1 == y2 ? y1 : (y1 + y2) / 2};
        element.plateHalfExtents = {std::abs(secondEdge - firstEdge) / 2, overlap / 2};
    }
    else {
        double firstEdge = y1 < y2 ? y1 + h1 / 2 : y1 - h1 / 2;
        double secondEdge = y1 < y2 ? y2 - h2 / 2 : y2 + h2 / 2;
        if (!firstTurn.get_dimensions() || !secondTurn.get_dimensions()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "Turns '" + firstTurn.get_name() + "' and '" + secondTurn.get_name() + "' have no dimensions: their parallel-plate overlap cannot be placed");
        }
        double left = std::max(x1 - firstTurn.get_dimensions().value()[0] / 2, x2 - secondTurn.get_dimensions().value()[0] / 2);
        double right = std::min(x1 + firstTurn.get_dimensions().value()[0] / 2, x2 + secondTurn.get_dimensions().value()[0] / 2);
        centre = {(left + right) / 2, (firstEdge + secondEdge) / 2};
        element.plateHalfExtents = {std::abs(right - left) / 2, std::abs(secondEdge - firstEdge) / 2};
    }
    place_plate_in_section(element, firstTurn, centre);
    return element;
}

// ABT #2522: the flats of two OVAL turns (stadiums) that face each other. The pair is classed by the axis that
// separates the stadiums' bounding rectangles, in the first turn's frame (rectangle_axis_separation); their flats
// face when that axis is across both turns' longer axes, over the overlap of the two flats (each as long as its
// turn's longer dimension less its shorter one). The second turn's rotation is read as the first's: exact on bobbins,
// and on a toroid off by the angle between neighbouring turns. A round turn, or a pair whose ends face, has none.
struct FacingFlats {
    double length = 0;                 // m, the facing length of the flats (0: they do not face)
    std::array<double, 2> centre{};    // the middle of the facing strip between the outer flats, first turn's frame
    double outerGap = 0;               // m, the gap between the outer flats
    bool acrossX = false;              // the flats face across x (they run along y)
};

static FacingFlats oval_facing_flats(const Turn& firstTurn, const Turn& secondTurn) {
    FacingFlats flats;
    if (!is_oval_turn(firstTurn) || !is_oval_turn(secondTurn)) {
        return flats;
    }
    auto a = oval_dimensions(firstTurn);
    auto b = oval_dimensions(secondTurn);
    if (a[0] == a[1] || b[0] == b[1]) {
        return flats;  // a stadium of equal sides is a circle: no flat
    }
    auto [x1, y1, x2, y2] = turn_pair_in_first_turn_frame(firstTurn, secondTurn);
    auto separation = rectangle_axis_separation(x2 - x1, y2 - y1, a[0], a[1], b[0], b[1]);
    const bool firstLongAlongX = a[0] > a[1];
    const bool secondLongAlongX = b[0] > b[1];
    // Across x the flats must run along y (both longer along y); across y, along x.
    if (separation.alongX ? (firstLongAlongX || secondLongAlongX) : (!firstLongAlongX || !secondLongAlongX)) {
        return flats;
    }
    const double firstFlat = std::abs(a[0] - a[1]);
    const double secondFlat = std::abs(b[0] - b[1]);
    const double u1 = separation.alongX ? y1 : x1, u2 = separation.alongX ? y2 : x2;  // along the flats
    const double v1 = separation.alongX ? x1 : y1, v2 = separation.alongX ? x2 : y2;  // across them
    const double low = std::max(u1 - firstFlat / 2, u2 - secondFlat / 2);
    const double high = std::min(u1 + firstFlat / 2, u2 + secondFlat / 2);
    if (high <= low) {
        return flats;  // offset past each other: the flats do not face
    }
    const double firstShort = std::min(a[0], a[1]), secondShort = std::min(b[0], b[1]);
    const double firstEdge = v1 < v2 ? v1 + firstShort / 2 : v1 - firstShort / 2;
    const double secondEdge = v1 < v2 ? v2 - secondShort / 2 : v2 + secondShort / 2;
    flats.length = high - low;
    flats.outerGap = separation.gap;
    flats.acrossX = separation.alongX;
    const double u = (low + high) / 2, v = (firstEdge + secondEdge) / 2;
    flats.centre = separation.alongX ? std::array<double, 2>{v, u} : std::array<double, 2>{u, v};
    return flats;
}

double StrayCapacitance::calculate_static_capacitance_between_two_turns(Turn firstTurn, Wire firstWire, Turn secondTurn, Wire secondWire, std::optional<Coil> coil) {
    throw_if_turns_are_shorted(firstTurn, firstWire, secondTurn, secondWire);

    auto isFlatWire = [](WireType type) {
        return type == WireType::PLANAR || type == WireType::FOIL || type == WireType::RECTANGULAR;
    };
    auto isRoundLike = [](WireType type) {
        return type == WireType::ROUND || type == WireType::LITZ;
    };

    if (isFlatWire(firstWire.get_type()) && isFlatWire(secondWire.get_type())) {
        // Both wires are flat: use parallel plate model
        StrayCapacitanceParallelPlateModel model;
        _methodsUsed.insert(model.methodName);
        auto aux = model.preprocess_data_for_planar_wires(firstTurn, firstWire, secondTurn, secondWire);
        double averageTurnLength = aux[0];
        double overlappingDimension = aux[1];
        double distanceThroughLayers = aux[2];
        double relativePermittivityInsulationLayers = aux[3];
        double capacitance = model.calculate_static_capacitance_between_two_turns(overlappingDimension, averageTurnLength, distanceThroughLayers, relativePermittivityInsulationLayers);
        throw_if_capacitance_is_not_finite(capacitance, firstTurn, firstWire, secondTurn, secondWire);
        if (_energyElementRecorder) {
            _energyElementRecorder->push_back(plate_pair_energy_element(firstTurn, firstWire, secondTurn, secondWire, capacitance, averageTurnLength));
        }
        return capacitance;
    }
    else if (isRoundLike(firstWire.get_type()) && isRoundLike(secondWire.get_type())) {
        // Both wires are round-like (ROUND or LITZ): use cylindrical wire model
        _methodsUsed.insert(_model->methodName);
        auto elementCapacitance = [&](const Turn& first, const Turn& second, std::optional<std::vector<Layer>> layers) {
            auto aux = _model->preprocess_data_for_round_wires(first, firstWire, second, secondWire, coil, layers);
            double wireCoatingThickness = aux[0];
            double averageTurnLength = aux[1];
            double conductingRadius = aux[2];
            double distanceThroughLayers = aux[3];
            double distanceThroughAir = aux[4];
            double relativePermittivityWireCoating = aux[5];
            double relativePermittivityInsulationLayers = aux[6];
            if (!std::isfinite(distanceThroughLayers) || !std::isfinite(distanceThroughAir)) {
                throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Turns '" + first.get_name() + "' and '" + second.get_name() +
                    "' have no finite separation (" + std::to_string(distanceThroughLayers) + " m through insulation layers, " +
                    std::to_string(distanceThroughAir) + " m through air), so no turn-to-turn capacitance can be computed for them");
            }
            double elementCapacitance = _model->calculate_static_capacitance_between_two_turns(wireCoatingThickness, averageTurnLength, conductingRadius, distanceThroughLayers, distanceThroughAir, relativePermittivityWireCoating, relativePermittivityInsulationLayers);
            if (_energyElementRecorder) {
                // The geometry the pair model was evaluated at, for the Albach flux tubes that place its energy.
                // The gap's permittivity is the one Albach's model forms from the same inputs.
                ElectricEnergyElement element;
                element.kind = ElectricEnergyElement::Kind::ROUND_PAIR;
                element.firstCentre = {first.get_coordinates()[0], first.get_coordinates()[1]};
                element.secondCentre = {second.get_coordinates()[0], second.get_coordinates()[1]};
                element.length = averageTurnLength;
                element.capacitance = elementCapacitance;
                element.conductingRadius = conductingRadius;
                element.coatingThickness = wireCoatingThickness;
                element.coatingPermittivity = relativePermittivityWireCoating;
                element.gap = distanceThroughLayers + distanceThroughAir;
                double gapPermittivity = relativePermittivityInsulationLayers;
                if (distanceThroughAir > 0 && distanceThroughLayers > 0) {
                    gapPermittivity = get_effective_relative_permittivity(distanceThroughLayers, relativePermittivityInsulationLayers, distanceThroughAir, 1);
                }
                else if (distanceThroughAir > 0 && distanceThroughLayers == 0) {
                    gapPermittivity = 1;
                }
                element.gapPermittivity = gapPermittivity;
                _energyElementRecorder->push_back(element);
            }
            // ABT #2522: two OVAL turns whose flats face: the pair model above is the two half-cylinder ends (one
            // cylinder pair of the shorter dimension), and the flats between them are a parallel plate over the
            // facing length, across the series stack of both coatings, the insulation layers and the air.
            auto flats = oval_facing_flats(first, second);
            if (flats.length > 0) {
                double coatings = 2 * wireCoatingThickness;
                double plateDistance = coatings + distanceThroughLayers + distanceThroughAir;
                double airEquivalentDistance = coatings / relativePermittivityWireCoating + distanceThroughAir;
                if (distanceThroughLayers > 0) {
                    airEquivalentDistance += distanceThroughLayers / relativePermittivityInsulationLayers;
                }
                if (!(plateDistance > 0) || !(airEquivalentDistance > 0)) {
                    throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT,
                        "The flats of OVAL turns '" + first.get_name() + "' and '" + second.get_name() + "' touch with no dielectric between them");
                }
                StrayCapacitanceParallelPlateModel plateModel;
                double flatCapacitance = plateModel.calculate_static_capacitance_between_two_turns(flats.length, averageTurnLength, plateDistance,
                                                                                                    plateDistance / airEquivalentDistance);
                if (_energyElementRecorder) {
                    ElectricEnergyElement plate;
                    plate.kind = ElectricEnergyElement::Kind::PLATE_PAIR;
                    plate.firstCentre = {first.get_coordinates()[0], first.get_coordinates()[1]};
                    plate.secondCentre = {second.get_coordinates()[0], second.get_coordinates()[1]};
                    plate.length = averageTurnLength;
                    plate.capacitance = flatCapacitance;
                    // Between the conducting flats: the outer gap plus a coating on each side.
                    double across = (flats.outerGap + coatings) / 2;
                    plate.plateHalfExtents = flats.acrossX ? std::array<double, 2>{across, flats.length / 2}
                                                           : std::array<double, 2>{flats.length / 2, across};
                    place_plate_in_section(plate, first, flats.centre);
                    _energyElementRecorder->push_back(plate);
                }
                elementCapacitance += flatCapacitance;
            }
            return elementCapacitance;
        };

        double capacitance;
        if (is_toroidal_turn_pair(firstTurn, secondTurn, coil)) {
            capacitance = calculate_toroidal_pair_capacitance(firstTurn, secondTurn, coil, elementCapacitance);
        }
        else {
            capacitance = elementCapacitance(firstTurn, secondTurn, std::nullopt);
        }
        throw_if_capacitance_is_not_finite(capacitance, firstTurn, firstWire, secondTurn, secondWire);
        return capacitance;
    }
    else {
        // Mixed types (e.g., ROUND next to FOIL, LITZ next to RECTANGULAR)
        // Use parallel plate model as a conservative approximation
        StrayCapacitanceParallelPlateModel model;
        auto aux = model.preprocess_data_for_planar_wires(firstTurn, firstWire, secondTurn, secondWire);
        double averageTurnLength = aux[0];
        double overlappingDimension = aux[1];
        double distanceThroughLayers = aux[2];
        double relativePermittivityInsulationLayers = aux[3];
        double capacitance = model.calculate_static_capacitance_between_two_turns(overlappingDimension, averageTurnLength, distanceThroughLayers, relativePermittivityInsulationLayers);
        throw_if_capacitance_is_not_finite(capacitance, firstTurn, firstWire, secondTurn, secondWire);
        if (_energyElementRecorder) {
            _energyElementRecorder->push_back(plate_pair_energy_element(firstTurn, firstWire, secondTurn, secondWire, capacitance, averageTurnLength));
        }
        return capacitance;
    }
}


// Effective bare-conductor radius for the turn-to-core field-spreading integral.
// Round/litz wires pass their true radius; rectangular wire passes half its height
// (the extent along the row, ABT #2522). Foil and planar conductors are modelled as an AREA-EQUIVALENT cylinder, r_eq = sqrt(w*h/pi):
// the turn-to-core element is a fringing/curvature field that leaves the conductor
// surface and spreads to the core, and calculate_turn_to_core_capacitance stays
// finite at contact only because of that curvature. A true flat-face parallel
// plate would diverge at zero separation (touching plates), and these planar parts
// carry no modelled trace-to-core dielectric to bound it — so reusing the curvature
// integral with an equivalent radius is the physically consistent, finite choice
// (rather than fabricating a dielectric thickness absent from the data).
static double turn_to_core_equivalent_radius(Wire wire) {
    if (wire.get_type() == WireType::ROUND || wire.get_type() == WireType::LITZ) {
        return wire.get_maximum_conducting_width() / 2.0;
    }
    if (wire.get_type() == WireType::RECTANGULAR) {
        // ABT #2522 (Alf's interim decision 2026-11-23, until the rectangle-specific model of ABT #2523): a
        // rectangular conductor takes half its extent ALONG THE ROW, i.e. its conducting height (toroid turns
        // carry [radial width, tangential height]; bobbin layers stack along the height too). The area-equivalent
        // circle is wider than the row pitch for edge-wound strip (Edge 40 turns: 2.585 x 0.985 mm, circle
        // 1.69 mm, bore pitch 1.138 mm), which made neighbouring conductors overlap and the export throw.
        return wire.get_maximum_conducting_height() / 2.0;
    }
    double conductingWidth = wire.get_maximum_conducting_width();
    double conductingHeight = wire.get_maximum_conducting_height();
    return std::sqrt(conductingWidth * conductingHeight / std::numbers::pi);
}

// The series dielectric stack between a turn's copper and the ferrite as its air-equivalent thickness sum t_i / eps_ri
// (calculate_turn_to_core_capacitance): wire enamel, the air gap, the core coating or case, the bobbin wall.
static double turn_to_core_air_equivalent_gap(double wireCoatingThickness, double wireCoatingRelativePermittivity, double airGapToCore,
                                              double coreCoatingThickness, double coreCoatingRelativePermittivity,
                                              double bobbinThickness, double bobbinRelativePermittivity) {
    const double enamelTerm = wireCoatingRelativePermittivity > 0 ? wireCoatingThickness / wireCoatingRelativePermittivity : 0.0;
    const double coatingTerm = coreCoatingRelativePermittivity > 0 ? coreCoatingThickness / coreCoatingRelativePermittivity : 0.0;
    // ABT #1164: the bobbin wall is plastic, not air — it enters the series stack as its
    // air-equivalent thickness t/eps_r, exactly as the wire enamel and the core jacket do. A
    // bobbin-less part (toroid, bare core) passes thickness 0 and contributes nothing.
    if (bobbinThickness > 0 && !(bobbinRelativePermittivity > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Turn-to-core capacitance was given a bobbin wall thickness with no relative"
            " permittivity: the bobbin layer cannot enter the dielectric stack");
    }
    const double bobbinTerm = bobbinThickness > 0 ? bobbinThickness / bobbinRelativePermittivity : 0.0;
    const double airEquivalentGap = enamelTerm + std::max(0.0, airGapToCore) + coatingTerm + bobbinTerm;
    if (airEquivalentGap <= 0) {
        // Bare copper on a bare conductor: the image solution diverges, and so does the physics
        // — that is a short, which the callers' geometry guards report; never a number here.
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "Turn-to-core capacitance asked for a bare conductor in contact with the core (no wire"
            " coating, no air gap, no core coating): that is a short circuit, not a capacitance");
    }
    return airEquivalentGap;
}

// A rectangular conductor as one turn-to-core face sees it: its conducting half extents along the face and normal to
// it, and its corner radius. The turn's dimensions are its outer section in the window's frame (x, y) or, on a toroid,
// the crossing's (radial, tangential); the wire's own width and height are matched to them, so a turn wound edge-on
// or flat reads the right extent either way. The face's normal is the turn's first dimension on the central column
// and on every toroid surface (bore, outside and the flat faces: the wire bends round the ring's edge about its
// tangential axis, so the extent normal to the ferrite stays the radial one), its second dimension on a yoke.
struct RectangularConductorSection {
    double halfAlong;
    double halfNormal;
    double edgeRadius;
};

static RectangularConductorSection rectangular_conductor_section(const Wire& wire, const Turn& turn, StrayCapacitance::ElectricEnergyElement::Surface surface) {
    using Surface = StrayCapacitance::ElectricEnergyElement::Surface;
    bool normalIsFirstDimension;
    switch (surface) {
        case Surface::BORE:
        case Surface::OUTSIDE:
        case Surface::TOROID_FLAT_FACE:
        case Surface::COLUMN:
            normalIsFirstDimension = true;
            break;
        case Surface::UPPER_YOKE:
        case Surface::LOWER_YOKE:
            normalIsFirstDimension = false;
            break;
        default:
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "Turn '" + turn.get_name() + "' of rectangular wire faces a core surface the coil's bobbin does not place:"
                " which of its sides faces the ferrite is unknown");
    }
    if (!turn.get_dimensions() || turn.get_dimensions()->size() < 2) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Turn '" + turn.get_name() + "' of rectangular wire has no dimensions: which of its sides faces the ferrite is unknown");
    }
    auto dimensions = turn.get_dimensions().value();
    const double outerWidth = wire.get_maximum_outer_width();
    const double outerHeight = wire.get_maximum_outer_height();
    const double conductingWidth = wire.get_maximum_conducting_width();
    const double conductingHeight = wire.get_maximum_conducting_height();
    // The turn's first dimension runs along the wire's width when it is closer to the outer width than to the height.
    const bool firstIsWidth = std::abs(dimensions[0] - outerWidth) <= std::abs(dimensions[0] - outerHeight);
    const double conductingFirst = firstIsWidth ? conductingWidth : conductingHeight;
    const double conductingSecond = firstIsWidth ? conductingHeight : conductingWidth;
    RectangularConductorSection section;
    section.halfNormal = (normalIsFirstDimension ? conductingFirst : conductingSecond) / 2;
    section.halfAlong = (normalIsFirstDimension ? conductingSecond : conductingFirst) / 2;
    // A rectangular wire that states no edge radius is a rectangle with sharp corners, as its record describes it
    // (Alf's choice, 2026-11-26, over throwing: MAS makes edgeRadius optional and custom flat wires omit it).
    section.edgeRadius = wire.get_edge_radius() ? resolve_dimensional_values(wire.get_edge_radius().value()) : 0.0;
    return section;
}

double StrayCapacitance::calculate_turn_to_core_capacitance(double conductingRadius, double turnLength,
                                                            double wireCoatingThickness, double wireCoatingRelativePermittivity,
                                                            double airGapToCore,
                                                            double coreCoatingThickness, double coreCoatingRelativePermittivity,
                                                            double bobbinThickness, double bobbinRelativePermittivity,
                                                            double leftNeighbourPitch, double rightNeighbourPitch) {
    // Capacitance of a turn to the equipotential ferrite core, after Kovacic et al.,
    // "Analytical Wideband Model of a Common-Mode Choke" (IEEE TPEL 2012), eqs (36)-(38).
    // The displacement field leaves the bare conductor surface and reaches the ferrite
    // along field lines that spread with the angle phi; each line crosses, in series, the
    // dielectric stack
    //   wire enamel (t_we / eps_we) | air gap | core coating (t_co / eps_co),
    // where the air-gap length grows with phi as (phi/sin phi)*(w_s + r*(1-cos phi)).
    // Integrating dC = eps0 * dS / sum(x_i/eps_ri), with dS = L*(d_w/2) dphi, over phi in
    // [-pi/2, pi/2] (symmetric, so 0..pi/2 doubled). The ferrite's own permittivity does
    // not enter — it is the electrode. Unlike the old Massarini reuse (bounded by the wire
    // enamel and almost insensitive to the core gap/coating), this is properly sensitive to
    // the wire-to-core air gap and the core coating thickness — the terms that set the real,
    // sub-pF turn-to-core value. The wire enamel is kept in the stack so the element stays
    // finite even at zero air gap and no core coating (close-wound, uncoated).
    //
    // ABT #848 (2026-08-23): the Kovacic construction above — radial field lines leaving the
    // lower half of the conductor, each stretched by phi/sin(phi) — is an engineering
    // approximation, and against the exact solution it is low by 1.3-2x for the geometries the
    // WE chokes actually have (checked on 230 measured parts: 0.5-0.8x). The exact electrostatic
    // solution for a conducting cylinder of radius r whose axis sits a height h above a
    // conducting plane (image method, Smythe §4.13) is
    //     C' = 2 pi eps0 / acosh(h / r)   per unit length,
    // and it counts the whole circumference, not a half. The series dielectric layers between
    // the copper and the ferrite — wire enamel, the wire-to-core air gap and the core coating or
    // case — enter as their air-equivalent thickness t_i / eps_ri (exact in the parallel-plate
    // limit t << r; for a thick case wall the result lies between the all-air and
    // all-dielectric solutions, which is the right order). Same inputs, same bounded behaviour:
    // finite at zero air gap (the enamel keeps h > r), monotone in the gap and the coating.
    if (conductingRadius <= 0 || turnLength <= 0) {
        return 0;
    }
        const double wireRadius = conductingRadius;  // contract: conductingRadius is the radius (Dc = 2*r)
    const double airEquivalentGap = turn_to_core_air_equivalent_gap(wireCoatingThickness, wireCoatingRelativePermittivity, airGapToCore,
                                                                    coreCoatingThickness, coreCoatingRelativePermittivity,
                                                                    bobbinThickness, bobbinRelativePermittivity);
    // Neighbour screening (see the header). The Smythe solution quoted above is the ISOLATED cylinder: it counts
    // the whole circumference, including the field that leaves the flanks of the turn towards
    // the core and, with a neighbour beside it, ends on that neighbour instead. In a network of
    // turn-to-core and turn-to-turn elements the turn-to-core element must be the Maxwell row
    // sum (the turn's charge with all neighbours at its potential); the isolated value
    // double-counts the flank field the turn-to-turn element already carries. On a close-wound
    // toroid bore (pitch = wire OD) under a 0.6 mm case this is a factor ~2 (WE 744822222:
    // 23.6 vs 50.9 pF/m). No neighbour on a side (infinite pitch) is exactly the old element.
    const double axisHeight = wireRadius + airEquivalentGap;
    const double leftPerLength = calculate_conductor_row_over_plane_capacitance_per_length(wireRadius, axisHeight, leftNeighbourPitch);
    const double rightPerLength = calculate_conductor_row_over_plane_capacitance_per_length(wireRadius, axisHeight, rightNeighbourPitch);
    return 0.5 * (leftPerLength + rightPerLength) * turnLength;
}

double StrayCapacitance::calculate_conductor_row_over_plane_capacitance_per_length(double radius, double axisHeight, double pitch) {
    const double vacuumPermittivity = Constants().vacuumPermittivity;
    if (!(radius > 0) || !(axisHeight > radius)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Conductor row over a plane needs a positive radius and an axis height above the radius"
            " (the conductor would touch or cross the plane)");
    }
    if (std::isinf(pitch)) {
        // Isolated cylinder over a plane, exact (Smythe, image method).
        return 2.0 * std::numbers::pi * vacuumPermittivity / std::acosh(axisHeight / radius);
    }
    return solve_conductor_row_over_plane(radius, axisHeight, pitch).capacitancePerLength;
}

const StrayCapacitance::ConductorRowOverPlaneSolution& StrayCapacitance::solve_conductor_row_over_plane(double radius, double axisHeight, double pitch) {
    const double vacuumPermittivity = Constants().vacuumPermittivity;
    if (!(radius > 0) || !(axisHeight > radius)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Conductor row over a plane needs a positive radius and an axis height above the radius"
            " (the conductor would touch or cross the plane)");
    }
    if (std::isinf(pitch)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Conductor row over a plane: an infinite pitch is the isolated conductor, which has a closed form"
            " and no charge-simulation solution");
    }
    if (!(pitch >= 2.0 * radius)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Conductor row over a plane: pitch " + std::to_string(pitch) + " m is below the conductor"
            " diameter " + std::to_string(2.0 * radius) + " m, i.e. neighbouring conductors overlap");
    }
    // Memoised: a winding repeats the same (r, H, p) for most of its turns. std::map nodes are stable, so the
    // returned reference stays valid.
    static thread_local std::map<std::tuple<double, double, double>, ConductorRowOverPlaneSolution> cache;
    auto key = std::make_tuple(radius, axisHeight, pitch);
    if (auto it = cache.find(key); it != cache.end()) {
        return it->second;
    }
    // Charge simulation method, lengths normalised to the radius. Line charges inside the
    // reference conductor: one at the isolated image-solution position (height sqrt(H^2 - r^2)),
    // which carries the near-contact field, and a ring of M at 0.6 r around the axis. Each source
    // stands for the whole periodic row (every conductor carries the same charge by symmetry)
    // plus its image row below the plane, whose potential per unit charge (in units of
    // 1/(2 pi eps0)) is
    //   G = 1/2 ln[(cosh(a(y+ys)) - cos(a(x-xs))) / (cosh(a(y-ys)) - cos(a(x-xs)))],  a = 2 pi / p,
    // exactly zero on the plane y = 0. The charges are fitted in least squares to unit potential
    // at 4(M+1) points on the conductor surface. Converged to < 1e-4 relative for p >= 2r and
    // H >= 1.0001 r at M = 48 (checked against M = 96 and against both closed-form limits).
    const size_t ringCharges = 48;
    const double height = axisHeight / radius;
    const double period = pitch / radius;
    const double a = 2.0 * std::numbers::pi / period;
    std::vector<double> sourceX, sourceY;
    sourceX.push_back(0.0);
    sourceY.push_back(std::sqrt(height * height - 1.0));
    for (size_t k = 0; k < ringCharges; ++k) {
        double angle = 2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(ringCharges);
        sourceX.push_back(0.6 * std::cos(angle));
        sourceY.push_back(height + 0.6 * std::sin(angle));
    }
    const size_t numberSources = sourceX.size();
    const size_t numberPoints = 4 * numberSources;
    Eigen::MatrixXd influence(numberPoints, numberSources);
    for (size_t i = 0; i < numberPoints; ++i) {
        double angle = 2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(numberPoints);
        double x = std::cos(angle);
        double y = height + std::sin(angle);
        for (size_t j = 0; j < numberSources; ++j) {
            double cosine = std::cos(a * (x - sourceX[j]));
            influence(i, j) = 0.5 * std::log((std::cosh(a * (y + sourceY[j])) - cosine) /
                                             (std::cosh(a * (y - sourceY[j])) - cosine));
        }
    }
    Eigen::VectorXd unitPotential = Eigen::VectorXd::Ones(numberPoints);
    Eigen::VectorXd charges = influence.colPivHouseholderQr().solve(unitPotential);
    double residual = (influence * charges - unitPotential).cwiseAbs().maxCoeff();
    if (!(residual < 1e-3)) {
        throw NaNResultException("Conductor row over a plane (r = " + std::to_string(radius) + " m, H = " +
                                 std::to_string(axisHeight) + " m, p = " + std::to_string(pitch) +
                                 " m): the charge simulation does not meet the equipotential condition"
                                 " (max residual " + std::to_string(residual) + ")");
    }
    ConductorRowOverPlaneSolution solution;
    solution.height = height;
    solution.period = period;
    solution.sourceX = sourceX;
    solution.sourceY = sourceY;
    solution.charges.assign(charges.data(), charges.data() + charges.size());
    solution.capacitancePerLength = 2.0 * std::numbers::pi * vacuumPermittivity * charges.sum();
    return cache.emplace(key, std::move(solution)).first->second;
}

std::array<double, 2> StrayCapacitance::conductor_row_over_plane_potential_gradient(const ConductorRowOverPlaneSolution& solution, double x, double y) {
    // d/dx and d/dy of G = 1/2 ln(A/B), A = cosh(a(y+ys)) - cos(a(x-xs)), B = cosh(a(y-ys)) - cos(a(x-xs)):
    //   dG/dx = a/2 sin(a(x-xs)) (1/A - 1/B),  dG/dy = a/2 (sinh(a(y+ys))/A - sinh(a(y-ys))/B).
    // Far from the row (|u| = |a(y +- ys)| large) sinh(u)/(cosh(u) - c) -> sign(u) and 1/(cosh(u) - c) -> 0 to
    // within exp(-|u|); they are evaluated in that form beyond |u| = 40 (relative change below 1e-17), where
    // cosh would otherwise overflow.
    const double a = 2.0 * std::numbers::pi / solution.period;
    auto inverseDenominator = [](double u, double c) {
        return std::abs(u) > 40 ? 0.0 : 1.0 / (std::cosh(u) - c);
    };
    auto sinhOverDenominator = [](double u, double c) {
        return std::abs(u) > 40 ? (u > 0 ? 1.0 : -1.0) : std::sinh(u) / (std::cosh(u) - c);
    };
    double gradientX = 0;
    double gradientY = 0;
    for (size_t k = 0; k < solution.charges.size(); ++k) {
        double angle = a * (x - solution.sourceX[k]);
        double cosine = std::cos(angle);
        double plus = a * (y + solution.sourceY[k]);
        double minus = a * (y - solution.sourceY[k]);
        gradientX += solution.charges[k] * 0.5 * a * std::sin(angle) * (inverseDenominator(plus, cosine) - inverseDenominator(minus, cosine));
        gradientY += solution.charges[k] * 0.5 * a * (sinhOverDenominator(plus, cosine) - sinhOverDenominator(minus, cosine));
    }
    return {gradientX, gradientY};
}

namespace {

// Integral over the straight segment (x0, y0)-(x1, y1) of ln|P - S| ds, exact: in the segment's frame P sits at
// s along it and h off it, and the integral is F(L - s) - F(-s), F(t) = t ln sqrt(t^2 + h^2) - t + h atan(t / h).
double segment_log_integral(double px, double py, double x0, double y0, double x1, double y1) {
    const double length = std::hypot(x1 - x0, y1 - y0);
    const double ux = (x1 - x0) / length;
    const double uy = (y1 - y0) / length;
    const double s = (px - x0) * ux + (py - y0) * uy;
    const double h = std::abs(-(px - x0) * uy + (py - y0) * ux);
    auto primitive = [h](double t) {
        double squared = t * t + h * h;
        double value = (squared > 0 ? 0.5 * t * std::log(squared) : 0.0) - t;
        if (h > 0) {
            value += h * std::atan(t / h);
        }
        return value;
    };
    return primitive(length - s) - primitive(-s);
}

// Its gradient with respect to P, exact: along the segment 1/2 ln((s^2 + h^2) / ((s - L)^2 + h^2)), across it
// atan(s / h) - atan((s - L) / h), h signed. P never lies on the segment (it is a point outside the conductor).
std::array<double, 2> segment_log_integral_gradient(double px, double py, double x0, double y0, double x1, double y1) {
    const double length = std::hypot(x1 - x0, y1 - y0);
    const double ux = (x1 - x0) / length;
    const double uy = (y1 - y0) / length;
    const double s = (px - x0) * ux + (py - y0) * uy;
    const double h = -(px - x0) * uy + (py - y0) * ux;
    double along = 0.5 * std::log((s * s + h * h) / ((s - length) * (s - length) + h * h));
    double across = h != 0 ? std::atan(s / h) - std::atan((s - length) / h) : 0.0;
    return {along * ux - across * uy, along * uy + across * ux};
}

// The remainder holds only the row's columns two or more pitches away, smooth over a panel (a panel is a small part
// of the pitch): two Gauss-Legendre points integrate it to the panel's (length / distance)^4.
constexpr std::array<double, 2> kGaussNodes = {-0.5773502691896258, 0.5773502691896258};
constexpr std::array<double, 2> kGaussWeights = {1.0, 1.0};

// The row's periodic Green's function minus its three nearest columns (the conductor, its neighbours on either
// side, and their images), which segment_log_integral carries exactly: what is left is smooth over the cell.
//   G = 1/2 ln[(cosh(k(y+ys)) - cos(k dx)) / (cosh(k(y-ys)) - cos(k dx))] = sum_m 1/2 ln(r_image,m^2 / r_m^2).
double periodic_green_remainder(double x, double y, double xs, double ys, double period) {
    const double k = 2.0 * std::numbers::pi / period;
    const double cosine = std::cos(k * (x - xs));
    auto logDenominator = [&](double u) {
        // ln(cosh(u) - c), overflow-free beyond |u| = 40
        return std::abs(u) > 40 ? std::abs(u) - std::numbers::ln2 : std::log(std::cosh(u) - cosine);
    };
    double full = 0.5 * (logDenominator(k * (y + ys)) - logDenominator(k * (y - ys)));
    double near = 0;
    for (double shift : {-period, 0.0, period}) {
        double dx = x - xs - shift;
        near += 0.5 * std::log((dx * dx + (y + ys) * (y + ys)) / (dx * dx + (y - ys) * (y - ys)));
    }
    return full - near;
}

std::array<double, 2> periodic_green_remainder_gradient(double x, double y, double xs, double ys, double period) {
    const double k = 2.0 * std::numbers::pi / period;
    const double angle = k * (x - xs);
    const double cosine = std::cos(angle);
    auto inverseDenominator = [&](double u) {
        return std::abs(u) > 40 ? 0.0 : 1.0 / (std::cosh(u) - cosine);
    };
    auto sinhOverDenominator = [&](double u) {
        return std::abs(u) > 40 ? (u > 0 ? 1.0 : -1.0) : std::sinh(u) / (std::cosh(u) - cosine);
    };
    double plus = k * (y + ys);
    double minus = k * (y - ys);
    double gradientX = 0.5 * k * std::sin(angle) * (inverseDenominator(plus) - inverseDenominator(minus));
    double gradientY = 0.5 * k * (sinhOverDenominator(plus) - sinhOverDenominator(minus));
    for (double shift : {-period, 0.0, period}) {
        double dx = x - xs - shift;
        double imageSquared = dx * dx + (y + ys) * (y + ys);
        double sourceSquared = dx * dx + (y - ys) * (y - ys);
        gradientX -= dx / imageSquared - dx / sourceSquared;
        gradientY -= (y + ys) / imageSquared - (y - ys) / sourceSquared;
    }
    return {gradientX, gradientY};
}

// The potential at P of a unit charge density on panel (x0, y0)-(x1, y1), with the row and the image, in units
// of 1 / (2 pi eps0): the three nearest columns exactly, the rest by Gauss-Legendre over the panel.
double rectangle_panel_potential(double px, double py, const std::array<double, 4>& panel, double period) {
    const auto [x0, y0, x1, y1] = panel;
    const bool isolated = std::isinf(period);
    double potential = 0;
    for (double shift : isolated ? std::vector<double>{0.0} : std::vector<double>{-period, 0.0, period}) {
        potential += segment_log_integral(px, py, x0 + shift, -y0, x1 + shift, -y1) - segment_log_integral(px, py, x0 + shift, y0, x1 + shift, y1);
    }
    if (!isolated) {
        const double halfLength = std::hypot(x1 - x0, y1 - y0) / 2;
        for (size_t point = 0; point < kGaussNodes.size(); ++point) {
            double t = (kGaussNodes[point] + 1) / 2;
            potential += kGaussWeights[point] * halfLength * periodic_green_remainder(px, py, x0 + (x1 - x0) * t, y0 + (y1 - y0) * t, period);
        }
    }
    return potential;
}

std::array<double, 2> rectangle_panel_potential_gradient(double px, double py, const std::array<double, 4>& panel, double period) {
    const auto [x0, y0, x1, y1] = panel;
    const bool isolated = std::isinf(period);
    double gradientX = 0, gradientY = 0;
    for (double shift : isolated ? std::vector<double>{0.0} : std::vector<double>{-period, 0.0, period}) {
        auto image = segment_log_integral_gradient(px, py, x0 + shift, -y0, x1 + shift, -y1);
        auto source = segment_log_integral_gradient(px, py, x0 + shift, y0, x1 + shift, y1);
        gradientX += image[0] - source[0];
        gradientY += image[1] - source[1];
    }
    if (!isolated) {
        const double halfLength = std::hypot(x1 - x0, y1 - y0) / 2;
        for (size_t point = 0; point < kGaussNodes.size(); ++point) {
            double t = (kGaussNodes[point] + 1) / 2;
            auto remainder = periodic_green_remainder_gradient(px, py, x0 + (x1 - x0) * t, y0 + (y1 - y0) * t, period);
            gradientX += kGaussWeights[point] * halfLength * remainder[0];
            gradientY += kGaussWeights[point] * halfLength * remainder[1];
        }
    }
    return {gradientX, gradientY};
}

}  // namespace

const StrayCapacitance::RectangleRowOverPlaneSolution& StrayCapacitance::solve_rectangle_row_over_plane(double halfAlong, double halfNormal, double edgeRadius,
                                                                                                         double bottomHeight, double pitch) {
    const double vacuumPermittivity = Constants().vacuumPermittivity;
    if (!(halfAlong > 0) || !(halfNormal > 0) || !(bottomHeight > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Rectangular conductor row over a plane needs positive half extents and its lower face above the plane"
            " (the conductor would touch or cross the plane)");
    }
    if (!(edgeRadius >= 0) || edgeRadius > std::min(halfAlong, halfNormal)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Rectangular conductor row over a plane: the corner radius " + std::to_string(edgeRadius) +
            " m does not fit the conductor's half extents " + std::to_string(halfAlong) + " m and " + std::to_string(halfNormal) + " m");
    }
    if (!(pitch >= 2.0 * halfAlong)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Rectangular conductor row over a plane: pitch " + std::to_string(pitch) + " m is below the conductor width " +
            std::to_string(2.0 * halfAlong) + " m along the row, i.e. neighbouring conductors overlap");
    }
    // Normalised to halfNormal: the solution depends only on the shape's ratios.
    const double a = halfAlong / halfNormal;
    const double r = edgeRadius / halfNormal;
    const double g = bottomHeight / halfNormal;
    const double p = std::isinf(pitch) ? pitch : pitch / halfNormal;
    static thread_local std::map<std::tuple<double, double, double, double>, RectangleRowOverPlaneSolution> cache;
    auto key = std::make_tuple(a, r, g, p);
    if (auto it = cache.find(key); it != cache.end()) {
        return it->second;
    }

    // The contour, counter-clockwise from the lower face: four straight sides, graded towards their ends (cosine
    // spacing: the charge density is singular at a sharp corner and steep near a rounded one), and four quarter
    // arcs of radius r in chords. Fixed counts, whatever the aspect ratio (the graded ends carry the crowding, and a
    // count that followed the length would explode for a thin strip): 48 panels on the lower face, which carries most
    // of the charge when the gap is small, 24 on each other side. The two lower arcs, 32 panels each, are graded
    // quadratically towards their point nearest the plane: a rounded edge next to the plane carries the
    // near-contact crowding over an angle of order sqrt(2 gap / r) (a circle 0.003 r above the plane is then within
    // 0.7 % of its closed form); the upper arcs, 16 each, cosine-graded.
    const size_t panelsOnLowerFace = 48;
    const size_t panelsPerSide = 24;
    const size_t panelsPerLowerArc = 32;
    const size_t panelsPerUpperArc = 16;
    const double centreY = g + 1.0;
    std::vector<std::array<double, 4>> panels;
    auto addSide = [&](double x0, double y0, double x1, double y1, size_t count) {
        // A side the corner radius uses up entirely (a stadium, a circle) comes out a rounding error long, not zero:
        // anything below 1e-12 of the half thickness is no side.
        double length = std::hypot(x1 - x0, y1 - y0);
        if (length <= 1e-12) {
            return;
        }
        for (size_t i = 0; i < count; ++i) {
            double t0 = 0.5 * (1 - std::cos(std::numbers::pi * static_cast<double>(i) / static_cast<double>(count)));
            double t1 = 0.5 * (1 - std::cos(std::numbers::pi * static_cast<double>(i + 1) / static_cast<double>(count)));
            panels.push_back({x0 + (x1 - x0) * t0, y0 + (y1 - y0) * t0, x0 + (x1 - x0) * t1, y0 + (y1 - y0) * t1});
        }
    };
    // clusterAt: +1 grades towards the arc's start, -1 towards its end (the lowest point), 0 cosine towards both.
    auto addArc = [&](double cx, double cy, double startAngle, int clusterAt) {
        if (!(r > 0)) {
            return;
        }
        const size_t count = clusterAt == 0 ? panelsPerUpperArc : panelsPerLowerArc;
        auto grade = [&](size_t i) {
            double u = static_cast<double>(i) / static_cast<double>(count);
            if (clusterAt > 0) {
                return u * u;
            }
            if (clusterAt < 0) {
                return 1 - (1 - u) * (1 - u);
            }
            return 0.5 * (1 - std::cos(std::numbers::pi * u));
        };
        for (size_t i = 0; i < count; ++i) {
            double angle0 = startAngle + std::numbers::pi / 2 * grade(i);
            double angle1 = startAngle + std::numbers::pi / 2 * grade(i + 1);
            panels.push_back({cx + r * std::cos(angle0), cy + r * std::sin(angle0), cx + r * std::cos(angle1), cy + r * std::sin(angle1)});
        }
    };
    addSide(-a + r, g, a - r, g, panelsOnLowerFace);
    addArc(a - r, g + r, -std::numbers::pi / 2, 1);
    addSide(a, g + r, a, centreY + 1.0 - r, panelsPerSide);
    addArc(a - r, centreY + 1.0 - r, 0, 0);
    addSide(a - r, centreY + 1.0, -a + r, centreY + 1.0, panelsPerSide);
    addArc(-a + r, centreY + 1.0 - r, std::numbers::pi / 2, 0);
    addSide(-a, centreY + 1.0 - r, -a, g + r, panelsPerSide);
    addArc(-a + r, g + r, std::numbers::pi, -1);

    const size_t numberPanels = panels.size();
    Eigen::MatrixXd influence(numberPanels, numberPanels);
    for (size_t i = 0; i < numberPanels; ++i) {
        double mx = (panels[i][0] + panels[i][2]) / 2;
        double my = (panels[i][1] + panels[i][3]) / 2;
        for (size_t j = 0; j < numberPanels; ++j) {
            influence(i, j) = rectangle_panel_potential(mx, my, panels[j], p);
        }
    }
    Eigen::VectorXd charges = influence.partialPivLu().solve(Eigen::VectorXd::Ones(static_cast<Eigen::Index>(numberPanels)));
    double totalCharge = 0;
    for (size_t j = 0; j < numberPanels; ++j) {
        totalCharge += charges[static_cast<Eigen::Index>(j)] * std::hypot(panels[j][2] - panels[j][0], panels[j][3] - panels[j][1]);
    }
    if (!std::isfinite(totalCharge) || !(totalCharge > 0)) {
        throw NaNResultException("Rectangular conductor row over a plane (half extents " + std::to_string(halfAlong) + " m and " +
                                 std::to_string(halfNormal) + " m, lower face " + std::to_string(bottomHeight) + " m above the plane, pitch " +
                                 std::to_string(pitch) + " m): the boundary-element solution has no positive charge");
    }
    RectangleRowOverPlaneSolution solution;
    solution.halfAlong = a;
    solution.edgeRadius = r;
    solution.bottomHeight = g;
    solution.period = p;
    solution.panels = std::move(panels);
    solution.charges.assign(charges.data(), charges.data() + charges.size());
    solution.capacitancePerLength = 2.0 * std::numbers::pi * vacuumPermittivity * totalCharge;
    const size_t numberClusters = 16;
    for (size_t c = 0; c < numberClusters; ++c) {
        RectangleRowOverPlaneSolution::Cluster cluster;
        cluster.first = numberPanels * c / numberClusters;
        cluster.end = numberPanels * (c + 1) / numberClusters;
        // The centre is the charge-weighted midpoint, so the stretch's dipole moment about it vanishes and the line
        // charge is right to (radius / distance)^2. A stretch with a panel of no positive charge (a screened flank of a
        // tight row can carry all but none) has no such centre: it is never lumped (radius infinite).
        bool allPositive = true;
        for (size_t j = cluster.first; j < cluster.end; ++j) {
            const auto& panel = solution.panels[j];
            double charge = solution.charges[j] * std::hypot(panel[2] - panel[0], panel[3] - panel[1]);
            allPositive = allPositive && charge > 0;
            cluster.charge += charge;
            cluster.x += charge * (panel[0] + panel[2]) / 2;
            cluster.y += charge * (panel[1] + panel[3]) / 2;
        }
        if (!allPositive) {
            cluster.radius = std::numeric_limits<double>::infinity();
            solution.clusters.push_back(cluster);
            continue;
        }
        cluster.x /= cluster.charge;
        cluster.y /= cluster.charge;
        for (size_t j = cluster.first; j < cluster.end; ++j) {
            const auto& panel = solution.panels[j];
            cluster.radius = std::max({cluster.radius, std::hypot(panel[0] - cluster.x, panel[1] - cluster.y), std::hypot(panel[2] - cluster.x, panel[3] - cluster.y)});
        }
        solution.clusters.push_back(cluster);
    }
    return cache.emplace(key, std::move(solution)).first->second;
}

double StrayCapacitance::calculate_rectangle_row_over_plane_capacitance_per_length(double halfAlong, double halfNormal, double edgeRadius,
                                                                                   double bottomHeight, double pitch) {
    return solve_rectangle_row_over_plane(halfAlong, halfNormal, edgeRadius, bottomHeight, pitch).capacitancePerLength;
}

double StrayCapacitance::calculate_rectangular_turn_to_core_capacitance(double conductingHalfAlong, double conductingHalfNormal, double edgeRadius,
                                                                        double turnLength,
                                                                        double wireCoatingThickness, double wireCoatingRelativePermittivity,
                                                                        double airGapToCore,
                                                                        double coreCoatingThickness, double coreCoatingRelativePermittivity,
                                                                        double bobbinThickness, double bobbinRelativePermittivity,
                                                                        double leftNeighbourPitch, double rightNeighbourPitch) {
    // The round element's construction (calculate_turn_to_core_capacitance) with the conductor's own section: the
    // copper's lower face sits the stack's air-equivalent thickness above the ferrite, and the element is the
    // Maxwell row sum of identical rectangles at the row's pitch on either side. A flat conductor is not its
    // area-equivalent circle: lying flat on the core its whole face is a near parallel plate, edge-on only its
    // edge faces it, and the circle, wider than the edge-on pitch, overlaps its neighbours.
    if (!(conductingHalfAlong > 0) || !(conductingHalfNormal > 0) || !(turnLength > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Turn-to-core capacitance of a rectangular conductor with no positive section or length");
    }
    const double airEquivalentGap = turn_to_core_air_equivalent_gap(wireCoatingThickness, wireCoatingRelativePermittivity, airGapToCore,
                                                                    coreCoatingThickness, coreCoatingRelativePermittivity,
                                                                    bobbinThickness, bobbinRelativePermittivity);
    const double leftPerLength = calculate_rectangle_row_over_plane_capacitance_per_length(conductingHalfAlong, conductingHalfNormal, edgeRadius,
                                                                                           airEquivalentGap, leftNeighbourPitch);
    const double rightPerLength = calculate_rectangle_row_over_plane_capacitance_per_length(conductingHalfAlong, conductingHalfNormal, edgeRadius,
                                                                                            airEquivalentGap, rightNeighbourPitch);
    return 0.5 * (leftPerLength + rightPerLength) * turnLength;
}

std::array<double, 2> StrayCapacitance::rectangle_row_over_plane_potential_gradient(const RectangleRowOverPlaneSolution& solution, double x, double y) {
    // Far charge as line charges: a cluster of panels beyond four of its radii, else each of its panels beyond four of
    // its lengths, acts at its charge-weighted centre, to (size / distance)^2 / 12 of its own field (under 0.6 %): for
    // the row through the closed-form periodic Green's function, which carries every column and image at once;
    // isolated, the charge and its image. Nearer panels are integrated exactly.
    double gradientX = 0, gradientY = 0;
    const bool isolated = std::isinf(solution.period);
    const double k = isolated ? 0.0 : 2.0 * std::numbers::pi / solution.period;
    auto distance = [&](double sx, double sy) {
        return isolated ? std::hypot(x - sx, y - sy) : std::hypot(std::remainder(x - sx, solution.period), y - sy);
    };
    auto addLineCharge = [&](double charge, double sx, double sy) {
        double dx = x - sx;
        if (isolated) {
            double sourceSquared = dx * dx + (y - sy) * (y - sy);
            double imageSquared = dx * dx + (y + sy) * (y + sy);
            gradientX += charge * (dx / imageSquared - dx / sourceSquared);
            gradientY += charge * ((y + sy) / imageSquared - (y - sy) / sourceSquared);
            return;
        }
        double angle = k * dx;
        double cosine = std::cos(angle);
        double plus = k * (y + sy);
        double minus = k * (y - sy);
        auto inverseDenominator = [&](double u) { return std::abs(u) > 40 ? 0.0 : 1.0 / (std::cosh(u) - cosine); };
        auto sinhOverDenominator = [&](double u) { return std::abs(u) > 40 ? (u > 0 ? 1.0 : -1.0) : std::sinh(u) / (std::cosh(u) - cosine); };
        gradientX += charge * 0.5 * k * std::sin(angle) * (inverseDenominator(plus) - inverseDenominator(minus));
        gradientY += charge * 0.5 * k * (sinhOverDenominator(plus) - sinhOverDenominator(minus));
    };
    for (const auto& cluster : solution.clusters) {
        if (distance(cluster.x, cluster.y) > 4 * cluster.radius) {
            addLineCharge(cluster.charge, cluster.x, cluster.y);
            continue;
        }
        for (size_t j = cluster.first; j < cluster.end; ++j) {
            const auto& panel = solution.panels[j];
            double length = std::hypot(panel[2] - panel[0], panel[3] - panel[1]);
            double mx = (panel[0] + panel[2]) / 2;
            double my = (panel[1] + panel[3]) / 2;
            if (distance(mx, my) > 4 * length) {
                addLineCharge(solution.charges[j] * length, mx, my);
                continue;
            }
            auto gradient = rectangle_panel_potential_gradient(x, y, panel, solution.period);
            gradientX += solution.charges[j] * gradient[0];
            gradientY += solution.charges[j] * gradient[1];
        }
    }
    return {gradientX, gradientY};
}

bool StrayCapacitance::rectangle_row_over_plane_inside(const RectangleRowOverPlaneSolution& solution, double x, double y) {
    // The rounded rectangle centred at (0, bottomHeight + 1), half extents (halfAlong, 1), corner radius edgeRadius.
    double dx = std::abs(x) - (solution.halfAlong - solution.edgeRadius);
    double dy = std::abs(y - solution.bottomHeight - 1.0) - (1.0 - solution.edgeRadius);
    if (dx > solution.edgeRadius || dy > solution.edgeRadius) {
        return false;
    }
    if (dx > 0 && dy > 0) {
        return dx * dx + dy * dy < solution.edgeRadius * solution.edgeRadius;
    }
    return true;
}

double StrayCapacitance::core_image_factor(const Core& core, double frequency) {
    // ABT #848: the floating-core network (turn -> core -> turn) treats the core as an
    // EQUIPOTENTIAL ELECTRODE — a perfect image plane for every turn. That is exact for a
    // conductor and, for AC fields, holds for any body whose complex permittivity dwarfs the
    // dielectric between it and the turns: the field cannot penetrate it, and its surface
    // polarisation charge follows the field like free charge would. A body whose permittivity
    // is only a few times the surroundings images a line charge with the dielectric half-space
    // fraction
    //     beta = (|eps2| - eps1) / (|eps2| + eps1),
    // with eps2 the core's COMPLEX relative permittivity at the frequency of interest,
    //     eps2 = eps' - j eps'',   eps'' = eps''_dielectric + 1 / (omega eps0 rho),
    // and eps1 the dielectric on the core surface (jacket, else air). MnZn at 1-100 MHz:
    // |eps2| ~ 1e4-1e5 -> beta = 1.000; nanocrystalline ribbon (rho ~ 1e-6 Ohm.m): |eps2| ~ 1e10
    // -> beta = 1; NiZn K07 at 10 MHz: eps' 15, conduction negligible -> beta ~ 0.9 bare,
    // ~0.6 under an epoxy jacket. Every quantity is a MAS material property; nothing chosen.
    //
    // Measured (WE NiZn chokes, geometry right): the four K07 parts resonate at x1.20 of
    // RedExpert with beta = 1, x1.08 with this fraction, and x3.3 with the network switched
    // OFF — so a dielectric core IS an image plane to its turns (the displacement-based
    // picture above), and gating the network on conduction alone, which had seemed the safer
    // physics, is contradicted by the data. The fraction is what the measurements support.
    //
    // The external medium eps1 is the dielectric the core surface touches: its jacket when it
    // has one (parylene/epoxy/nylon case), else air.
    auto material = core.resolve_material();
    double epsExternal = 1.0;
    {
        auto coating = core.get_functional_description().get_coating();
        bool magneticShield = coating && std::holds_alternative<CoreCoating>(coating.value()) &&
                              std::get<CoreCoating>(coating.value()).get_type() &&
                              std::get<CoreCoating>(coating.value()).get_type().value() == CoatingType::MAGNETIC_EPOXY;
        if (!magneticShield && core.get_coating_thickness() > 0) {
            epsExternal = core.get_coating_relative_permittivity();
        }
    }
    double omega = 2.0 * std::numbers::pi * frequency;
    const double vacuumPermittivity = Constants().vacuumPermittivity;
    double epsReal = 0.0, epsImag = 0.0;
    bool haveData = false;
    if (material.get_permittivity() && material.get_permittivity()->get_complex()) {
        auto complexPermittivity = material.get_permittivity()->get_complex().value();
        epsReal = interpolate_permittivity_points(complexPermittivity.get_real(), frequency);
        epsImag = interpolate_permittivity_points(complexPermittivity.get_imaginary(), frequency);
        haveData = epsReal > 0;
    }
    // Resistivity is optional on a core material since MAS b56fd13. A grade whose maker does
    // not publish it simply falls through to the NO-DATA case documented below, which is the
    // correct outcome here: this branch needs a resistivity to say anything at all.
    else if (material.get_resistivity() && !material.get_resistivity()->empty() && frequency > 0) {
        // Conduction only (metallic ribbon cores, or a ferrite whose permittivity the database
        // does not carry but whose resistivity it does): eps'' = 1 / (omega eps0 rho).
        //
        // ABT #948: this branch knows eps'' and NOT eps', so it bounds |eps_core| FROM BELOW —
        // |eps_core| = hypot(eps', eps'') >= eps''. Treating the unknown eps' as ZERO is not a
        // neutral choice: it asserts the core is less polarisable than vacuum, which no material
        // is (NiZn ferrites sit at eps' ~ 15-100, MnZn at 1e4-1e5). For a CONDUCTOR the lower
        // bound is decisive — a nanocrystalline ribbon at rho ~ 1e-6 Ohm.m gives eps'' ~ 1e10, so
        // beta = 1 whatever eps' is — which is the case this branch was written for. For an
        // INSULATING grade it is not: rho = 1e6 Ohm.m gives eps'' ~ 2e-4 at 10 MHz, and the
        // formula then returned beta = 0, silently deleting the entire floating-core term. That
        // is what it did to the shipped Wurth catalogue: N5D/F5H/F6D/F4D/FB301 all carry
        // resistivity >= 1e6 Ohm.m and no permittivity record, and the exported self-capacitance
        // of IndPD/IndTPC/IndTI/IndLQS/IndLQFS did not move at all when the core term was wired
        // in, while the low-resistivity grades (N2J 6.5, M6D 1e3) moved by 5-10x.
        //
        // So the branch is used only where it decides the question: when the conduction term
        // alone already exceeds the external dielectric. Below that it establishes nothing about
        // eps' and the state is the documented NO-DATA case handled below (the core is the
        // electrode), not a measurement of "does not image". A grade whose real eps' matters is
        // a grade whose permittivity belongs in MAS — that remains the proper fix, and the
        // permittivity branch above uses it the moment it is there.
        auto resistivity = material.get_resistivity().value()[0];
        double rho = resistivity.get_value();
        if (rho > 0) {
            double conductionPermittivity = 1.0 / (omega * vacuumPermittivity * rho);
            if (conductionPermittivity > epsExternal) {
                epsImag = conductionPermittivity;
                haveData = true;
            }
        }
    }
    if (!haveData) {
        // No permittivity and no resistivity in the database: the model keeps its pre-#848
        // meaning — the core is the electrode. (A ferrite with no data is not a reason to
        // invent a permittivity; it is a reason to add it to MAS.)
        return 1.0;
    }
    double epsCoreMagnitude = std::hypot(epsReal, epsImag);
    double beta = (epsCoreMagnitude - epsExternal) / (epsCoreMagnitude + epsExternal);
    return std::clamp(beta, 0.0, 1.0);
}

// One bounding core face as seen by one turn: how much AIR and how much BOBBIN PLASTIC lie
// between the turn's insulation surface and the ferrite. They are separate members because they
// are separate layers of the series dielectric stack — air enters at its own thickness, plastic
// at t/eps_r (ABT #1164).
struct TurnToCoreFace {
    double airGap;
    double bobbinThickness;
    // The share of the turn's length that faces this surface. 1 for a bobbin-wound turn, whose
    // whole length faces each flange and the column (a drum turn is a circle at fixed height).
    // A toroid turn ENCIRCLES the ring cross-section, so its length is split between the bore,
    // the outer surface and the two flat faces (ABT #1163, ring-turn segments).
    double lengthFraction;
    // Centre-to-centre distance, along this face, to the nearest conductor on each side that
    // faces the same surface (neighbour screening, see calculate_turn_to_core_capacitance).
    // Infinity = no neighbour on that side = the isolated element.
    double leftNeighbourPitch = std::numeric_limits<double>::infinity();
    double rightNeighbourPitch = std::numeric_limits<double>::infinity();
    // Where the face is, for the energy picture only (calculate_electric_energy_elements); the capacitance does
    // not read these. surface: which core surface; crossing: the turn centre (toroid: the crossing) facing it;
    // halfExtentTowardsSurface: the turn's outer half extent along the face normal; inPlane: false for the
    // toroid's top and bottom runs, which are not in the ring plane.
    StrayCapacitance::ElectricEnergyElement::Surface surface = StrayCapacitance::ElectricEnergyElement::Surface::NONE;
    std::array<double, 2> crossing = {0, 0};
    double halfExtentTowardsSurface = 0;
    bool inPlane = true;
};

// ABT #1164: the bobbin plastic between the winding and the ferrite is a DIELECTRIC, not air.
// turn_to_core_air_gaps used to hand its thickness back inside the air gap ("counted as air ...
// the conservative side"), which is not conservative but wrong by a factor: the series stack
// wants t/eps_r, and catalogue bobbins run eps_r 3.6-5.0, so every bobbin-wound winding-to-core
// term came out several times too LOW.
//
// Mirrors resolve_core_jacket above: resolve the permittivity from the record, never invent one.
// The material is only ever asked for when there IS plastic in the path (column/wall thickness
// > 0), so a toroid's virtual bobbin (both thicknesses 0) never reaches here. A declared material
// that the insulation database does not know is MISSING_DATA naming it — never silently air.
// MKF resolves insulation materials by exact name only.
//
// A bobbin with real wall thickness but NO declared material resolves to
// Defaults().defaultBobbinMaterial ("PET", src/Defaults.h:70) - the single project-wide answer
// for an undeclared bobbin plastic, already used by Temperature.cpp:253 for the same question.
// Counting that plastic as air instead is the very error ABT #1164 fixes, and the plastic is
// certainly there, so a default is better than air. Two caveats a reader must have (Alf's
// ruling, 2026-09-12, which chose this over throwing):
//
//   * PET is recorded at eps_r 3.0, the LOWEST of the eight bobbin plastics in the database -
//     the others run 3.6 to 5.0 (PBT 3.6, PA66 4.0, Zen.6130L 4.0, PPS 4.2, SKYT.5220FR 4.7,
//     A3X2G10 5.0, x2g5 5.0). So this default systematically UNDER-states the very term this
//     ticket exists to raise. That is the conservative direction for the fix but the WRONG
//     direction for design safety: a real PA66 bobbin's winding-to-core capacitance is reported
//     low here, and its self-resonance correspondingly high.
//   * It applies to 116 of the 504 catalogue bobbins (23%) - those whose record declares no
//     material at all - plus every bobbin MKF synthesises itself (Bobbin::create_quick_bobbin
//     sets 1 mm walls and no functional description). The declared ones are PA66 176,
//     SKYT.5220FR 131, PET 42, PPS 14, A3X2G10 13, PBT 8, Zen.6130L 2, x2g5 2.
//
// The fix for both is DATA, not code: declare the material on those 116 bobbin records.
static double resolve_bobbin_wall_relative_permittivity(Bobbin& bobbin) {
    std::string materialName = Defaults().defaultBobbinMaterial;
    auto functionalDescription = bobbin.get_functional_description();
    if (functionalDescription) {
        auto material = functionalDescription->get_material();
        if (material) {
            if (std::holds_alternative<MAS::InsulationMaterial>(material.value())) {
                OpenMagnetics::InsulationMaterial resolved(std::get<MAS::InsulationMaterial>(material.value()));
                if (!resolved.get_relative_permittivity()) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA,
                        "Bobbin material '" + resolved.get_name() + "' carries no relative permittivity:"
                        " the bobbin wall cannot enter the turn-to-core dielectric stack");
                }
                return resolved.get_relative_permittivity().value();
            }
            materialName = std::get<std::string>(material.value());
        }
    }
    auto insulationMaterial = find_insulation_material_by_name(materialName);
    if (!insulationMaterial.get_relative_permittivity()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Bobbin material '" + materialName + "' carries no relative permittivity in the database:"
            " the bobbin wall cannot enter the turn-to-core dielectric stack");
    }
    return insulationMaterial.get_relative_permittivity().value();
}

// The turn's OUTER (insulation) half-extents, from the wound geometry. Every turn the winder
// produces carries them; a turn without them cannot be placed against a core face at all, and
// per the no-fallbacks rule that is an error rather than an assumed size.
static std::pair<double, double> turn_outer_half_extents(const Turn& turn) {
    if (!turn.get_dimensions()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Turn '" + turn.get_name() + "' has no dimensions: its line of sight to the core"
            " faces cannot be established");
    }
    auto dimensions = turn.get_dimensions().value();
    if (dimensions.size() < 2) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Turn '" + turn.get_name() + "' has fewer than two dimensions: its line of sight to"
            " the core faces cannot be established");
    }
    return {dimensions[0] / 2, dimensions[1] / 2};
}

// ABT #848: the air gap between a turn's conductor surface and the core surface it faces, from
// the coil's real geometry instead of "close-wound, 0". Toroid (round window): the first layer
// sits on the (jacketed) core, a deeper layer sits on the layer below it, so the gap is how far
// the turn's radial position lies inside the bore surface. Bobbin-wound (rectangular window):
// the turn is separated from the central ferrite column by the bobbin wall and any inner
// layers, i.e. by its distance from the ferrite column surface.
//
// ABT #1164: the bobbin plastic in that path (column_thickness radially, wall_thickness axially)
// is returned SEPARATELY from the air, so the caller can put it in the stack as t/eps_r. It used
// to be handed back as air, which under-stated every bobbin-wound term by the acosh ratio of the
// two stacks (about 1.7-2x for a 1 mm wall at eps_r 4 under a 0.5 mm wire).
//
// ABT #1163: only the turn immediately adjacent to a given core face contributes against it.
// Outer layers are electrostatically SCREENED by the inner one (Biela/Kolar review; Massarini):
// their field toward the core terminates on the inner-layer turns, which the model already
// counts as turn-to-turn energy, so charging them against the core as well is a double count.
// It is not a small one — 2*pi*eps0/acosh(h/r) decays only logarithmically, so a layer-2 turn
// still carried ~14% of a layer-1 turn and a layer-3 turn ~11%, and the error grew with layer
// count and with turns per layer (every turn of a stack was charged against the top flange, not
// just the topmost). The test below is exactly that statement geometrically: a face is returned
// only when no other turn lies between this turn and it, per face, so a turn can be screened
// radially and still face a flange.
//
// A bare conductor at zero gap is then only ever asked for when it really is in contact, and
// calculate_turn_to_core_capacitance refuses it as the short it is.
// The share of a bobbin-wound turn's length that lies under the yoke (or plate) bounding its
// rectangular winding window. The yoke is ferrite only across the core's depth, |z| <= D/2, while
// the turn is a racetrack around the column that, on an E/EI/EFD/ETD/EQ core, runs OUTSIDE the
// core for the part of its length that wraps the column's front and back faces. That part sees no
// yoke above it: charging the turn's whole length against the yoke (as the axial faces did) counts
// a ferrite surface that is not there. A pot, RM, PQ or drum core whose depth covers the whole
// turn keeps a share of 1.
//
// The turn, in the column frame (columnWidth/columnDepth are half dimensions to the winding
// surface, standoff s = radius - columnWidth, corner bend radius b), is four straights and four
// quarter arcs:
//     L_z = columnDepth + s - b   half-length of each straight along the depth (z)
//     x_h = columnWidth + s - b   half-length of each straight across the window (x)
//     l   = 4 L_z + 4 x_h + 2 pi b
// (b = s for the classic sharp-cornered model, which gives get_turn_length_in_frame's
// 4 columnDepth + 4 columnWidth + 2 pi s; b = the charged bend radius under real winding; b = the
// turn radius for a round or oblong column, whose L_z and x_h then collapse to the oblong's
// straight and 0). With h = D/2, the length inside |z| <= h is
//     4 min(h, L_z)                                    the depth straights
//   + 4 b asin(min(1, (h - L_z) / b))   if h > L_z     the arcs up to |z| = h
//   + 4 x_h                             if L_z + b <= h  the cross straights
// An E core with no bobbin wall (columnDepth = h, b = s) gives 2 D / l.
static double rectangular_turn_share_under_yoke(Coil& coil, const Core& core, const Turn& turn) {
    if (!turn.get_section()) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "Turn " + turn.get_name() + " has no section: its column frame, and so its share under the yoke, is unknown");
    }
    auto frame = coil.get_wound_column_frame_for_section(turn.get_section().value());
    const double turnX = turn.get_coordinates()[0];
    const double radius = frame.axisX == 0 ? std::abs(turnX) : std::abs(turnX - frame.axisX);
    const double standoff = radius - frame.columnWidth;
    double bendRadius;
    if (frame.shape == ColumnShape::ROUND || frame.shape == ColumnShape::OBLONG) {
        bendRadius = radius;
    }
    else if (frame.shape == ColumnShape::RECTANGULAR || frame.shape == ColumnShape::IRREGULAR) {
        bendRadius = Settings::GetInstance().get_coil_use_real_winding_geometry()
                         ? coil.get_turn_bend_radius_in_frame(frame, turnX, coil.get_turn_bend_radius(turn.get_name()))
                         : standoff;
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA, "Turn-to-yoke share: unsupported column shape");
    }
    double depthStraight;
    double crossStraight;
    if (frame.shape == ColumnShape::ROUND || frame.shape == ColumnShape::OBLONG) {
        // b = radius, so columnWidth + s - b is columnWidth - columnWidth: exactly 0, and the depth straight is the
        // column's own oblong straight, columnDepth - columnWidth (0 on a round column). Written out rather than
        // evaluated as columnWidth + (radius - columnWidth) - radius, which rounds to a few 1e-19 m below zero and
        // made a turn on an oblong column look like it does not wrap its frame.
        depthStraight = frame.columnDepth - frame.columnWidth;
        crossStraight = 0;
    }
    else {
        depthStraight = frame.columnDepth + standoff - bendRadius;
        crossStraight = frame.columnWidth + standoff - bendRadius;
    }
    if (!(bendRadius > 0) || depthStraight < 0 || crossStraight < 0) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "Turn " + turn.get_name() + " does not wrap its column frame (bend radius " + std::to_string(bendRadius) +
            " m, straights " + std::to_string(depthStraight) + " m / " + std::to_string(crossStraight) + " m)");
    }
    const double halfDepth = core.get_depth() / 2;
    if (!(halfDepth > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Turn-to-yoke share: the core has no depth");
    }
    const double total = 4 * depthStraight + 4 * crossStraight + 2 * std::numbers::pi * bendRadius;
    double inside = 4 * std::min(halfDepth, depthStraight);
    if (halfDepth > depthStraight) {
        inside += 4 * bendRadius * std::asin(std::min(1.0, (halfDepth - depthStraight) / bendRadius));
    }
    if (depthStraight + bendRadius <= halfDepth) {
        inside += 4 * crossStraight;
    }
    return inside / total;
}

static std::vector<TurnToCoreFace> turn_to_core_air_gaps(Coil& coil, const Core& core, const Turn& turn, Wire wire,
                                                         const std::vector<Turn>& allTurns) {
    auto bobbin = coil.resolve_bobbin();
    if (!bobbin.get_processed_description()) {
        return {{0.0, 0.0, 1.0}};
    }
    auto processed = bobbin.get_processed_description().value();
    auto windows = processed.get_winding_windows();
    if (windows.empty()) {
        return {{0.0, 0.0, 1.0}};
    }
    auto coordinates = turn.get_coordinates();
    auto [turnHalfWidth, turnHalfHeight] = turn_outer_half_extents(turn);

    if (bobbin.get_winding_window_shape() == WindingWindowShape::ROUND) {
        // Bore radius of the surface the first layer rests on; the turn's radius from the axis.
        //
        // ABT #964: measured from the turn's INSULATION surface, as the rectangular branch below
        // is. What this function returns is the AIR in the series stack, and
        // calculate_turn_to_core_capacitance adds the wire coating separately as t/eps_r.
        // Measuring from the CONDUCTING surface hands the enamel back a second time, as if it
        // were air: a turn resting on the bore reports a gap of one enamel thickness instead of
        // zero, so its air-equivalent stack becomes t/eps + t rather than t/eps -- a factor of
        // (1 + eps_r), which is 4,5x for enamel. It is a geometry error on its face: the same turn,
        // in the same place, must report the same gap whichever window it sits in, and ABT #948
        // recorded it as the remaining inconsistency after correcting the rectangular branch.
        //
        // CAUTION, because this branch is NOT unvalidated: the 107 measured WE common-mode chokes
        // of ABT #848 are toroids, so they were fitted with this form -- and with the powder-core
        // coating thickness that ABT #964 has now replaced for ferrite. Those two errors push the
        // series gap in OPPOSITE directions (the enamel double-count widened it, the too-thin
        // jacket narrowed it), so the corpus was matched with both present and neither can be
        // corrected alone without moving it. Both are corrected together here. The only toroid
        // reference in the suite, Test_Impedance_0, lands at +24,6% against its 1,400 MHz with
        // both applied, against +27,0% with the jacket alone -- but that is ONE part, and the
        // 107-choke corpus has not been re-measured since. Re-measure it before trusting toroid
        // capacitance to better than that band.
        //
        // A toroid's bobbin is virtual (column and wall thickness 0, BobbinTDataProcessor), so
        // there is no plastic layer on this face — the bobbin term is 0 here by geometry, not by
        // assumption.
        if (!windows[0].get_radial_height()) {
            return {{0.0, 0.0, 1.0}};
        }
        double boreRadius = windows[0].get_radial_height().value();
        double turnRadius = std::hypot(coordinates[0], coordinates.size() > 1 ? coordinates[1] : 0.0);
        double turnInsulationRadius = wire.get_maximum_outer_width() / 2;

        // ABT #1163, ring-turn segments. A toroid turn ENCIRCLES the ring cross-section: up the
        // bore, across the top face, down the outer surface and back under the bottom face. This
        // branch used to charge the turn's whole length against the bore alone, which is only
        // harmless while nothing is screened. With screening it is wrong in a specific way: the
        // bore is the CROWDED part of a toroid (its circumference is roughly half the outer one),
        // so that is where layers form, and a turn in the second bore layer lost its entire core
        // term -- while along its outer and flat runs, where there is room, it is typically still
        // lying on the ferrite and screened by nothing. Measured on the 280 wound WE chokes of
        // the corpus: a median 35% of turns are screened at the bore and 0% on the outside.
        //
        // The ring is fully determined by the core shape's A (outer diameter), B (inner diameter)
        // and C (height), so the split is geometry, not a chosen parameter. Of the encircling path
        // P = 2C + (A - B), the bore run takes C/P, the outer run C/P, and the top and bottom runs
        // (A - B)/2P each. The shares only redistribute turn.get_length(); they never change it.
        auto shape = core.resolve_shape();
        if (!shape.get_dimensions()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "Toroidal core shape has no dimensions: the ring cross-section a turn encircles cannot"
                " be resolved, so its turn-to-core capacitance cannot be split between the ring faces");
        }
        auto ringDimensions = flatten_dimensions(shape.get_dimensions().value());
        for (const std::string key : {"A", "B", "C"}) {
            if (!ringDimensions.count(key)) {
                throw InvalidInputException(ErrorCode::MISSING_DATA,
                    "Toroidal core shape has no dimension " + key + ": the ring cross-section a turn"
                    " encircles cannot be resolved");
            }
        }
        double ringOuterDiameter = ringDimensions.at("A");
        double ringInnerDiameter = ringDimensions.at("B");
        double ringHeight = ringDimensions.at("C");
        if (!(ringOuterDiameter > ringInnerDiameter) || !(ringHeight > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Toroidal core shape has A <= B or C <= 0: it has no ring cross-section for a turn to"
                " encircle");
        }
        double encirclingPath = 2 * ringHeight + (ringOuterDiameter - ringInnerDiameter);
        double boreShare = ringHeight / encirclingPath;
        double outerShare = ringHeight / encirclingPath;
        // Half of ONE flat run (see the trapezoid below).
        double flatRunHalfShare = (ringOuterDiameter - ringInnerDiameter) / 4.0 / encirclingPath;

        // The outer crossing is the turn's wound position outside the ring. Every toroid the winder
        // produces records one, EXCEPT the last station of a conductor (ABT #685: its exit terminal
        // ascends axially instead of crossing to a next station, so it has none by design). A turn
        // without one that ISN'T that last station cannot be placed against the outer surface, and
        // that is missing data rather than an assumption -- see the otherTurn loop below for the
        // last-station case (ABT #1353), which is expected and excluded rather than thrown on.
        // ABT #1353: the last station of a conductor has no recorded outer crossing by design
        // (Coil::wind_toroidal_additional_turns, ABT #685: its exit terminal ascends axially instead
        // of crossing to a next station). Rather than invent a position for it, this turn's own outer
        // surface, top-outer-half and bottom-outer-half faces are omitted entirely below -- exactly
        // the treatment a turn that IS screened from outside already gets, since either way nothing
        // should be charged against a face this turn has no known presence at (owner decision,
        // 2026-09-24: no positional guess, only the recorded winder geometry).
        auto turnAdditionalCoordinates = turn.get_additional_coordinates();
        bool turnHasOuterCrossing = turnAdditionalCoordinates && !turnAdditionalCoordinates->empty() &&
                                     turnAdditionalCoordinates->at(0).size() >= 2;
        double outerCrossingRadius = 0.0;
        double outerCrossingAngle = 0.0;
        if (turnHasOuterCrossing) {
            const auto& outerCrossing = turnAdditionalCoordinates->at(0);
            outerCrossingRadius = std::hypot(outerCrossing[0], outerCrossing[1]);
            outerCrossingAngle = std::atan2(outerCrossing[1], outerCrossing[0]);
        }

        // The outer ferrite surface, in the SAME datum as the bore. boreRadius is the winding
        // window's radial height, which is B/2 for a bare ring and B/2 minus the case for a cased
        // one; the case is a uniform jacket, so it offsets the outer surface by the same amount.
        // Validated on the wound corpus rather than assumed: the first-layer outer gap this gives
        // is 0.0000 wire diameters from p1 to p99 on bare rings and p10 to p99 on cased ones. Both
        // alternatives fail on real records: A/2 ignores the case (cased median +1.12 diameters),
        // and radial height + 2*column_width inherits the half/full-width ambiguity of
        // column_width that ABT #948 found (bare-ring p10 -3.0 diameters).
        double outerSurfaceRadius = ringOuterDiameter / 2 + (ringInnerDiameter / 2 - boreRadius);
        double boreGap = (boreRadius - turnInsulationRadius) - turnRadius;
        double outerGap = turnHasOuterCrossing
            ? (outerCrossingRadius - turnInsulationRadius) - outerSurfaceRadius
            : 0.0;

        // A wound turn rests ON the surface it is wound against; it can never be inside the core.
        // Two surfaces bound it, and the turn must clear both: the winding window it was wound in
        // (the gaps above), and the core's own jacketed surface, B/2 - t_jacket at the bore and
        // A/2 + t_jacket outside. They coincide for a consistent record (the bobbin of a coated
        // ring is the coated bore). They differ when the turns were wound for a different window
        // than this core has -- e.g. a stored winding laid in the BARE bore of a ring that carries
        // a 0.6 mm epoxy jacket, which puts every bore turn half a millimetre inside the epoxy.
        // This used to be clamped to "touching" (std::max(0, gap)) without a word, so the model
        // evaluated an impossible geometry as a valid one. Only floating-point rounding of a
        // touching turn may go below zero.
        //
        // Only a DECLARED coating is geometry: a toroid that declares none is bare
        // (Core::get_coating_thickness() is 0), and the core's processing, the bobbin and the
        // winder all seat its turns on the bare ferrite.
        double jacketThickness = core.get_functional_description().get_coating() ? resolve_core_jacket(core).first : 0.0;
        double coatedBoreRadius = ringInnerDiameter / 2 - jacketThickness;
        double coatedOuterRadius = ringOuterDiameter / 2 + jacketThickness;
        double boreSurfaceRadius = std::min(boreRadius, coatedBoreRadius);
        double boreOverlap = (turnRadius + turnInsulationRadius) - boreSurfaceRadius;
        const double rounding = 64 * std::numeric_limits<double>::epsilon() * ringOuterDiameter;
        auto mm = [](double metres) { return std::to_string(metres * 1e3); };
        if (boreOverlap > rounding) {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                "Toroidal turn '" + turn.get_name() + "' lies inside the core at the bore: its insulation"
                " reaches r = " + mm(turnRadius + turnInsulationRadius) + " mm, " + mm(boreOverlap) +
                " mm past the bore surface at r = " + mm(boreSurfaceRadius) + " mm (winding window " +
                mm(boreRadius) + " mm, core bore B/2 = " + mm(ringInnerDiameter / 2) + " mm minus a " +
                mm(jacketThickness) + " mm jacket). The turns were wound for a different window than"
                " this core's.");
        }
        if (turnHasOuterCrossing) {
            double outerSurface = std::max(outerSurfaceRadius, coatedOuterRadius);
            double outerOverlap = outerSurface - (outerCrossingRadius - turnInsulationRadius);
            if (outerOverlap > rounding) {
                throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                    "Toroidal turn '" + turn.get_name() + "' lies inside the core at its outer crossing:"
                    " its insulation reaches down to r = " + mm(outerCrossingRadius - turnInsulationRadius) +
                    " mm, " + mm(outerOverlap) + " mm inside the outer surface at r = " + mm(outerSurface) +
                    " mm (A/2 = " + mm(ringOuterDiameter / 2) + " mm plus a " + mm(jacketThickness) +
                    " mm jacket). The turns were wound for a different window than this core's.");
            }
        }
        // Both checks passed, so a negative gap here is rounding of a touching turn, nothing more.
        boreGap = std::max(boreGap, 0.0);
        outerGap = std::max(outerGap, 0.0);

        // Screening, at each crossing on its own. At the bore "closer to the core" means a LARGER
        // radius from the axis; outside the ring it means a SMALLER one. Another turn screens this
        // one at a crossing when it lies entirely nearer that surface AND blocks the line of sight,
        // i.e. their separation measured as an arc at the screening turn's radius is under the two
        // half-widths together -- the polar form of the rectangular branch's overlap test.
        double turnAngle = std::atan2(coordinates.size() > 1 ? coordinates[1] : 0.0, coordinates[0]);
        double turnOuterRadius = std::max(turnHalfWidth, turnHalfHeight);
        bool screenedFromBore = false;
        // No recorded outer crossing -> no known presence on the outer surface -> nothing is ever
        // charged against it below, same as if some other turn were found screening it.
        bool screenedFromOutside = !turnHasOuterCrossing;
        for (const auto& otherTurn : allTurns) {
            if (screenedFromBore && screenedFromOutside) {
                break;
            }
            if (otherTurn.get_name() == turn.get_name()) {
                continue;
            }
            auto [otherHalfWidth, otherHalfHeight] = turn_outer_half_extents(otherTurn);
            double otherOuterRadius = std::max(otherHalfWidth, otherHalfHeight);
            if (!screenedFromBore) {
                auto otherCoordinates = otherTurn.get_coordinates();
                double otherRadius = std::hypot(otherCoordinates[0], otherCoordinates.size() > 1 ? otherCoordinates[1] : 0.0);
                if (otherRadius - otherOuterRadius >= turnRadius + turnOuterRadius) {
                    double otherAngle = std::atan2(otherCoordinates.size() > 1 ? otherCoordinates[1] : 0.0, otherCoordinates[0]);
                    double angleDifference = std::abs(std::remainder(otherAngle - turnAngle, 2 * std::numbers::pi));
                    if (otherRadius * angleDifference < otherOuterRadius + turnOuterRadius) {
                        screenedFromBore = true;
                    }
                }
            }
            if (!screenedFromOutside) {
                auto otherAdditionalCoordinates = otherTurn.get_additional_coordinates();
                // ABT #1353: the last station of a conductor is DELIBERATELY left without an outer
                // crossing (Coil::wind_toroidal_additional_turns, ABT #685) -- its exit terminal
                // ascends axially instead of crossing to a next station, so no such position exists
                // to record. That is a known, name-stable state, not missing data: a station with no
                // presence recorded on the outer surface cannot screen ANYTHING from outside it, so
                // it is simply excluded from this turn's outside-screening search rather than an error.
                if (!otherAdditionalCoordinates || otherAdditionalCoordinates->empty() || otherAdditionalCoordinates->at(0).size() < 2) {
                    continue;
                }
                const auto& otherOuterCrossing = otherAdditionalCoordinates->at(0);
                double otherOuterCrossingRadius = std::hypot(otherOuterCrossing[0], otherOuterCrossing[1]);
                if (otherOuterCrossingRadius + otherOuterRadius <= outerCrossingRadius - turnOuterRadius) {
                    double otherAngle = std::atan2(otherOuterCrossing[1], otherOuterCrossing[0]);
                    double angleDifference = std::abs(std::remainder(otherAngle - outerCrossingAngle, 2 * std::numbers::pi));
                    if (otherOuterCrossingRadius * angleDifference < otherOuterRadius + turnOuterRadius) {
                        screenedFromOutside = true;
                    }
                }
            }
        }

        // The four faces. The bore and outer runs sit at their crossing's standoff. A flat run
        // joins the two crossings, so its standoff and its screening change along it and neither
        // crossing describes all of it; the model knows the two ENDS, so each flat run is
        // integrated by the trapezoid rule -- half its length at the inner crossing's standoff and
        // screening, half at the outer crossing's. The top and bottom runs are identical here
        // because the wound description is two-dimensional and carries no axial asymmetry.
        // Neighbour screening at each crossing: the nearest conductor on either side along the
        // surface, among the turns lying in the same row against it (their centre within one
        // turn radius of this turn's radius -- the first layer at the bore, the turns resting on
        // the outer surface outside). The centre-to-centre distance to the nearest one on each
        // side is the pitch of the row the element is solved in (the true distance, not the arc:
        // outside the ring the crossings of different layers settle at slightly different radii,
        // and the angular separation alone would put two touching turns closer than their
        // diameter). Everything in a row screens, whatever its winding: the element
        // is the Maxwell row sum, which does not depend on the neighbours' potentials (the
        // potential DIFFERENCE is carried by the turn-to-turn element). A flat run is again
        // integrated by the trapezoid rule, half at each crossing's row.
        auto rowPitches = [&](double radius, double angle, bool atBore) {
            double leftAngle = std::numeric_limits<double>::infinity();
            double rightAngle = std::numeric_limits<double>::infinity();
            double leftDistance = std::numeric_limits<double>::infinity();
            double rightDistance = std::numeric_limits<double>::infinity();
            const double x0 = radius * std::cos(angle);
            const double y0 = radius * std::sin(angle);
            for (const auto& otherTurn : allTurns) {
                if (otherTurn.get_name() == turn.get_name()) {
                    continue;
                }
                double otherX, otherY;
                if (atBore) {
                    auto otherCoordinates = otherTurn.get_coordinates();
                    otherX = otherCoordinates[0];
                    otherY = otherCoordinates.size() > 1 ? otherCoordinates[1] : 0.0;
                }
                else {
                    auto otherAdditionalCoordinates = otherTurn.get_additional_coordinates();
                    if (!otherAdditionalCoordinates || otherAdditionalCoordinates->empty() || otherAdditionalCoordinates->at(0).size() < 2) {
                        continue;  // ABT #1353: a last station has no presence outside the ring
                    }
                    otherX = otherAdditionalCoordinates->at(0)[0];
                    otherY = otherAdditionalCoordinates->at(0)[1];
                }
                // A flat turn's row is the turns within its RADIAL half extent (its first dimension): its larger
                // extent may be the tangential one, which would take the next layer into the row.
                const double rowHalfWidth = wire.get_type() == WireType::RECTANGULAR ? turnHalfWidth : turnOuterRadius;
                if (std::abs(std::hypot(otherX, otherY) - radius) >= rowHalfWidth) {
                    continue;  // another layer, not this row
                }
                double separation = std::remainder(std::atan2(otherY, otherX) - angle, 2 * std::numbers::pi);
                double distance = std::hypot(otherX - x0, otherY - y0);
                if (separation > 0) {
                    if (separation < leftAngle) {
                        leftAngle = separation;
                        leftDistance = distance;
                    }
                }
                else {
                    if (-separation < rightAngle) {
                        rightAngle = -separation;
                        rightDistance = distance;
                    }
                }
            }
            return std::make_pair(leftDistance, rightDistance);
        };

        std::vector<TurnToCoreFace> faces;
        using Surface = StrayCapacitance::ElectricEnergyElement::Surface;
        auto placed = [&](TurnToCoreFace face, Surface surface, double crossingX, double crossingY) {
            face.surface = surface;
            face.crossing = {crossingX, crossingY};
            face.halfExtentTowardsSurface = turnOuterRadius;
            face.inPlane = surface != Surface::TOROID_FLAT_FACE;
            return face;
        };
        if (!screenedFromBore) {
            auto [left, right] = rowPitches(turnRadius, turnAngle, true);
            double crossingY = coordinates.size() > 1 ? coordinates[1] : 0.0;
            faces.push_back(placed({boreGap, 0.0, boreShare, left, right}, Surface::BORE, coordinates[0], crossingY));                      // bore
            faces.push_back(placed({boreGap, 0.0, flatRunHalfShare, left, right}, Surface::TOROID_FLAT_FACE, coordinates[0], crossingY));   // top face, inner half
            faces.push_back(placed({boreGap, 0.0, flatRunHalfShare, left, right}, Surface::TOROID_FLAT_FACE, coordinates[0], crossingY));   // bottom face, inner half
        }
        if (!screenedFromOutside) {
            auto [left, right] = rowPitches(outerCrossingRadius, outerCrossingAngle, false);
            const auto& outerCrossing = turnAdditionalCoordinates->at(0);
            faces.push_back(placed({outerGap, 0.0, outerShare, left, right}, Surface::OUTSIDE, outerCrossing[0], outerCrossing[1]));                // outer surface
            faces.push_back(placed({outerGap, 0.0, flatRunHalfShare, left, right}, Surface::TOROID_FLAT_FACE, outerCrossing[0], outerCrossing[1]));   // top face, outer half
            faces.push_back(placed({outerGap, 0.0, flatRunHalfShare, left, right}, Surface::TOROID_FLAT_FACE, outerCrossing[0], outerCrossing[1]));   // bottom face, outer half
        }
        return faces;
    }
    // Rectangular window: the ferrite column surface sits one bobbin wall inside the radial
    // INNER EDGE OF THE WINDING WINDOW, and the turn's conductor surface at |x| - r.
    //
    // ABT #948: the datum used to be column_width - column_thickness. Both are meant to name the
    // same place (Bobbin.cpp sets column_width = column half-width + wall, so window inner edge
    // == column_width for a bobbin MKF builds itself), but column_width is a HALF-width while
    // nothing in the record forces a supplied bobbin to honour that, and catalogue bobbins reach
    // this code carrying the column's full width there. When they do, the "ferrite surface" lands
    // outside the whole winding window, every turn's gap goes negative, and the clamp below hands
    // back 0 for ALL of them -- so an outer layer, a full wire diameter away from the ferrite, is
    // told it is touching, and its turn-to-core element is inflated by the ratio of acosh terms
    // (several-fold). Measured on the shipped Wurth catalogue: the multi-layer drum families were
    // the ones that overshot after the core term was wired in, while single-layer families landed.
    // The winding window's inner edge is the datum the WINDER itself places turns against, so
    // deriving the ferrite surface from it cannot disagree with the turn coordinates. It is
    // identical to the old expression for every bobbin MKF generates.
    //
    // ABT #948, second correction in this branch: the gap returned here is the AIR in the stack,
    // and calculate_turn_to_core_capacitance adds the wire coating to it as a separate series
    // layer (t_coating / eps_coating). Measuring from the CONDUCTING surface therefore hands back
    // the coating a second time, as if it were air: a turn resting on the ferrite reports a gap
    // of one coating thickness instead of zero, and its air-equivalent stack becomes
    // t/eps + t instead of t/eps -- a factor of (1 + eps) too thick, which for enamel is 4.5x and
    // cost a factor of ~2 in the element. The insulation surface is the right boundary: outside
    // it is air, inside it is the coating the callee already accounts for.
    //
    // The ROUND (toroid) branch above still measures from the conducting surface. That is not an
    // oversight: its form is what the 107 measured WE common-mode chokes of ABT #848 were
    // validated against, no toroid measurement is in scope here, and correcting a term in a
    // branch this corpus cannot re-measure would be an unverified change. It is recorded in
    // ABT #948 as the remaining inconsistency.
    if (!windows[0].get_coordinates() || !windows[0].get_width()) {
        return {{0.0, 0.0, 1.0}};
    }
    double windowInnerEdge = windows[0].get_coordinates().value()[0] - windows[0].get_width().value() / 2;
    double turnInsulationSurface = std::abs(coordinates[0]) - wire.get_maximum_outer_width() / 2;
    // ABT #1164: the plastic column wall is between the window's inner edge and the ferrite, and
    // the air is whatever the turn stands off the window edge by. Their sum is the gap the old
    // code returned; only the split is new.
    double columnThickness = processed.get_column_thickness();
    // ABT #3670: the radial AIR between the bobbin's bore and the core column. column_thickness is the plastic wall,
    // and a catalogue former's bore (d3) clears its leg (MAS catalogue median 0.25 mm on round legs). That air is in
    // series with the wall and the turn's own stand-off, so it joins the column face's air gap; leaving it out made
    // the turn-to-core term about 2x high on single-layer bobbin designs against 3D FEM. A bore inside the leg is
    // refused, not clamped.
    double boreClearance = 0;
    {
        const auto coreColumns = core.get_processed_description()->get_columns();
        if (coreColumns.empty()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "The core has no columns for the turns to face");
        }
        boreClearance = windowInnerEdge - columnThickness - coreColumns[0].get_width() / 2;
        if (boreClearance < -1e-9 * std::max(1e-3, coreColumns[0].get_width())) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "The bobbin's winding window starts " + std::to_string(windowInnerEdge) + " m from the axis with a " +
                std::to_string(columnThickness) + " m wall, inside the core column's half-width " +
                std::to_string(coreColumns[0].get_width() / 2) + " m");
        }
        boreClearance = std::max(0.0, boreClearance);   // rounding only: anything below it threw above
    }
    std::vector<TurnToCoreFace> faces;

    // Neighbour screening, as in the ROUND branch's rowPitches: the turn-to-core element of a turn
    // in a close-wound row is the Maxwell row sum (the turn's charge with its row neighbours at its
    // own potential), not the isolated cylinder over a plane, whose flank field ends on the
    // neighbours and is already carried by the turn-to-turn element. The row facing the column is
    // the turns of the same layer (|x_o - x| under the turn's outer radius, same window side) and
    // the pitch is the centre distance to the nearest one above and below; the row facing a yoke or
    // plate is the turns at the same height, nearest one radially inward and outward. For round and
    // litz conductors the row is a row of cylinders; for rectangular wire a row of identical
    // rectangles (calculate_rectangular_turn_to_core_capacitance), so a neighbour continues it only in
    // the same orientation. Foil and planar conductors keep the isolated element: their equivalent
    // cylinder (turn_to_core_equivalent_radius) is wider than their pitch.
    const double turnOuterRadius = std::max(turnHalfWidth, turnHalfHeight);
    const bool rowScreening = wire.get_type() == WireType::ROUND || wire.get_type() == WireType::LITZ || wire.get_type() == WireType::RECTANGULAR;
    const double noNeighbour = std::numeric_limits<double>::infinity();
    // alongColumn: the row runs along the column axis (y); otherwise radially (x).
    auto rectangularRowPitches = [&](bool alongColumn) {
        double towardsPositive = noNeighbour;
        double towardsNegative = noNeighbour;
        if (!rowScreening) {
            return std::make_pair(towardsPositive, towardsNegative);
        }
        // The nearest conductor on each side ends or continues the row. The row element is a row
        // of IDENTICAL cylinders at a common pitch, so that conductor continues the row only when
        // it is the same conductor as this turn: same winding (same wire) and same section. A turn
        // of another section is a different conductor across the section's insulation (often a
        // thinner wire, whose centre can sit closer than this turn's diameter without touching
        // it); there the row ends, and this turn's flank toward it is the isolated cylinder's.
        const Turn* nearestPositive = nullptr;
        const Turn* nearestNegative = nullptr;
        for (const auto& otherTurn : allTurns) {
            if (otherTurn.get_name() == turn.get_name()) {
                continue;
            }
            auto otherCoordinates = otherTurn.get_coordinates();
            double across = alongColumn ? otherCoordinates[0] - coordinates[0] : otherCoordinates[1] - coordinates[1];
            double along = alongColumn ? otherCoordinates[1] - coordinates[1] : otherCoordinates[0] - coordinates[0];
            // A flat turn's row is the turns within its half extent ACROSS the row: its larger extent may lie along
            // it, which would take the next layer (stacked turns sharing the row coordinate) into the row.
            const double rowHalfWidth = wire.get_type() == WireType::RECTANGULAR ? (alongColumn ? turnHalfWidth : turnHalfHeight) : turnOuterRadius;
            if (std::abs(across) >= rowHalfWidth) {
                continue;  // another layer (or another height), not this row
            }
            if (alongColumn && (otherCoordinates[0] > 0) != (coordinates[0] > 0)) {
                continue;  // the other window side
            }
            double distance = std::hypot(otherCoordinates[0] - coordinates[0], otherCoordinates[1] - coordinates[1]);
            if (along > 0) {
                if (distance < towardsPositive) {
                    towardsPositive = distance;
                    nearestPositive = &otherTurn;
                }
            }
            else if (along < 0) {
                if (distance < towardsNegative) {
                    towardsNegative = distance;
                    nearestNegative = &otherTurn;
                }
            }
            else {
                throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                    "Turns " + turn.get_name() + " and " + otherTurn.get_name() + " share a centre: overlapping conductors have no capacitance to the core");
            }
        }
        auto continuesTheRow = [&](const Turn* neighbour) {
            if (neighbour->get_winding() != turn.get_winding() || neighbour->get_section() != turn.get_section()) {
                return false;
            }
            if (wire.get_type() == WireType::RECTANGULAR) {
                // A row of identical rectangles: the neighbour lies the same way.
                auto [neighbourHalfWidth, neighbourHalfHeight] = turn_outer_half_extents(*neighbour);
                return neighbourHalfWidth == turnHalfWidth && neighbourHalfHeight == turnHalfHeight;
            }
            return true;
        };
        if (nearestPositive && !continuesTheRow(nearestPositive)) {
            towardsPositive = noNeighbour;
        }
        if (nearestNegative && !continuesTheRow(nearestNegative)) {
            towardsNegative = noNeighbour;
        }
        return std::make_pair(towardsPositive, towardsNegative);
    };

    // ABT #1163, radial-inner face: another turn screens this one when it lies entirely closer
    // to the column (smaller |x|) and overlaps it axially, so it stands in the line of sight.
    bool screenedRadially = false;
    for (const auto& otherTurn : allTurns) {
        if (otherTurn.get_name() == turn.get_name()) {
            continue;
        }
        auto otherCoordinates = otherTurn.get_coordinates();
        auto [otherHalfWidth, otherHalfHeight] = turn_outer_half_extents(otherTurn);
        if (std::abs(otherCoordinates[0]) + otherHalfWidth > std::abs(coordinates[0]) - turnHalfWidth) {
            continue;  // not inside this turn radially
        }
        if (std::abs(otherCoordinates[1] - coordinates[1]) < otherHalfHeight + turnHalfHeight) {
            screenedRadially = true;
            break;
        }
    }
    using Surface = StrayCapacitance::ElectricEnergyElement::Surface;
    auto placed = [&](TurnToCoreFace face, Surface surface, double halfExtent) {
        face.surface = surface;
        face.crossing = {coordinates[0], coordinates.size() > 1 ? coordinates[1] : 0.0};
        face.halfExtentTowardsSurface = halfExtent;
        return face;
    };
    if (!screenedRadially) {
        auto [above, below] = rectangularRowPitches(true);
        faces.push_back(placed({std::max(0.0, turnInsulationSurface - windowInnerEdge) + boreClearance, columnThickness, 1.0, above, below}, Surface::COLUMN, turnHalfWidth));
    }

    // ABT #948, third correction: a turn faces the core on more than one side. A winding WINDOW
    // is by definition the space the core encloses, and for a rectangular one the two AXIAL
    // boundaries are core as surely as the radial-inner one is — the yoke of an E/EI/PQ/RM/pot
    // core, the two flanges of a drum. The model counted only the central column, so every turn
    // was missing the two nearest large ferrite surfaces above and below it, and the whole
    // floating-core term came out low by the ratio of what was counted to what is there.
    // Measured on the shipped Wurth catalogue with the real wound coordinates: summing the two
    // axial faces multiplies the per-turn element by 1.3-1.8x across the drum families, and the
    // deficit it closes is uniform in turn count (0.45-0.56 of measurement from N=1 to N=50),
    // which is the signature of a missing SURFACE rather than a mis-scaled one.
    //
    // Each face is its own cylinder-over-plane element and they charge the same floating core
    // node in parallel, so the caller sums them. The turn's full length faces each of them (a
    // drum turn is a circle at a fixed axial height, so all of it sits at the same distance from
    // a flange) — the same approximation the radial face already makes.
    //
    // wall_thickness is the bobbin plastic between the winding and the yoke, the axial
    // counterpart of column_thickness, and enters the stack as t/eps_r exactly as
    // column_thickness does (ABT #1164).
    //
    // ABT #1163: and exactly as on the radial face, only the turn adjacent to each flange faces
    // it — the turns below the topmost one are screened from the upper yoke by it, and their
    // field toward it terminates on that turn as turn-to-turn energy the model already has.
    //
    // NOT included, and recorded in ABT #948 as the remaining known face: the OUTER radial
    // boundary. It is ferrite for a closed core (a shielded drum's ring, an E core's outer leg)
    // and air for an open one, and nothing in the bobbin record distinguishes the two — the
    // processed description carries a column_thickness and a wall_thickness but no outer wall.
    // Inventing which one it is would be exactly the fabricated input this work refuses. The
    // shielded families sitting lowest against measurement is the evidence that it is real.
    if (windows[0].get_height() && windows[0].get_coordinates().value().size() > 1) {
        double windowCentreY = windows[0].get_coordinates().value()[1];
        double windowHalfHeight = windows[0].get_height().value() / 2;
        double wallThickness = processed.get_wall_thickness();
        double windowUpperEdge = windowCentreY + windowHalfHeight;
        double windowLowerEdge = windowCentreY - windowHalfHeight;

        bool screenedAbove = false;
        bool screenedBelow = false;
        for (const auto& otherTurn : allTurns) {
            if (otherTurn.get_name() == turn.get_name()) {
                continue;
            }
            auto otherCoordinates = otherTurn.get_coordinates();
            auto [otherHalfWidth, otherHalfHeight] = turn_outer_half_extents(otherTurn);
            if (std::abs(otherCoordinates[0] - coordinates[0]) >= otherHalfWidth + turnHalfWidth) {
                continue;  // no radial overlap: it stands beside this turn, not between it and a yoke
            }
            if (otherCoordinates[1] - otherHalfHeight >= coordinates[1] + turnHalfHeight) {
                screenedAbove = true;
            }
            if (otherCoordinates[1] + otherHalfHeight <= coordinates[1] - turnHalfHeight) {
                screenedBelow = true;
            }
        }
        if (!screenedAbove || !screenedBelow) {
            const double axialShare = rectangular_turn_share_under_yoke(coil, core, turn);
            auto [outward, inward] = rectangularRowPitches(false);
            if (!screenedAbove) {
                faces.push_back(placed({std::max(0.0, windowUpperEdge - (coordinates[1] + turnHalfHeight)), wallThickness, axialShare, outward, inward}, Surface::UPPER_YOKE, turnHalfHeight));
            }
            if (!screenedBelow) {
                faces.push_back(placed({std::max(0.0, (coordinates[1] - turnHalfHeight) - windowLowerEdge), wallThickness, axialShare, outward, inward}, Surface::LOWER_YOKE, turnHalfHeight));
            }
        }
    }
    return faces;
}

// One turn's total capacitance to the floating core: the parallel sum of its element against
// every core surface bounding its winding window that it is not screened from by another turn
// (ABT #948, ABT #1163). Shared by the three callers so the self, inter-winding and whole-winding
// paths cannot drift apart on which faces they count.
// Every face of one turn with its element (no image factor), in the order turn_to_core_air_gaps returns them.
static std::vector<std::pair<TurnToCoreFace, double>> turn_to_core_face_capacitances(Coil& coil, const Core& core, const Turn& turn, Wire wire,
                                                                                    double coreCoatingThickness, double coreCoatingRelativePermittivity,
                                                                                    const std::vector<Turn>& allTurns) {
    double conductingRadius = turn_to_core_equivalent_radius(wire);
    double wireCoatingThickness = wire.get_coating_thickness();
    double wireCoatingRelativePermittivity = get_wire_insulation_relative_permittivity(wire);
    auto faces = turn_to_core_air_gaps(coil, core, turn, wire, allTurns);
    // ABT #1164: resolve the bobbin plastic's permittivity once per turn, and only when there is
    // plastic in some face's path — a toroid's virtual bobbin never asks the database for one.
    bool hasBobbinLayer = false;
    for (const auto& face : faces) {
        if (face.bobbinThickness > 0) {
            hasBobbinLayer = true;
            break;
        }
    }
    double bobbinRelativePermittivity = 1.0;
    if (hasBobbinLayer) {
        auto bobbin = coil.resolve_bobbin();
        bobbinRelativePermittivity = resolve_bobbin_wall_relative_permittivity(bobbin);
    }
    std::vector<std::pair<TurnToCoreFace, double>> faceCapacitances;
    faceCapacitances.reserve(faces.size());
    for (const auto& face : faces) {
        if (wire.get_type() == WireType::RECTANGULAR) {
            // A flat conductor faces the core with its own section (calculate_rectangular_turn_to_core_capacitance).
            auto section = rectangular_conductor_section(wire, turn, face.surface);
            faceCapacitances.emplace_back(face, StrayCapacitance::calculate_rectangular_turn_to_core_capacitance(
                section.halfAlong, section.halfNormal, section.edgeRadius, turn.get_length() * face.lengthFraction,
                wireCoatingThickness, wireCoatingRelativePermittivity,
                face.airGap, coreCoatingThickness, coreCoatingRelativePermittivity,
                face.bobbinThickness, bobbinRelativePermittivity,
                face.leftNeighbourPitch, face.rightNeighbourPitch));
            continue;
        }
        faceCapacitances.emplace_back(face, StrayCapacitance::calculate_turn_to_core_capacitance(
            conductingRadius, turn.get_length() * face.lengthFraction,
            wireCoatingThickness, wireCoatingRelativePermittivity,
            face.airGap, coreCoatingThickness, coreCoatingRelativePermittivity,
            face.bobbinThickness, bobbinRelativePermittivity,
            face.leftNeighbourPitch, face.rightNeighbourPitch));
    }
    return faceCapacitances;
}

static double turn_to_core_element(Coil& coil, const Core& core, const Turn& turn, Wire wire,
                                   double coreCoatingThickness, double coreCoatingRelativePermittivity,
                                   const std::vector<Turn>& allTurns) {
    double element = 0;
    for (const auto& [face, capacitance] : turn_to_core_face_capacitances(coil, core, turn, wire, coreCoatingThickness, coreCoatingRelativePermittivity, allTurns)) {
        element += capacitance;
    }
    return element;
}

// Every turn's turn-to-core element, image factor included, indexed like the turns description.
// The elements are GEOMETRY (and frequency, through the image factor) and depend on nothing else --
// not on the per-turn potentials, and in particular not on the V3 offset the orchestration loop
// converges. So they are built once per capacitance call and the energy functions below only
// re-weight them. Each element is exactly the expression the energy functions used to evaluate
// inline, visited in the same turn order, so every sum built on them is bit-identical to computing
// them in place: this is a hoist, not an approximation.
static std::vector<double> turn_to_core_elements(Coil& coil, const Core& core, std::optional<double> frequency) {
    if (!coil.get_turns_description()) {
        coil.wind();
    }
    auto turns = coil.get_turns_description().value();
    auto wirePerWinding = coil.get_wires();
    auto [coreCoatingThickness, coreCoatingRelativePermittivity] = resolve_core_jacket(core);
    double imageFactor = frequency ? StrayCapacitance::core_image_factor(core, frequency.value()) : 1.0;

    std::vector<double> elements;
    elements.reserve(turns.size());
    for (auto& turn : turns) {
        auto wire = wirePerWinding[coil.get_winding_index_by_name(turn.get_winding())];
        elements.push_back(imageFactor * turn_to_core_element(
            coil, core, turn, wire, coreCoatingThickness, coreCoatingRelativePermittivity, turns));
    }
    return elements;
}

// ONE winding against the core, re-weighting precomputed elements
// (the physics is documented on StrayCapacitance::calculate_winding_to_core_self_energy).
// ===================== ABT #1166 BEGIN (air gap in the through-core path) =====================
// Self-contained: the classification and the gap element live here, and the only thing
// calculate_through_core_capacitance does with them is one call before its per-turn loop and one
// branch after it (both under an ABT #1166 banner there).

// Fringing on a gap between two ferrite faces, as a multiplier on the parallel-plate eps0*A/g.
//
// A gap of length g between two faces of area A and perimeter P stores more than eps0*A/g: the
// field spills outside the footprint. Palmer's edge correction adds an effective rim of width
//     d = (g/pi) * (1 + ln(2*pi*a/g)),   a = a representative face half-dimension,
// i.e. a relative excess P*d/A. Worked on an ETD49 centre post (round, r = 8.1 mm,
// A = 2.06 cm^2, P = 50.9 mm) that is +10% at g = 0.2 mm, +22% at 0.5 mm, +42% at 1 mm and
// +67% at 2 mm. The correction is therefore strongly gap-dependent and a single constant can
// only be right in the middle of the range; 1.30 is the value at g ~ 0.7 mm, the gap an offline
// flyback of this size actually runs, and it sits inside the 20-50% band the design note quotes.
// It is deliberately a NAMED CONSTANT and an explicit argument to gap_capacitance rather than a
// number buried in the formula, so a future gap-shape-aware correction replaces it in one place.
// Note the design note's own worked table (19 pF at 0.2 mm on A = 4.2 cm^2) carries NO fringing,
// so these results sit ~30% above it in Cgap and ~10-20% above it in the series total; the
// TREND -- and the series behaviour, which is what the note is demonstrating -- is identical.
static constexpr double kGapFringingFactor = 1.30;

// A gap whose two faces lie within this multiple of the gap length of a common plane counts as
// being IN that plane. Two core halves mating on one surface have all their gaps at the same
// axial height by construction; anything further apart is not a clean two-body split and is left
// on the historical single-node model rather than guessed at.
static constexpr double kGapPlaneToleranceInGapLengths = 1.0;

// Relative permittivity of whatever fills the gap, from the core's own record.
//
// The GAP record (MAS core/gap.json) carries no filler field -- but the spacer does not live on
// the gap, it is a GEOMETRICAL ELEMENT of the core: core.json's geometricalDescription items are a
// oneOf of core/piece.json OR core/spacer.json, and core/spacer.json REQUIRES insulationMaterial,
// an InsulationMaterialDataOrNameUnion resolving (by record or by name, through
// find_insulation_material_by_name) into data/insulation_materials.ndjson, which carries
// relativePermittivity. So a properly recorded spacer-gapped core states its dielectric, and that
// is what is used here. A solid spacer at eps_r 3-4 multiplies Cgap by that and gives most of the
// ungapped inter-winding capacitance back, so this is not a detail: reading it wrong is a 3-4x
// error on the term.
//
// WHETHER the gap has a filler at all is decided by the GAP TYPE in the functional description, not
// by whether a geometrical description happens to have been built:
//   - SUBTRACTIVE (ground) gaps only -> 1.0, air. Correct by construction: a ground gap is material
//     removed from the core and no spacer exists. Not a fallback.
//   - any ADDITIVE gap -> a spacer is shimmed between the halves and MUST be recorded. Its
//     insulationMaterial is resolved; a core with no geometrical description, or one with no
//     spacer element, THROWS naming the core and the gap, because required data is missing.
//     Treating a missing record as air would understate Cgap by the 3-4x above.
// A spacer that declares no insulationMaterial, or one the database does not carry, THROWS naming
// it (insulationMaterial is schema-REQUIRED). MKF's own synthesised spacers carry
// Defaults().defaultSpacerMaterial (PET, ABT #1200), and saved designs with MKF's older spacer
// forms are migrated to it on load (MasMigration), so these fire only on a malformed record.
// What a spacer IS comes from Core::get_spacers() (ABT #1170), the single place that knows.
static double gap_relative_permittivity(Core& core, const std::vector<const CoreGap*>& nonResidualGaps) {
    const CoreGap* additiveGap = nullptr;
    for (const auto* gap : nonResidualGaps) {
        if (gap->get_type() == GapType::ADDITIVE) {
            additiveGap = gap;
            break;
        }
    }
    if (!additiveGap) {
        return 1.0;  // ground gaps only: material removed, no spacer exists -- air by construction
    }

    auto describeCoreAndGap = [&]() {
        std::ostringstream description;
        description << "core '" << (core.get_name() ? core.get_name().value() : std::string("<unnamed>"))
                    << "', additive gap of length " << additiveGap->get_length() << " m";
        if (additiveGap->get_coordinates()) {
            auto coordinates = additiveGap->get_coordinates().value();
            description << " at (";
            for (size_t index = 0; index < coordinates.size(); ++index) {
                description << (index ? ", " : "") << coordinates[index];
            }
            description << ")";
        }
        return description.str();
    };
    if (!core.get_geometrical_description()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "The " + describeCoreAndGap() + " is a spacer shimmed between the halves, but the core has"
            " no geometrical description, so the spacer and its insulationMaterial are missing. The gap"
            " capacitance depends directly on that dielectric and it will not be assumed air");
    }
    auto spacers = core.get_spacers();
    if (spacers.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "The " + describeCoreAndGap() + " is a spacer shimmed between the halves, but the core's"
            " geometrical description has no spacer element for it. The gap capacitance"
            " depends directly on the spacer's dielectric and it will not be assumed air");
    }

    bool haveSpacer = false;
    double relativePermittivity = 0;
    for (const auto& spacer : spacers) {
        if (!spacer.get_insulation_material()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "A spacer in the geometrical description of the " + describeCoreAndGap() +
                " declares no insulationMaterial, which core/spacer.json requires. The gap capacitance"
                " depends directly on the spacer's relative permittivity and it will not be"
                " guessed: record the spacer material");
        }
        auto materialUnion = spacer.get_insulation_material().value();
        InsulationMaterial material = std::holds_alternative<MAS::InsulationMaterial>(materialUnion)
            ? InsulationMaterial(std::get<MAS::InsulationMaterial>(materialUnion))
            : find_insulation_material_by_name(std::get<std::string>(materialUnion));
        if (!material.get_relative_permittivity()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Spacer insulation material '" + material.get_name() + "' of the " + describeCoreAndGap() +
                " has no relative permittivity in the database, so the gap capacitance"
                " cannot be computed");
        }
        double thisPermittivity = material.get_relative_permittivity().value();
        if (haveSpacer && thisPermittivity != relativePermittivity) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "The spacers of the " + describeCoreAndGap() + " declare different insulation materials;"
                " which dielectric the gap capacitance should use is ambiguous and will not be"
                " picked");
        }
        relativePermittivity = thisPermittivity;
        haveSpacer = true;
    }
    return relativePermittivity;
}

double StrayCapacitance::gap_capacitance(double totalGappedArea, double gapLength,
                                         double gapRelativePermittivity, double fringingFactor) {
    if (!(totalGappedArea > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Gap capacitance asked for a gapped cross-section of " + std::to_string(totalGappedArea) +
            " m^2: the core gapping carries no usable area, and an area cannot be invented");
    }
    if (!(gapLength > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Gap capacitance asked for a gap length of " + std::to_string(gapLength) +
            " m: the core gapping carries no usable length, and a length cannot be invented");
    }
    if (!(gapRelativePermittivity > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Gap capacitance asked for a relative permittivity of " +
            std::to_string(gapRelativePermittivity) + ": not a dielectric");
    }
    if (!(fringingFactor > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Gap capacitance asked for a fringing factor of " + std::to_string(fringingFactor));
    }
    // Every factor is a double: no integer division anywhere in A / g.
    return fringingFactor * Constants().vacuumPermittivity * gapRelativePermittivity *
           (totalGappedArea / gapLength);
}

StrayCapacitance::ThroughCoreGapSplit StrayCapacitance::core_gap_topology(
        Core core, Coil coil, const std::string& firstWindingName, const std::string& secondWindingName) {
    return core_gap_topology(core, coil, nullptr, firstWindingName, secondWindingName);
}

StrayCapacitance::ThroughCoreGapSplit StrayCapacitance::core_gap_topology(
        Core& core, Coil& coil, const std::vector<Turn>* windingTurns,
        const std::string& firstWindingName, const std::string& secondWindingName) {
    ThroughCoreGapSplit split;  // defaults to SHARED_CORE_NODE: the historical behaviour

    // ---- 1. every column carries a non-residual gap? (else case A: the ungapped legs still
    //         join the two halves into one body) ----
    const auto& gapping = core.get_gapping();
    if (gapping.empty()) {
        return split;
    }
    // Read once: the MAS getter returns the optional BY VALUE, so every call is a full copy.
    const auto processedDescription = core.get_processed_description();
    if (!processedDescription) {
        // Nothing says how many columns the core has, so "all legs gapped" cannot be
        // established. Not a physical quantity to default -- a classification that cannot be
        // made -- so the model stays where it was.
        return split;
    }
    const auto& columns = processedDescription->get_columns();
    if (columns.empty()) {
        return split;
    }

    // One non-residual gap per column, all in one plane, is what a two-body split means. More
    // than one gap on a column (a distributed gapping) makes more than two bodies and is not
    // this model; it stays on the single-node path.
    std::vector<int> nonResidualGapsPerColumn(columns.size(), 0);
    double planeSum = 0;
    double planeMinimum = std::numeric_limits<double>::max();
    double planeMaximum = std::numeric_limits<double>::lowest();
    double totalArea = 0;
    double shortestGap = std::numeric_limits<double>::max();
    double longestGap = std::numeric_limits<double>::lowest();
    size_t countedGaps = 0;
    std::vector<const CoreGap*> nonResidualGaps;  // into `gapping`, which outlives this function body
    for (const auto& gap : gapping) {
        if (gap.get_type() == GapType::RESIDUAL) {
            continue;
        }
        nonResidualGaps.push_back(&gap);
        if (!gap.get_coordinates() || gap.get_coordinates()->size() < 2) {
            // Which column this gap is on cannot be established, so neither can "all legs
            // gapped". Historical model, no invented geometry.
            return split;
        }
        auto coordinates = gap.get_coordinates().value();
        int columnIndex = Core::find_closest_column_index_by_coordinates(columns, coordinates);
        if (columnIndex < 0 || static_cast<size_t>(columnIndex) >= columns.size()) {
            return split;
        }
        nonResidualGapsPerColumn[static_cast<size_t>(columnIndex)] += 1;
        planeSum += coordinates[1];
        planeMinimum = std::min(planeMinimum, coordinates[1]);
        planeMaximum = std::max(planeMaximum, coordinates[1]);
        shortestGap = std::min(shortestGap, gap.get_length());
        longestGap = std::max(longestGap, gap.get_length());
        countedGaps += 1;
        // The area is only demanded once the core is already known to be case C -- see below --
        // so a case A/B core with an area-less gap is not made to throw by this work.
        if (gap.get_area()) {
            totalArea += gap.get_area().value();
        }
        else {
            totalArea = std::numeric_limits<double>::quiet_NaN();
        }
    }
    if (countedGaps == 0) {
        return split;  // residual gapping only: the halves are in contact
    }
    for (size_t columnIndex = 0; columnIndex < columns.size(); ++columnIndex) {
        if (nonResidualGapsPerColumn[columnIndex] != 1) {
            // A column with no non-residual gap still joins the halves (case A); a column with
            // several is a distributed gapping, which is more than two bodies.
            return split;
        }
    }
    double gapPlane = planeSum / static_cast<double>(countedGaps);
    if (planeMaximum - planeMinimum > kGapPlaneToleranceInGapLengths * longestGap) {
        return split;  // the gaps are not one mating surface
    }

    // ---- 2. do the two windings sit on OPPOSITE sides of that plane? (else case B: each
    //         winding faces both halves and the couplings shunt the gap) ----
    if (!coil.get_turns_description()) {
        coil.wind();
    }
    auto bobbin = coil.resolve_bobbin();
    if (bobbin.get_winding_window_shape() == WindingWindowShape::ROUND) {
        // A round (toroidal) window's turn coordinates are polar -- coordinates[1] is an angle,
        // not an axial height -- so the plane test below is meaningless there. Toroids are
        // ungapped anyway; this guard makes that explicit rather than incidental.
        return split;
    }

    // The caller's turns when it has them (no copy); otherwise this coil's own, held by value --
    // MAS getters return by value, so a reference would bind into a temporary optional that dies
    // at the end of the statement (the dangling-reference trap).
    std::vector<Turn> ownTurns;
    if (!windingTurns) {
        ownTurns = coil.get_turns_description().value();
        windingTurns = &ownTurns;
    }
    const std::vector<Turn>& turns = *windingTurns;
    double firstMinimum = std::numeric_limits<double>::max();
    double firstMaximum = std::numeric_limits<double>::lowest();
    double secondMinimum = std::numeric_limits<double>::max();
    double secondMaximum = std::numeric_limits<double>::lowest();
    size_t firstTurns = 0;
    size_t secondTurns = 0;
    for (const auto& turn : turns) {
        const auto& coordinates = turn.get_coordinates();  // a reference into the live turn
        if (coordinates.size() < 2) {
            return split;
        }
        double axial = coordinates[1];
        if (turn.get_winding() == firstWindingName) {
            firstMinimum = std::min(firstMinimum, axial);
            firstMaximum = std::max(firstMaximum, axial);
            firstTurns += 1;
        }
        else if (turn.get_winding() == secondWindingName) {
            secondMinimum = std::min(secondMinimum, axial);
            secondMaximum = std::max(secondMaximum, axial);
            secondTurns += 1;
        }
    }
    if (firstTurns == 0 || secondTurns == 0) {
        return split;
    }
    // Strictly on opposite sides. Concentric (overlapping) windings both straddle the plane and
    // fail this on both orderings, which is exactly case B. Two windings stacked in the SAME
    // half also fail it -- correctly, since the gap then cuts neither of them off from the other.
    bool firstAbove = firstMinimum > gapPlane && secondMaximum < gapPlane;
    bool firstBelow = firstMaximum < gapPlane && secondMinimum > gapPlane;
    if (!firstAbove && !firstBelow) {
        return split;
    }

    // ---- 3. case C. Now, and only now, the gap's area and length are required inputs. ----
    if (!(totalArea > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "An all-legs-gapped core with side-by-side windings puts the gap in series with the"
            " inter-winding path, but at least one of its gaps carries no area: the"
            " gap capacitance cannot be computed and will not be guessed");
    }
    if (!(shortestGap > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "An all-legs-gapped core with side-by-side windings puts the gap in series with the"
            " inter-winding path, but its gap length is not positive");
    }
    // The gaps of the different columns are in PARALLEL between the two core bodies, so the
    // total gapped cross-section is what enters; the length is the one plane's thickness, and
    // the columns of a spacer/ground gapping share it. Where they differ (a ground gapping
    // grinds the centre leg only, and the lateral gaps are then shorter), the SHORTEST gap is
    // the one that would have to be bridged and using it is the conservative -- largest-Cgap,
    // smallest-correction -- choice.
    //
    // What fills the gap is decided by the gap type: ground gaps are air by construction, an
    // additive gap's spacer is read from the core's geometrical description (its schema-required
    // insulationMaterial) and is never assumed. See gap_relative_permittivity above.
    const double gapRelativePermittivity = gap_relative_permittivity(core, nonResidualGaps);
    split.topology = ThroughCoreGapTopology::SPLIT_CORE_NODES;
    split.totalGappedArea = totalArea;
    split.gapLength = shortestGap;
    split.gapPlaneAxialCoordinate = gapPlane;
    split.gapCapacitance = gap_capacitance(totalArea, shortestGap, gapRelativePermittivity,
                                           kGapFringingFactor);
    return split;
}

// Energy stored in the turn-to-core elements when the core is TWO floating bodies joined by
// Cgap, body 0 facing the first winding and body 1 the second (case C above).
//
// Charge balance on the two floating nodes, with CA = sum of body-0 elements, SA = sum C_i V_i
// over body 0 (CB, SB likewise):
//     (CA + Cg) Va -        Cg  Vb = SA
//         - Cg   Va + (CB + Cg) Vb = SB
// and W = 0.5 sum_A C_i (V_i - Va)^2 + 0.5 sum_B C_j (V_j - Vb)^2 + 0.5 Cg (Va - Vb)^2.
//
// This is exactly the series network the design note describes: with every turn of a winding at
// one potential (Cpc = Csc = C, +-V/2) it reduces analytically to C*Cg/(C + 2*Cg), i.e.
// 1/Ctot = 1/Cpc + 1/Cgap + 1/Csc -- and to the single-node answer Cpc/2 as Cg -> infinity, so
// it degrades continuously into the behaviour it replaces.
static double through_core_split_core_energy(const std::vector<double>& turnCoreCapacitance,
                                             const std::vector<double>& turnPotential,
                                             const std::vector<bool>& turnOnFirstBody,
                                             double gapCapacitance) {
    double capacitanceFirstBody = 0;
    double capacitanceSecondBody = 0;
    double chargeFirstBody = 0;
    double chargeSecondBody = 0;
    for (size_t k = 0; k < turnCoreCapacitance.size(); ++k) {
        if (turnOnFirstBody[k]) {
            capacitanceFirstBody += turnCoreCapacitance[k];
            chargeFirstBody += turnCoreCapacitance[k] * turnPotential[k];
        }
        else {
            capacitanceSecondBody += turnCoreCapacitance[k];
            chargeSecondBody += turnCoreCapacitance[k] * turnPotential[k];
        }
    }
    if (!(capacitanceFirstBody > 0) || !(capacitanceSecondBody > 0) || !(gapCapacitance > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "The split-core through-core path needs a positive turn-to-core"
            " capacitance on each core body and a positive gap capacitance");
    }
    double determinant = capacitanceFirstBody * capacitanceSecondBody +
                         gapCapacitance * (capacitanceFirstBody + capacitanceSecondBody);
    double potentialFirstBody = (chargeFirstBody * (capacitanceSecondBody + gapCapacitance) +
                                 gapCapacitance * chargeSecondBody) / determinant;
    double potentialSecondBody = (chargeSecondBody * (capacitanceFirstBody + gapCapacitance) +
                                  gapCapacitance * chargeFirstBody) / determinant;

    double energy = 0;
    for (size_t k = 0; k < turnCoreCapacitance.size(); ++k) {
        double bodyPotential = turnOnFirstBody[k] ? potentialFirstBody : potentialSecondBody;
        energy += 0.5 * turnCoreCapacitance[k] * std::pow(turnPotential[k] - bodyPotential, 2);
    }
    energy += 0.5 * gapCapacitance * std::pow(potentialFirstBody - potentialSecondBody, 2);
    return energy;
}
// ====================== ABT #1166 END ======================

static double winding_to_core_self_energy_from_elements(const std::vector<Turn>& turns,
        const std::vector<double>& elements, const std::string& windingName,
        const std::vector<double>& voltagesPerTurn, std::optional<double> fixedCorePotential) {
    std::vector<double> turnCoreCapacitance;
    std::vector<double> turnPotential;
    double sumCV = 0;
    double sumC = 0;
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        if (turns[turnIndex].get_winding() != windingName) {
            continue;
        }
        double capacitance = elements[turnIndex];
        turnCoreCapacitance.push_back(capacitance);
        turnPotential.push_back(voltagesPerTurn[turnIndex]);
        sumCV += capacitance * voltagesPerTurn[turnIndex];
        sumC += capacitance;
    }
    if (sumC <= 0) {
        return 0;
    }
    // ABT #1167: a FLOATING core takes the charge-balanced potential of the turns facing it;
    // a BONDED one (clip, strap, flux band, conductive tape) is held at its reference and the
    // charge balance no longer applies -- the reference sources whatever charge the difference
    // demands. For a linear potential ramp and uniform elements the two give C0/12 and C0/3
    // respectively, a factor of 4 on identical copper (see MAS magnetic.md, "Core electrical
    // reference"). Absent reference == nullopt == floating == the pre-#1167 behaviour.
    double corePotential = fixedCorePotential ? fixedCorePotential.value() : sumCV / sumC;
    double energy = 0;
    for (size_t k = 0; k < turnCoreCapacitance.size(); ++k) {
        energy += 0.5 * turnCoreCapacitance[k] * std::pow(turnPotential[k] - corePotential, 2);
    }
    return energy;
}

// A winding PAIR against the floating core, re-weighting precomputed elements
// (the physics is documented on StrayCapacitance::calculate_winding_pair_to_core_energy).
static double winding_pair_to_core_energy_from_elements(const std::vector<Turn>& turns,
        const std::vector<double>& elements, const std::string& firstWindingName,
        const std::string& secondWindingName, const std::vector<double>& voltagesPerTurn,
        double firstWindingPotentialOffset,
        const StrayCapacitance::ThroughCoreGapSplit& gapSplit) {
    if (firstWindingName == secondWindingName) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "calculate_winding_pair_to_core_energy asked for a pair of one winding ('" +
            firstWindingName + "') with itself: use calculate_winding_to_core_self_energy");
    }
    std::vector<double> turnCoreCapacitance;
    std::vector<double> turnPotential;
    // ABT #1166: which of the two core bodies each turn faces, used only in case C below.
    std::vector<bool> turnOnFirstBody;
    double sumCV = 0;
    double sumC = 0;
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        const auto& windingName = turns[turnIndex].get_winding();
        double potential;
        if (windingName == firstWindingName) {
            potential = firstWindingPotentialOffset + voltagesPerTurn[turnIndex];
        }
        else if (windingName == secondWindingName) {
            potential = -voltagesPerTurn[turnIndex];  // opposing DM current
        }
        else {
            continue;
        }
        double capacitance = elements[turnIndex];
        turnCoreCapacitance.push_back(capacitance);
        turnPotential.push_back(potential);
        // Case C puts each winding on one core body: the classification established that the
        // two windings sit on opposite sides of the gap plane, so winding identity IS the body.
        turnOnFirstBody.push_back(windingName == firstWindingName);
        sumCV += capacitance * potential;
        sumC += capacitance;
    }
    if (sumC <= 0) {
        return 0;
    }
    // ----- ABT #1166: case C -- the gap cuts every conductive route between the two windings'
    // footprints, so the core is two floating bodies joined by Cgap instead of one node. Same
    // turn elements and the same per-turn potentials; only the energy changes. Cases A and B
    // never enter here and are bit-for-bit unchanged. -----
    if (gapSplit.topology == StrayCapacitance::ThroughCoreGapTopology::SPLIT_CORE_NODES) {
        return through_core_split_core_energy(turnCoreCapacitance, turnPotential, turnOnFirstBody,
                                              gapSplit.gapCapacitance);
    }
    double corePotential = sumCV / sumC;
    double energy = 0;
    for (size_t k = 0; k < turnCoreCapacitance.size(); ++k) {
        energy += 0.5 * turnCoreCapacitance[k] * std::pow(turnPotential[k] - corePotential, 2);
    }
    return energy;
}

// The mean of one quantity computed at several sections of the way round (ABT #3574): numbers are averaged, maps and vectors
// entry by entry; every section must have the same entries.
static double average_over_sections(const std::vector<double>& values) {
    double sum = 0;
    for (double value : values) {
        sum += value;
    }
    return sum / static_cast<double>(values.size());
}
static DimensionWithTolerance average_over_sections(const std::vector<DimensionWithTolerance>& values) {
    std::vector<double> nominals;
    for (const auto& value : values) {
        nominals.push_back(value.get_nominal().value());
    }
    DimensionWithTolerance average;
    average.set_nominal(average_over_sections(nominals));
    return average;
}
template <typename Value> static std::map<std::string, Value> average_over_sections(const std::vector<std::map<std::string, Value>>& maps);
static ScalarMatrixAtFrequency average_over_sections(const std::vector<ScalarMatrixAtFrequency>& matrices) {
    std::vector<std::map<std::string, std::map<std::string, DimensionWithTolerance>>> magnitudes;
    for (const auto& matrix : matrices) {
        magnitudes.push_back(matrix.get_magnitude());
    }
    ScalarMatrixAtFrequency average = matrices.front();
    average.set_magnitude(average_over_sections(magnitudes));
    return average;
}
// Every section must have exactly the same entries: one an entry the first lacks is refused as loudly as the reverse
// (checking only the first section's entries let an empty first section drop every entry of the others in silence).
template <typename Value> static void require_same_entries_in_every_section(const std::vector<std::map<std::string, Value>>& maps) {
    for (size_t sectionIndex = 1; sectionIndex < maps.size(); ++sectionIndex) {
        for (const auto& [name, value] : maps.front()) {
            if (!maps[sectionIndex].contains(name)) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Stray capacitance: section " + std::to_string(sectionIndex + 1) + " of " +
                                           std::to_string(maps.size()) + " of the coil has no entry for " + name + ", which section 1 has");
            }
        }
        for (const auto& [name, value] : maps[sectionIndex]) {
            if (!maps.front().contains(name)) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Stray capacitance: section 1 of " + std::to_string(maps.size()) +
                                           " of the coil has no entry for " + name + ", which section " + std::to_string(sectionIndex + 1) + " has");
            }
        }
    }
}
template <typename Value> static std::map<std::string, Value> average_over_sections(const std::vector<std::map<std::string, Value>>& maps) {
    require_same_entries_in_every_section(maps);
    std::map<std::string, Value> average;
    for (const auto& [name, value] : maps.front()) {
        std::vector<Value> values;
        for (const auto& map : maps) {
            values.push_back(map.at(name));
        }
        average[name] = average_over_sections(values);
    }
    return average;
}

double StrayCapacitance::calculate_winding_to_core_capacitance(Coil coil, Core core, std::string windingName, std::optional<double> frequency) {
    // ABT #3574: averaged over the sections the turns climb through round the column.
    if (coil.has_opening_crossings()) {
        std::vector<double> capacitances;
        for (double fraction : Coil::azimuthSamples) {
            capacitances.push_back(calculate_winding_to_core_capacitance(coil.section_at_azimuth(fraction).coil, core, windingName, frequency));
        }
        return average_over_sections(capacitances);
    }
    complete_turn_geometry(coil);
    // Total capacitance from one whole winding to the (equipotential) ferrite core,
    // = the parallel sum of every turn's turn-to-core element (all turns of the
    // winding share the single core node). This is the building block for the
    // through-core inter-winding coupling that sets the differential-mode resonance
    // of a separated-winding CMC (the two windings have no adjacent turns, so the
    // only capacitive path between them is turn -> core -> turn).
    //
    // The core coating is the dielectric floor that keeps the turn-to-core element
    // finite at contact; the winding is taken as close-wound onto the coated core
    // (air gap = 0), matching the literature shortcut C_winding-to-core ~ 2*C_turn-to-turn
    // for bobbin-less toroids (Tu et al., CPSS 2025; Massarini & Kazimierczuk 1997).
    if (!coil.get_turns_description()) {
        coil.wind();
    }

    auto [coreCoatingThickness, coreCoatingRelativePermittivity] = resolve_core_jacket(core);
    double imageFactor = frequency ? core_image_factor(core, frequency.value()) : 1.0;

    auto turns = coil.get_turns_description().value();
    auto wirePerWinding = coil.get_wires();
    auto windingIndex = coil.get_winding_index_by_name(windingName);
    auto wire = wirePerWinding[windingIndex];

    // calculate_turn_to_core_capacitance takes the bare-conductor RADIUS. Round/litz
    // wires use their true radius; flat conductors use an area-equivalent radius
    // (see turn_to_core_equivalent_radius), so planar/foil/rectangular windings get a
    // finite through-core element instead of throwing.
    double windingToCore = 0;
    for (auto& turn : turns) {
        if (turn.get_winding() != windingName) {
            continue;
        }
        windingToCore += imageFactor * turn_to_core_element(
            coil, core, turn, wire, coreCoatingThickness, coreCoatingRelativePermittivity, turns);
    }
    return windingToCore;
}

double StrayCapacitance::calculate_winding_pair_to_core_energy(Coil coil, Core core,
        const std::string& firstWindingName, const std::string& secondWindingName,
        const std::vector<double>& voltagesPerTurn, double firstWindingPotentialOffset,
        std::optional<double> frequency) {
    complete_turn_geometry(coil);
    // Energy in the turn -> core -> turn path of a winding PAIR, against the floating,
    // equipotential ferrite core. Energy method (CPSS 2025 core-potential approach):
    //   1. each turn i has a turn-to-core element C_i and sits at potential V_i;
    //   2. the two windings carry opposing DM currents, so the second winding's turns
    //      enter with the opposite sign (V_i -> -V_i); the first winding's turns carry
    //      the common-mode offset the orchestration loop is converging (V3);
    //   3. the core is a single floating node -- its potential balances the charge:
    //      V_core = sum(C_i V_i) / sum(C_i);
    //   4. the energy stored in all the turn-to-core capacitors is
    //      W = sum 0.5 C_i (V_i - V_core)^2.
    // Weighting by the actual per-turn potential (instead of summing every turn at the
    // full winding voltage) is what removes the gross overestimate of the naive sum.
    //
    // ABT #1165: this path exists for EVERY pair, not only for windings with no adjacent
    // turns. The caller adds this energy to the turn-to-turn energy of the same pair and
    // reduces the sum once against the pair's terminal voltage, so the through-core term
    // adds to the direct term instead of replacing it.
    //
    // The per-turn elements are geometry and are built once, in turn_to_core_elements; this entry
    // point builds them for its own call, the orchestration loop builds them once for all pairs.
    auto elements = turn_to_core_elements(coil, core, frequency);
    auto turns = coil.get_turns_description().value();
    // ABT #1166: an all-legs gap with the two windings on opposite sides of the gap plane puts
    // Cgap in series with this path; anything else keeps the single shared core node.
    auto gapSplit = core_gap_topology(core, coil, &turns, firstWindingName, secondWindingName);
    return winding_pair_to_core_energy_from_elements(turns, elements, firstWindingName, secondWindingName,
                                                     voltagesPerTurn, firstWindingPotentialOffset, gapSplit);
}

double StrayCapacitance::calculate_through_core_capacitance(Coil coil, Core core,
        const std::string& firstWindingName, const std::string& secondWindingName,
        const std::vector<double>& voltagesPerTurn, std::optional<double> frequency) {
    complete_turn_geometry(coil);
    // Terminal-referenced form of the pair energy above: C = 2W / V_dm^2, with V_dm the
    // differential terminal voltage across the two windings (the first winding spans
    // [0, maxFirst]; the second, negated, spans [minSecond, 0]). Kept as the standalone
    // entry point for callers that want the through-core capacitance on its own; the
    // orchestration loop folds the ENERGY in instead (ABT #1165) so that one reduction
    // covers the direct and the through-core path together.
    double energy = calculate_winding_pair_to_core_energy(
        coil, core, firstWindingName, secondWindingName, voltagesPerTurn, 0.0, frequency);
    if (energy <= 0) {
        return 0;
    }
    if (!coil.get_turns_description()) {
        coil.wind();
    }
    auto turns = coil.get_turns_description().value();
    double maxFirstPotential = -std::numeric_limits<double>::max();
    double minSecondPotential = std::numeric_limits<double>::max();
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        auto windingName = turns[turnIndex].get_winding();
        double potential;
        if (windingName == firstWindingName) {
            potential = voltagesPerTurn[turnIndex];
        }
        else if (windingName == secondWindingName) {
            potential = -voltagesPerTurn[turnIndex];
        }
        else {
            continue;
        }
        if (potential >= 0) {
            maxFirstPotential = std::max(maxFirstPotential, potential);
        }
        else {
            minSecondPotential = std::min(minSecondPotential, potential);
        }
    }
    double differentialVoltage = maxFirstPotential - minSecondPotential;
    if (differentialVoltage <= 0) {
        return 0;
    }
    return 2.0 * energy / (differentialVoltage * differentialVoltage);
}

double StrayCapacitance::calculate_winding_to_core_self_energy(Coil coil, Core core,
        const std::string& windingName,
        const std::vector<double>& voltagesPerTurn, std::optional<double> frequency,
        std::optional<double> fixedCorePotential) {
    complete_turn_geometry(coil);
    // One winding against the floating core (ABT #848). Mirrors
    // calculate_through_core_capacitance exactly — same per-turn elements, same
    // charge-balanced core node — but over a single winding's turns, all with
    // positive sign, and returning the ENERGY rather than a terminal-referenced
    // capacitance: the caller folds it into the self-pair energy sum, which is
    // already referenced to the winding's own voltage span.
    auto elements = turn_to_core_elements(coil, core, frequency);
    auto turns = coil.get_turns_description().value();
    return winding_to_core_self_energy_from_elements(turns, elements, windingName, voltagesPerTurn, fixedCorePotential);
}

std::optional<double> StrayCapacitance::resolve_core_reference_potential(Coil& coil,
        const std::optional<CoreElectricalReference>& coreElectricalReference,
        const StrayCapacitanceOutput& voltagesOutput,
        const std::map<std::string, double>& voltageRmsPerWinding) {
    // ABT #1167. Returns the potential the core node is HELD at, or nullopt when it floats.
    if (!coreElectricalReference) {
        return std::nullopt;  // absent means floating: exactly the pre-#1167 behaviour
    }
    switch (coreElectricalReference->get_type()) {
        case CoreElectricalReferenceType::FLOATING:
            return std::nullopt;
        case CoreElectricalReferenceType::GROUNDED:
            // A node with no potential swing. The per-turn potentials of every winding are
            // expressed against a single zero (each winding's voltage divider runs from its
            // full voltage down to 0 at its end terminal), so the local ground of any
            // isolation side and protective earth are the same 0 in this frame:
            // isolationSide identifies WHICH node it is, it does not move it. What the bond
            // changes is that the core no longer charge-balances -- and that the
            // primary->core->secondary path is diverted to the reference (handled by the
            // caller, which drops the inter-winding through-core term).
            return 0.0;
        case CoreElectricalReferenceType::TIED_TO_WINDING:
            break;
    }

    if (!coreElectricalReference->get_winding() || !coreElectricalReference->get_terminal()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "coreElectricalReference of type tiedToWinding needs both a winding name and a "
            "terminal (start or end); the schema requires them and this document has "
            + std::string(coreElectricalReference->get_winding() ? "no terminal" : "no winding"));
    }
    auto referenceWindingName = coreElectricalReference->get_winding().value();
    auto terminal = coreElectricalReference->get_terminal().value();

    if (!coil.get_turns_description()) {
        coil.wind();
    }
    auto turns = coil.get_turns_description().value();
    bool found = false;
    size_t firstTurnIndexOfWinding = 0;
    size_t lastTurnIndexOfWinding = 0;
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        if (turns[turnIndex].get_winding() != referenceWindingName) {
            continue;
        }
        if (!found) {
            firstTurnIndexOfWinding = turnIndex;
            found = true;
        }
        lastTurnIndexOfWinding = turnIndex;
    }
    if (!found) {
        std::string known;
        for (auto& winding : coil.get_functional_description()) {
            known += (known.empty() ? "" : ", ") + winding.get_name();
        }
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "coreElectricalReference ties the core to winding '" + referenceWindingName +
            "', which this coil does not have (its windings are: " + known + ")");
    }
    if (!voltageRmsPerWinding.contains(referenceWindingName)) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "coreElectricalReference ties the core to winding '" + referenceWindingName +
            "', which has no voltage in this calculation");
    }
    if (!voltagesOutput.get_voltage_divider_start_per_turn() || !voltagesOutput.get_voltage_divider_end_per_turn()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "coreElectricalReference of type tiedToWinding needs the per-turn voltage dividers "
            "to locate the winding's terminal potential, and they are missing");
    }
    // The TERMINAL potentials, not the turn centres voltagesPerTurn carries: the divider at the
    // start of the winding's first turn is 1 (its full voltage) and at the end of its last turn
    // is 0. With parallels every parallel repeats the same ramp, so the first and last turn of
    // the winding carry the same two ends.
    auto voltageDividerStartPerTurn = voltagesOutput.get_voltage_divider_start_per_turn().value();
    auto voltageDividerEndPerTurn = voltagesOutput.get_voltage_divider_end_per_turn().value();
    double windingVoltage = voltageRmsPerWinding.at(referenceWindingName);
    if (terminal == WindingTerminal::START) {
        return windingVoltage * voltageDividerStartPerTurn[firstTurnIndexOfWinding];
    }
    return windingVoltage * voltageDividerEndPerTurn[lastTurnIndexOfWinding];
}

double StrayCapacitance::calculate_energy_between_two_turns(Turn firstTurn, Wire firstWire, Turn secondTurn, Wire secondWire, double voltageDrop, std::optional<Coil> coil) {
    double capacitance = calculate_static_capacitance_between_two_turns(firstTurn, firstWire, secondTurn, secondWire, coil);
    double energy = 0.5 * capacitance * pow(voltageDrop, 2);
    return energy;
}

double StrayCapacitance::calculate_energy_density_between_two_turns(Turn firstTurn, Wire firstWire, Turn secondTurn, Wire secondWire, double voltageDrop, std::optional<Coil> coil) {
    double energy = calculate_energy_between_two_turns(firstTurn, firstWire, secondTurn, secondWire, voltageDrop, coil);
    double area = calculate_area_between_two_turns(firstTurn, secondTurn);
    return energy / area;
}

double StrayCapacitance::calculate_differential_mode_capacitance(Coil coil, Core core, std::optional<double> frequency,
                                                                 std::optional<CoreElectricalReference> coreElectricalReference) {
    // The DM port of a two-winding magnetic (a common-mode choke measured differentially): the
    // two windings in series opposition, their far ends joined, the port across the two start
    // terminals. With the windings' own ramps v (calculate_voltages_per_turn: V at the start
    // terminal down to 0 at the far end), the port drives the first winding's turns to +v_i and
    // the second's to -v_j, the joined far ends sitting at 0, so V_port = max(+v) - min(-v).
    // Every capacitance the port charges stores energy at these potentials:
    //   W = sum over all turn pairs (inside either winding and between them) 1/2 C_ij (V_i - V_j)^2
    //     + the turn-to-core elements against the core node
    // (floating: the core settles where it carries no net charge, sum C_i (V_i - V_c) = 0, and a
    // gapped core splits into two bodies -- winding_pair_to_core_energy_from_elements, the same
    // energy the inter-winding entry uses; bonded: the core is held at its reference potential,
    // 1/2 sum C_i (V_i - V_ref)^2.) The lumped capacitance the port sees is the one storing the
    // same energy at the port voltage, C_DM = 2 W / V_port^2 (energy method, as in
    // calculate_capacitance_with_voltages; Massarini & Kazimierczuk 1997, Kovacic et al. 2012).
    // ABT #3574: averaged over the sections the turns climb through round the column.
    if (coil.has_opening_crossings()) {
        std::vector<double> capacitances;
        for (double fraction : Coil::azimuthSamples) {
            capacitances.push_back(calculate_differential_mode_capacitance(coil.section_at_azimuth(fraction).coil, core, frequency, coreElectricalReference));
        }
        return average_over_sections(capacitances);
    }
    complete_turn_geometry(coil);
    auto windings = coil.get_functional_description();
    if (windings.size() != 2) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "The differential-mode port is defined for exactly two windings in series opposition; this coil has " +
            std::to_string(windings.size()));
    }
    if (!coil.get_turns_description()) {
        coil.wind();
    }
    const auto firstWindingName = windings[0].get_name();
    const auto secondWindingName = windings[1].get_name();
    std::map<std::string, double> voltageRmsPerWinding;
    double primaryNumberTurns = windings[0].get_number_turns();
    for (auto& winding : windings) {
        voltageRmsPerWinding[winding.get_name()] = 10.0 * winding.get_number_turns() / primaryNumberTurns;
    }
    // Terminal convention (an assumption, stated so it can be checked): calculate_voltages_per_turn
    // ramps each winding from its FIRST turn in the turns description (full voltage, the start
    // terminal) to its last (0, the far end). The port is therefore taken across the two windings'
    // first-turn terminals with the last-turn terminals joined -- the line side of a common-mode
    // choke wound with both windings in the same sense, measured with its load side shorted. MAS
    // records no other terminal identity; a part whose line side is the last turn of a winding
    // has the mirror-image ramp on that winding, and its C_DM is not this one.
    auto voltagesOutput = calculate_voltages_per_turn(coil, voltageRmsPerWinding);
    auto voltagesPerTurn = voltagesOutput.get_voltage_per_turn().value();
    auto turns = coil.get_turns_description().value();

    std::vector<double> portPotential(turns.size(), 0.0);
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        if (turns[turnIndex].get_winding() == firstWindingName) {
            portPotential[turnIndex] = voltagesPerTurn[turnIndex];
        }
        else if (turns[turnIndex].get_winding() == secondWindingName) {
            portPotential[turnIndex] = -voltagesPerTurn[turnIndex];
        }
        else {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                "Turn " + turns[turnIndex].get_name() + " belongs to winding '" + turns[turnIndex].get_winding() +
                "', which is not one of the coil's two windings");
        }
    }
    // ABT #3675: across the two START terminals (full voltage each, opposed), not the extreme turn centres, which no
    // longer reach the terminals (calculate_voltages_per_turn).
    const double portVoltage = voltageRmsPerWinding.at(firstWindingName) + voltageRmsPerWinding.at(secondWindingName);
    if (!(portVoltage > 0)) {
        throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Differential-mode port voltage is not positive: the two windings carry no ramp");
    }

    double energy = 0;
    // The map carries every adjacent pair under both orderings (i, j) and (j, i); each pair's
    // capacitor stores its energy once.
    for (const auto& [turnsKey, capacitance] : calculate_capacitance_among_turns(coil)) {
        if (turnsKey.first > turnsKey.second) {
            continue;
        }
        double voltageDrop = portPotential[turnsKey.first] - portPotential[turnsKey.second];
        energy += 0.5 * capacitance * voltageDrop * voltageDrop;
    }
    if (std::isnan(energy)) {
        throw NaNResultException("Differential-mode turn-to-turn energy is NaN");
    }

    auto elements = turn_to_core_elements(coil, core, frequency);
    auto fixedCorePotential = resolve_core_reference_potential(coil, coreElectricalReference, voltagesOutput, voltageRmsPerWinding);
    if (fixedCorePotential) {
        double corePotential = fixedCorePotential.value();
        if (coreElectricalReference->get_type() == CoreElectricalReferenceType::TIED_TO_WINDING) {
            auto tiedWinding = coreElectricalReference->get_winding().value();
            if (tiedWinding == secondWindingName) {
                corePotential = -corePotential;  // that winding's potentials are negated at the DM port
            }
            else if (tiedWinding != firstWindingName) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT,
                    "The core is tied to winding '" + tiedWinding + "', which is not part of the differential-mode port");
            }
        }
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            double drop = portPotential[turnIndex] - corePotential;
            energy += 0.5 * elements[turnIndex] * drop * drop;
        }
    }
    else {
        auto gapSplit = core_gap_topology(core, coil, &turns, firstWindingName, secondWindingName);
        // winding_pair_to_core_energy_from_elements applies the DM sign to the second winding
        // itself, so it takes the unsigned ramp, with the joined far ends at offset 0.
        energy += winding_pair_to_core_energy_from_elements(turns, elements, firstWindingName, secondWindingName,
                                                            voltagesPerTurn, 0.0, gapSplit);
    }
    return 2 * energy / (portVoltage * portVoltage);
}

std::map<std::pair<size_t, size_t>, double> StrayCapacitance::calculate_capacitance_among_turns(Coil coil) {
    complete_turn_geometry(coil);
    if (!coil.get_turns_description()) {
        throw std::invalid_argument("Missing turns description");
    }

    std::map<std::pair<size_t, size_t>, double> capacitanceAmongTurns;

    auto turns = coil.get_turns_description().value();
    auto wirePerWinding = coil.get_wires();

    // Compute global minimum gap once for all turns
    auto globalMinimumGap = compute_global_minimum_gap(turns);
    if (!globalMinimumGap) {
        // Fewer than two turns: there is no turn pair, so no turn-to-turn capacitance.
        return capacitanceAmongTurns;
    }

    std::set<std::pair<size_t, size_t>> turnsCombinations;

    // ABT #853: corresponding turns of two parallels of the SAME winding are one electrical
    // node -- the parallels join at the terminals, and the per-turn voltage divider
    // (calculate_voltages_per_turn) hands turn k of every parallel the identical potential.
    // There is no voltage across such a pair, hence no capacitor to compute and nothing that
    // can short, however tightly a bifilar/trifilar pair is wound. get_surrounding_turns()
    // filters by coordinates only, so without this the pair reached the short-circuit guard
    // as an ordinary neighbour and a bare (or zero-derived) coating declared the winding
    // shorted. The ordinal is counted exactly as the voltage divider counts it (per winding,
    // per parallel, in turns order) so "same node" here means "same potential" there.
    std::map<std::string, std::map<int64_t, size_t>> nextOrdinalPerWindingPerParallel;
    std::vector<size_t> ordinalWithinParallel;
    ordinalWithinParallel.reserve(turns.size());
    for (auto& turn : turns) {
        ordinalWithinParallel.push_back(nextOrdinalPerWindingPerParallel[turn.get_winding()][turn.get_parallel()]++);
    }
    auto areSameElectricalNode = [&](size_t firstIndex, size_t secondIndex) {
        return turns[firstIndex].get_winding() == turns[secondIndex].get_winding() &&
               turns[firstIndex].get_parallel() != turns[secondIndex].get_parallel() &&
               ordinalWithinParallel[firstIndex] == ordinalWithinParallel[secondIndex];
    };

    for (size_t turnIndex = 0; turnIndex <  turns.size(); ++turnIndex) {
        auto turnWindingIndex = coil.get_winding_index_by_name(turns[turnIndex].get_winding());
        auto turnWire = wirePerWinding[turnWindingIndex];
        auto surroundingTurns = OpenMagnetics::StrayCapacitance::get_surrounding_turns(turns[turnIndex], turns, globalMinimumGap.value());

        for (auto [surroundingTurn, surroundingTurnIndex] : surroundingTurns) {
            auto key = std::make_pair(turnIndex, surroundingTurnIndex);
            auto inverseKey = std::make_pair(surroundingTurnIndex, turnIndex);
            if (turnsCombinations.contains(key) || turnsCombinations.contains(inverseKey)) {
                continue;
            }
            if (areSameElectricalNode(turnIndex, surroundingTurnIndex)) {
                turnsCombinations.insert(key);
                continue;
            }
            auto surroundingTurnWindingIndex = coil.get_winding_index_by_name(surroundingTurn.get_winding());
            auto surroundingTurnWire = wirePerWinding[surroundingTurnWindingIndex];
            size_t recordedBefore = _energyElementRecorder ? _energyElementRecorder->size() : 0;
            double capacitance = calculate_static_capacitance_between_two_turns(turns[turnIndex], turnWire, surroundingTurn, surroundingTurnWire, coil);
            if (_energyElementRecorder) {
                for (size_t elementIndex = recordedBefore; elementIndex < _energyElementRecorder->size(); ++elementIndex) {
                    (*_energyElementRecorder)[elementIndex].firstTurnIndex = turnIndex;
                    (*_energyElementRecorder)[elementIndex].secondTurnIndex = surroundingTurnIndex;
                }
            }
            capacitanceAmongTurns[key] = capacitance;
            capacitanceAmongTurns[inverseKey] = capacitance;
            turnsCombinations.insert(key);
        }
    }

    return capacitanceAmongTurns;
}


/**
 * @brief Calculates the 3x3 capacitance matrix between two windings.
 * 
 * Based on: "Using Transformer Parasitics for Resonant Converters—A Review of the 
 * Calculation of the Stray Capacitance of Transformers" by Juergen Biela and Johann W. Kolar
 * IEEE Transactions on Industry Applications, Vol. 44, No. 1, January/February 2008
 * Section V: "Calculation of the Equivalent Capacitance Network"
 * 
 * This method converts stored electric field energy between windings into a six-capacitor
 * network model, then transforms it to a 3x3 Maxwell capacitance matrix representation.
 * 
 * The six-capacitor network (γ1-γ6) represents capacitances between:
 * - Primary start/end terminals
 * - Secondary start/end terminals  
 * - Cross-winding capacitances
 * 
 * The transformation to 3-terminal representation uses the **turns ratio** (n = N1/N2)
 * to properly scale cross-winding terms, as capacitance depends on voltage ratios which
 * scale with turns ratio (unlike resistance matrix which uses inductance ratio √(L1/L2)).
 * 
 * Key equations from Biela/Kolar (Section V-A):
 * - C0 = 2 * E / V² (total equivalent capacitance from stored energy)
 * - γ1 = γ2 = -C0/6 (self-capacitance negative terms)
 * - γ3 = γ4 = C0/3 (mutual capacitance terms)
 * - γ5 = γ6 = C0/6 (cross-coupling terms)
 * 
 * Matrix elements with turns ratio (n) scaling:
 * - C[1][1] = γ1 + n*(γ4 + γ5)
 * - C[1][2] = -2*γ4
 * - C[1][3] = 2*n*γ5
 * - C[2][2] = γ2 + γ4 + γ6
 * - C[2][3] = 2*γ6
 * - C[3][3] = γ3 + γ5 + γ6
 * 
 * @param energy Total electric field energy stored between windings [J]
 * @param voltageDrop Voltage difference between the windings [V]
 * @param relativeTurnsRatio Turns ratio N_primary/N_secondary
 * @return 3x3 capacitance matrix representation at DC (frequency = 0)
 */
ScalarMatrixAtFrequency StrayCapacitance::calculate_capacitance_matrix_between_windings(double energy, double voltageDrop, double relativeTurnsRatio) {
    // C0: Total equivalent capacitance from energy method, C = 2E/V² (from E = ½CV²).
    return calculate_capacitance_matrix_between_windings(energy * 2 / pow(voltageDrop, 2), relativeTurnsRatio);
}

ScalarMatrixAtFrequency StrayCapacitance::calculate_capacitance_matrix_between_windings(double C0, double relativeTurnsRatio) {
    ScalarMatrixAtFrequency scalarMatrixAtFrequency;
    // This assembles the internal three-input-multipole coefficients whose ["*"]["3"] entries drive
    // the floating-node (V3) convergence in calculate_capacitance_with_voltages. It is an internal
    // solver representation, NOT the terminal Maxwell matrix (see calculate_maxwell_capacitance_matrix).
    scalarMatrixAtFrequency.set_frequency(0);  // Static result

    auto gamma1 = -C0 / 6;
    auto gamma2 = -C0 / 6;
    auto gamma3 = C0 / 3;
    auto gamma4 = C0 / 3;
    auto gamma5 = C0 / 6;
    auto gamma6 = C0 / 6;

    scalarMatrixAtFrequency.get_mutable_magnitude()["1"]["1"].set_nominal(gamma1 + relativeTurnsRatio * (gamma4 + gamma5));
    scalarMatrixAtFrequency.get_mutable_magnitude()["1"]["2"].set_nominal(-2 * gamma4);
    scalarMatrixAtFrequency.get_mutable_magnitude()["1"]["3"].set_nominal(2 * relativeTurnsRatio * gamma5);
    scalarMatrixAtFrequency.get_mutable_magnitude()["2"]["2"].set_nominal(gamma2 + gamma4 + gamma6);
    scalarMatrixAtFrequency.get_mutable_magnitude()["2"]["3"].set_nominal(2 * gamma6);
    scalarMatrixAtFrequency.get_mutable_magnitude()["3"]["3"].set_nominal(gamma3 + gamma5 + gamma6);

    return scalarMatrixAtFrequency;
}

// Canonical Biela & Kolar six-capacitor two-port network (IEEE Trans. Ind. Appl. 2008, eq. 30) for
// a winding pair, from the static inter-winding capacitance C0 by the electrostatic energy method.
// Node topology (their Fig. 16), terminals P1+ P1- P2+ P2-:
//   C1: P1+ - P1-  (primary self)     = -C0/6
//   C2: P2+ - P2-  (secondary self)   = -C0/6
//   C3: P1+ - P2+  (top-to-top)       =  C0/3
//   C4: P1- - P2-  (bottom-to-bottom) =  C0/3
//   C5: P1+ - P2-  (cross)            =  C0/6
//   C6: P1- - P2+  (cross)            =  C0/6
// The -C0/6 self terms are INTRINSIC to this complete energy-equivalent representation (a valid
// mathematical two-port, not a passive netlist). Do NOT emit this to transient SPICE — use the
// positive three-capacitor pi/tripole model for simulation.
SixCapacitorNetworkPerWinding StrayCapacitance::calculate_six_capacitor_network(double staticInterwindingCapacitance) {
    const double C0 = staticInterwindingCapacitance;
    SixCapacitorNetworkPerWinding n;
    n.set_c1(-C0 / 6.0);
    n.set_c2(-C0 / 6.0);
    n.set_c3(C0 / 3.0);
    n.set_c4(C0 / 3.0);
    n.set_c5(C0 / 6.0);
    n.set_c6(C0 / 6.0);
    return n;
}


StrayCapacitanceOutput StrayCapacitance::calculate_capacitance(const Magnetic& magnetic, std::optional<double> frequency) {
    // ABT #1167: the magnetic is the object that knows how its core is bonded.
    return calculate_capacitance(magnetic.get_coil(), std::optional<Core>(magnetic.get_core()), frequency,
                                 magnetic.get_core_electrical_reference());
}

StrayCapacitanceOutput StrayCapacitance::calculate_capacitance(const Magnetic& magnetic, OperatingPoint operatingPoint, std::optional<double> frequency) {
    return calculate_capacitance(magnetic.get_coil(), operatingPoint, std::optional<Core>(magnetic.get_core()), frequency,
                                 magnetic.get_core_electrical_reference());
}

StrayCapacitanceOutput StrayCapacitance::calculate_capacitance(Coil coil, std::optional<Core> core, std::optional<double> frequency, std::optional<CoreElectricalReference> coreElectricalReference) {
    std::map<std::string, double> voltageRmsPerWinding;
    double primaryNumberTurns = coil.get_functional_description()[0].get_number_turns();
    for (auto winding : coil.get_functional_description()) {
        double turnsRatio = primaryNumberTurns /  winding.get_number_turns();
        voltageRmsPerWinding[winding.get_name()] = 10.0 / turnsRatio;
    }
    return calculate_capacitance_with_voltages(coil, voltageRmsPerWinding, core, frequency, coreElectricalReference);
}

StrayCapacitanceOutput StrayCapacitance::calculate_capacitance(Coil coil, OperatingPoint operatingPoint, std::optional<Core> core, std::optional<double> frequency, std::optional<CoreElectricalReference> coreElectricalReference) {
    // Extract actual RMS voltages from operating point
    std::map<std::string, double> voltageRmsPerWinding;
    
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        if (windingIndex >= operatingPoint.get_excitations_per_winding().size()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing excitation for winding index: " + std::to_string(windingIndex));
        }
        
        auto& excitation = operatingPoint.get_excitations_per_winding()[windingIndex];
        
        if (!excitation.get_voltage()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing voltage in excitation for winding: " + coil.get_functional_description()[windingIndex].get_name());
        }
        
        if (!excitation.get_voltage()->get_processed()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Voltage is not processed for winding: " + coil.get_functional_description()[windingIndex].get_name());
        }
        
        auto rmsVoltage = excitation.get_voltage()->get_processed()->get_rms();
        if (!rmsVoltage) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing RMS voltage value for winding: " + coil.get_functional_description()[windingIndex].get_name());
        }
        
        voltageRmsPerWinding[coil.get_functional_description()[windingIndex].get_name()] = rmsVoltage.value();
    }

    return calculate_capacitance_with_voltages(coil, voltageRmsPerWinding, core, frequency, coreElectricalReference);
}

StrayCapacitanceOutput StrayCapacitance::calculate_capacitance_with_voltages(Coil coil, std::map<std::string, double> voltageRmsPerWinding, std::optional<Core> core, std::optional<double> frequency, std::optional<CoreElectricalReference> coreElectricalReference) {
    // ABT #3574: the capacitances of the sections the turns climb through round the column, averaged. The outputs per turn are
    // given for the crossings the coil is drawn with: an opening crossing is no conductor and has no capacitance.
    if (coil.has_opening_crossings()) {
        const auto crossings = coil.get_turns_description().value();
        std::vector<StrayCapacitanceOutput> outputs;
        std::set<std::string> methodsUsed;
        for (double fraction : Coil::azimuthSamples) {
            outputs.push_back(calculate_capacitance_with_voltages(coil.section_at_azimuth(fraction).coil, voltageRmsPerWinding, core, frequency, coreElectricalReference));
            methodsUsed.insert(_methodsUsed.begin(), _methodsUsed.end());
        }
        _methodsUsed.clear();
        _methodsUsed.insert(methodsUsed.begin(), methodsUsed.end());
        auto average = [&](auto get) {
            std::vector<std::remove_cvref_t<decltype(get(outputs.front()).value())>> values;
            for (const auto& output : outputs) {
                values.push_back(get(output).value());
            }
            return average_over_sections(values);
        };
        auto with_opening_crossings = [&](std::map<std::string, std::map<std::string, double>> valuePerTurns) {
            for (const auto& first : crossings) {
                for (const auto& second : crossings) {
                    valuePerTurns[first.get_name()].try_emplace(second.get_name(), 0.0);
                }
            }
            return valuePerTurns;
        };
        const auto capacitanceAmongWindings = average([](const auto& output) { return output.get_capacitance_among_windings(); });
        auto averagedOutput = calculate_voltages_per_turn(coil, voltageRmsPerWinding);
        averagedOutput.set_capacitance_among_windings(capacitanceAmongWindings);
        averagedOutput.set_capacitance_among_turns(with_opening_crossings(average([](const auto& output) { return output.get_capacitance_among_turns(); })));
        averagedOutput.set_electric_energy_among_turns(with_opening_crossings(average([](const auto& output) { return output.get_electric_energy_among_turns(); })));
        averagedOutput.set_voltage_drop_among_turns(with_opening_crossings(average([](const auto& output) { return output.get_voltage_drop_among_turns(); })));
        // The matrix of a winding pair is a function of the pair's inter-winding capacitance and turns ratio alone
        // (calculate_capacitance_matrix_between_windings), so it is built from the AVERAGED capacitance, as the six-capacitor
        // network and the Maxwell matrix are, not averaged matrix by matrix: a section in which the pair has no neighbouring
        // turns builds no matrix (the through-core path has no three-input multipole), and the pair is still coupled through
        // the sections where it has. A pair with neighbouring turns in no section has no matrix, as on a coil without
        // opening crossings.
        std::vector<std::map<std::string, std::map<std::string, ScalarMatrixAtFrequency>>> matricesPerSection;
        for (const auto& output : outputs) {
            matricesPerSection.push_back(output.get_capacitance_matrix().value());
        }
        require_same_entries_in_every_section(matricesPerSection);
        auto capacitanceMatrix = matricesPerSection.front();
        for (auto& [firstWindingName, matrices] : capacitanceMatrix) {
            std::vector<std::map<std::string, ScalarMatrixAtFrequency>> rowPerSection;
            for (const auto& ofSection : matricesPerSection) {
                rowPerSection.push_back(ofSection.at(firstWindingName));
            }
            require_same_entries_in_every_section(rowPerSection);
            for (auto& [secondWindingName, matrix] : matrices) {
                const bool builtInSomeSection = std::any_of(rowPerSection.begin(), rowPerSection.end(), [&](const auto& row) {
                    return !row.at(secondWindingName).get_magnitude().empty();
                });
                if (!builtInSomeSection) {
                    continue;
                }
                // The same orientation as the single-section loop: the winding earlier in the functional description first.
                const size_t firstIndex = coil.get_winding_index_by_name(firstWindingName);
                const size_t secondIndex = coil.get_winding_index_by_name(secondWindingName);
                const auto& windings = coil.get_functional_description();
                const double relativeTurnsRatio = static_cast<double>(windings[std::min(firstIndex, secondIndex)].get_number_turns()) /
                                                  windings[std::max(firstIndex, secondIndex)].get_number_turns();
                matrix = calculate_capacitance_matrix_between_windings(capacitanceAmongWindings.at(firstWindingName).at(secondWindingName), relativeTurnsRatio);
            }
        }
        averagedOutput.set_capacitance_matrix(capacitanceMatrix);
        averagedOutput.set_maxwell_capacitance_matrix(calculate_maxwell_capacitance_matrix(coil, capacitanceAmongWindings));
        auto sixCapacitors = outputs.front().get_six_capacitor_network_per_winding().value();
        auto tripoles = outputs.front().get_tripole_capacitance_per_winding().value();
        for (auto& [firstWindingName, networks] : sixCapacitors) {
            for (auto& [secondWindingName, network] : networks) {
                const auto found = capacitanceAmongWindings.at(firstWindingName).find(secondWindingName);
                const double between = found != capacitanceAmongWindings.at(firstWindingName).end() ? found->second : capacitanceAmongWindings.at(secondWindingName).at(firstWindingName);
                network = calculate_six_capacitor_network(between);
            }
        }
        for (auto& [firstWindingName, networks] : tripoles) {
            for (auto& [secondWindingName, tripole] : networks) {
                std::vector<double> c1, c2, c3;
                for (const auto& output : outputs) {
                    const auto ofSection = output.get_tripole_capacitance_per_winding()->at(firstWindingName).at(secondWindingName);
                    c1.push_back(ofSection.get_c1());
                    c2.push_back(ofSection.get_c2());
                    c3.push_back(ofSection.get_c3());
                }
                tripole.set_c1(average_over_sections(c1));
                tripole.set_c2(average_over_sections(c2));
                tripole.set_c3(average_over_sections(c3));
            }
        }
        averagedOutput.set_six_capacitor_network_per_winding(sixCapacitors);
        averagedOutput.set_tripole_capacitance_per_winding(tripoles);
        averagedOutput.set_origin(ResultOrigin::SIMULATION);
        std::string used;
        for (const auto& name : _methodsUsed) {
            used += (used.empty() ? "" : "+") + name;
        }
        averagedOutput.set_method_used(used.empty() ? _model->methodName : used);
        return averagedOutput;
    }

    complete_turn_geometry(coil);
    // Per-call, not per-object: the same StrayCapacitance is reused across magnetics (the SPICE
    // export calls it twice, once to estimate resonance and once refined), and a stale entry would
    // report a model that ran for a previous coil.
    _methodsUsed.clear();
    std::map<std::pair<size_t, size_t>, double> electricEnergyBetweenTurnsMap;
    std::map<std::pair<size_t, size_t>, double> voltageDropBetweenTurnsMap;
    std::map<std::string, std::map<std::string, ScalarMatrixAtFrequency>> capacitanceMatrix;
    std::map<std::string, std::map<std::string, SixCapacitorNetworkPerWinding>> sixCapacitorNetworkPerWinding;
    std::map<std::string, std::map<std::string, TripoleCapacitancePerWinding>> tripoleCapacitancePerWinding;

    auto capacitanceAmongTurns = calculate_capacitance_among_turns(coil);

    auto strayCapacitanceOutput = StrayCapacitance::calculate_voltages_per_turn(coil, voltageRmsPerWinding);
    auto voltagesPerTurn = strayCapacitanceOutput.get_voltage_per_turn().value();
    const auto voltageDividerStartPerTurn = strayCapacitanceOutput.get_voltage_divider_start_per_turn().value();
    const auto voltageDividerEndPerTurn = strayCapacitanceOutput.get_voltage_divider_end_per_turn().value();
    // ABT #1167: nullopt = the core floats (charge-balanced node), which is what an absent
    // reference means and what every result before this ticket assumed. A value means the core
    // is bonded and HELD there, which both fixes the self term's core potential and diverts the
    // inter-winding through-core path to the reference (so that term disappears from the pair).
    auto fixedCorePotential = resolve_core_reference_potential(coil, coreElectricalReference, strayCapacitanceOutput, voltageRmsPerWinding);
    // The turn-to-core elements are geometry (and frequency, through the image factor): they do not
    // depend on the per-turn potentials nor on the V3 offset converged below. Build them ONCE here,
    // not once per winding pair per V3 iteration, and let the loop only re-weight them -- the energy
    // sums are bit-identical either way, the cost is not.
    std::vector<double> turnCoreElements;
    std::vector<Turn> turnsFacingCore;
    if (core) {
        turnCoreElements = turn_to_core_elements(coil, core.value(), frequency);
        turnsFacingCore = coil.get_turns_description().value();
    }
    auto windings = coil.get_functional_description();
    std::map<std::pair<std::string, std::string>, double> capacitanceMapPerWindings;
    for (auto firstWinding : windings) {
        auto firstWindingName = firstWinding.get_name();
        auto turnsInFirstWinding = coil.get_turns_indexes_by_winding(firstWindingName);
        for (auto secondWinding : windings) {
            auto secondWindingName = secondWinding.get_name();
            auto windingsKey = std::make_pair(firstWindingName, secondWindingName);
            if (capacitanceMapPerWindings.contains(windingsKey) || capacitanceMapPerWindings.contains(std::make_pair(secondWindingName, firstWindingName))) {
                continue;
            }


            // ABT #1166: the gap classification is pure geometry -- the gapping, the columns and
            // where the two windings sit relative to the gap plane -- so it is the same on every
            // V3 iteration and for every turn pair. Computed once per winding pair, here.
            StrayCapacitance::ThroughCoreGapSplit gapSplit;
            if (core && firstWindingName != secondWindingName) {
                gapSplit = core_gap_topology(core.value(), coil, &turnsFacingCore,
                                             firstWindingName, secondWindingName);
            }

            double V3 = 0;
            double V3calculated = 0;
            bool firstConvergenceIteration = true;

            double energyInBetweenTheseWindings = 0;
            double voltageDropBetweenWindings = 0;
            double relativeTurnsRatio = 0;
            ScalarMatrixAtFrequency capacitanceMatrixBetweenWindings;
            while (firstConvergenceIteration || fabs(V3 - V3calculated) > 0.001 * std::max(fabs(V3), std::numeric_limits<double>::min())) {
                firstConvergenceIteration = false;
                energyInBetweenTheseWindings = 0;
                V3 = V3calculated;
                // double C0 = 0;
                auto turnsInSecondWinding = coil.get_turns_indexes_by_winding(secondWindingName);
                bool windingAreNotAdjacent = true;
                std::set<std::pair<size_t, size_t>> turnsCombinations;
                for (auto turnInFirstWinding : turnsInFirstWinding) {

                    auto firstTurnVoltage = voltagesPerTurn[turnInFirstWinding];
                    for (auto turnInSecondWinding : turnsInSecondWinding) {

                        auto secondTurnVoltage = voltagesPerTurn[turnInSecondWinding];
                        if (firstWindingName != secondWindingName) {
                            secondTurnVoltage = -secondTurnVoltage;
                        }
                        auto turnsKey = std::make_pair(turnInFirstWinding, turnInSecondWinding);
                        auto inverseTurnsKey = std::make_pair(turnInSecondWinding, turnInFirstWinding);

                        if (turnsCombinations.contains(turnsKey) || turnsCombinations.contains(inverseTurnsKey)) {
                            continue;
                        }
                        turnsCombinations.insert(turnsKey);
                        if (capacitanceAmongTurns.contains(turnsKey)) {
                            windingAreNotAdjacent = false;
                            double voltageDropAmongTurns = V3 + firstTurnVoltage - secondTurnVoltage;
                            double energyBetweenTurns = 0.5 * capacitanceAmongTurns[turnsKey] * pow(voltageDropAmongTurns, 2);
                            if (firstWindingName != secondWindingName) {
                                // ABT #3681: along the pair the difference is not constant. The first turn falls by its span
                                // V1/N1 and the second, negated, rises by V2/N2, so the difference ramps by their sum about
                                // the centre drop above and adds the mean square of that ramp, delta^2/12. Two turns of one
                                // winding fall side by side (equal spans), so for them the term is zero.
                                const double rampDifference =
                                    voltageRmsPerWinding.at(firstWindingName) * (voltageDividerStartPerTurn[turnInFirstWinding] - voltageDividerEndPerTurn[turnInFirstWinding]) +
                                    voltageRmsPerWinding.at(secondWindingName) * (voltageDividerStartPerTurn[turnInSecondWinding] - voltageDividerEndPerTurn[turnInSecondWinding]);
                                energyBetweenTurns += 0.5 * capacitanceAmongTurns[turnsKey] * rampDifference * rampDifference / 12;
                            }
                            energyInBetweenTheseWindings += energyBetweenTurns;
                            electricEnergyBetweenTurnsMap[turnsKey] = energyBetweenTurns;
                            voltageDropBetweenTurnsMap[turnsKey] = voltageDropAmongTurns;

                            if (std::isnan(energyInBetweenTheseWindings)) {
                                // ABT #395: say WHICH pair and WHICH factor, so a NaN arriving by a
                                // route the capacitance guard does not cover is still localisable
                                // instead of being an anonymous failure of the whole export.
                                throw NaNResultException(
                                    "Energy cannot be nan: turns " + std::to_string(turnInFirstWinding) + " (" +
                                    firstWindingName + ", " + std::to_string(firstTurnVoltage) + " V) and " +
                                    std::to_string(turnInSecondWinding) + " (" + secondWindingName + ", " +
                                    std::to_string(secondTurnVoltage) + " V) have capacitance " +
                                    std::to_string(capacitanceAmongTurns[turnsKey]) + " F across a voltage drop of " +
                                    std::to_string(voltageDropAmongTurns) + " V");
                            }
                        }
                    }
                }
                // ABT #848: a winding's self-capacitance is chain PLUS core. The pair sum
                // above only carries the turn-to-turn chain, which SHRINKS with turn count
                // (adjacent turns differ by V/(N-1)); the turn-to-core elements against the
                // floating core GROW with it, and on toroids they dominate — without them
                // the self term came out ~50-100x low against 107 measured WE chokes
                // (near-zero for single-layer windings). Same energy method and per-turn
                // elements as the through-core inter-winding path below.
                if (core) {
                    if (firstWindingName == secondWindingName) {
                        energyInBetweenTheseWindings += winding_to_core_self_energy_from_elements(
                            turnsFacingCore, turnCoreElements, firstWindingName, voltagesPerTurn, fixedCorePotential);
                        // ABT #3675: along one turn the potential itself falls by V/N (start to end divider), so against
                        // the core each turn also stores the energy of that spread about its centre, 1/2 c (V/N)^2 / 12
                        // (the mean square of a linear ramp about its mean). Zero for a turn-to-turn pair, whose two
                        // ramps run side by side at a constant difference.
                        const double windingVoltage = voltageRmsPerWinding.at(firstWindingName);
                        for (size_t turnIndex = 0; turnIndex < turnsFacingCore.size(); ++turnIndex) {
                            if (turnsFacingCore[turnIndex].get_winding() != firstWindingName) {
                                continue;
                            }
                            const double turnSpan = windingVoltage * (voltageDividerStartPerTurn[turnIndex] - voltageDividerEndPerTurn[turnIndex]);
                            energyInBetweenTheseWindings += 0.5 * turnCoreElements[turnIndex] * turnSpan * turnSpan / 12;
                        }
                    }
                    // ABT #1165: the turn -> core -> turn path between two DIFFERENT windings
                    // exists whether or not they have adjacent turns. It used to be computed
                    // only when they had none (the separated-winding CMC), so every concentric
                    // or contiguous transformer pair on a bobbin was reported with its direct
                    // turn-to-turn coupling alone -- although the outer winding still faces the
                    // yokes and flanges that #948 made the model count, and its displacement
                    // current still returns through the core to the other winding. Folding the
                    // ENERGY into the same sum as the turn-to-turn pairs (rather than reducing a
                    // second capacitance against a second voltage) makes the separated case the
                    // special case of one path: there the turn-to-turn sum is simply empty.
                    //
                    // ABT #1167: unless the core is BONDED. A clip, strap or flux band returns
                    // the first winding's displacement current to the reference instead of
                    // letting it close through the core into the second winding, and each
                    // winding's turn-to-core elements become a defined shunt to that reference
                    // (already carried by the self term above, evaluated at the fixed potential).
                    // So a grounded or tied core diverts exactly the term #1165 adds.
                    else if (!fixedCorePotential) {
                        // ABT #1166: the gap classification is geometry, so it is the same on
                        // every V3 iteration; it is computed once per pair, outside the loop.
                        energyInBetweenTheseWindings += winding_pair_to_core_energy_from_elements(
                            turnsFacingCore, turnCoreElements, firstWindingName, secondWindingName, voltagesPerTurn, V3,
                            gapSplit);
                        // ABT #3681: as in the self term (#3675), each turn of either winding also stores the spread of its own
                        // ramp about its centre against the (constant) core potential, 1/2 c (V/N)^2 / 12, whichever body it faces.
                        for (size_t turnIndex = 0; turnIndex < turnsFacingCore.size(); ++turnIndex) {
                            const auto& windingName = turnsFacingCore[turnIndex].get_winding();
                            if (windingName != firstWindingName && windingName != secondWindingName) {
                                continue;
                            }
                            const double turnSpan = voltageRmsPerWinding.at(windingName) * (voltageDividerStartPerTurn[turnIndex] - voltageDividerEndPerTurn[turnIndex]);
                            energyInBetweenTheseWindings += 0.5 * turnCoreElements[turnIndex] * turnSpan * turnSpan / 12;
                        }
                    }
                }

                // ABT #3675: the energy is reduced against the TERMINAL voltages: the first winding's start terminal (its
                // full voltage) and the second's, negated, or for a winding with itself its own end terminal (0). The turn
                // centres no longer reach the terminals (calculate_voltages_per_turn), so their extremes are not them.
                const double firstTerminalVoltage = voltageRmsPerWinding.at(firstWindingName);
                const double secondTerminalVoltage = firstWindingName == secondWindingName ? 0.0 : -voltageRmsPerWinding.at(secondWindingName);
                voltageDropBetweenWindings = firstTerminalVoltage - secondTerminalVoltage + V3;
                if (windingAreNotAdjacent && firstWindingName == secondWindingName) {
                    // A winding none of whose turns neighbours another turn of the same winding (a single-turn winding,
                    // or one the winder has scattered, as most transformer secondaries): no turn-to-turn chain, but its
                    // turns still face the core at different potentials. ABT #2741: that energy, folded in above, is
                    // its self-capacitance; it used to be dropped and the winding reported at exactly 0.
                    capacitanceMapPerWindings[windingsKey] = voltageDropBetweenWindings > 0 ? energyInBetweenTheseWindings * 2 / pow(voltageDropBetweenWindings, 2) : 0;
                    continue;
                }

                if (windingAreNotAdjacent) {
                    // No turn of the first winding is adjacent to any turn of the second, so
                    // there is no direct turn-to-turn capacitive path between them (the
                    // separated-winding CMC case: the two windings sit on opposite arcs of the
                    // toroid). Everything the pair has is the through-core energy folded in
                    // above, and it is reduced against the same terminal voltage below. There is
                    // no three-input multipole to solve -- the six-capacitor representation
                    // describes a DIRECT two-port coupling -- so the common-mode offset V3 stays
                    // at 0 and no capacitance matrix is built for this pair, exactly as before.
                    if (energyInBetweenTheseWindings == 0) {
                        capacitanceMapPerWindings[windingsKey] = 0;
                    }
                    else if (voltageDropBetweenWindings == 0) {
                        throw NaNResultException("Nonzero through-core energy with zero voltage drop between windings '"
                                                 + firstWindingName + "' and '" + secondWindingName + "'");
                    }
                    else {
                        capacitanceMapPerWindings[windingsKey] = energyInBetweenTheseWindings * 2 / pow(voltageDropBetweenWindings, 2);
                    }
                    continue;
                }

                relativeTurnsRatio = static_cast<double>(firstWinding.get_number_turns()) / secondWinding.get_number_turns(); 
                capacitanceMatrixBetweenWindings = calculate_capacitance_matrix_between_windings(energyInBetweenTheseWindings, voltageDropBetweenWindings, relativeTurnsRatio);
                if (firstWindingName != secondWindingName) {
                    V3calculated = fabs(-(resolve_dimensional_values(capacitanceMatrixBetweenWindings.get_mutable_magnitude()["1"]["3"]) * firstTerminalVoltage + resolve_dimensional_values(capacitanceMatrixBetweenWindings.get_mutable_magnitude()["2"]["3"]) * fabs(secondTerminalVoltage)) / resolve_dimensional_values(capacitanceMatrixBetweenWindings.get_mutable_magnitude()["3"]["3"]));
                }
                // ABT #278: a single-turn winding has no intra-winding turn pairs, so its
                // self-capacitance term has zero energy AND zero voltage drop — the formula's 0/0
                // produced NaN (found by the example battery on the 1-turn current-sense primary).
                // Zero energy means zero capacitance exactly, whatever the voltage drop; a nonzero
                // energy with no voltage drop is inconsistent and must fail loudly, not divide.
                if (energyInBetweenTheseWindings == 0) {
                    capacitanceMapPerWindings[windingsKey] = 0;
                }
                else if (voltageDropBetweenWindings == 0) {
                    throw NaNResultException("Nonzero inter-turn energy with zero voltage drop between windings '"
                                             + firstWindingName + "' and '" + secondWindingName + "'");
                }
                else {
                    capacitanceMapPerWindings[windingsKey] = energyInBetweenTheseWindings * 2 / pow(voltageDropBetweenWindings, 2);
                }
            }
            capacitanceMatrix[firstWindingName][secondWindingName] = capacitanceMatrixBetweenWindings;
            capacitanceMatrix[secondWindingName][firstWindingName] = capacitanceMatrixBetweenWindings;
            // 6-capacitor network + positive 3-capacitor (tripole/pi) model are derived below, once
            // the full positive self+inter capacitance map is available (the tripole needs BOTH
            // windings' self-capacitances, which are only complete after this loop).
        }
    }

    std::map<std::string, std::map<std::string, double>> staticCapacitanceMapPerWindings;
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        auto winding = windings[windingIndex];
        staticCapacitanceMapPerWindings[winding.get_name()] = std::map<std::string, double>();
    }

    for (size_t firstWindingIndex = 0; firstWindingIndex < windings.size(); ++firstWindingIndex) {
        auto firstWinding = windings[firstWindingIndex];
        for (size_t secondWindingIndex = 0; secondWindingIndex < windings.size(); ++secondWindingIndex) {
            auto secondWinding = windings[secondWindingIndex];
            auto windingsKey = std::make_pair(firstWinding.get_name(), secondWinding.get_name());
            if (!capacitanceMapPerWindings.contains(windingsKey)) {
                continue;
            }
            auto capacitance = capacitanceMapPerWindings[windingsKey];
            staticCapacitanceMapPerWindings[firstWinding.get_name()][secondWinding.get_name()] = capacitance;
            staticCapacitanceMapPerWindings[secondWinding.get_name()][firstWinding.get_name()] = capacitance;
        }
    }

    // Positive 3-capacitor (pi / tripole) model + canonical 6-capacitor network per winding PAIR,
    // now that the full positive self+inter capacitance map is known. The tripole is the measurable,
    // SPICE-friendly model (Lu/Zhu/Hui 2003; Coilcraft/OMICRON vendor models): C1 = self-capacitance
    // of the first winding, C2 = self of the second, C3 = the inter-winding capacitance — all
    // positive, straight from the energy method (the same values the SPICE export uses). The 6C is
    // the complete Biela/Kolar energy-equivalent (with its intrinsic negative self terms) built from
    // the inter-winding static capacitance.
    for (size_t i = 0; i < windings.size(); ++i) {
        std::string wi = windings[i].get_name();
        for (size_t j = i + 1; j < windings.size(); ++j) {
            std::string wj = windings[j].get_name();
            if (!staticCapacitanceMapPerWindings.contains(wi) || !staticCapacitanceMapPerWindings.at(wi).contains(wj)) {
                continue;
            }
            double cinter = staticCapacitanceMapPerWindings.at(wi).at(wj);
            double cselfI = staticCapacitanceMapPerWindings.at(wi).contains(wi) ? staticCapacitanceMapPerWindings.at(wi).at(wi) : 0.0;
            double cselfJ = staticCapacitanceMapPerWindings.at(wj).contains(wj) ? staticCapacitanceMapPerWindings.at(wj).at(wj) : 0.0;

            TripoleCapacitancePerWinding tripole;
            tripole.set_c1(cselfI);
            tripole.set_c2(cselfJ);
            tripole.set_c3(cinter);
            tripoleCapacitancePerWinding[wi][wj] = tripole;
            tripoleCapacitancePerWinding[wj][wi] = tripole;

            auto sixCap = calculate_six_capacitor_network(cinter);
            sixCapacitorNetworkPerWinding[wi][wj] = sixCap;
            sixCapacitorNetworkPerWinding[wj][wi] = sixCap;
        }
    }


    std::map<std::string, std::map<std::string, double>> electricEnergyAmongTurns;
    std::map<std::string, std::map<std::string, double>> voltageDropAmongTurns;
    std::map<std::string, std::map<std::string, double>> capacitanceAmongTurnsOutput;
    auto turns = coil.get_turns_description().value();
    for (size_t firstTurnIndex = 0; firstTurnIndex < turns.size(); ++firstTurnIndex) {
        auto firstTurnName = turns[firstTurnIndex].get_name();
        for (size_t secondTurnIndex = 0; secondTurnIndex < turns.size(); ++secondTurnIndex) {
        // for (size_t secondTurnIndex = firstTurnIndex + 1; secondTurnIndex < turns.size(); ++secondTurnIndex) {
            auto secondTurnName = turns[secondTurnIndex].get_name();
            auto turnsKey = std::make_pair(firstTurnIndex, secondTurnIndex);
            auto inverseTurnsKey = std::make_pair(secondTurnIndex, firstTurnIndex);
            
            // Electric energy - check both key directions
            if (electricEnergyBetweenTurnsMap.contains(turnsKey)) {
                electricEnergyAmongTurns[firstTurnName][secondTurnName] = electricEnergyBetweenTurnsMap[turnsKey];
            } else if (electricEnergyBetweenTurnsMap.contains(inverseTurnsKey)) {
                electricEnergyAmongTurns[firstTurnName][secondTurnName] = electricEnergyBetweenTurnsMap[inverseTurnsKey];
            } else {
                electricEnergyAmongTurns[firstTurnName][secondTurnName] = 0;
            }
            
            // Voltage drop - check both key directions (with sign flip for inverse)
            if (voltageDropBetweenTurnsMap.contains(turnsKey)) {
                voltageDropAmongTurns[firstTurnName][secondTurnName] = voltageDropBetweenTurnsMap[turnsKey];
            } else if (voltageDropBetweenTurnsMap.contains(inverseTurnsKey)) {
                // For inverse key, negate the voltage drop (V_ab = -V_ba)
                voltageDropAmongTurns[firstTurnName][secondTurnName] = -voltageDropBetweenTurnsMap[inverseTurnsKey];
            } else {
                voltageDropAmongTurns[firstTurnName][secondTurnName] = 0;
            }
            
            // Capacitance - check both key directions (capacitance is symmetric)
            if (capacitanceAmongTurns.contains(turnsKey)) {
                capacitanceAmongTurnsOutput[firstTurnName][secondTurnName] = capacitanceAmongTurns[turnsKey];
            } else if (capacitanceAmongTurns.contains(inverseTurnsKey)) {
                capacitanceAmongTurnsOutput[firstTurnName][secondTurnName] = capacitanceAmongTurns[inverseTurnsKey];
            } else {
                capacitanceAmongTurnsOutput[firstTurnName][secondTurnName] = 0;
            }
        }
    }

    strayCapacitanceOutput.set_capacitance_among_turns(capacitanceAmongTurnsOutput);
    strayCapacitanceOutput.set_capacitance_among_windings(staticCapacitanceMapPerWindings);
    strayCapacitanceOutput.set_electric_energy_among_turns(electricEnergyAmongTurns);
    strayCapacitanceOutput.set_voltage_drop_among_turns(voltageDropAmongTurns);
    strayCapacitanceOutput.set_maxwell_capacitance_matrix(calculate_maxwell_capacitance_matrix(coil, staticCapacitanceMapPerWindings));
    strayCapacitanceOutput.set_capacitance_matrix(capacitanceMatrix);
    strayCapacitanceOutput.set_six_capacitor_network_per_winding(sixCapacitorNetworkPerWinding);
    strayCapacitanceOutput.set_tripole_capacitance_per_winding(tripoleCapacitancePerWinding);
    strayCapacitanceOutput.set_origin(ResultOrigin::SIMULATION);
    // The method the caller ASKED for is _model->methodName; what actually ran is what the
    // dispatch recorded. They differ whenever a pair involves a flat conductor, and a winding can
    // legitimately use both. Naming every model that contributed is the only honest answer for a
    // mixed winding, and it costs nothing to read (ABT #950).
    if (_methodsUsed.empty()) {
        strayCapacitanceOutput.set_method_used(_model->methodName);
    }
    else {
        std::string used;
        for (const auto& name : _methodsUsed) {
            used += (used.empty() ? "" : "+") + name;
        }
        strayCapacitanceOutput.set_method_used(used);
    }

    return strayCapacitanceOutput;
}


std::vector<ScalarMatrixAtFrequency> StrayCapacitance::calculate_maxwell_capacitance_matrix(Coil coil, std::map<std::string, std::map<std::string, double>> capacitanceAmongWindings) {
    ScalarMatrixAtFrequency scalarMatrixAtFrequency;
    scalarMatrixAtFrequency.set_frequency(0);  // Static result

    auto windings = coil.get_functional_description();

    for (auto firstWinding : windings) {
        std::string firstWindingName = firstWinding.get_name();
        double capacitanceSum = 0;
        for (auto secondWinding : windings) {
            std::string secondWindingName = secondWinding.get_name();
            if (capacitanceAmongWindings.contains(firstWindingName)) {
                if (capacitanceAmongWindings[firstWindingName].contains(secondWindingName)) {
                    auto capacitance = capacitanceAmongWindings[firstWindingName][secondWindingName];
                    capacitanceSum += capacitance;
                    if (firstWindingName != secondWindingName) {
                        scalarMatrixAtFrequency.get_mutable_magnitude()[firstWindingName][secondWindingName].set_nominal(-capacitance);
                        scalarMatrixAtFrequency.get_mutable_magnitude()[secondWindingName][firstWindingName].set_nominal(-capacitance);
                    }
                }
            }
            else {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Old code, this should not happen");
            }
        }
        scalarMatrixAtFrequency.get_mutable_magnitude()[firstWindingName][firstWindingName].set_nominal(capacitanceSum);
    }

    return {scalarMatrixAtFrequency};
}


double capacitance_turn_to_turn(double turnDiameter, double wireRadius, double centerSeparation) {
    // According to https://sci-hub.st/https://ieeexplore.ieee.org/document/793378
    double epsilon0 = Constants().vacuumPermittivity;
    double ctt = pow(std::numbers::pi, 2) * turnDiameter * epsilon0 / log(centerSeparation / (2 * wireRadius) + sqrt(pow(centerSeparation / (2 * wireRadius), 2) - 1));
    return ctt;
}

double capacitance_turn_to_shield(double turnDiameter, double wireRadius, double distance) {
    // According to https://sci-hub.st/https://ieeexplore.ieee.org/document/793378
    double epsilon0 = Constants().vacuumPermittivity;
    double cts = 2 * pow(std::numbers::pi, 2) * turnDiameter * epsilon0 / log(distance / wireRadius + sqrt(pow(distance / wireRadius, 2) - 1));
    return cts;
}

double cab(double n, double ctt, double cts) {
    // Iterative ladder (ABT #346). The former n-2 recursion with exact
    // n==2 / n==3 base cases never terminated for n < 2 or non-integer n
    // (0-turn placeholder coils), and legitimately-huge turn counts (open
    // magnetic circuits needing tens of thousands of turns) exceeded the
    // WASM call-depth budget and killed the whole Magnetic Adviser.
    if (n < 2 || n != std::floor(n)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Stray capacitance ladder cab() needs an integer number of turns >= 2, got " + std::to_string(n));
    }
    bool even = std::fmod(n, 2) == 0;
    double value = even ? (ctt + cts / 2) : (ctt / 2 + cts / 2);
    for (double k = even ? 2 : 3; k < n; k += 2) {
        value = (value * ctt / 2) / (value + ctt / 2) + cts / 2;
    }
    return value;
}

double cas(double n, double ctt, double cts) {
    // Iterative ladder (ABT #346), same reasoning as cab().
    if (n < 1 || n != std::floor(n)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Stray capacitance ladder cas() needs an integer number of turns >= 1, got " + std::to_string(n));
    }
    double value = cts;
    for (double k = 1; k < n; k += 1) {
        value = (value * ctt) / (value + ctt) + cts;
    }
    return value;
}

double StrayCapacitanceOneLayer::calculate_capacitance(Coil coil, std::optional<Core> core) {
    // Baed on https://sci-hub.st/https://ieeexplore.ieee.org/document/793378
    double numberTurns = coil.get_functional_description()[0].get_number_turns();
    auto wireRadius = coil.resolve_wire(0).get_maximum_conducting_width() / 2;
    double columnThickness = coil.resolve_bobbin().get_processed_description()->get_column_thickness();
    double distanceTurnsToCore = columnThickness + coil.resolve_wire(0).get_maximum_outer_width() / 2;

    // ABT #846: capacitance_turn_to_turn / capacitance_turn_to_shield are the textbook
    // per-unit-length forms (pi*e0/acosh, 2*pi*e0/acosh) times pi*turnDiameter, so the
    // parameter must be a DIAMETER — the turn length is then pi*D. column_width is the
    // column RADIUS (Bobbin sets it to coreColumn.width/2 + columnThickness), so the turn
    // wraps at radius (column_width + wireRadius) and its diameter is twice that. The old
    // code passed the CIRCUMFERENCE 2*pi*(column_width + wireRadius), making every
    // capacitance pi times too large (verified against Medhurst's 1947 solenoid data).
    double turnDiameter = 2 * (coil.resolve_bobbin().get_processed_description()->get_column_width().value() + wireRadius);

    // A toroid's winding window is ROUND; its turn does not circle a round column but wraps
    // the core CROSS-SECTION — length 2*(radialThickness + height) plus the rounding of the
    // four corners at radius (columnThickness + wireRadius). The core height never enters
    // the bobbin's column data, so this needs the core itself (ABT #845/#846).
    bool toroidal = coil.resolve_bobbin().get_winding_window_shape(0) == WindingWindowShape::ROUND;
    if (toroidal && numberTurns > 1) {
        // The toroid model below is only correct with the core's cross-section: the bobbin
        // column carries no height, so without the core the turn length would silently fall
        // back to the column-based circle — neither the old behaviour nor the new one.
        // Require it loudly instead of guessing (the optional default serves non-toroids).
        if (!core || !core->get_processed_description()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "StrayCapacitanceOneLayer needs the processed core for a toroidal coil: the "
                "turn wraps the core cross-section (width and height), which the bobbin's "
                "column data cannot provide. Pass the core, or process its description first.");
        }
        auto column = core->get_processed_description()->get_columns().at(0);
        double turnLength = 2 * (column.get_width() + column.get_depth()) + 2 * std::numbers::pi * (columnThickness + wireRadius);
        turnDiameter = turnLength / std::numbers::pi;
    }
    double centerSeparation = coil.resolve_wire(0).get_maximum_outer_width();
    if (coil.get_turns_description()) {
        if (coil.get_turns_description().value().size() > 1) {
            auto firstTurn = coil.get_turns_description().value()[0];
            auto secondTurn = coil.get_turns_description().value()[1];
            centerSeparation = sqrt(pow(firstTurn.get_coordinates()[0] - secondTurn.get_coordinates()[0], 2) + pow(firstTurn.get_coordinates()[1] - secondTurn.get_coordinates()[1], 2));
        }
    }

    // The two building blocks are cylinder-to-cylinder / cylinder-to-plane
    // capacitances, C ~ 1/acosh(x), valid only for x > 1 (conductors not touching):
    //   turn-to-turn:   x = centerSeparation / (2*wireRadius)
    //   turn-to-shield: x = distanceTurnsToCore / wireRadius
    // x -> 1 is the contact singularity (acosh(1)=0 => C=inf => the cas/cab
    // recursion produces NaN). This happens for a flat/planar conductor (whose
    // half-WIDTH is used as "wireRadius" while the stacking pitch is the thin
    // dimension) and for thick round Grade-1 wire flush to the core (proportionally
    // thin coating + zero bobbin column thickness => distanceTurnsToCore == wireRadius).
    // In those degenerate cases this fast single-layer round-wire approximation is
    // outside its validity domain, so defer to the full StrayCapacitance model
    // (parallel-plate for planar, Albach for round) which is finite and wire-type aware.
    // The 1.001 margin matches the acosh-domain guard the Albach/Koch models use and
    // also avoids the near-singular huge-but-finite value just above contact.
    constexpr double acoshDomainFloor = 1.001;
    auto wireType = coil.resolve_wire(0).get_type();
    bool roundLike = (wireType == WireType::ROUND || wireType == WireType::LITZ);
    double turnToTurnArg = centerSeparation / (2 * wireRadius);
    double turnToShieldArg = distanceTurnsToCore / wireRadius;
    if (!roundLike || turnToTurnArg <= acoshDomainFloor || turnToShieldArg <= acoshDomainFloor) {
        auto capacitanceAmongWindings = StrayCapacitance().calculate_capacitance(coil).get_capacitance_among_windings().value();
        auto firstWindingName = coil.get_functional_description()[0].get_name();
        return capacitanceAmongWindings[firstWindingName][firstWindingName];
    }

    double ctt = capacitance_turn_to_turn(turnDiameter, wireRadius, centerSeparation);
    double cts = capacitance_turn_to_shield(turnDiameter, wireRadius, distanceTurnsToCore);

    // ABT #845: the cas/cab ladder models a GROUNDED shield, which screens distant turns and
    // makes the result converge to the fixed point sqrt(cts*ctt), independent of turn count
    // above ~15 turns. A magnetic core has no terminal: it is a FLOATING conductor that
    // settles at the potential where its displacement currents balance (Pasko, Kazimierczuk,
    // Grzesik, IEEE Trans. EMC 57(2), 2015). For a single-layer toroid with the standard
    // linear voltage distribution V_k = V*k/(N-1), charge balance puts the core at V/2 and
    // the stored energies reduce to two closed forms:
    //   turn-to-turn chain: (N-1) series gaps of V/(N-1) -> C_chain = ctt / (N-1)
    //   turn-to-core:       (1/2)*cts*Sum((k/(N-1) - 1/2)^2)*V^2 -> C_core ~ N*cts/12
    // The core term GROWS with N — measured WE common-mode chokes scale as C ~ N^+1.3 while
    // the grounded ladder scales as N^-0.05, resonating 3x high on many-turn parts and
    // parking a spurious low resonance on few-turn parts (ABT #845 has the data).
    //
    // N=1 deliberately falls through to the ladder below (which reduces to cts): the chain
    // term ctt/(N-1) is singular at one turn, and a single turn has no turn-to-turn chain
    // for the floating-core reduction to act on. The model discontinuity at N=2 is known
    // and intended — do not "fix" the guard to >= 1.
    if (toroidal && numberTurns > 1) {
        double capacitance = ctt / (numberTurns - 1) + numberTurns * cts / 12;
        if (std::isnan(capacitance)) {
            throw NaNResultException("capacitance cannot be NaN");
        }
        // Deliberately NO layers multiplier here (unlike the ladder path below): the
        // floating-core energy sum already counts every turn once, and on a multi-layer
        // toroid the outer layers sit FARTHER from the core, weakening — not multiplying —
        // their coupling. Applying the legacy x-layers heuristic doubled the capacitance of
        // the 110-turn T12.5/7.5/5 anchor (2 layers) and moved its self-resonance from the
        // measured ~180 kHz to 130 kHz; without it the single-layer form lands on the pin.
        return capacitance;
    }

    double C2;
    double casValue = cas(numberTurns, ctt, cts);

    if (std::isnan(casValue)) {
        throw NaNResultException("capacitance cannot be NaN");
    }

    if (numberTurns > 1) {
        double cabValue = cab(numberTurns, ctt, cts);
        C2 = 2 * cabValue * casValue / (4 * cabValue - casValue);
        double C1 = cabValue - cabValue * casValue / (4 * cabValue - casValue);

        C2 = C2 * 2;

        if (C1 > 1e-13) {
            C2 =  1.0 / (1.0 / C2 + 1.0 / C1);
        }

    }
    else {
        C2 = casValue;
    }


    auto capacitance = C2;
    if (coil.get_layers_description()) {
        capacitance *= coil.get_layers_by_winding_index(0).size();
    }

    return capacitance;
}


// ==================== The model's electrostatic energy, element by element ====================

std::vector<StrayCapacitance::ElectricEnergyElement> StrayCapacitance::calculate_electric_energy_elements(Coil coil, std::optional<Core> core, std::optional<double> frequency) {
    complete_turn_geometry(coil);
    if (!coil.get_turns_description()) {
        coil.wind();
    }
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("The coil could not be wound: it has no turns to place electric energy at");
    }
    auto turns = coil.get_turns_description().value();

    // The turn-to-turn pairs: exactly the pairs, halves and models calculate_capacitance_among_turns evaluates,
    // recorded by the dispatch as it evaluates them.
    std::vector<ElectricEnergyElement> elements;
    struct RecorderGuard {
        std::vector<ElectricEnergyElement>*& recorder;
        ~RecorderGuard() { recorder = nullptr; }
    } recorderGuard{_energyElementRecorder};
    _energyElementRecorder = &elements;
    calculate_capacitance_among_turns(coil);
    _energyElementRecorder = nullptr;

    if (!core) {
        return elements;
    }
    // The turn-to-core faces: the faces, screening, row pitches and image factor of turn_to_core_elements.
    auto wirePerWinding = coil.get_wires();
    auto [coreCoatingThickness, coreCoatingRelativePermittivity] = resolve_core_jacket(core.value());
    double imageFactor = frequency ? core_image_factor(core.value(), frequency.value()) : 1.0;
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        const auto& turn = turns[turnIndex];
        auto wire = wirePerWinding[coil.get_winding_index_by_name(turn.get_winding())];
        auto faceCapacitances = turn_to_core_face_capacitances(coil, core.value(), turn, wire, coreCoatingThickness, coreCoatingRelativePermittivity, turns);
        double conductingRadius = turn_to_core_equivalent_radius(wire);
        double wireCoatingThickness = wire.get_coating_thickness();
        double wireCoatingRelativePermittivity = get_wire_insulation_relative_permittivity(wire);
        double bobbinRelativePermittivity = 1.0;
        for (const auto& [face, capacitance] : faceCapacitances) {
            if (face.bobbinThickness > 0) {
                auto bobbin = coil.resolve_bobbin();
                bobbinRelativePermittivity = resolve_bobbin_wall_relative_permittivity(bobbin);
                break;
            }
        }
        for (const auto& [face, capacitance] : faceCapacitances) {
            ElectricEnergyElement element;
            element.kind = ElectricEnergyElement::Kind::CORE_FACE;
            element.firstTurnIndex = turnIndex;
            element.firstCentre = face.crossing;
            element.length = turn.get_length() * face.lengthFraction;
            element.capacitance = imageFactor * capacitance;
            element.inPlane = face.inPlane;
            element.surface = face.surface;
            element.conductingRadius = conductingRadius;
            // The stack of calculate_turn_to_core_capacitance, term by term.
            const double enamelTerm = wireCoatingRelativePermittivity > 0 ? wireCoatingThickness / wireCoatingRelativePermittivity : 0.0;
            const double coatingTerm = coreCoatingRelativePermittivity > 0 ? coreCoatingThickness / coreCoatingRelativePermittivity : 0.0;
            const double bobbinTerm = face.bobbinThickness > 0 ? face.bobbinThickness / bobbinRelativePermittivity : 0.0;
            element.airEquivalentGap = enamelTerm + std::max(0.0, face.airGap) + coatingTerm + bobbinTerm;
            element.realDistance = face.halfExtentTowardsSurface + std::max(0.0, face.airGap) + face.bobbinThickness + coreCoatingThickness;
            element.positivePitch = face.leftNeighbourPitch;
            element.negativePitch = face.rightNeighbourPitch;
            if (wire.get_type() == WireType::RECTANGULAR) {
                auto section = rectangular_conductor_section(wire, turn, face.surface);
                element.conductor = ElectricEnergyElement::Conductor::RECTANGULAR;
                element.conductingHalfAlong = section.halfAlong;
                element.conductingHalfNormal = section.halfNormal;
                element.conductingEdgeRadius = section.edgeRadius;
            }
            elements.push_back(element);
        }
    }
    return elements;
}

StrayCapacitance::ElectricEnergyDistribution StrayCapacitance::calculate_electric_energy_per_element(const std::vector<ElectricEnergyElement>& elements, Coil coil, std::optional<Core> core,
                                                                                                     const std::vector<std::complex<double>>& turnPotentials,
                                                                                                     std::optional<std::complex<double>> fixedCorePotential) {
    complete_turn_geometry(coil);
    if (!coil.get_turns_description()) {
        coil.wind();
    }
    auto turns = coil.get_turns_description().value();
    if (turnPotentials.size() != turns.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Electric energy per element: " + std::to_string(turnPotentials.size()) + " turn potentials for " +
            std::to_string(turns.size()) + " turns");
    }
    ElectricEnergyDistribution distribution;
    distribution.energyPerElement.assign(elements.size(), 0.0);

    // The core node(s) the faces end on.
    std::vector<size_t> faceIndexes;
    for (size_t elementIndex = 0; elementIndex < elements.size(); ++elementIndex) {
        if (elements[elementIndex].kind == ElectricEnergyElement::Kind::CORE_FACE) {
            faceIndexes.push_back(elementIndex);
        }
    }
    std::vector<size_t> bodyPerFace(faceIndexes.size(), 0);
    if (!faceIndexes.empty()) {
        if (!core) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Electric energy per element: turn-to-core elements were given without the core they end on");
        }
        if (fixedCorePotential) {
            distribution.corePotentialPerBody = {fixedCorePotential.value()};
        }
        else {
            auto windings = coil.get_functional_description();
            bool split = false;
            double gapCapacitance = 0;
            if (windings.size() == 2) {
                Core coreCopy = core.value();
                auto gapSplit = core_gap_topology(coreCopy, coil, &turns, windings[0].get_name(), windings[1].get_name());
                if (gapSplit.topology == ThroughCoreGapTopology::SPLIT_CORE_NODES) {
                    split = true;
                    gapCapacitance = gapSplit.gapCapacitance;
                }
            }
            if (split) {
                // The two core bodies of case C (ABT #1166), each winding on its own body, joined by Cgap: the
                // charge balance of through_core_split_core_energy, with complex potentials.
                double capacitanceFirstBody = 0;
                double capacitanceSecondBody = 0;
                std::complex<double> chargeFirstBody = 0;
                std::complex<double> chargeSecondBody = 0;
                for (size_t faceIndex = 0; faceIndex < faceIndexes.size(); ++faceIndex) {
                    const auto& element = elements[faceIndexes[faceIndex]];
                    bool onFirstBody = turns[element.firstTurnIndex].get_winding() == windings[0].get_name();
                    bodyPerFace[faceIndex] = onFirstBody ? 0 : 1;
                    if (onFirstBody) {
                        capacitanceFirstBody += element.capacitance;
                        chargeFirstBody += element.capacitance * turnPotentials[element.firstTurnIndex];
                    }
                    else {
                        capacitanceSecondBody += element.capacitance;
                        chargeSecondBody += element.capacitance * turnPotentials[element.firstTurnIndex];
                    }
                }
                if (!(capacitanceFirstBody > 0) || !(capacitanceSecondBody > 0) || !(gapCapacitance > 0)) {
                    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                        "The split-core path needs a positive turn-to-core capacitance on each core body and a positive gap capacitance");
                }
                double determinant = capacitanceFirstBody * capacitanceSecondBody + gapCapacitance * (capacitanceFirstBody + capacitanceSecondBody);
                std::complex<double> potentialFirstBody = (chargeFirstBody * (capacitanceSecondBody + gapCapacitance) + gapCapacitance * chargeSecondBody) / determinant;
                std::complex<double> potentialSecondBody = (chargeSecondBody * (capacitanceFirstBody + gapCapacitance) + gapCapacitance * chargeFirstBody) / determinant;
                distribution.corePotentialPerBody = {potentialFirstBody, potentialSecondBody};
                distribution.gapEnergy = 0.5 * gapCapacitance * std::norm(potentialFirstBody - potentialSecondBody);
            }
            else {
                double sumC = 0;
                std::complex<double> sumCV = 0;
                for (auto elementIndex : faceIndexes) {
                    sumC += elements[elementIndex].capacitance;
                    sumCV += elements[elementIndex].capacitance * turnPotentials[elements[elementIndex].firstTurnIndex];
                }
                if (!(sumC > 0)) {
                    throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT, "Electric energy per element: the turn-to-core elements add up to no capacitance");
                }
                distribution.corePotentialPerBody = {sumCV / sumC};
            }
        }
    }

    size_t faceCounter = 0;
    for (size_t elementIndex = 0; elementIndex < elements.size(); ++elementIndex) {
        const auto& element = elements[elementIndex];
        if (element.firstTurnIndex >= turns.size() || (element.kind != ElectricEnergyElement::Kind::CORE_FACE && element.secondTurnIndex >= turns.size())) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Electric energy per element: an element refers to a turn the coil does not have");
        }
        std::complex<double> drop;
        if (element.kind == ElectricEnergyElement::Kind::CORE_FACE) {
            drop = turnPotentials[element.firstTurnIndex] - distribution.corePotentialPerBody[distribution.corePotentialPerBody.size() == 1 ? 0 : bodyPerFace[faceCounter]];
            ++faceCounter;
        }
        else {
            drop = turnPotentials[element.firstTurnIndex] - turnPotentials[element.secondTurnIndex];
        }
        distribution.energyPerElement[elementIndex] = 0.5 * element.capacitance * std::norm(drop);
    }
    return distribution;
}

// ---- Sampling the elements' own fields ----

// Albach's flux tubes of a round pair, in the pair's local frame (x along the line of centres, origin at the
// midpoint, conductor centres at -+D/2 with D = 2R + g, R = r0 + delta). A tube leaves conductor 1 at angle phi,
// crosses its coating radially, runs straight (parallel to the line of centres) through the gap at
// y = R sin(phi), and crosses conductor 2's coating radially. Per unit length and for eps0 = 1 its capacitance is
//     dC = R cos(phi) dphi / (2 L R cos(phi) + s(phi)),   s(phi) = g/eps_g + 2R(1 - cos(phi)),
// with the coating as L R cos(phi), L = (delta/R + (delta/R)^2 / 2) / eps_c (ln(R/r0) to the second order Albach's
// closed form carries). Integrated over phi in (-pi/2, pi/2) it is Albach's 2 Y1.
struct AlbachTubeGeometry {
    double conductingRadius;
    double outerRadius;
    double coatingTerm;   // L
    double gap;
    double gapPermittivity;
    double coatingPermittivity;
};

static AlbachTubeGeometry albach_tube_geometry(const StrayCapacitance::ElectricEnergyElement& element) {
    if (!(element.conductingRadius > 0) || element.coatingThickness < 0 || !(element.coatingPermittivity > 0) || element.gap < 0 || !(element.gapPermittivity > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Round pair energy element with a non-physical geometry (radius, coating, gap or permittivities)");
    }
    AlbachTubeGeometry geometry;
    geometry.conductingRadius = element.conductingRadius;
    geometry.outerRadius = element.conductingRadius + element.coatingThickness;
    double ratio = element.coatingThickness / geometry.outerRadius;
    geometry.coatingTerm = (ratio + ratio * ratio / 2) / element.coatingPermittivity;
    geometry.gap = element.gap;
    geometry.gapPermittivity = element.gapPermittivity;
    geometry.coatingPermittivity = element.coatingPermittivity;
    if (!(geometry.gap > 0) && !(geometry.coatingTerm > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Round pair energy element of two bare conductors in contact: no field to sample");
    }
    return geometry;
}

static double albach_tube_density(const AlbachTubeGeometry& geometry, double phi) {
    double R = geometry.outerRadius;
    double cosine = std::cos(phi);
    return R * cosine / (2 * geometry.coatingTerm * R * cosine + geometry.gap / geometry.gapPermittivity + 2 * R * (1 - cosine));
}

// The tube capacitance (eps0 = 1) between phi0 and phi1, by the midpoint rule on subdivisions points.
static double albach_tube_capacitance(const AlbachTubeGeometry& geometry, double phi0, double phi1, size_t subdivisions) {
    double step = (phi1 - phi0) / static_cast<double>(subdivisions);
    double sum = 0;
    for (size_t index = 0; index < subdivisions; ++index) {
        sum += albach_tube_density(geometry, phi0 + (static_cast<double>(index) + 0.5) * step);
    }
    return sum * step;
}

// Bipolar description of a conductor (normalised radius 1) over the plane y = 0 at axis height H:
// x = a sin(sigma) / (cosh(tau) - cos(sigma)), y = a sinh(tau) / (cosh(tau) - cos(sigma)), a = sqrt(H^2 - 1),
// scale factor h = a / (cosh(tau) - cos(sigma)); the plane is tau = 0 and the conductor surface tau0 = acosh(H).
// The half x >= 0 is sigma in (0, pi), the half x < 0 sigma in (-pi, 0). One half's energy per unit length at a
// unit potential difference is (eps0 / 2) * integral of |grad phi|^2 h^2 dtau dsigma over it: for the isolated
// conductor phi = tau / tau0 and the integrand is the constant 1 / tau0^2; for a row of pitch p the
// charge-simulation potential of solve_conductor_row_over_plane, clipped to the half cell |x| <= p / 2 (the rest
// of the half plane is the neighbours' cells, which carry the same energy by periodicity).
struct CoreFaceSample {
    double x;       // along the plane, normalised to the radius
    double y;       // above the plane, normalised to the radius (air-equivalent geometry)
    double energy;  // J/m at a unit potential difference
};

static std::vector<CoreFaceSample> core_face_half_samples(double height, double period, int side, double spacing) {
    // spacing: the largest cell, normalised to the radius, a sample may stand for.
    static thread_local std::map<std::tuple<double, double, int, double>, std::vector<CoreFaceSample>> cache;
    auto key = std::make_tuple(height, period, side, spacing);
    if (auto it = cache.find(key); it != cache.end()) {
        return it->second;
    }
    const double vacuumPermittivity = Constants().vacuumPermittivity;
    const double focalDistance = std::sqrt(height * height - 1.0);
    const double surfaceTau = std::acosh(height);
    const bool isolated = std::isinf(period);
    const StrayCapacitance::ConductorRowOverPlaneSolution* solution = nullptr;
    if (!isolated) {
        // radius 1, axis height H, pitch p in normalised units: the same solution as the element's (the CSM is
        // solved in normalised lengths).
        solution = &StrayCapacitance::solve_conductor_row_over_plane(1.0, height, period);
    }
    auto toCartesian = [&](double tau, double sigma) {
        double denominator = std::cosh(tau) - std::cos(sigma);
        return std::array<double, 3>{focalDistance * std::sin(sigma) / denominator, focalDistance * std::sinh(tau) / denominator, focalDistance / denominator};
    };
    auto integrand = [&](double tau, double sigma, bool clipped) {
        if (isolated) {
            return 0.5 * vacuumPermittivity / (surfaceTau * surfaceTau);
        }
        auto point = toCartesian(tau, sigma);
        if (clipped && std::abs(point[0]) > period / 2) {
            return 0.0;
        }
        auto gradient = StrayCapacitance::conductor_row_over_plane_potential_gradient(*solution, point[0], point[1]);
        return 0.5 * vacuumPermittivity * (gradient[0] * gradient[0] + gradient[1] * gradient[1]) * point[2] * point[2];
    };

    struct Cell { double tau0, tau1, sigma0, sigma1; size_t depth; };
    const double sigmaLow = side > 0 ? 0.0 : -std::numbers::pi;
    const double sigmaHigh = side > 0 ? std::numbers::pi : 0.0;
    const size_t initialTau = 16;
    const size_t initialSigma = 32;
    std::vector<Cell> stack;
    double coarseTotal = 0;
    for (size_t i = 0; i < initialTau; ++i) {
        for (size_t j = 0; j < initialSigma; ++j) {
            Cell cell{surfaceTau * i / initialTau, surfaceTau * (i + 1) / initialTau,
                      sigmaLow + (sigmaHigh - sigmaLow) * j / initialSigma, sigmaLow + (sigmaHigh - sigmaLow) * (j + 1) / initialSigma, 0};
            coarseTotal += integrand((cell.tau0 + cell.tau1) / 2, (cell.sigma0 + cell.sigma1) / 2, true) * (cell.tau1 - cell.tau0) * (cell.sigma1 - cell.sigma0);
            stack.push_back(cell);
        }
    }
    // Refinement: a cell is split while it is larger than the spacing in the plane, or, down to a sixteenth of
    // it, while it straddles the half-cell boundary |x| = p / 2, unless the energy it holds is below 1e-9 of the half's (its samples then
    // carry that energy at their midpoint, a placement error of at most that share). The share sets the
    // resolution of the far field only; the energy is conserved exactly, whatever it is.
    const double negligibleShare = 1e-9;
    const size_t maximumDepth = 16;
    std::vector<CoreFaceSample> samples;
    while (!stack.empty()) {
        Cell cell = stack.back();
        stack.pop_back();
        double tauMid = (cell.tau0 + cell.tau1) / 2;
        double sigmaMid = (cell.sigma0 + cell.sigma1) / 2;
        auto middle = toCartesian(tauMid, sigmaMid);
        double area = (cell.tau1 - cell.tau0) * (cell.sigma1 - cell.sigma0);
        double energy = integrand(tauMid, sigmaMid, true) * area;
        double size = middle[2] * std::max(cell.tau1 - cell.tau0, cell.sigma1 - cell.sigma0);
        bool straddles = false;
        if (!isolated) {
            bool anyInside = false;
            bool anyOutside = false;
            for (double tau : {cell.tau0, cell.tau1}) {
                for (double sigma : {cell.sigma0, cell.sigma1}) {
                    if (tau == 0 && sigma == 0) {
                        anyOutside = true;  // the point at infinity
                        continue;
                    }
                    (std::abs(toCartesian(tau, sigma)[0]) > period / 2 ? anyOutside : anyInside) = true;
                }
            }
            straddles = anyInside && anyOutside;
        }
        // A straddling cell's midpoint may lie outside the half cell: judge it by the unclipped field there.
        double scale = straddles ? integrand(tauMid, sigmaMid, false) * area : energy;
        bool matters = scale > negligibleShare * coarseTotal;
        if (cell.depth < maximumDepth && matters && (size > spacing || (straddles && size > spacing / 16))) {
            double tauHalf = (cell.tau0 + cell.tau1) / 2;
            double sigmaHalf = (cell.sigma0 + cell.sigma1) / 2;
            stack.push_back({cell.tau0, tauHalf, cell.sigma0, sigmaHalf, cell.depth + 1});
            stack.push_back({tauHalf, cell.tau1, cell.sigma0, sigmaHalf, cell.depth + 1});
            stack.push_back({cell.tau0, tauHalf, sigmaHalf, cell.sigma1, cell.depth + 1});
            stack.push_back({tauHalf, cell.tau1, sigmaHalf, cell.sigma1, cell.depth + 1});
            continue;
        }
        if (energy > 0) {
            samples.push_back({middle[0], middle[1], energy});
        }
    }
    cache.emplace(key, samples);
    return samples;
}

// The same for a rectangular conductor (solve_rectangle_row_over_plane), lengths normalised to its half extent normal
// to the plane: the half x >= 0 (side > 0) or x < 0 of the cell |x| <= p / 2, from the plane up, in a quadtree of
// Cartesian cells. Each cell carries (eps0 / 2) |grad phi|^2 at its midpoint times its area (nothing inside the
// conductor). A cell is split while it is larger than the spacing, while it straddles the conductor's contour (down to
// a sixteenth of the spacing), or while it holds more than 1e-3 of the half's energy (the gap under the conductor and
// its corners), unless it holds less than 1e-6 of it. A straddling cell that is not split further is read on a 3 x 3
// grid inside it, its outside points only, so the field next to the copper is not lost to a midpoint inside it. The half's energy is known exactly, C' / 4 (the cell is
// symmetric): the field is cut off a box a few periods high (exp(-4 pi y / p) beyond it) or, for an isolated conductor,
// 50 conductor sizes out (the image dipole's energy beyond it is ~1e-3 of the total), and the caller's normalisation
// carries the remainder.
static std::vector<CoreFaceSample> rectangle_face_half_samples(const StrayCapacitance::RectangleRowOverPlaneSolution& solution, int side, double spacing) {
    static thread_local std::map<std::tuple<const void*, int, double>, std::vector<CoreFaceSample>> cache;
    auto key = std::make_tuple(static_cast<const void*>(&solution), side, spacing);
    if (auto it = cache.find(key); it != cache.end()) {
        return it->second;
    }
    const double vacuumPermittivity = Constants().vacuumPermittivity;
    const bool isolated = std::isinf(solution.period);
    const double size = solution.halfAlong + solution.bottomHeight + 2.0;
    const double width = isolated ? 50 * size : solution.period / 2;
    const double height = isolated ? 50 * size : solution.bottomHeight + 2.0 + 3 * solution.period;
    const double halfEnergy = solution.capacitancePerLength / 4;
    auto density = [&](double x, double y) {
        if (StrayCapacitance::rectangle_row_over_plane_inside(solution, x, y)) {
            return 0.0;
        }
        auto gradient = StrayCapacitance::rectangle_row_over_plane_potential_gradient(solution, x, y);
        return 0.5 * vacuumPermittivity * (gradient[0] * gradient[0] + gradient[1] * gradient[1]);
    };
    auto straddlesContour = [&](double x0, double x1, double y0, double y1) {
        bool anyInside = false, anyOutside = false;
        for (double x : {x0, x1, (x0 + x1) / 2}) {
            for (double y : {y0, y1, (y0 + y1) / 2}) {
                (StrayCapacitance::rectangle_row_over_plane_inside(solution, x, y) ? anyInside : anyOutside) = true;
            }
        }
        // A cell that holds a corner of the contour without any of its test points inside it.
        bool spansConductor = x0 < solution.halfAlong && x1 > -solution.halfAlong && y0 < solution.bottomHeight + 2.0 && y1 > solution.bottomHeight;
        return (anyInside && anyOutside) || (spansConductor && !anyInside);
    };
    struct Cell { double x0, x1, y0, y1; size_t depth; };
    const size_t initialCells = 32;
    const double xLow = side > 0 ? 0.0 : -width;
    const double xHigh = side > 0 ? width : 0.0;
    // Square starting cells, 32 along the box's longer side (a half cell of a tight row is tall and narrow: slivers
    // would be split down to the spacing along their long side and over-resolved along the short one).
    const double startSize = std::max(xHigh - xLow, height) / static_cast<double>(initialCells);
    const size_t columns = std::max<size_t>(1, static_cast<size_t>(std::ceil((xHigh - xLow) / startSize - 1e-9)));
    const size_t rows = std::max<size_t>(1, static_cast<size_t>(std::ceil(height / startSize - 1e-9)));
    std::vector<Cell> stack;
    for (size_t i = 0; i < columns; ++i) {
        for (size_t j = 0; j < rows; ++j) {
            stack.push_back({xLow + (xHigh - xLow) * i / columns, xLow + (xHigh - xLow) * (i + 1) / columns,
                             height * j / rows, height * (j + 1) / rows, 0});
        }
    }
    const double negligibleShare = 1e-6;
    const double resolvedShare = 1e-3;
    const size_t maximumDepth = 16;
    std::vector<CoreFaceSample> samples;
    while (!stack.empty()) {
        Cell cell = stack.back();
        stack.pop_back();
        double xMid = (cell.x0 + cell.x1) / 2;
        double yMid = (cell.y0 + cell.y1) / 2;
        double area = (cell.x1 - cell.x0) * (cell.y1 - cell.y0);
        double cellSize = std::max(cell.x1 - cell.x0, cell.y1 - cell.y0);
        bool straddles = straddlesContour(cell.x0, cell.x1, cell.y0, cell.y1);
        double energy = density(xMid, yMid) * area;
        // A straddling cell's midpoint may lie in the conductor: judge it by its outside corners' field.
        double scale = energy;
        if (straddles) {
            for (double x : {cell.x0, cell.x1}) {
                for (double y : {cell.y0, cell.y1}) {
                    scale = std::max(scale, density(x, y) * area);
                }
            }
        }
        bool matters = scale > negligibleShare * halfEnergy;
        bool split = matters && (cellSize > spacing || (straddles && cellSize > spacing / 16) || scale > resolvedShare * halfEnergy);
        if (cell.depth < maximumDepth && split) {
            double xHalf = (cell.x0 + cell.x1) / 2;
            double yHalf = (cell.y0 + cell.y1) / 2;
            stack.push_back({cell.x0, xHalf, cell.y0, yHalf, cell.depth + 1});
            stack.push_back({xHalf, cell.x1, cell.y0, yHalf, cell.depth + 1});
            stack.push_back({cell.x0, xHalf, yHalf, cell.y1, cell.depth + 1});
            stack.push_back({xHalf, cell.x1, yHalf, cell.y1, cell.depth + 1});
            continue;
        }
        if (straddles) {
            const size_t subdivisions = 3;
            double subEnergy = 0, subX = 0, subY = 0;
            for (size_t i = 0; i < subdivisions; ++i) {
                for (size_t j = 0; j < subdivisions; ++j) {
                    double x = cell.x0 + (cell.x1 - cell.x0) * (i + 0.5) / subdivisions;
                    double y = cell.y0 + (cell.y1 - cell.y0) * (j + 0.5) / subdivisions;
                    double part = density(x, y) * area / (subdivisions * subdivisions);
                    subEnergy += part;
                    subX += part * x;
                    subY += part * y;
                }
            }
            if (subEnergy > 0) {
                samples.push_back({subX / subEnergy, subY / subEnergy, subEnergy});
            }
            continue;
        }
        if (energy > 0) {
            samples.push_back({xMid, yMid, energy});
        }
    }
    cache.emplace(key, samples);
    return samples;
}

double StrayCapacitance::sample_electric_energy_element(const ElectricEnergyElement& element, double energyPerLength, double samplingSpacing,
                                                        const EnergySampleCallback& callback) {
    if (!(samplingSpacing > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Electric energy sampling needs a positive spacing");
    }
    if (!(energyPerLength >= 0) || !std::isfinite(energyPerLength)) {
        throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT, "Electric energy sampling was given a negative or non-finite energy");
    }
    if (energyPerLength == 0) {
        return 0;
    }
    using Kind = ElectricEnergyElement::Kind;
    using Surface = ElectricEnergyElement::Surface;
    const double pointSpacing = samplingSpacing / 2;

    if (element.kind == Kind::ROUND_PAIR) {
        auto geometry = albach_tube_geometry(element);
        const double R = geometry.outerRadius;
        const double r0 = geometry.conductingRadius;
        const double centreDistance = 2 * R + geometry.gap;
        double dx = element.secondCentre[0] - element.firstCentre[0];
        double dy = element.secondCentre[1] - element.firstCentre[1];
        double separation = std::hypot(dx, dy);
        if (!(separation > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Round pair energy element with both conductors at the same centre");
        }
        const double ex = dx / separation;
        const double ey = dy / separation;
        const double midX = (element.firstCentre[0] + element.secondCentre[0]) / 2;
        const double midY = (element.firstCentre[1] + element.secondCentre[1]) / 2;
        auto place = [&](double x, double y, double energy) {
            callback(midX + x * ex - y * ey, midY + x * ey + y * ex, energy);
        };
        // Tubes no wider (across the gap) than a quarter of the spacing; each tube's capacitance integrated
        // over its own angular interval, so that the shares are exact to the quadrature whatever the tube count.
        size_t numberTubes = std::max<size_t>(64, static_cast<size_t>(std::ceil(std::numbers::pi * R / (pointSpacing / 2))));
        double tubeWidth = std::numbers::pi / static_cast<double>(numberTubes);
        std::vector<double> tubeCapacitance(numberTubes);
        long double totalCapacitance = 0;  // extended: the shares must add up to the element's energy to rounding
        for (size_t tube = 0; tube < numberTubes; ++tube) {
            double phi0 = -std::numbers::pi / 2 + tube * tubeWidth;
            tubeCapacitance[tube] = albach_tube_capacitance(geometry, phi0, phi0 + tubeWidth, 16);
            totalCapacitance += tubeCapacitance[tube];
        }
        for (size_t tube = 0; tube < numberTubes; ++tube) {
            double tubeEnergy = static_cast<double>(energyPerLength * tubeCapacitance[tube] / totalCapacitance);
            double phi = -std::numbers::pi / 2 + (tube + 0.5) * tubeWidth;
            double cosine = std::cos(phi);
            double sine = std::sin(phi);
            // Series parts of the tube: the energy of a series chain at one charge splits as the air-equivalent
            // lengths.
            double coatingLength = geometry.coatingTerm * R * cosine;
            double gapLength = geometry.gap / geometry.gapPermittivity + 2 * R * (1 - cosine);
            double tubeLength = 2 * coatingLength + gapLength;
            // The straight run between the coating surfaces, x in (-x_s, x_s): the gap band |x| < g/2 at eps_g,
            // the rest air.
            double runHalfLength = centreDistance / 2 - R * cosine;
            if (runHalfLength > 0 && gapLength > 0) {
                double runEnergy = tubeEnergy * gapLength / tubeLength;
                size_t segments = std::max<size_t>(1, static_cast<size_t>(std::ceil(2 * runHalfLength / pointSpacing)));
                double segmentLength = 2 * runHalfLength / static_cast<double>(segments);
                for (size_t segment = 0; segment < segments; ++segment) {
                    double x0 = -runHalfLength + segment * segmentLength;
                    double x1 = x0 + segmentLength;
                    double inGap = std::max(0.0, std::min(x1, geometry.gap / 2) - std::max(x0, -geometry.gap / 2));
                    double airEquivalent = inGap / geometry.gapPermittivity + (segmentLength - inGap);
                    place((x0 + x1) / 2, R * sine, runEnergy * airEquivalent / gapLength);
                }
            }
            if (coatingLength > 0) {
                // In the coating the flux is radial: energy per ln(rho) is uniform.
                double coatingEnergy = tubeEnergy * coatingLength / tubeLength;
                size_t steps = std::max<size_t>(1, static_cast<size_t>(std::ceil((R - r0) / pointSpacing)));
                for (size_t step = 0; step < steps; ++step) {
                    double rho = r0 * std::pow(R / r0, (step + 0.5) / static_cast<double>(steps));
                    place(-centreDistance / 2 + rho * cosine, rho * sine, coatingEnergy / static_cast<double>(steps));
                    place(centreDistance / 2 - rho * cosine, rho * sine, coatingEnergy / static_cast<double>(steps));
                }
            }
        }
        return 0;
    }

    if (element.kind == Kind::PLATE_PAIR) {
        size_t columns = std::max<size_t>(1, static_cast<size_t>(std::ceil(2 * element.plateHalfExtents[0] / pointSpacing)));
        size_t rows = std::max<size_t>(1, static_cast<size_t>(std::ceil(2 * element.plateHalfExtents[1] / pointSpacing)));
        double energy = energyPerLength / static_cast<double>(columns * rows);
        const double angle = element.plateRotation * std::numbers::pi / 180;
        const double c = std::cos(angle), s = std::sin(angle);
        for (size_t i = 0; i < columns; ++i) {
            for (size_t j = 0; j < rows; ++j) {
                if (element.plateRotation == 0) {
                    callback(element.plateCentre[0] - element.plateHalfExtents[0] + (i + 0.5) * 2 * element.plateHalfExtents[0] / columns,
                             element.plateCentre[1] - element.plateHalfExtents[1] + (j + 0.5) * 2 * element.plateHalfExtents[1] / rows,
                             energy);
                    continue;
                }
                // A turned plate (a toroid turn's): its points about its centre, along its own axes.
                const double u = -element.plateHalfExtents[0] + (i + 0.5) * 2 * element.plateHalfExtents[0] / columns;
                const double v = -element.plateHalfExtents[1] + (j + 0.5) * 2 * element.plateHalfExtents[1] / rows;
                callback(element.plateCentre[0] + c * u - s * v, element.plateCentre[1] + s * u + c * v, energy);
            }
        }
        return 0;
    }

    // CORE_FACE
    if (element.surface == Surface::NONE) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Turn-to-core energy element of turn " + std::to_string(element.firstTurnIndex) + " faces no known core surface (the bobbin carries no"
            " winding-window geometry): its energy cannot be placed");
    }
    if (!element.inPlane) {
        return energyPerLength;  // a toroid's top or bottom run: not in the ring plane
    }
    const bool rectangular = element.conductor == ElectricEnergyElement::Conductor::RECTANGULAR;
    // The length the field's geometry is normalised to: the radius, or a rectangle's half extent normal to the plane.
    const double radius = rectangular ? element.conductingHalfNormal : element.conductingRadius;
    const double airEquivalentHeight = radius + element.airEquivalentGap;
    if (!(radius > 0) || !(element.airEquivalentGap > 0) || !(element.realDistance > 0) || (rectangular && !(element.conductingHalfAlong > 0))) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Turn-to-core energy element with a non-physical geometry");
    }
    // The real distance from the axis to the ferrite carries the air-equivalent height: y_real = y * D / H.
    const double heightScale = element.realDistance / airEquivalentHeight;
    auto perLength = [&](double pitch) {
        return rectangular ? calculate_rectangle_row_over_plane_capacitance_per_length(element.conductingHalfAlong, element.conductingHalfNormal,
                                                                                       element.conductingEdgeRadius, element.airEquivalentGap, pitch)
                           : calculate_conductor_row_over_plane_capacitance_per_length(radius, airEquivalentHeight, pitch);
    };
    const double positivePerLength = perLength(element.positivePitch);
    const double negativePerLength = perLength(element.negativePitch);
    const double cx = element.firstCentre[0];
    const double cy = element.firstCentre[1];

    // Map (along, height) in metres, measured from the foot of the axis on the plane, to the window.
    std::function<bool(double, double, double&, double&)> toWindow;
    switch (element.surface) {
        case Surface::BORE:
        case Surface::OUTSIDE: {
            double crossingRadius = std::hypot(cx, cy);
            double crossingAngle = std::atan2(cy, cx);
            double surfaceRadius = element.surface == Surface::BORE ? crossingRadius + element.realDistance : crossingRadius - element.realDistance;
            double towardsAxis = element.surface == Surface::BORE ? -1.0 : 1.0;
            if (!(surfaceRadius > 0)) {
                throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Toroid turn-to-core energy element with no ferrite surface radius");
            }
            toWindow = [=](double along, double height, double& x, double& y) {
                if (std::abs(along) > std::numbers::pi * surfaceRadius) {
                    return false;
                }
                double r = surfaceRadius + towardsAxis * height;
                double angle = crossingAngle + along / surfaceRadius;
                x = r * std::cos(angle);
                y = r * std::sin(angle);
                return true;
            };
            break;
        }
        case Surface::COLUMN:
        case Surface::UPPER_YOKE:
        case Surface::LOWER_YOKE: {
            double normalX, normalY, tangentX, tangentY;
            if (element.surface == Surface::COLUMN) {
                if (cx == 0) {
                    throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Turn-to-column energy element of a turn on the column axis");
                }
                normalX = cx > 0 ? 1.0 : -1.0;
                normalY = 0;
                tangentX = 0;
                tangentY = 1;
            }
            else {
                normalX = 0;
                normalY = element.surface == Surface::UPPER_YOKE ? -1.0 : 1.0;
                tangentX = 1;
                tangentY = 0;
            }
            double footX = cx - normalX * element.realDistance;
            double footY = cy - normalY * element.realDistance;
            toWindow = [=](double along, double height, double& x, double& y) {
                x = footX + tangentX * along + normalX * height;
                y = footY + tangentY * along + normalY * height;
                return true;
            };
            break;
        }
        default:
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Turn-to-core energy element on a surface that has no place in the plane");
    }

    double unplaced = 0;
    const double normalisedSpacing = pointSpacing / (radius * std::max(1.0, heightScale));
    for (int side : {1, -1}) {
        double pitch = side > 0 ? element.positivePitch : element.negativePitch;
        double share = (side > 0 ? positivePerLength : negativePerLength) / (positivePerLength + negativePerLength);
        auto samples = rectangular ? rectangle_face_half_samples(solve_rectangle_row_over_plane(element.conductingHalfAlong, element.conductingHalfNormal,
                                                                                                element.conductingEdgeRadius, element.airEquivalentGap, pitch),
                                                                 side, normalisedSpacing)
                                   : core_face_half_samples(airEquivalentHeight / radius, pitch / radius, side, normalisedSpacing);
        long double total = 0;  // millions of samples, extended: the shares must add up to the element's energy to rounding
        for (const auto& sample : samples) {
            total += sample.energy;
        }
        if (!(total > 0)) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Turn-to-core energy element: its field holds no energy on one side");
        }
        for (const auto& sample : samples) {
            double energy = static_cast<double>(energyPerLength * share * sample.energy / total);
            double x, y;
            if (toWindow(sample.x * radius, sample.y * radius * heightScale, x, y)) {
                callback(x, y, energy);
            }
            else {
                unplaced += energy;
            }
        }
    }
    return unplaced;
}

double StrayCapacitance::integrate_electric_energy_element(const ElectricEnergyElement& element, double samplingSpacing) {
    const double vacuumPermittivity = Constants().vacuumPermittivity;
    using Kind = ElectricEnergyElement::Kind;
    if (element.kind == Kind::ROUND_PAIR) {
        auto geometry = albach_tube_geometry(element);
        size_t numberTubes = std::max<size_t>(64, static_cast<size_t>(std::ceil(std::numbers::pi * geometry.outerRadius / samplingSpacing)));
        double capacitancePerLength = vacuumPermittivity * albach_tube_capacitance(geometry, -std::numbers::pi / 2, std::numbers::pi / 2, 16 * numberTubes);
        return capacitancePerLength / 2;
    }
    if (element.kind == Kind::PLATE_PAIR) {
        // The uniform field of the element is the element: nothing beyond its closed form.
        return element.capacitance / (2 * element.length);
    }
    if (element.conductor == ElectricEnergyElement::Conductor::RECTANGULAR) {
        double energy = 0;
        for (int side : {1, -1}) {
            double pitch = side > 0 ? element.positivePitch : element.negativePitch;
            const auto& solution = solve_rectangle_row_over_plane(element.conductingHalfAlong, element.conductingHalfNormal, element.conductingEdgeRadius,
                                                                  element.airEquivalentGap, pitch);
            for (const auto& sample : rectangle_face_half_samples(solution, side, samplingSpacing / element.conductingHalfNormal)) {
                energy += sample.energy;
            }
        }
        return energy;
    }
    const double radius = element.conductingRadius;
    const double airEquivalentHeight = radius + element.airEquivalentGap;
    double energy = 0;
    for (int side : {1, -1}) {
        double pitch = side > 0 ? element.positivePitch : element.negativePitch;
        for (const auto& sample : core_face_half_samples(airEquivalentHeight / radius, pitch / radius, side, samplingSpacing / radius)) {
            energy += sample.energy;
        }
    }
    return energy;
}


} // namespace OpenMagnetics
