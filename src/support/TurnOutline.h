#pragma once
#include <array>
#include <cstddef>
#include <string>
#include <variant>
#include <vector>
#include <MAS.hpp>

using namespace MAS;

// Turn cross-sections in the winding-window section, ONE implementation for every consumer (ABT #2522): the copper
// overlap judge (Coil::judge_copper_overlaps, which the Painter and ResultsAnalyzer's TURNS_OVERLAP read) and the
// stray capacitance's neighbour selection and turn-pair gaps.

namespace OpenMagnetics {

// The cross-section a turn is drawn with: its shape and its width and height [m].
struct TurnSection {
    TurnCrossSectionalShape shape = TurnCrossSectionalShape::ROUND;
    double width = 0;
    double height = 0;
};

class Wire;
class Winding;

// A turn's cross-section: the one it stores (shape and dimensions), or, when it stores no shape or no dimensions, its
// winding's wire's (round and litz: a circle of the outer diameter; rectangular, planar and foil: the outer width x
// height). When neither gives it, the reason, naming the turn, its winding, the wire and what it lacks.
std::variant<TurnSection, std::string> resolve_turn_section(const Turn& turn, const std::vector<Winding>& windings,
                                                            const std::vector<Wire>& wires);

// A convex outline in the winding-window section: a circle, or a convex polygon (counter-clockwise).
struct ConvexOutline {
    bool round = false;
    double cx = 0, cy = 0, r = 0;
    std::vector<std::array<double, 2>> polygon;
    double xMin = 0, xMax = 0, yMin = 0, yMax = 0;
};

// The arcs of a round outline are sampled only for the drawn region; every overlap depth is exact.
inline constexpr size_t kArcSamples = 96;

std::vector<std::array<double, 2>> sample_circle(double cx, double cy, double r);
void set_bounds(ConvexOutline& outline);
// A width x height rectangle about (cx, cy), turned `rotationDegrees` counter-clockwise.
ConvexOutline rectangle_outline(double cx, double cy, double width, double height, double rotationDegrees);
// A stadium (an OVAL turn): the rectangle with semicircles on its shorter sides, sampled along the arcs.
ConvexOutline oval_outline(double cx, double cy, double width, double height, double rotationDegrees);
ConvexOutline circle_outline(double cx, double cy, double r);
// Overlap of the projections of two outlines on the unit axis (ax, ay).
double projected_overlap(const ConvexOutline& a, const ConvexOutline& b, double ax, double ay);
// The depth two convex outlines interpenetrate (separating-axis theorem); <= 0 when they are apart or only touch
// (its magnitude is then NOT their distance: use signed_gap for that).
double penetration_depth(const ConvexOutline& a, const ConvexOutline& b);
// The signed surface-to-surface gap of two convex outlines: their true distance when they are apart (0 when they
// touch), minus penetration_depth when they interpenetrate.
double signed_gap(const ConvexOutline& a, const ConvexOutline& b);
// The overlapping region of two convex outlines (Sutherland-Hodgman, a round outline sampled), as {x, y} points.
std::vector<std::vector<double>> overlap_region(const ConvexOutline& a, const ConvexOutline& b);

// Two axis-aligned rectangles of widths w1, w2 and heights h1, h2 whose centres are (dx, dy) apart, in a common frame:
// the axis that separates them and the gap along it, the larger of |dx| - (w1/2 + w2/2) and |dy| - (h1/2 + h2/2)
// (negative: they overlap on both axes). Side by side (alongX) when the gap across x is the larger one: a pair is
// classed by the axis that really separates it, not by whether its centres share a row to some tolerance (ABT #2522).
struct AxisSeparation {
    bool alongX = true;
    double gap = 0;
};
AxisSeparation rectangle_axis_separation(double dx, double dy, double w1, double h1, double w2, double h2);

// A capsule: every point within `radius` of the segment p-q. A round turn is a capsule of zero length (p == q); an
// OVAL turn, the stadium its winding-window section draws, is the capsule of its longer axis, with the radius of half
// its shorter dimension (ABT #2522).
struct Capsule {
    std::array<double, 2> p = {0, 0};
    std::array<double, 2> q = {0, 0};
    double radius = 0;
};
Capsule round_capsule(double cx, double cy, double radius);
// The stadium of an OVAL turn's width x height about (cx, cy), turned `rotationDegrees` counter-clockwise.
Capsule oval_capsule(double cx, double cy, double width, double height, double rotationDegrees);
// The exact signed surface gap of two capsules: the distance of their segments minus both radii (negative when they
// overlap). Two round capsules give hypot(dx, dy) - (r1 + r2) exactly.
double capsule_gap(const Capsule& a, const Capsule& b);

// The centres of a turn's stations in the winding-window section: its coordinates, then a toroid's additional ones.
std::vector<std::vector<double>> turn_station_centres(const Turn& turn);
// The outline of every station of a turn (turn_station_centres order), with its cross-section.
std::vector<ConvexOutline> turn_station_outlines(const Turn& turn, const TurnSection& section);

} // namespace OpenMagnetics
