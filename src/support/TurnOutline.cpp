#include "support/TurnOutline.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <string>
#include "support/Exceptions.h"
#include "support/Utils.h"
#include "constructive_models/Coil.h"
#include "constructive_models/Wire.h"
#include <magic_enum.hpp>

// Moved verbatim from Coil.cpp's anonymous namespace (ABT #2522) so the copper overlap judge and the stray
// capacitance share one outline implementation; signed_gap and turn_station_centres are new.

namespace OpenMagnetics {

std::vector<std::array<double, 2>> sample_circle(double cx, double cy, double r) {
    std::vector<std::array<double, 2>> points;
    for (size_t k = 0; k < kArcSamples; ++k) {
        const double angle = 2 * std::numbers::pi * double(k) / double(kArcSamples);
        points.push_back({cx + r * std::cos(angle), cy + r * std::sin(angle)});
    }
    return points;
}

void set_bounds(ConvexOutline& outline) {
    if (outline.round) {
        outline.xMin = outline.cx - outline.r;
        outline.xMax = outline.cx + outline.r;
        outline.yMin = outline.cy - outline.r;
        outline.yMax = outline.cy + outline.r;
        return;
    }
    outline.xMin = outline.yMin = std::numeric_limits<double>::max();
    outline.xMax = outline.yMax = std::numeric_limits<double>::lowest();
    for (const auto& [x, y] : outline.polygon) {
        outline.xMin = std::min(outline.xMin, x);
        outline.xMax = std::max(outline.xMax, x);
        outline.yMin = std::min(outline.yMin, y);
        outline.yMax = std::max(outline.yMax, y);
    }
}

// A width x height rectangle about (cx, cy), turned `rotationDegrees` counter-clockwise.
ConvexOutline rectangle_outline(double cx, double cy, double width, double height, double rotationDegrees) {
    ConvexOutline outline;
    const double angle = rotationDegrees * std::numbers::pi / 180;
    const double c = std::cos(angle), s = std::sin(angle);
    for (const auto& [u, v] : std::vector<std::array<double, 2>>{{-0.5, -0.5}, {0.5, -0.5}, {0.5, 0.5}, {-0.5, 0.5}}) {
        const double x = u * width, y = v * height;
        outline.polygon.push_back({cx + c * x - s * y, cy + s * x + c * y});
    }
    set_bounds(outline);
    return outline;
}

// A stadium (an OVAL turn): the rectangle with semicircles on its shorter sides, sampled along the arcs.
ConvexOutline oval_outline(double cx, double cy, double width, double height, double rotationDegrees) {
    ConvexOutline outline;
    const bool alongX = width >= height;
    const double r = 0.5 * std::min(width, height);
    const double half = 0.5 * std::max(width, height) - r;
    const double angle = rotationDegrees * std::numbers::pi / 180;
    const double c = std::cos(angle), s = std::sin(angle);
    std::vector<std::array<double, 2>> local;
    for (int end = 0; end < 2; ++end) {
        const double centre = end == 0 ? half : -half;
        const double start = end == 0 ? -std::numbers::pi / 2 : std::numbers::pi / 2;
        for (size_t k = 0; k <= kArcSamples / 2; ++k) {
            const double a = start + std::numbers::pi * double(k) / double(kArcSamples / 2);
            const double u = centre + r * std::cos(a), v = r * std::sin(a);
            local.push_back(alongX ? std::array<double, 2>{u, v} : std::array<double, 2>{-v, u});
        }
    }
    for (const auto& [x, y] : local) {
        outline.polygon.push_back({cx + c * x - s * y, cy + s * x + c * y});
    }
    set_bounds(outline);
    return outline;
}

ConvexOutline circle_outline(double cx, double cy, double r) {
    ConvexOutline outline;
    outline.round = true;
    outline.cx = cx;
    outline.cy = cy;
    outline.r = r;
    set_bounds(outline);
    return outline;
}

// Overlap of the projections of a polygon and of an outline on the unit axis (ax, ay).
double projected_overlap(const ConvexOutline& a, const ConvexOutline& b, double ax, double ay) {
    auto project = [&](const ConvexOutline& outline) {
        if (outline.round) {
            const double centre = outline.cx * ax + outline.cy * ay;
            return std::pair<double, double>{centre - outline.r, centre + outline.r};
        }
        double low = std::numeric_limits<double>::max(), high = std::numeric_limits<double>::lowest();
        for (const auto& [x, y] : outline.polygon) {
            const double p = x * ax + y * ay;
            low = std::min(low, p);
            high = std::max(high, p);
        }
        return std::pair<double, double>{low, high};
    };
    const auto [aLow, aHigh] = project(a);
    const auto [bLow, bHigh] = project(b);
    return std::min(aHigh, bHigh) - std::max(aLow, bLow);
}

// The depth two convex outlines interpenetrate (separating-axis theorem: the least overlap over the
// polygons' edge normals and, against a circle, the axis to the polygon's nearest vertex); <= 0 when
// they are apart or only touch.
double penetration_depth(const ConvexOutline& a, const ConvexOutline& b) {
    if (a.round && b.round) {
        return a.r + b.r - std::hypot(a.cx - b.cx, a.cy - b.cy);
    }
    double depth = std::numeric_limits<double>::max();
    for (const auto* outline : {&a, &b}) {
        if (outline->round) {
            continue;
        }
        const auto& polygon = outline->polygon;
        for (size_t k = 0; k < polygon.size(); ++k) {
            const auto& p = polygon[k];
            const auto& q = polygon[(k + 1) % polygon.size()];
            const double length = std::hypot(q[0] - p[0], q[1] - p[1]);
            if (length == 0) {
                continue;
            }
            depth = std::min(depth, projected_overlap(a, b, (q[1] - p[1]) / length, -(q[0] - p[0]) / length));
        }
    }
    const ConvexOutline* circle = a.round ? &a : (b.round ? &b : nullptr);
    const ConvexOutline* polygon = a.round ? &b : &a;
    if (circle != nullptr) {
        double nearest = std::numeric_limits<double>::max();
        std::array<double, 2> vertex{0, 0};
        for (const auto& point : polygon->polygon) {
            const double distance = std::hypot(point[0] - circle->cx, point[1] - circle->cy);
            if (distance < nearest) {
                nearest = distance;
                vertex = point;
            }
        }
        if (nearest > 0) {
            depth = std::min(depth, projected_overlap(a, b, (vertex[0] - circle->cx) / nearest, (vertex[1] - circle->cy) / nearest));
        }
    }
    return depth;
}

// Distance from a point to the segment pq.
static double point_to_segment_distance(const std::array<double, 2>& point, const std::array<double, 2>& p, const std::array<double, 2>& q) {
    const double dx = q[0] - p[0], dy = q[1] - p[1];
    const double lengthSquared = dx * dx + dy * dy;
    double t = 0;
    if (lengthSquared > 0) {
        t = std::clamp(((point[0] - p[0]) * dx + (point[1] - p[1]) * dy) / lengthSquared, 0.0, 1.0);
    }
    return std::hypot(point[0] - (p[0] + t * dx), point[1] - (p[1] + t * dy));
}

// Distance from a point to a polygon's boundary.
static double point_to_boundary_distance(const std::array<double, 2>& point, const std::vector<std::array<double, 2>>& polygon) {
    double distance = std::numeric_limits<double>::max();
    for (size_t k = 0; k < polygon.size(); ++k) {
        distance = std::min(distance, point_to_segment_distance(point, polygon[k], polygon[(k + 1) % polygon.size()]));
    }
    return distance;
}

double signed_gap(const ConvexOutline& a, const ConvexOutline& b) {
    const double depth = penetration_depth(a, b);
    if (depth > 0) {
        return -depth;
    }
    // Apart or touching (the separating-axis test found a separating axis): the true distance. Two disjoint convex
    // polygons are nearest at a vertex of one against an edge of the other; a circle is nearest the polygon's
    // boundary along the normal from its centre, which lies outside the polygon.
    if (a.round && b.round) {
        return std::hypot(a.cx - b.cx, a.cy - b.cy) - a.r - b.r;
    }
    if (a.round || b.round) {
        const ConvexOutline& circle = a.round ? a : b;
        const ConvexOutline& polygon = a.round ? b : a;
        return point_to_boundary_distance({circle.cx, circle.cy}, polygon.polygon) - circle.r;
    }
    double distance = std::numeric_limits<double>::max();
    for (const auto& vertex : a.polygon) {
        distance = std::min(distance, point_to_boundary_distance(vertex, b.polygon));
    }
    for (const auto& vertex : b.polygon) {
        distance = std::min(distance, point_to_boundary_distance(vertex, a.polygon));
    }
    return distance;
}

// The overlapping region of two convex outlines (Sutherland-Hodgman, a round outline sampled), as {x, y} points.
std::vector<std::vector<double>> overlap_region(const ConvexOutline& a, const ConvexOutline& b) {
    auto points = [](const ConvexOutline& outline) {
        return outline.round ? sample_circle(outline.cx, outline.cy, outline.r) : outline.polygon;
    };
    std::vector<std::array<double, 2>> subject = points(a);
    const auto clip = points(b);
    for (size_t k = 0; k < clip.size() && !subject.empty(); ++k) {
        const auto& p = clip[k];
        const auto& q = clip[(k + 1) % clip.size()];
        auto inside = [&](const std::array<double, 2>& point) {
            return (q[0] - p[0]) * (point[1] - p[1]) - (q[1] - p[1]) * (point[0] - p[0]) >= 0;
        };
        auto cut = [&](const std::array<double, 2>& s, const std::array<double, 2>& e) {
            const double a1 = q[1] - p[1], b1 = p[0] - q[0], c1 = a1 * p[0] + b1 * p[1];
            const double a2 = e[1] - s[1], b2 = s[0] - e[0], c2 = a2 * s[0] + b2 * s[1];
            const double determinant = a1 * b2 - a2 * b1;
            return std::array<double, 2>{(b2 * c1 - b1 * c2) / determinant, (a1 * c2 - a2 * c1) / determinant};
        };
        std::vector<std::array<double, 2>> output;
        for (size_t m = 0; m < subject.size(); ++m) {
            const auto& current = subject[m];
            const auto& previous = subject[(m + subject.size() - 1) % subject.size()];
            if (inside(current)) {
                if (!inside(previous)) {
                    output.push_back(cut(previous, current));
                }
                output.push_back(current);
            }
            else if (inside(previous)) {
                output.push_back(cut(previous, current));
            }
        }
        subject = output;
    }
    std::vector<std::vector<double>> region;
    for (const auto& [x, y] : subject) {
        region.push_back({x, y});
    }
    return region;
}

AxisSeparation rectangle_axis_separation(double dx, double dy, double w1, double h1, double w2, double h2) {
    const double gapAlongX = std::abs(dx) - (w1 / 2 + w2 / 2);
    const double gapAlongY = std::abs(dy) - (h1 / 2 + h2 / 2);
    if (gapAlongX >= gapAlongY) {
        return {true, gapAlongX};
    }
    return {false, gapAlongY};
}

Capsule round_capsule(double cx, double cy, double radius) {
    return {{cx, cy}, {cx, cy}, radius};
}

Capsule oval_capsule(double cx, double cy, double width, double height, double rotationDegrees) {
    const double radius = 0.5 * std::min(width, height);
    const double half = 0.5 * std::max(width, height) - radius;
    const double angle = rotationDegrees * std::numbers::pi / 180;
    // The longer axis in the turn's own frame (x when width >= height, as oval_outline draws it), then turned.
    const double ux = width >= height ? std::cos(angle) : -std::sin(angle);
    const double uy = width >= height ? std::sin(angle) : std::cos(angle);
    return {{cx - half * ux, cy - half * uy}, {cx + half * ux, cy + half * uy}, radius};
}

// Whether the segments p1-q1 and p2-q2 cross (or touch).
static bool segments_cross(const std::array<double, 2>& p1, const std::array<double, 2>& q1, const std::array<double, 2>& p2, const std::array<double, 2>& q2) {
    auto orientation = [](const std::array<double, 2>& a, const std::array<double, 2>& b, const std::array<double, 2>& c) {
        const double cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        return (cross > 0) - (cross < 0);
    };
    const int o1 = orientation(p1, q1, p2), o2 = orientation(p1, q1, q2);
    const int o3 = orientation(p2, q2, p1), o4 = orientation(p2, q2, q1);
    // Collinear or touching cases are covered by the end-point distances (which are then 0).
    return o1 * o2 < 0 && o3 * o4 < 0;
}

double capsule_gap(const Capsule& a, const Capsule& b) {
    const bool aIsPoint = a.p == a.q;
    const bool bIsPoint = b.p == b.q;
    if (aIsPoint && bIsPoint) {
        return std::hypot(a.p[0] - b.p[0], a.p[1] - b.p[1]) - (a.radius + b.radius);
    }
    double distance = 0;
    if (aIsPoint) {
        distance = point_to_segment_distance(a.p, b.p, b.q);
    }
    else if (bIsPoint) {
        distance = point_to_segment_distance(b.p, a.p, a.q);
    }
    else if (!segments_cross(a.p, a.q, b.p, b.q)) {
        distance = std::min({point_to_segment_distance(a.p, b.p, b.q), point_to_segment_distance(a.q, b.p, b.q),
                             point_to_segment_distance(b.p, a.p, a.q), point_to_segment_distance(b.q, a.p, a.q)});
    }
    return distance - (a.radius + b.radius);
}

std::vector<std::vector<double>> turn_station_centres(const Turn& turn) {
    std::vector<std::vector<double>> centres{turn.get_coordinates()};
    if (turn.get_additional_coordinates()) {
        const auto additional = turn.get_additional_coordinates().value();   // bound: never range over a temporary
        for (const auto& extra : additional) {
            centres.push_back(extra);
        }
    }
    return centres;
}

// The outline of every station of a turn where the winding-window section draws it, with its
// cross-section (resolve_turn_section): at its coordinates, and at a toroid's additional ones.
std::vector<ConvexOutline> turn_station_outlines(const Turn& turn, const TurnSection& section) {
    std::vector<ConvexOutline> outlines;
    if (turn.get_coordinate_system() && turn.get_coordinate_system().value() != CoordinateSystem::CARTESIAN) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Turn '" + turn.get_name() + "' has coordinates that are not cartesian");
    }
    const double rotation = turn.get_rotation().value_or(0);
    const auto centres = turn_station_centres(turn);
    for (const auto& centre : centres) {
        ConvexOutline outline;
        switch (section.shape) {
            case TurnCrossSectionalShape::ROUND:
                outline = circle_outline(centre[0], centre[1], section.width / 2);
                break;
            case TurnCrossSectionalShape::RECTANGULAR:
                outline = rectangle_outline(centre[0], centre[1], section.width, section.height, rotation);
                break;
            case TurnCrossSectionalShape::OVAL:
                outline = oval_outline(centre[0], centre[1], section.width, section.height, rotation);
                break;
        }
        outlines.push_back(outline);
    }
    return outlines;
}

// Moved from Coil.cpp (ABT #2522) so the stray capacitance places a turn that stores no shape from its wire too.
// Alf, 2026-10-27 (ABT #2109): a turn's cross-section is the one it stores (shape and dimensions); a
// turn that stores no shape or no dimensions takes it from its winding's wire -- a round or litz wire a
// circle of its outer diameter, a rectangular, planar or foil wire a rectangle of its outer width and
// height (the turn's rotation applies to it). Real data, not a default. When neither the turn nor its
// wire gives it, the reason, naming the turn, its winding, the wire and what it lacks.
std::variant<TurnSection, std::string> resolve_turn_section(const Turn& turn, const std::vector<Winding>& windings,
                                                            const std::vector<Wire>& wires) {
    if (turn.get_cross_sectional_shape() && turn.get_dimensions() && turn.get_dimensions()->size() >= 2) {
        const auto dimensions = turn.get_dimensions().value();
        return TurnSection{turn.get_cross_sectional_shape().value(), dimensions[0], dimensions[1]};
    }
    const size_t windingIndex = Coil::get_winding_index_by_name(windings, turn.get_winding());
    const auto& wire = wires.at(windingIndex);
    const std::string stored = turn.get_cross_sectional_shape() ? "no dimensions" : "no cross-sectional shape";
    const std::string wireName = wire.get_name() ? "'" + wire.get_name().value() + "'" : "(unnamed)";
    auto unknown = [&](const std::string& lacks) {
        return "turn '" + turn.get_name() + "' (winding '" + turn.get_winding() + "') stores " + stored + ", and its " +
               std::string(magic_enum::enum_name(wire.get_type())) + " wire " + wireName + " " + lacks + ", so its outline is unknown";
    };
    auto positive = [](double value) { return std::isfinite(value) && value > 0; };
    switch (wire.get_type()) {
        case WireType::ROUND: {
            if (!wire.get_outer_diameter()) {
                return unknown("states no outer diameter");
            }
            const double diameter = resolve_dimensional_values(wire.get_outer_diameter().value());
            if (!positive(diameter)) {
                return unknown("states an outer diameter of " + std::to_string(diameter) + " m");
            }
            return TurnSection{TurnCrossSectionalShape::ROUND, diameter, diameter};
        }
        case WireType::LITZ: {
            // A litz bundle that states no outer diameter has the envelope its strands make
            // (Wire::calculate_outer_diameter), the one MKF winds it with.
            double diameter;
            if (wire.get_outer_diameter()) {
                diameter = resolve_dimensional_values(wire.get_outer_diameter().value());
            }
            else if (!wire.get_strand() || !wire.get_number_conductors()) {
                return unknown("states no outer diameter, nor the strand and number of conductors its bundle is made of");
            }
            else {
                diameter = Wire::calculate_outer_diameter(wire);
            }
            if (!positive(diameter)) {
                return unknown("has an outer diameter of " + std::to_string(diameter) + " m");
            }
            return TurnSection{TurnCrossSectionalShape::ROUND, diameter, diameter};
        }
        case WireType::RECTANGULAR:
        case WireType::PLANAR:
        case WireType::FOIL: {
            if (!wire.get_outer_width() || !wire.get_outer_height()) {
                return unknown(std::string("states no outer ") + (!wire.get_outer_width() && !wire.get_outer_height() ? "width or height"
                                                                   : !wire.get_outer_width() ? "width" : "height"));
            }
            const double width = resolve_dimensional_values(wire.get_outer_width().value());
            const double height = resolve_dimensional_values(wire.get_outer_height().value());
            if (!positive(width) || !positive(height)) {
                return unknown("states an outer width and height of " + std::to_string(width) + " x " + std::to_string(height) + " m");
            }
            return TurnSection{TurnCrossSectionalShape::RECTANGULAR, width, height};
        }
    }
    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire for turn '" + turn.get_name() + "'");
}

} // namespace OpenMagnetics
