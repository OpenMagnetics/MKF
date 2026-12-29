#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>
#include "constructive_models/Coil.h"
#include "constructive_models/RideOutline.h"
#include "support/Exceptions.h"

using namespace OpenMagnetics;
using Catch::Matchers::WithinAbs;

namespace {

// Three layers of a 0.943 mm wire, two parallels: a return in the connection plane and its sibling one wire further round on
// each layer change, and the exit leads one and two wires off the plane on the outer layer (ABT #4076).
constexpr double wire = 0.943e-3;
const std::vector<double> radii{7.5715e-3, 8.5145e-3, 9.4575e-3};

RideOutlines three_layers() {
    const double azimuth = std::asin(wire / radii[1]);
    std::vector<RideReturn> returns;
    for (const double lane : {radii[1], radii[2]}) {
        returns.push_back({lane, wire, -lane * azimuth, lane - wire, wire / 2});
        returns.push_back({lane, wire, 0.0, lane - wire, wire / 2});
    }
    return RideOutlines(radii, returns, {{radii[2], wire, wire / 2}, {radii[2], 2 * wire, wire / 2}});
}

double least_distance(const RideOutline& a, const RideOutline& b) {
    const int samples = 1500;
    double least = 1;
    for (int i = 0; i < samples; ++i) {
        const auto p = a.at_along(a.length() * (i + 0.5) / samples);
        for (int j = 0; j < samples; ++j) {
            const auto q = b.at_along(b.length() * (j + 0.5) / samples);
            least = std::min(least, std::hypot(p.x - q.x, p.depth - q.depth));
        }
    }
    return least;
}

TEST_CASE("A turn with nothing beneath it is its column's circle", "[ride-outline][smoke-test]") {
    const RideOutline circle({{0, 0, 7e-3}});
    CHECK_FALSE(circle.lifted());
    CHECK_THAT(circle.length(), WithinAbs(2 * std::numbers::pi * 7e-3, 1e-12));
    CHECK_THAT(circle.crossing(), WithinAbs(std::numbers::pi * 7e-3, 1e-12));
    CHECK_THAT(circle.at_x(3e-3).depth, WithinAbs(std::sqrt(40.0) * 1e-3, 1e-12));
}

TEST_CASE("A turn over a return is lifted by the return's wire, and only near it", "[ride-outline][smoke-test]") {
    const auto outlines = three_layers();
    CHECK_FALSE(outlines.at(radii[0]).lifted());
    // One return in the connection plane: by its wire.
    const RideOutlines alone(radii, {{radii[1], wire, 0.0, radii[0], wire / 2}}, {});
    CHECK_THAT(alone.at(radii[1]).peak(), WithinAbs(wire, 1e-9));
    CHECK_THAT(alone.at(radii[2]).peak(), WithinAbs(wire, 1e-9));
    // Beside one a wire further round, a layer with a corner over both stands on its own circle moved out along the plane's normal,
    // never further than the half turn moved out to clear the far end of the second return (RideShape::HALF_TURN).
    const double azimuth = std::asin(wire / radii[1]);
    const double x = radii[1] * std::sin(azimuth) + wire / 2 * std::cos(azimuth), depth = radii[1] * std::cos(azimuth) - wire / 2 * std::sin(azimuth);
    const double most = depth - std::sqrt(radii[0] * radii[0] - x * x) + 1e-9;
    CHECK(outlines.at(radii[1]).peak() >= wire - 1e-9);
    CHECK(outlines.at(radii[1]).peak() <= most);
    CHECK(outlines.at(radii[2]).peak() >= 2 * wire - 1e-9);
    CHECK(outlines.at(radii[2]).peak() <= wire + most);
    for (size_t layer : {1, 2}) {
        const auto& outline = outlines.at(radii[layer]);
        // The half turn away from the connection face stays on the column's circle.
        for (const auto& piece : outline.pieces()) {
            for (const auto& [x, depth] : {std::pair{piece.x0, piece.depth0}, std::pair{piece.x1, piece.depth1}}) {
                if (depth <= 0) {
                    CHECK_THAT(std::hypot(x, depth), WithinAbs(radii[layer], 1e-12));
                }
            }
        }
        // Moving the whole half turn out would add twice the ride to its length; pulled taut it adds less.
        CHECK(outline.length() > 2 * std::numbers::pi * radii[layer]);
        CHECK(outline.length() < 2 * std::numbers::pi * radii[layer] + 2 * outline.peak());
    }
}

TEST_CASE("Layers over the same returns stay a layer step apart", "[ride-outline][smoke-test]") {
    const auto outlines = three_layers();
    CHECK(least_distance(outlines.at(radii[0]), outlines.at(radii[1])) >= wire - 1e-9);
    CHECK(least_distance(outlines.at(radii[1]), outlines.at(radii[2])) >= wire - 1e-9);
}

// The outline's reach in the direction `phi`, from the column axis.
double reach(const RideOutline& outline, double phi) {
    double most = -1;
    for (const auto& piece : outline.pieces()) {
        most = std::max({most, piece.x0 * std::sin(phi) + piece.depth0 * std::cos(phi), piece.x1 * std::sin(phi) + piece.depth1 * std::cos(phi)});
        if (piece.arc && phi >= piece.phi0 && phi <= piece.phi1) {
            most = std::max(most, piece.disc.x * std::sin(phi) + piece.disc.depth * std::cos(phi) + piece.disc.radius);
        }
    }
    return most;
}

// A two-layer primary and a secondary over it, their leads side by side. Where the seat of one ends just past the tangent to the return,
// by rounding, that tangent was taken for one a lap further on, and the secondary ran up to 0.4 mm through the return.
TEST_CASE("A layer whose seat ends at a return's tangent goes on round the return", "[ride-outline][abt4076][smoke-test]") {
    const double od = 1e-3, outerOd = 1.5e-3, coating = 0.05e-3;
    const std::vector<double> layers{7.5e-3, 8.5e-3, 9.75e-3};
    size_t cut = 0;
    double deepest = 0;
    for (int i = 0; i <= 40; ++i) {
        for (int j = 0; j <= 40; ++j) {
            const double primary = -4e-3 - 0.05e-3 * i, secondary = -4e-3 - 0.05e-3 * j;
            const RideOutlines outlines(layers, {{layers[1], od, 0, layers[0], od / 2, coating}},
                                        {{layers[1], primary, od / 2, 1, 0.0125, coating}, {layers[2], secondary, outerOd / 2, -1, 0.03, coating}});
            double depth = 0;
            for (double phi = -1.2; phi <= 1.2; phi += 0.02) {
                depth = std::max(depth, reach(outlines.at(layers[1]), phi) + layers[2] - layers[1] - reach(outlines.at(layers[2]), phi));
            }
            cut += depth > 1e-8;
            deepest = std::max(deepest, depth);
        }
    }
    CAPTURE(deepest);
    CHECK(cut == 0);
}

TEST_CASE("Returns that touch go on touching where the layer beneath them is lifted", "[ride-outline][smoke-test]") {
    const auto outlines = three_layers();
    for (const size_t pair : {0, 2}) {
        const auto& a = outlines.leaving(pair);
        const auto& b = outlines.leaving(pair + 1);
        const double apart = std::hypot(a.x + wire * std::sin(a.phi) - b.x - wire * std::sin(b.phi),
                                        a.depth + wire * std::cos(a.phi) - b.depth - wire * std::cos(b.phi));
        CHECK(apart >= wire - 1e-9);
    }
}

// How far `outline` stands out past its circle moved out by `ride`, the displaced half turn of RideShape::HALF_TURN.
double past_half_turn(const RideOutline& outline, double ride) {
    double most = -1;
    for (int i = -999; i < 1000; ++i) {
        const double x = outline.radius() * i / 1000;
        most = std::max(most, outline.at_x(x).depth - std::sqrt(outline.radius() * outline.radius() - x * x) - ride);
    }
    return most;
}

TEST_CASE("A lead bends off a turn over returns where the turn is straight or no tighter than its layer", "[ride-outline][abt4076][smoke-test]") {
    const auto outlines = three_layers();
    const auto& outer = outlines.at(radii[2]);
    for (const double x : {wire, 2 * wire}) {
        const auto place = outer.at_x(x);
        CAPTURE(x, place.phi);
        CHECK(outer.has_room(place, 1, wire / 2 * std::tan((std::numbers::pi / 2 - place.phi) / 2)));
    }
    // A layer whose leads ask nothing has the tight bend over the return there.
    const double azimuth = std::asin(wire / radii[1]);
    const auto bare = RideOutlines(radii, {{radii[1], wire, 0.0, radii[0], wire / 2}, {radii[1], wire, -radii[1] * azimuth, radii[0], wire / 2}}, {}).at(radii[1]);
    CHECK_FALSE(bare.has_room(bare.at_x(0.7 * wire), 1, wire / 2));
}

// Alf, 2026-12-26 (the DS litz transformer of the sweep, whose outer turn ran level out to its lead and 0.78 mm past the half turn,
// into the core's wall): the local bump takes no more room than the displaced half turn.
TEST_CASE("A lead far off the plane does not widen the bump past the displaced half turn", "[ride-outline][abt4076][smoke-test]") {
    const std::vector<double> layers{7.4847e-3, 8.6963e-3, 9.6358e-3, 10.0307e-3, 11.2423e-3};
    const double od = 0.4697e-3;
    const std::vector<RideReturn> returns{{layers[1], od, 0.0, layers[0], od / 2}, {layers[2], od, 0.0, layers[1], od / 2}};
    for (double lead = 0; lead < 7e-3; lead += 0.25e-3) {
        for (const int wireSide : {-1, 1}) {
            const auto outline = RideOutlines(layers, returns, {{layers[4], lead, 0.6e-3, wireSide}, {layers[4], -lead, 0.6e-3, -wireSide}}).at(layers[4]);
            CAPTURE(lead, wireSide);
            // The return's own wire is straight across for its bends: that chord over the circle is all that stands past it.
            CHECK(past_half_turn(outline, 2 * od) < od * od / layers[0]);
            const auto place = outline.at_x(lead);
            CHECK(outline.has_room(place, wireSide, 0.6e-3 * std::tan((std::numbers::pi / 2 - wireSide * place.phi) / 2)));
        }
    }
}

// The Secondary of the corpus's flyback (four parallels side by side, 0.079 of climb): its entrance leads run along the column first,
// and their bends found the seat 8 % too short, so they were drawn sharp, into the parallel beside.
TEST_CASE("A lead that runs along the column has its bend's room off a climbing turn", "[ride-outline][abt4076][smoke-test]") {
    const double r = 9.2e-3, od = 1.1155e-3, climb = 0.079;
    const std::vector<double> layers{7e-3, r};
    for (const double x : {-od, -2 * od, -3 * od}) {
        const auto outline = RideOutlines(layers, {{r, 0.9e-3, 0.0, layers[0], 0.45e-3}}, {{r, x, od / 2, -1, climb}}).at(r);
        CAPTURE(x);
        CHECK(outline.has_room(outline.at_x(x), -1, od / 2 * std::tan((std::numbers::pi / 2 + std::atan(climb)) / 2)));
    }
}

TEST_CASE("A return lands square on its turn", "[ride-outline][abt4076][smoke-test]") {
    const auto outlines = three_layers();
    for (const size_t index : {0, 1, 2, 3}) {
        const auto &foot = outlines.foot(index), &lands = outlines.landing(index);
        CAPTURE(index);
        const double leg = std::hypot(lands.x - foot.x, lands.depth - foot.depth);
        CHECK(leg >= wire - 1e-12);
        CHECK_THAT((lands.x - foot.x) / leg, WithinAbs(std::sin(lands.phi), 1e-9));
    }
}

TEST_CASE("A return keeps its azimuth over a layer nothing lifts", "[ride-outline][smoke-test]") {
    const auto outlines = three_layers();
    const double azimuth = std::asin(wire / radii[1]);
    CHECK_THAT(outlines.leaving(0).phi, WithinAbs(-azimuth, 1e-12));
    CHECK_THAT(outlines.foot(0).x, WithinAbs(-wire, 1e-12));
}

TEST_CASE("A return with nothing wound beneath it lies at its lane, however far round", "[ride-outline][smoke-test]") {
    // It comes in from the outer layer of the section beside, and lands on the innermost one (ABT #1487's stacked sections).
    const double azimuth = 0.9;
    const RideOutlines outlines(radii, {{radii[0], wire, -radii[0] * azimuth, radii[2], wire / 2}}, {});
    CHECK_THAT(outlines.foot(0).x, WithinAbs(-radii[0] * std::sin(azimuth), 1e-12));
    CHECK_THAT(outlines.leaving(0).x, WithinAbs(outlines.foot(0).x, 1e-12));
    for (const double radius : radii) {
        CHECK(outlines.at(radius).lifted());
    }
    CHECK(least_distance(outlines.at(radii[0]), outlines.at(radii[1])) >= wire - 1e-9);
}

TEST_CASE("The outline settles however far out a wire goes from it", "[ride-outline][smoke-test]") {
    // A wire that leaves the second layer for a lane well outside it (past an insulated gap): the seat for its corner
    // moves the place it leaves at.
    for (double gap = 0; gap < 4 * wire; gap += wire / 10) {
        for (double azimuth = 0; azimuth < 0.2; azimuth += 0.005) {
            const std::vector<double> layers{7e-3, 7e-3 + wire, 7e-3 + 2 * wire + gap};
            const RideOutlines outlines(layers, {{layers[1], wire, -layers[1] * 0.06, layers[0], wire / 2},
                                                 {layers[2], wire, -layers[2] * azimuth, layers[1], wire / 2}}, {});
            // And it leaves where its bend has room.
            CHECK(outlines.at(layers[1]).has_room(outlines.leaving(1), 1, wire / 2));
        }
    }
}

TEST_CASE("The corners of three returns that land on a layer and three that leave it settle together", "[ride-outline][smoke-test]") {
    // A candidate the magnetic adviser winds for an isolated buck-boost: the corners move one another, so a step shortened for
    // good when one of them overshoots never got there.
    const std::vector<double> radii{6.92421678322e-3, 7.98621678322e-3, 8.88021678322e-3, 9.55621678322e-3,
                                    10.4502167832e-3, 11.5122167832e-3, 12.4062167832e-3, 13.0822167832e-3};
    std::vector<RideReturn> returns{{radii[4], 1.062e-3, 0, radii[1], 0.531e-3}, {radii[5], 1.062e-3, 0, radii[4], 0.531e-3}};
    for (const double along : {-0.870202145815e-3, -1.54676720849e-3, -2.22333227116e-3}) {
        returns.push_back({radii[3], 0.676e-3, along, radii[2], 0.338e-3});
    }
    for (const double along : {-1.12972703645e-3, -2.00806760008e-3, -2.8864081637e-3}) {
        returns.push_back({radii[6], 0.676e-3, along, radii[3], 0.338e-3});
    }
    const RideOutlines outlines(radii, returns, {});
    const auto& outline = outlines.at(radii[3]);
    for (size_t index = 5; index < returns.size(); ++index) {
        CAPTURE(index, outlines.leaving(index).x);
        CHECK(outline.has_room(outlines.leaving(index), 1, returns[index].bendRadius));
    }
}

TEST_CASE("An outline is never made up for a layer that is not wound", "[ride-outline][smoke-test]") {
    CHECK_THROWS(three_layers().at(8.0e-3));
    CHECK_THROWS(RideOutlines(radii, {{8.0e-3, wire, 0.0, radii[0], wire / 2}}, {}));
    CHECK_THROWS(RideOutline({{0, 0, 7e-3}, {0, -6.9e-3, 1e-3}}));
}

// A lane past its turn leaves tangentially off the back of the turn. The lap up to there runs over the returns on the
// connection face: the outline's length, longer than the circle's. Callers divide it by the outline's whole length.
TEST_CASE("A tangential lead off a turn over returns stands at its share of the turn's outline", "[ride-outline][abt4076][smoke-test]") {
    // Returns on the +x half only, so the two halves of the lap differ.
    const double azimuth = std::asin(wire / radii[1]);
    const auto outline = RideOutlines(radii, {{radii[1], wire, radii[1] * azimuth, radii[0], wire / 2},
                                              {radii[1], wire, 2 * radii[1] * azimuth, radii[0], wire / 2}}, {}).at(radii[1]);
    REQUIRE(outline.lifted());
    TerminalTurnPath path;
    path.shape = MAS::ColumnShape::ROUND;
    path.wrapDirection = -1;
    path.cornerRadius = path.laneBound = radii[1];
    path.faceHalfStraight = path.lateralHalfStraight = 0;
    path.length = outline.length();
    path.outline = outline;
    ConnectionRoute exit;
    exit.kind = ConnectionKind::TERMINAL_EXIT;
    exit.winding = "w";
    exit.plannedBendRadius = wire;
    auto entrance = exit;
    entrance.kind = ConnectionKind::TERMINAL_ENTRANCE;
    const double lane = radii[1] + 0.4e-3;
    for (const auto& [route, x] : {std::pair{exit, lane}, std::pair{entrance, -lane}}) {
        const auto lead = OpenMagnetics::Coil::plan_terminal_tangential_lead(route, path, x);
        CHECK(lead.tangentPoint[1] > 0);   // off the back of the turn
        // The outline has the connection face ahead (+depth), the lead's frame at -z.
        const auto there = outline.at_along(outline.crossing() + lead.along);
        CAPTURE(x, lead.along);
        CHECK_THAT(there.x, WithinAbs(lead.tangentPoint[0], 1e-9));
        CHECK_THAT(there.depth, WithinAbs(-lead.tangentPoint[1], 1e-9));
        CHECK_FALSE(lead.crossesFarSide);
    }
}

}  // namespace

TEST_CASE("A turn over the returns of both connection faces is lifted by each on its own half (ABT #4203)", "[ride-outline][smoke-test][abt4203]") {
    // The face of three_layers(), and one opposite it with a single return under the outer layer.
    const auto front = three_layers();
    const RideOutlines back(radii, {{radii[2], wire, 0.0, radii[1], wire / 2}}, {});
    const auto both = front.with_opposite(back), turned = back.with_opposite(front);
    CHECK(both.at(radii[0]).length() == front.at(radii[0]).length());
    CHECK(both.at(radii[1]).length() == front.at(radii[1]).length());   // the opposite return is outside this layer: nothing changes
    for (const double radius : {radii[1], radii[2]}) {
        const auto &a = front.at(radius), &b = back.at(radius), &c = both.at(radius), &d = turned.at(radius);
        const double circle = 2 * std::numbers::pi * radius;
        INFO("radius " << radius * 1e3 << " mm");
        // What each face adds to the lap is added once, and the two faces see one and the same curve.
        CHECK_THAT(c.length() - circle, WithinAbs(a.length() - circle + b.length() - circle, 1e-12));
        CHECK_THAT(d.length(), WithinAbs(c.length(), 1e-12));
        CHECK_THAT(c.peak(), WithinAbs(a.peak(), 1e-15));
        CHECK_THAT(d.peak(), WithinAbs(b.peak(), 1e-15));
        CHECK_THAT(c.crossing(), WithinAbs(c.length() - d.crossing(), 1e-12));
        for (const double share : {-0.9, -0.4, 0.0, 0.3, 0.8}) {
            CHECK_THAT(c.at_x(share * radius).depth, WithinAbs(a.at_x(share * radius).depth, 1e-12));
            CHECK_THAT(d.at_x(share * radius).depth, WithinAbs(b.at_x(share * radius).depth, 1e-12));
        }
        RideOutlinePlace last = c.at_along(0);
        const int samples = 4000;
        for (int i = 0; i <= samples; ++i) {
            const auto here = c.at_along(c.length() * i / samples);
            const auto there = d.at_along(std::fmod(c.length() * i / samples + d.crossing(), d.length()));
            REQUIRE(std::hypot(here.x + there.x, here.depth + there.depth) < 1e-10);   // half a lap apart
            REQUIRE(std::hypot(here.x - last.x, here.depth - last.depth) <= c.length() / samples + 1e-12);   // one unbroken wire
            last = here;
        }
        CHECK_THAT(std::hypot(last.x - c.at_along(0).x, last.depth - c.at_along(0).depth), WithinAbs(0, 1e-10));
    }
    // A return's place on its layer is the same place, however long the back of the lap has grown.
    const auto &before = front.landing(2), &after = both.landing(2);
    CHECK(after.x == before.x);
    CHECK_THAT(both.at(radii[2]).at_along(after.along).x, WithinAbs(before.x, 1e-12));
    CHECK_THAT(both.at(radii[2]).at_along(after.along).depth, WithinAbs(before.depth, 1e-12));
}

TEST_CASE("The halves of a turn over the returns of both faces meet between the two lifts, wherever that is (ABT #4203)", "[ride-outline][smoke-test][abt4203]") {
    const auto over = [](double azimuth) { return RideOutlines(radii, {{radii[1], wire, azimuth * radii[1], radii[0], wire / 2}}, {}); };
    const double r = radii[2];
    // One return on each face, the first further and further round towards the other: it lands short of the quarter lap (a return
    // lands square on its own face), but lifts the turn past it.
    const auto back = over(0);
    for (const double azimuth : {-1.5, 0.0, 1.2, 1.5}) {
        INFO("azimuth " << azimuth << " rad");
        const auto front = over(azimuth);
        const auto &a = front.at(r), &b = back.at(r);
        const auto c = a.with_opposite(b), d = b.with_opposite(a);
        const double circle = 2 * std::numbers::pi * r;
        if (std::abs(azimuth) == 1.5) {   // the premise: this lift runs past the quarter lap
            CHECK((azimuth > 0 ? a.pieces().back().phi0 : -a.pieces().front().phi1) > std::numbers::pi / 2);
        }
        CHECK_THAT(c.length(), WithinAbs(a.length() + b.length() - circle, 1e-12));
        CHECK_THAT(d.length(), WithinAbs(c.length(), 1e-12));
        const int samples = 4000;
        for (int i = 0; i <= samples; ++i) {
            const auto here = c.at_along(c.length() * i / samples);
            const auto there = d.at_along(std::fmod(c.length() * i / samples + d.crossing(), d.length()));
            REQUIRE(std::hypot(here.x + there.x, here.depth + there.depth) < 1e-10);
        }
    }
    // Where the two lifts would meet no turn can lie over both: the reason is an enum, for the advisers.
    const auto far = over(1.5), near = over(-1.5);
    try {
        far.with_opposite(near);
        FAIL("two lifts that overlap were joined");
    }
    catch (const WindingRefusedException& refused) {
        CHECK(refused.reason() == WindingRefusalReason::RETURN_TOO_FAR_ROUND);
    }
}
