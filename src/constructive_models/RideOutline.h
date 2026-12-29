#pragma once
#include <cstddef>
#include <map>
#include <memory>
#include <numbers>
#include <vector>

// ABT #4076 (Alf, 2026-12-24): a round column's turn as it lies over the returns beneath it. The wire is pulled taut: it
// follows the column's circle, leaves it on a straight tangent to the first return, passes over it and comes back, so it
// is lifted only where something lies under it. Seen along the column axis that is the convex hull of the column's circle
// (at the layer's radius) and of the returns, each a disc as far out as the wire's centre has to stay from the return's.
//
// Frame: x along the connection face, depth from the column axis towards that face (the frame of MKF's row-end judges).
// phi is the azimuth of the outward normal from the connection plane, x = sin(phi), depth = cos(phi).
namespace OpenMagnetics {

// A disc the taut wire passes round: the column (0, 0, the layer's radius) or a return. Or a seat: the arc from azimuth `from`
// to `to` of the layer's own circle moved out over the returns, where a lead or a return corners off the turn (RideOutlines).
struct RideDisc {
    double x = 0;
    double depth = 0;
    double radius = 0;
    double from = -std::numbers::pi, to = std::numbers::pi;
    bool seat() const { return to - from < 2 * std::numbers::pi; }
};

struct RideOutlinePiece {
    bool arc = false;
    RideDisc disc;                    // arc: the disc it follows
    double phi0 = 0, phi1 = 0;        // the normal's azimuth at its two ends (equal on a straight)
    double x0 = 0, depth0 = 0;        // its two ends
    double x1 = 0, depth1 = 0;
    double length = 0;
};

// A place on an outline: `along` is measured from the back of the column (phi = -pi).
struct RideOutlinePlace {
    double along = 0;
    double x = 0;
    double depth = 0;
    double phi = 0;
};

class RideOutline {
  public:
    // The hull of `discs`, the first of which is the column's own circle. Throws when a disc reaches past the back of the
    // column, where a return never lies.
    explicit RideOutline(const std::vector<RideDisc>& discs);

    const std::vector<RideOutlinePiece>& pieces() const { return _pieces; }
    const std::vector<RideDisc>& discs() const { return _discs; }
    double radius() const { return _discs.front().radius; }
    double length() const { return _length; }
    // How far the wire stands off the column's circle on the connection plane's side: 0 where nothing lifts it.
    double peak() const { return _peak; }
    bool lifted() const { return _pieces.size() > 1; }
    // Where the outline crosses the connection plane (x = 0 towards the connection face).
    double crossing() const { return _crossing; }

    RideOutlinePlace at_along(double along) const;
    // The place whose wire `step` further out lies `length` along its own path from the connection plane (+x positive).
    RideOutlinePlace at_length_outside(double length, double step) const;
    // On the connection face's half, at x. Throws when |x| is not less than the outline's half width.
    RideOutlinePlace at_x(double x) const;
    // The nearest place on the connection face's half that a wire from (x, depth) meets square.
    RideOutlinePlace square_from(double x, double depth) const;
    // Whether a corner at `place` has its bend's room: on a circle no smaller than the column's or, unless `onCircle`, on a
    // straight, for `room` along the wire towards +x (wireSide 1) or -x (-1), the side the turn's wire lies on. A circle
    // goes on for at least `rest` past that; what is left of a straight made for its bend is taken up by the bend beyond it.
    bool has_room(const RideOutlinePlace& place, int wireSide, double room, bool onCircle = false, double rest = 0) const;
    // This outline with the seat a corner square to the connection face needs at `x`; itself where it has the room.
    RideOutline with_corner(double x, double bendRadius, int wireSide, double climb = 0) const;
    // This turn as it also lies over the returns of the opposite connection face (ABT #4203): its half there is `opposite`'s half on
    // its own face, turned half a lap about the column. `opposite` is the same turn as that face alone lifts it. The half on this
    // face, and what is asked of it, stay: only `along`, measured from the back of the column, grows by what the back gains.
    // Refused (WindingRefusalReason::RETURN_TOO_FAR_ROUND) where the two faces' returns reach so far round that their lifts meet.
    RideOutline with_opposite(const RideOutline& opposite) const;

  private:
    std::shared_ptr<const RideOutline> _opposite;
    std::vector<RideDisc> _discs;
    std::vector<RideOutlinePiece> _pieces;
    double _length = 0;
    double _peak = 0;
    double _crossing = 0;
};

// A return laid across the connection face, under every turn at or outside its lane.
struct RideReturn {
    double laneRadius = 0;   // the layer it lands on: the radius its wire ends up at
    double height = 0;       // its wire, along the depth
    double along = 0;        // where it lies, signed arc length from the connection plane at laneRadius (+x positive)
    double fromRadius = 0;   // the layer its wire leaves
    double bendRadius = 0;   // of its two corners: the straight wire each needs in the turn it meets
    // The least a corner's bend leaves of the turn before that bends on: the wire's coating is thick. Less is no piece of wire.
    double coating = 0;
};

// A terminal lead of a turn at `radius`, leaving the connection face square at `x`. Its turn's wire lies towards +x of it (1, an
// exit: a turn travels towards -x) or towards -x (-1, an entrance).
struct RideLead {
    double radius = 0;
    double x = 0;
    double bendRadius = 0;
    int wireSide = 1;
    // Its turn's rise per length. A lead that first runs along the column bends off the climb there, which takes
    // bendRadius * tan((90 degrees + climb) / 2) of the turn; one straight out of the face takes no more than that.
    double climb = 0;
    double coating = 0;   // as RideReturn's
};

// Every layer of a round column as it lies over the returns of one connection face.
//   * A return lies on the layer beneath its lane as that layer lies there, one layer step off it (on the bare column where
//     nothing is wound beneath), and keeps its place along its own row of returns: neighbouring returns that touch go on
//     touching where the layer beneath them is lifted, and over a layer nothing lifts each keeps its azimuth.
//   * A corner (a lead's, or a return's at either end) bends off its turn, which needs the turn straight or gently curved under
//     the bend. A lead leaves its layer's own circle, so leads side by side stand to one another as on a turn
//     nothing lifts. Where that circle is not there, or a return's corner would fall on the tight bend over a return, the turn lies there on its own circle moved out along the
//     connection plane's normal, no further than the returns ask: all the corners of a layer on one circle. That circle is at
//     most the displaced half turn (RideShape::HALF_TURN), so the outline takes no more room than it.
class RideOutlines {
  public:
    RideOutlines(std::vector<double> layerRadii, std::vector<RideReturn> returns, std::vector<RideLead> leads);

    // The outline of a turn at `radius`, one of the layers' radii. Throws for any other.
    const RideOutline& at(double radius) const;
    // The place on its layer's outline where return `index` lands, and on the layer its wire comes from where it leaves.
    const RideOutlinePlace& landing(size_t index) const { return _landings.at(index); }
    const RideOutlinePlace& leaving(size_t index) const { return _leavings.at(index); }
    // Where return `index` lies on its lane: its wire's centre (`along` is not stated).
    const RideOutlinePlace& foot(size_t index) const { return _feet.at(index); }
    // Every turn as it also lies over the returns of the opposite face, whose outlines are `opposite` (RideOutline::with_opposite).
    RideOutlines with_opposite(const RideOutlines& opposite) const;

  private:
    std::vector<size_t> _landsOn, _leavesFrom;   // the layers of each return
    std::vector<double> _radii;
    std::vector<RideOutline> _outlines;   // by layer
    std::map<size_t, RideOutlinePlace> _landings, _leavings;
    std::vector<RideOutlinePlace> _feet;
};

}  // namespace OpenMagnetics
