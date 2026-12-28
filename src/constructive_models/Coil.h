#pragma once

#include <limits>
#include <memory>
#include "constructive_models/RideOutline.h"
#include "constructive_models/MasMigration.h"
#include "constructive_models/Insulation.h"
#include "constructive_models/Core.h"
#include "processors/Inputs.h"
#include "constructive_models/Wire.h"
#include "constructive_models/Bobbin.h"
#include "physical_models/WireBend.h"
#include "json.hpp"

#include <MAS.hpp>
#include <array>
#include <map>
#include <vector>
#include <set>
#include <functional>
#include <optional>
#include "support/Exceptions.h"

using namespace MAS;
using json = nlohmann::json;

namespace OpenMagnetics {

using BobbinDataOrNameUnion = std::variant<Bobbin, std::string>;
using WireDataOrNameUnion = std::variant<Wire, std::string>;


class Winding : public MAS::CoilFunctionalDescription {
    private:
        WireDataOrNameUnion wire = std::string("Dummy");  // Initialize with valid default

    public:
        const WireDataOrNameUnion & get_wire() const { return wire; }
        WireDataOrNameUnion & get_mutable_wire() { return wire; }
        // ABT #611: this member SHADOWS MAS::CoilFunctionalDescription::wire (it holds the
        // richer OpenMagnetics::Wire), and serializing through the base is the natural way to
        // emit schema-clean MAS json — so the base member is kept in sync on every write, or
        // base to_json silently emits the 'Dummy' placeholder and the file re-winds with a
        // 12.5 um dummy wire (the 25/26 PSPS delivery's hair-thin 298-turn winding).
        void set_wire(const WireDataOrNameUnion & value) {
            this->wire = value;
            if (std::holds_alternative<std::string>(value)) {
                MAS::CoilFunctionalDescription::set_wire(std::get<std::string>(value));
            }
            else {
                MAS::CoilFunctionalDescription::set_wire(static_cast<MAS::Wire>(std::get<Wire>(value)));
            }
        }

        void set_isolation_side_from_index(size_t windingIndex);
        Winding(const MAS::CoilFunctionalDescription& winding) {
            if (winding.get_connections()) {
                set_connections(winding.get_connections());
            }

            set_isolation_side(winding.get_isolation_side());
            set_name(winding.get_name());
            set_number_parallels(winding.get_number_parallels() > 0 ? winding.get_number_parallels() : 1);
            set_number_turns(winding.get_number_turns());
            set_wound_with(winding.get_wound_with());
            auto wireVariant = winding.get_wire();
            if (std::holds_alternative<std::string>(wireVariant)) {
                set_wire(std::get<std::string>(wireVariant));
            }
            else {
                set_wire(std::get<MAS::Wire>(wireVariant));
            }
        };
        
        // Default constructor - initialize all members
        Winding() : MAS::CoilFunctionalDescription() {
            set_isolation_side(IsolationSide::PRIMARY);
            set_name("");
            set_number_parallels(1);
            set_number_turns(1);
            // Parent's wire is set via base class, child's wire is default-initialized above
            MAS::CoilFunctionalDescription::set_wire(std::string("Dummy"));
        }
        
        // Copy constructor
        Winding(const Winding& other) : MAS::CoilFunctionalDescription(other), wire(other.wire) {}
        
        // Move constructor
        Winding(Winding&& other) noexcept : MAS::CoilFunctionalDescription(std::move(other)), wire(std::move(other.wire)) {}
        
        // Copy assignment
        Winding& operator=(const Winding& other) {
            if (this != &other) {
                MAS::CoilFunctionalDescription::operator=(other);
                wire = other.wire;
            }
            return *this;
        }
        
        // Move assignment
        Winding& operator=(Winding&& other) noexcept {
            if (this != &other) {
                MAS::CoilFunctionalDescription::operator=(std::move(other));
                wire = std::move(other.wire);
            }
            return *this;
        }
        
        virtual ~Winding() = default;

        Wire resolve_wire();
};

// ABT #492: which plane a connection marker's rectangle routes in.
enum class RoutePlane {
    // The winding-window XY cross-section every other rectangle in the coil lives in (default —
    // every marker that existed before ABT #492 is WINDOW_XY and completely unchanged).
    WINDOW_XY,
    // The core's front/back (YZ) face — where there are no lateral legs — used by the DRAGBACK of a
    // Z interleaved inter-section return: manufacturing routes that return as vertically as
    // possible on this face, riding as a local radial bump over the intervening sections' build, so
    // it consumes NO winding-window space. Coordinates/dimensions keep the coil's usual meaning
    // (index 0 = radial, index 1 = axial for overlapping layers), the rectangle just lives at an
    // azimuth outside the XY cut. Consequences for consumers:
    //   - The XY Painter must SKIP these markers (out of plane; a dedicated YZ view is a future
    //     feature).
    //   - They never block window turn slots and never charge a layer/section filling factor
    //     (they always carry an empty `layer`).
    //   - Their copper length is carried EXPLICITLY in `routedLength`, like every marker's: no
    //     consumer may infer it from the rectangle (a radial climb of a tall RECTANGULAR/FOIL wire
    //     can be SHORTER than the wire's own height, so even "the longer dimension" misreads it).
    FRONT_YZ,
    // ABT #2879: a toroid's TOP face (+Z), where the return of a ring wound Z runs azimuthally back
    // at its last turn's radius (ConnectionRoute::toroidalReturn). Out of the XY cut like FRONT_YZ:
    // the XY Painter skips the rectangle, it blocks no slot and charges no filling factor; its copper
    // is its routedLength.
    TOROID_TOP_FACE,
};

// ABT #2879: how a toroidal Z return leaves its ring. RISER_AT_LAST_TURN: the last turn's inner
// crossing (its bore leg, at the ring's radius and the last turn's azimuth) carries on straight up,
// past the top face, to the lane height; at that height the wire steps radially out to its lane
// radius (0 for lane 0) and bends into the azimuthal arc.
enum class ToroidalReturnDeparture {
    RISER_AT_LAST_TURN,
};

// ABT #2879: how a toroidal Z return reaches the next ring. WRAP_AT_DROP_AZIMUTH: at the drop
// azimuth the wire leaves the lane radially OUTWARD over the top face at the lane height, goes down
// the core's outside and back in along the bottom face at the next ring's level -- the top, outside
// and bottom of the ring's last turn, whose inner crossing was the riser -- and then rises in the bore
// as the next ring's first turn. The drop azimuth is NOT that turn's station: the bottom face takes
// the wire from the drop azimuth to it (ToroidalReturn::landingWaypoints).
enum class ToroidalReturnLanding {
    WRAP_AT_DROP_AZIMUTH,
};

// ABT #2879: how a lifted turn comes back down past the returns it rides over. TWO_BENDS: a plain
// step, two opposite bends of ToroidalTurnLift::bendRadius between stepDownStartRadius (the end of the
// plateau, where the first bend starts) and stepDownEndRadius (where the second ends, the turn back at
// its own height); a vertical joins the two bends when the lift is more than twice the bend radius,
// else they meet tangent (an S of two arcs). No ramp at any other angle.
enum class ToroidalStepDown {
    TWO_BENDS,
};

// ABT #2879 (Alf, 2026-12-03): the return of a toroidal ring wound Z, ring j -> ring j+1, one per
// parallel. "The return turns on a wire that runs at constant radius, on the top part (+Z), from the
// same radius that the last turn: when it finishes in its internal XY coordinate, we just increase a
// bit the height, and do a azimuthal wire there, at that radius." Every length in metres, every angle
// in radians, azimuths about the core axis in the core's XY plane (atan2(y, x) of the turn coordinates),
// radii from the core axis. Heights are above the core's TOP face; MKF lays a ring's top-face run as
// far above that face as its inner crossing is from the winding window's wall (windowRadius - r).
struct ToroidalReturn {
    RoutePlane plane = RoutePlane::TOROID_TOP_FACE;
    int64_t laneIndex = 0;            // = the parallel: lanes side by side radially, lane i at ringRadius + i * wire OD
    double ringRadius = 0;            // the radius of ring j's inner crossings (its last turn's)
    double laneRadius = 0;            // the arc's centreline radius: ringRadius + laneIndex * wire OD
    double laneHeight = 0;            // the arc's centreline height above the top face: ring j's top-run height, plus
                                      // the largest lift of ring j's turns under the arc, plus one wire OD (touching)
    double startAzimuth = 0;          // the last turn's azimuth, where the riser stands
    double dropAzimuth = 0;           // where the arc ends and the wrap leaves (ToroidalReturnLanding)
    double sweep = 0;                 // signed arc from startAzimuth to dropAzimuth: negative = clockwise seen from +Z
    double wireOuterDiameter = 0;     // the lane wire's OD, the bump it lays
    double nextRingRadius = 0;        // the radius of ring j+1's inner crossings
    ToroidalReturnDeparture departure = ToroidalReturnDeparture::RISER_AT_LAST_TURN;
    ToroidalReturnLanding landing = ToroidalReturnLanding::WRAP_AT_DROP_AZIMUTH;
    // The bottom-face path of the wrap, XY {x, y} at ring j+1's radius: the drop azimuth's point, then
    // ring j+1's first turn's (the turn named ConnectionRoute::toTurn). Equal when the two coincide.
    std::vector<std::vector<double>> landingWaypoints;
};

// ABT #2879: a turn whose TOP-face run rides over one or more toroidal Z returns (and over the lifted
// turns of the rings beneath it): the bumps add up, ring k of a section rises k wire ODs. Units and
// frame as ToroidalReturn. The run leaves the turn's inner crossing at plateauStartRadius (the turn's
// own radius: its bore leg carries on straight up by `lift`), stays `lift` above its own height up to
// stepDownStartRadius and steps down as `stepDown` says, back at its own height from stepDownEndRadius.
struct ToroidalTurnLift {
    std::string turn;
    std::string winding;
    double lift = 0;                  // added to the run's height above the top face
    double height = 0;                // the run's own height above the top face, unlifted (windowRadius - r)
    double plateauStartRadius = 0;
    double stepDownStartRadius = 0;
    double stepDownEndRadius = 0;
    double bendRadius = 0;            // = ConnectionLayout::wireBendRadius of the turn's winding
    ToroidalStepDown stepDown = ToroidalStepDown::TWO_BENDS;
};

// ABT #685 (Alf, 2026-08-16): WHAT a connection between two electrically-consecutive turns of one
// conductor physically IS. wind() already decides this — from the winding order (U or Z), from
// whether the two turns share a layer/section, and from whether the run crosses intervening
// layers — and then throws the decision away, publishing only rectangles. Every downstream
// consumer therefore had to GUESS it back from turn coordinates: MVB++'s 3D ConductorBuilder ran
// an isZReturn() heuristic (median pitch, filar-count thresholds, sign-of-advance rules, each
// tuned against a design where it had been wrong), and the YZ Painter kept a third copy of the
// same guess. Publishing the kind here makes MKF the single owner, exactly as the winding
// geometry itself is (Alf: "MVB++ ALWAYS follows MKF").
enum class ConnectionKind {
    TERMINAL_ENTRANCE,   // the conductor's start, routed out to its terminal
    TERMINAL_EXIT,       // the conductor's end, routed out to its terminal
    U_ADJACENT,          // serpentine turnaround: both connected turns sit at the SAME axial edge
    U_TANGENTIAL,        // same-section U: one constant-height tangential run, no vertical stub
    Z_DRAGBACK,          // return to the FAR end of the next layer — the classic dragback
    // ABT #685: the conductor FINISHING, not returning. The last layer holds exactly one turn of
    // this parallel and it is the conductor's last, so the wire simply crosses the window in one
    // revolution to land on it — the Turn chunk with a full-height pitch, not a connection. It
    // lays NO ride: nothing outside it has to bulge over a return that was never laid. True of
    // both winding orders (Alf: "which is also true for the U winding case").
    FINAL_LANDING,
    EDGE_CONTINUATION,   // run along the window edge, across the layers it passes over
    LAYER_SQUEEZE        // book-keeping only: the slot a CROSSED layer loses. No copper of its own
};

// One rectangle of radial space reserved by a terminal/connection lead crossing a layer boundary,
// used when real winding geometry is enabled (Settings::get_coil_use_real_winding_geometry). It
// both feeds the section filling factor and is drawn by the Painter for debugging.
struct ConnectionReservedSpace {
    std::string section;
    std::string layer;                // the conduction layer this lead squeezes (empty for terminal leads)
    std::string winding;              // the winding whose lead reserves the space
    int64_t parallel = -1;            // the parallel whose lead reserves the space (each parallel of a
                                      // bifilar/N-filar group is its own conductor with its own leads)
    std::vector<double> coordinates;  // centre of the reserved rectangle, cartesian as turns are
    // Which system `dimensions` (and `rotation`) are expressed in — the same declaration layers,
    // sections and turns carry, so a consumer reads it instead of inferring the window shape:
    //   CARTESIAN: {X extent, Y extent}, the convention every rectangle in a rectangular winding
    //       window uses. It does NOT depend on the layer orientation — a consumer wanting the extent
    //       along a layer's TURN axis indexes [1] for OVERLAPPING layers (turns stack axially) and [0]
    //       for CONTIGUOUS ones (turns run laterally), and the reverse for the layer axis.
    //   POLAR: {radial extent, azimuthal extent} with `rotation` the azimuth of the radial axis, as
    //       built by toroidal_connection_reserved_spaces. A toroidal lead runs RADIALLY, so its length
    //       is [0] whatever the layers orientation says. The centre stays cartesian either way,
    //       matching toroidal turns.
    CoordinateSystem coordinateSystem = CoordinateSystem::CARTESIAN;
    // ABT #492: the plane this rectangle routes in. WINDOW_XY (default) for everything in the
    // winding-window cross-section; FRONT_YZ for the out-of-plane dragback segments of a Z
    // interleaved inter-section return (see RoutePlane above for the consumer contract).
    RoutePlane plane = RoutePlane::WINDOW_XY;
    std::vector<double> dimensions;
    // ABT #492 loss-reader audit: the centerline COPPER LENGTH this marker charges to the
    // connection resistance, set by EVERY emitter from its own geometry. Authoritative for
    // resistance ONLY — `coordinates`/`dimensions` stay the geometric truth for painters and
    // blocking. It exists because inferring the run from the rectangle was structurally wrong in
    // two ways: an orientation-derived index misread every segment running along the OTHER axis (a
    // U stub counted as one wire width), and "the longer dimension" misread a radial climb of a
    // tall RECTANGULAR/FOIL wire (wire height > climb run). Space-only book-keeping markers (the
    // per-layer squeezes; the copper they represent is carried by the DRAWN segments of the same
    // route) set it to 0. A marker with it UNSET is an emitter bug: markers are always freshly
    // emitted at runtime, and WindingOhmicLosses throws on it (no-fallback rule).
    std::optional<double> routedLength;
    double rotation = 0;              // degrees, for diagonal links (Z continuations); 0 = axis-aligned
    // A terminal lead routes a winding end out to the bobbin window border (entrance/exit). It is
    // drawn and its length feeds the connection loss, but it does not squeeze a conduction layer.
    // A non-terminal lead is an inter-layer transition that squeezes the crossed layer.
    bool isTerminal = false;
    // ABT #229: distance from the window edge this run routes along to the run's INNER side (i.e.
    // the run occupies the band [edge, edge -/+ edgeDepth] ... [edgeDepth - wireHeight, edgeDepth]).
    // Each edge-routed run (terminal lead or U interleaved continuation) is allocated its own row by
    // the per-edge row allocator so the K parallels of an N-filar group no longer coincide; blocking
    // (compute_connection_blocked_slots_per_layer) derives each crossed layer's freed slots from the
    // DEEPEST run crossing it. 0 = not an edge-routed run (radial exits, stubs, Z diagonals).
    double edgeDepth = 0;
    // The depth, from the stack's base, at which the edge-row allocator stacked the row this run
    // lies in: 0 for a row flush at the edge (it meets no other row radially), else the bottom of
    // the deepest row it meets. Taken before the ABT #844 snap moves a flush row onto its turn, so
    // it says where the ALLOCATOR put the row, not where the snap drew it. Set on the edge run of a
    // terminal lead and of an edge continuation; empty on every other rectangle.
    std::optional<double> edgeRowStackDepth;
    // ABT #685: the CLASSIFICATION this rectangle belongs to (see ConnectionKind), and the two
    // turns it connects. Several rectangles make up one route (a stub, an edge run, a second
    // stub), and they are grouped back into that route by (winding, parallel, fromTurn, toTurn).
    // A terminal lead names only the turn it attaches to; its other end is the terminal itself.
    ConnectionKind kind = ConnectionKind::LAYER_SQUEEZE;
    std::string fromTurn;
    std::string toTurn;
    // ABT #1174 (WP5, MAS-RFC 0016): the outer diameter of the sleeve over this terminal lead
    // (inner diameter + 2 x wall x layers), empty for an unsleeved lead. A sleeved lead's edge row
    // is laid at this diameter (spec section 15: its reserved run is the bare wire), and it is the one lead the ABT #684 margin keep-out lets into
    // the margin band (see Coil::check_lead_margin_keep_out). Stubs keep the wire's own size: the
    // part of the sleeve reaching under the first turn (overlapIntoWinding) is not reserved in 2D.
    std::optional<double> sleeveOuterDiameter;
};

// ABT #685: one BUMP. A return laid at `radius` makes every turn at or outside that radius on the
// same face ride `height` further out — the local radial displacement the RoutePlane comment above
// describes, made explicit so consumers stop re-deriving it. Levels within half a wire merge.
//
// ABT #2274 (Alf, 2026-11-05: "MKF owns the placement"): MKF also decides WHERE each return lies --
// its face (`side`) and, on a round column, the azimuth off the connection plane its lane takes
// (ConnectionRoute::laneAzimuth) -- and the ride is computed from that placement. A turn riding over
// a lane `offPlane` off the plane has its half on that face translated along the face normal, and the
// translation that just clears a lane of wire `height` at radius r, phi off the plane, is the exact
// circle reach  r cos(phi) - sqrt((r - height)^2 - r^2 sin^2(phi))  -- `height` itself on the plane.
// That translation is `rise`, and it is what ride_at sums. A consumer draws `rise`; it never
// re-derives it.
struct ConnectionRideLevel {
    int side = 0;        // 0 = the PRIMARY isolation side's face, 1 = every other side's face
    double radius = 0;   // the lane's destination radius, in the layer-axis coordinate
    double height = 0;   // the lane's wire: a round section's outer diameter, a non-round one's radial depth
    double offPlane = 0; // the largest ConnectionRoute::laneAzimuth among the level's returns [rad] (round column)
    double rise = 0;     // how far a turn riding over the level is displaced along the face normal [m]
};

// ABT #1423: a terminal lead that leaves the winding TANGENTIALLY, straight off the end of a lateral
// face straight of a rectangular column, instead of bending off the connection face.
//
// Real winding lays a terminal lead radially out of the connection face (-Z, the bobbin frame
// below): the wire runs along that face's straight from the crossing and bends through
// ConnectionRoute::plannedBendRadius onto the radial run. That bend needs plannedBendRadius of
// straight between the lead's slot and the face's corner. A rectangular wire wound on edge bends
// edgewise there, at its IEC 60317-0-2 radius, and on a former whose corner is itself sized to that
// radius the face straight is shorter than the bend (realwinding_rect_wire_rect: a 12.5425 mm bend
// against a 5.4207 mm half straight). The wire then does what a winder does: it is not bent off the
// face at all. The last turn runs along its lateral face towards the connection face and simply
// carries on, straight, past the point where the corner would have started; the entrance arrives
// the same way on the other lateral face. The corner and the connection-face half straight are no
// longer the turn's copper; the straight lead is.
//
// Frame: the bobbin frame of ConnectionRoute::pinWaypoints -- MVB++'s concentric frame, column axis
// Y, the connection face at -Z -- with x measured from the WOUND column's own axis. Turns are
// CLOCKWISE seen from +Y: from the crossing on the -Z face a turn runs towards -X, round the -X-Z
// corner, along the -X face towards +Z, ..., along the +X face towards -Z and back to the crossing.
// So the entrance leaves along the -X face and the exit along the +X face.
// One turn found across a terminal lead's drawn straight: where it meets the lead's line, the two
// heights there and by how much their copper overlaps axially (half heights summed minus the gap).
struct LeadTurnCollision {
    std::string turnName;
    double distanceOut = 0;   // |z| of the meeting point, in the TangentDeparture frame [m]
    double leadHeight = 0;    // the lead's y there [m]
    double turnHeight = 0;    // the turn's pitch-true y there [m]
    double overlap = 0;       // (lead height + turn height) / 2 - |leadHeight - turnHeight| [m], > 0
};

// Alf, 2026-10-25 (draw and report): a condition of a tangent terminal lead that MKF does not model.
// The lead is still drawn, on the best route the geometry MKF has gives it (each condition says which),
// and analyze_results reports the condition with its numbers (LEAD_ROUTE_NOT_MODELLED). Real winding
// does not refuse the coil for it.
enum class TangentLeadCondition {
    // A dragback lane rides `rideHeight` over the connection face at the lead's radius: it displaces
    // that face and lengthens the lateral face by as much in a consumer that draws the ride. The lead
    // leaves where the UNRIDDEN lateral face straight ends -- the frame every turn length and the clash
    // check are charged in -- along the lateral face's own line.
    DRAGBACK_RIDE,
    // The turn is wound on a lateral column whose axis lies `columnAxisX` from the main one. The lead is
    // drawn in that column's own frame (x from its axis) with the main column's winding sense,
    // clockwise seen from +Y; the sense of a lateral column's turns is not modelled.
    LATERAL_COLUMN,
    // The lead is assigned to pin `pinName`. Its pin run starts where the tangent lead ends, on the
    // window border at the lead's own x, and is planned as a level run from there: the lead's climb
    // (its pitch slope) is not carried into the run.
    PIN_RUN,
    // The revolution the departure shortens, `revolutionFrom` -> `revolutionTo`, changes layer, so its
    // stations carry no pitch of a helix: the lead is drawn level at its station's height.
    LAYER_CHANGING_REVOLUTION,
    // The conductor has no other station (a one-turn winding): there is no pitch to climb, the lead is
    // drawn level at the station's height, and the entrance and exit both shorten that one turn.
    SINGLE_REVOLUTION,
};

struct TangentLeadUnmodelled {
    TangentLeadCondition condition = TangentLeadCondition::DRAGBACK_RIDE;
    double rideHeight = 0;     // DRAGBACK_RIDE [m]
    double columnAxisX = 0;    // LATERAL_COLUMN [m]
    std::optional<std::string> pinName;   // PIN_RUN: the pin's name, when it has one
    std::string revolutionFrom;   // LAYER_CHANGING_REVOLUTION
    std::string revolutionTo;     // LAYER_CHANGING_REVOLUTION
};

struct TangentDeparture {
    // The lateral face the lead continues: -1 = the -X face (entrance), +1 = the +X face (exit).
    int face = 0;
    // The connection face's half straight at this turn's standoff, from its midpoint to where its
    // corner begins: the room the radial lead's bend did not fit in (route.plannedBendRadius > it).
    double connectionFaceHalfStraight = 0;
    // Distance along that face, from the face's midpoint (z = 0) towards the connection face, to the
    // end of its straight -- where the corner would begin, and where the lead leaves: the face's
    // half straight at this turn's standoff, columnDepth + standoff - the turn's bend radius.
    double distanceAlongFace = 0;
    // The departure point on the wire's centreline, {x, y, z}: x = face * (columnWidth + standoff),
    // z = -distanceAlongFace, y = where the turn's pitch-true helix is there (the station plus or
    // minus the advance share of the cut-off part, turnLengthRemoved).
    std::vector<double> point;
    // Unit vector along which the lead leaves the winding, from `point` outward: the face straight's
    // own direction, climb included, so lead and face straight are ONE straight line.
    std::vector<double> direction;
    // The charged lead: from `point` along `direction` to the plane of the window border at the front
    // (the radial route's border, moved to the connection face's depth), and its length.
    std::vector<double> end;
    double length = 0;
    // The copper the first (entrance) or last (exit) revolution no longer has: the connection face's
    // half straight plus the quarter corner, at that turn's bend radius. Already taken off that
    // turn's length by wind().
    double turnLengthRemoved = 0;
    // The turn whose revolution was shortened (the one that carries its length).
    std::string shortenedTurn;
    // Every other turn that winds its corner across this lead's straight, closer than their half
    // heights (Alf, 2026-10-24: a lead that cannot be routed without a collision is still drawn along
    // this route, and analyze_results reports the collision; real winding does not refuse it).
    std::vector<LeadTurnCollision> collisions;
    // What of this lead's route MKF does not model (see TangentLeadCondition), in the order found.
    // Empty for a lead drawn on a route MKF models in full.
    std::vector<TangentLeadUnmodelled> unmodelled;

    // ABT #1705: which construction this is. LATERAL_FACE is ABT #1423 above: exitSlot empty, the lead
    // runs from `point` to the window border. OFF_THE_BACK is a lead whose lane lies at or beyond its
    // turn's half extent along the connection face (TerminalTangentialLead): the route KEEPS its
    // exitSlot (the lane its radial run lies at) and its waypoints (their projection), and a consumer
    // draws, in this order, the turn up to `point` (its pitch-true height there, alongTurn from the
    // crossing), the climb at `point` from point[1] to rowHeight (the route's stub, or its ramp when
    // rampLength is set, exactly as at a lane on the face), the level straight from `point` along
    // `direction` to `end` (length `length`), then one corner of cornerRadius about cornerCentre
    // through cornerAngle onto the radial run, which begins at cornerEnd = {lane, rowHeight, 0}. Its
    // frame is the route's own connection face: x along the face, y the turn axis, z = -1 towards the
    // face (side 1 mirrors the bobbin's z). turnLengthRemoved is |alongTurn|: the turn's copper from
    // the tangent point to the crossing, which the lead replaces; charge_tangent_departures takes it
    // off shortenedTurn (the attach turn), as it does for a LATERAL_FACE departure.
    // OFF_THE_FACE_END (Alf, 2026-10-25, spec S0: a lead on the OTHER half of the crossing -- an exit on
    // x < 0 or an entrance on x > 0 -- is accepted, and MKF plans its tangential departure too) is such a
    // lead on that other half: its turn runs on past the crossing along the face straight to its end, the
    // lead leaves there level and straight along the face line, then one 90 degree corner of cornerRadius
    // turns it onto the radial run, which begins at cornerEnd = {lane, rowHeight, face line - cornerRadius}
    // (TerminalTangentialLead). The fields mean what they mean for OFF_THE_BACK; `face` is the lane's sign.
    // turnLengthRemoved is then -|alongTurn|: the turn's copper past the crossing is ADDED to its length.
    // ABT #3576: in both, the lead's own copper up to the face line -- the straight, the corner and the radial run
    // from the corner's end to the line the turn's front runs along (lengthToFaceLine, TerminalTangentialLead) -- is
    // charged on shortenedTurn with turnLengthRemoved taken off: the straight runs along the side of the column where
    // the turn would, in its place in the window, so its resistance, the flux it links and the field it stands in are
    // the turn's. The route's routedLength starts at the face line, as every radial lead's. 0 for LATERAL_FACE, whose
    // routedLength is its whole straight.
    enum class Kind { LATERAL_FACE, OFF_THE_BACK, OFF_THE_FACE_END };
    Kind kind = Kind::LATERAL_FACE;
    double alongTurn = 0;
    double lengthToFaceLine = 0;
    double rowHeight = 0;
    double cornerRadius = 0;
    double cornerAngle = 0;
    std::vector<double> cornerCentre;
    std::vector<double> cornerEnd;
};

// Alf, 2026-10-26 (spec section 17, supersedes spec C4): a terminal lead that collides or does not fit
// is never refused while winding a design from the user's MAS or the web. MKF plans and draws it on its
// best route and records each finding here, on the route (ConnectionRoute::findings, a pin run's on
// PinLeadRoute::findings and then on its route). Advisers refuse any design that carries one
// (real_winding_refusal). A tangent lead's TangentDeparture::collisions (ABT #2012) and ::unmodelled
// (ABT #2061) stay where they are and FEED this list: get_connection_reserved_spaces copies each of them
// into its route's findings, so the route's list is the one complete record.
enum class LeadFindingKind {
    TURN_COLLISION,       // TangentDeparture::collisions: a turn wound across the tangent lead (`collision`)
    ROUTE_NOT_MODELLED,   // TangentDeparture::unmodelled: a condition of the route MKF does not model (`unmodelled`)
    CROSSES_FAR_SIDE,     // a tangential lead's straight meets its turn past the turn's far side
    NO_RADIAL_RUN,        // a tangential lead's corner ends past the border its radial run must reach
    MEETS_CORE_LEG,       // a lead off the back of its turn meets the core's outer leg
    LEADS_TOO_CLOSE,      // a tangential lead comes closer to another lead than their coated radii
    TIED_LEADS_COLLIDE,   // no order of tied leads keeps every member's turn clear of its siblings' leads
    LANES_COLLIDE,        // two leads that can meet in 3D stand closer along the face than their extents
    PIN_RUN_COLLIDES,     // every candidate run to the pin shares copper; the most direct one is drawn
    LIFT_TOO_SHORT,       // an off-face exit's lift (liftLength) and its bend onto the run need more axial room than the stub has
    LANES_DO_NOT_FIT,     // spec section 22: a lead fits neither its group's half of the face nor the spare half's unused lanes
    LEVEL_ROW_CLASH,      // ABT #2274: a lead's level row at its lane meets other copper (a lead, a turn, a dragback); the
                          // consumer refuses the part (throws with this witness) and may draw it only as a diagnostic
    NO_CONSISTENT_RAMP,   // ABT #2274 (Alf, 2026-11-09, G2): the ramp a lead needs moves its slot to where it needs another,
                          // and no standoff up to the face end moves its slot to where it needs none; drawn as planned, refused
    LANE_TRAVEL_NO_ROOM,  // ABT #2645: on its way from its closing station to its return's lane a wire is forced along its
                          // layer by what is wound under it, into the end of its section; stated as far as the section
                          // lets it travel, the consumer refuses the part
    LEADS_WIDER_THAN_CORE_SLOT,   // ABT #2904: the terminal leads do not fit the slot in a pot core's wall, side by side or
                                  // with each winding's exits over its entrances (CoilLanePlanJudge.h lane_core_slot_width)
    LEAD_OUTSIDE_CORE_OPENING,    // ABT #2904: the terminal lead leaves the winding window at a height where the core's
                                  // opening for the leads is closed (CoreLeadSlot::openFrom / openTo: an RS set's round half)
    LAYER_STEPS_COLLIDE,   // ABT #3536: two wires change layer across each other and their lanes leave no room for one to
                           // step over the other (Coil::judge_layer_step_crossings); the consumer refuses the part
};

// ABT #3536: the room a wind left short between a turn and a terminal lead, in the winding's own terms, so that the wind
// can be laid again with it (Coil::rewind_with_room_for_the_leads): the turn whose copper the lead meets, the turn the
// lead belongs to, how far one copper is inside the other, and how far apart their centrelines have to be.
struct LeadRoomShortfall {
    std::string turn;
    std::string leadTurn;
    double overlap = 0;
    double reach = 0;
};

struct LeadFinding {
    LeadFindingKind kind = LeadFindingKind::TURN_COLLISION;
    // What was found, with its numbers (the text the refusal used to carry).
    std::string witness;
    std::optional<LeadTurnCollision> collision;       // TURN_COLLISION
    std::optional<TangentLeadUnmodelled> unmodelled;  // ROUTE_NOT_MODELLED
    std::optional<LeadRoomShortfall> shortfall;       // LANES_DO_NOT_FIT: a first or last turn passing another lead
};

// Alf, 2026-10-25 (draw and report; ABT #2071): copper of the drawn design that overlaps other copper,
// in the winding-window section (the frame turns and connection reserved spaces are in). Never a
// refusal: the design is drawn as wound and routed, analyze_results reports each kind, and the Painter
// draws `region` in red (a consumer that welds, like MVB++'s CAD, fuses it instead).
enum class CopperOverlapKind {
    TURN_TURN,   // two turn stations' outlines (coating included) overlap
    LEAD_TURN,   // a terminal lead is drawn across a turn
    LEAD_LEAD,   // two terminal leads are drawn through each other
};

struct CopperOverlap {
    CopperOverlapKind kind = CopperOverlapKind::TURN_TURN;
    std::string first;           // a turn's name, or a lead's ("entrance lead of '<turn>'")
    std::string firstWinding;
    std::string second;          // the turn or lead it overlaps
    std::string secondWinding;
    // The depth the two outlines interpenetrate: the least distance one would have to move for them
    // only to touch [m], > 0. For a tangent lead across a turn: LeadTurnCollision::overlap.
    double overlap = 0;
    // LEAD_TURN only: the lead leaves tangentially, and the collision is its TangentDeparture's (the
    // turn's corner meets the lead's straight out on the connection face, LeadTurnCollision).
    bool tangentLead = false;
    // The overlapping copper as a closed polygon {x, y} in the section, in order: exact for straight
    // outlines, round ones sampled along their arcs. For a tangent lead, the lead's own radial band
    // across the axial band in which the two coppers overlap.
    std::vector<std::vector<double>> region;
};

// Alf, 2026-10-25 (draw and report; ABT #2071): a turn station whose copper lies outside the winding
// window it is wound in -- in the ferrite or past the former. Never a refusal: the design is drawn as
// wound, analyze_results reports it (TURNS_OUTSIDE_WINDOW), and the Painter draws `regions` in red.
// Judged in the winding-window section against the bobbin's rectangular winding windows (the same
// envelope are_turns_inside_winding_window tests), from the turn's own outline (its dimensions, shape
// and rotation): exact, no padding. A turn that only touches a window side is inside.
struct TurnOutsideWindow {
    std::string turn;
    std::string winding;
    // The window the turn belongs to: the one it overruns least (a multi-column coil has several).
    size_t windowIndex = 0;
    // How far the turn's copper reaches past that window [m], > 0: the largest of its four overruns.
    double overrun = 0;
    // Which side that largest overrun is past.
    enum class Side { OUTER, INNER, TOP, BOTTOM } side = Side::OUTER;
    // The copper outside the window as closed polygons {x, y} in the section (one per side it crosses):
    // exact for straight outlines, round ones sampled along their arcs.
    std::vector<std::vector<std::vector<double>>> regions;
};

// ABT #2274 (Alf, 2026-11-05: "MKF counts the bump"): a turn whose ride over the Z returns pushes its
// copper into the core. A return laid at a radius lifts every turn at or outside it on that face by
// the return's wire (ConnectionLayout::ride_at, the bump of ABT #685). Seen across the column, the
// lifted turn is its own outline with its half on that face translated `ride` further out along the
// face normal, the two halves joined by straights of length `ride` on the lateral faces -- what
// MVB++ draws ("the bump affects the -Z half only"). Where that copper meets an outer leg of the
// core (the core room of ABT #1487, OutsideLinkRoomGeometry: a PQ's legs outside its E/2 bore beyond
// G/2), the turn does not fit the core: an E core's straight legs leave the lifted turn room, a PQ's
// round bore does not.
struct RideOverCoreContact {
    std::string turn;
    std::string winding;
    int side = 0;                        // the face whose half is lifted (0: -z, 1: +z)
    double turnRadius = 0;               // the turn's layer-axis coordinate [m]
    double ride = 0;                     // ConnectionLayout::ride_at(turnRadius, side) [m]
    size_t rideLevels = 0;               // how many return levels at or inside the turn make that ride
    double copperRadius = 0;             // half the turn's radial copper extent (coating included) [m]
    std::vector<double> point;           // {x, z}: the centre of the copper that meets the leg, across the column [m]
    std::string witness;                 // the contact, with numbers
};

// ABT #1907 (Alf, 2026-10-18): a FOIL end that leaves through the END FACE (connections[].exit:
// axial) on its stated lead conductor (connections[].leadConductor, a round wire). The lead lies
// on the sheet's OUTER face, tangent to it -- copper on copper, no gap and no overlap ("the lead
// touches the foil") -- along the sheet's whole height (the ATTACH), and runs on, straight along
// the turn axis, out of the window, through the bobbin's flange, to one lead diameter beyond the
// flange's outer face (with no bobbin wall: one lead diameter beyond the window edge).
//
// Frame: the window half-plane of ConnectionRoute::waypoints (layer axis, turn axis), metres, at
// the crossing on the connection face; `alongFace` is the one coordinate off that plane. The
// route's `waypoints` are the lead's projection on the half-plane inside the window, from the
// attach's far end to the window edge, at `layerAxis`; `exitSlot` is empty (the lane along the
// face is `alongFace`).
struct AxialLead {
    // The lead's centreline on the layer axis: the sheet's centre plus half the sheet's conducting
    // thickness plus half the lead's conducting diameter, so the two coppers are tangent.
    double layerAxis = 0;
    // The stated lead conductor: its conducting (copper) and outer (coated) diameters.
    double conductingDiameter = 0;
    double outerDiameter = 0;
    // The attach, on the turn axis: from the sheet edge away from the exit (attachFrom) to the
    // sheet edge the lead leaves by (attachTo). The lead touches the sheet along all of it.
    double attachFrom = 0;
    double attachTo = 0;
    // The window edge (the flange's inner face), the outer face of the flange there (= windowEdge when
    // the bobbin has no wall) and where the lead's rise along its column ends: on the window edge's row,
    // half an outer diameter inside the edge, tangent to the flange (ABT #2291: it never crosses the flange).
    double windowEdge = 0;
    double flangeOuterFace = 0;
    double end = 0;
    // Distance along the connection face from the crossing to the lead's centreline, measured the
    // way the sheet runs away from the crossing at this end (an entrance: the way its first turn
    // leaves; an exit: back along the way its last turn arrives). The leads of one winding end
    // stand side by side in parallel order, each one outer diameter wide: the k-th at the sum of
    // the earlier ones' outer diameters plus half its own. So the sheet's end at the crossing is
    // alongFace - outerDiameter / 2 from it, and the next parallel's sheet -- wound over this one
    // -- begins exactly past this lead.
    double alongFace = 0;
    // The lead's copper length: from attachFrom to end.
    double length = 0;
    // ABT #2291 (Alf, 2026-11-06): at `end` the lead turns 90 degrees and runs along the layer axis
    // -- out of the connection face, along Z in 3D -- at `end` on the turn axis, from layerAxis to
    // radialEnd: the window border plus half the lead's outer diameter, where every radial terminal run
    // of the window ends. The corner is bent at the route's plannedBendRadius. radialLength =
    // radialEnd - layerAxis; the route's routedLength is length + radialLength, and its waypoints are
    // the attach's far end, the corner (layerAxis, end) and (radialEnd, end), in electrical order.
    double radialEnd = 0;
    double radialLength = 0;
    // ABT #1907 (Alf, 2026-10-19): the WELD STRIP that joins lead and sheet, like the solder/weld
    // seam along a real foil tab. Tangent copper touches along a line only, which carries no
    // current, so the strip is the copper that makes lead and sheet ONE conductor. A consumer
    // draws it as a rectangular bar fused to both coppers; its numbers are these, never its own.
    //   - Layer axis: from the sheet's centre (layerFrom, half-way through the sheet's copper) to
    //     the lead's centreline (layerTo = layerAxis). It therefore crosses the sheet's outer face
    //     and the tangent line, so its faces cut both coppers across instead of touching them.
    //   - Along the face: centred on the lead's centreline (alongFace), `width` wide: the chord of
    //     the lead's copper circle at half a radius from the sheet face, sqrt(3)/2 of the lead's
    //     conducting diameter. Its side faces meet the lead's surface at 30 degrees, half a radius
    //     off the sheet, never tangentially, and the strip stays inside the lead's own column (it
    //     is narrower than the lead's outer diameter, so it lies on this parallel's sheet only).
    //   - Turn axis: the attach, from attachFrom to attachTo (from = attachFrom, to = attachTo).
    // The wind is refused when the strip cannot be laid this way (see Coil.cpp addTerminalLead).
    struct WeldStrip {
        double layerFrom = 0;
        double layerTo = 0;
        double width = 0;
        double from = 0;
        double to = 0;
    } weld;
};

// ABT #1336: the path of a terminal route's attach turn along its connection face, from the crossing
// (x = 0) outwards: a straight of faceHalfStraight on either side, then an arc of cornerRadius. The
// turn climbs its advance uniformly over `length`, its whole path (MVB++ draws it so), which is how
// Coil::terminal_turn_height_at stands it at a lane. laneBound is how far from the crossing a lead
// and its ramp may leave the face: the straight on a rectangular column, the radius of the arc the
// face is on a round or oblong one. Built by Coil::terminal_turn_path.
//
// ABT #2257 (Alf, 2026-11-04): one REVOLUTION of a real-winding conductor and the point of the
// winding-window section it passes through half way round. Under real winding a turns-description
// entry is a STATION, the conductor's crossing of the connection plane (the 2-D section), and a layer
// of N turns lays N+1 of them (fence post): each revolution runs from one station to the conductor's
// next station IN THE SAME LAYER. A conductor changing layer does it by a connection (a link in the
// connection plane, or a dragback), not by a revolution, so a layer change starts no revolution.
// The revolution climbs its advance (the step from its first station to its last) uniformly along its
// whole path (MVB++ appendRoundWrap / appendRectWrap, the model Coil::terminal_turn_height_along
// reads), and the column it wraps is mirror-symmetric about the plane of the crossing, so half its
// path is the far crossing, opposite the connection plane: there it stands at the MIDPOINT of its two
// stations, axially (the helix of an overlapping layer) and radially (the spiral of a contiguous one).
struct RevolutionHalfPath {
    size_t fromTurn = 0;               // index in the turns description of the station it leaves
    size_t toTurn = 0;                 // index of the station it reaches (the conductor's next one)
    std::vector<double> coordinates;   // {x, y} half way round, in the section frame of the stations
};

// ABT #1705: seen across the column, the turn is a rounded rectangle about the wound column's axis
// (the connection face at -z): straights of half length faceHalfStraight along x (the connection
// face) and lateralHalfStraight along z (the lateral faces), joined by arcs of cornerRadius. ROUND:
// both straights 0, the arc is the turn. OBLONG: the connection face is the cap, so faceHalfStraight
// is 0 and lateralHalfStraight the stadium's straight. laneBound is the turn's half extent along the
// face (faceHalfStraight + cornerRadius): a lane at or beyond it leaves tangentially off the back of
// the turn (Coil::plan_terminal_tangential_lead). rideLength is the part of `length` the dragback
// rides add on the lateral faces: 2 (rideOwnFace + rideBackFace), the rides that push this route's
// connection face and the opposite face out (ConnectionLayout::ride_at).
struct TerminalTurnPath {
    ColumnShape shape;
    double length;
    double faceHalfStraight;
    double cornerRadius;
    double laneBound;
    double lateralHalfStraight = 0;
    double rideLength = 0;
    double rideOwnFace = 0;    // the ride pushing this route's connection face out
    double rideBackFace = 0;   // the ride pushing the opposite face out
    // The coated size of the attach turn's own wire, and of the lead conductor its stub is (the stated
    // lead conductor, else the winding's wire). A sleeve covers only the lead beyond the stub
    // (ConnectionRoute::sleeveOuterDiameter: "stubs keep the wire's own size"), so where a turn passes a
    // sibling's stub inside the winding these two sizes, not the sleeve's, set the clearance.
    double turnWireDiameter = 0;
    double stubDiameter = 0;
    // Alf, 2026-10-25 (spec RW-size; P7 "exact geometry everywhere"): the REAL coated sections of the
    // attach turn and of the stub's conductor across their runs, in the winding window (radial, axial):
    // a RECTANGULAR (rectangular or foil) conductor is its outer width along the layer axis (radial) by
    // its outer height along the turn axis (axial), the frame MKF lays every wire in; a round one (round,
    // litz, planar trace treated as its outer size) is a disc of the diameter above, and the two extents
    // then equal it. Coil::terminal_turn_path sets them; a lead's extent ALONG THE LANE and its thickness
    // in the section follow from them (CoilPins.cpp lead_lane_extent / lead_section_thickness).
    bool turnRectangular = false;
    double turnRadialExtent = 0;
    double turnAxialExtent = 0;
    bool stubRectangular = false;
    double stubRadialExtent = 0;
    double stubAxialExtent = 0;
    // ABT #2274 (agent 27): the way the attach turn travels along the face (ConnectionRoute::wrapDirection): -1, the
    // clockwise frame every length above is stated in (the turn leaves the crossing towards -x), +1 a counter-clockwise
    // turn (a mirrored window), which is that frame mirrored in x. Coil::terminal_turn_path sets it from the route and
    // the attach turn's orientation; Coil::terminal_lane_along reads a lane x through it.
    int wrapDirection = -1;
    // ABT #2274 item E (agent 47): the attach turn's height at the crossing (its station) and its signed axial advance
    // in the wire's direction, as terminal_lane_plan is given them (attachAxial / attachAdvance), so a ramped lead's
    // BUILT climb (CoilTerminalClimb.h) can be planned where its footprint is asked for. NaN: not known.
    double attachStation = std::numeric_limits<double>::quiet_NaN();
    double attachAdvance = std::numeric_limits<double>::quiet_NaN();
    // ABT #4076: the attach turn as it lies over the returns beneath it (ConnectionLayout::rideOutlines), where one lifts it;
    // `length` is then this outline's, and terminal_lane_along reads a lane on it. No lead's level stretch
    // is in it: the lanes are what this path is asked for, and terminal_lead_along lays the lead's own under it.
    std::optional<RideOutline> outline = std::nullopt;
};

// Alf, 2026-10-25 (spec S0/S1): Coil::terminal_lane_plan's answer, one entry per route. `slots` is
// terminal_exit_slots' answer; `halves` the half of the connection face each terminal lead packs on
// (-1: x <= 0, +1: x >= 0; 0 for any other route); `bundleRanks` the rank of the lead's bundle on its
// half and face (0 = placed first, nearest the crossing), empty for any other route.
struct TerminalLanePlan {
    std::vector<std::optional<double>> slots;
    std::vector<int> halves;
    std::vector<std::optional<int64_t>> bundleRanks;
    // Spec section 17: per route, TIED_LEADS_COLLIDE and LANES_COLLIDE found while laying the lanes.
    std::vector<std::vector<LeadFinding>> findings;
    // Spec section 22: per route, whether the terminal lead overflowed onto the OTHER half (its
    // isolation group's leads did not fit `halves`); `halves` stays the group's own half.
    std::vector<bool> overflowed;
    // Spec P5, real winding, per route: the attach turn's span and the tangential flag the planner
    // judged the lead's meetings with (ConnectionRoute::laneTurnSpan / laneTangential).
    std::vector<std::optional<std::pair<double, double>>> turnSpans;
    std::vector<std::optional<bool>> tangential;
};

// ABT #1705 (Alf, 2026-10-11 / 2026-10-24): a terminal lead whose lane lies at or beyond its turn's
// half extent along the connection face (TerminalTurnPath::laneBound) leaves -- an entrance joins --
// TANGENTIALLY off the back of the turn: a level straight tangent to the turn, then ONE corner of the
// lead's plannedBendRadius onto its radial run at the lane. The corner's centre lies on the column's
// mid plane (z = 0), one bend radius inside the lane, so a lane exactly at the turn's half extent
// leaves straight down the side with no corner at all. Plan coordinates (x, z) are the frame of the
// route's own connection face: x the lane axis, z = -1 towards that face; `along` is the signed path
// length from the crossing along the attach turn to the tangent point (positive towards +x).
//
// Alf, 2026-10-25 (spec S0): a lead on the OTHER half of the crossing (`farHalf`: an exit at x < 0, an
// entrance at x > 0) does not reach the back of the turn the way the turn runs. Its turn runs on past
// the crossing along the connection face's straight; the lead leaves at the straight's end (the
// crossing itself on a round column, whose face has no straight) level along the face line, and one
// 90 degree corner of its plannedBendRadius turns it onto its radial run at the lane, the corner's
// centre one bend radius outside the face line and one inside the lane. If the lane lies closer to the
// crossing than the straight's end plus the bend radius, the lead leaves the straight that much earlier
// (no straight). A lane closer to the crossing than one bend radius is refused.
struct TerminalTangentialLead {
    double lane = 0;
    double along = 0;
    std::vector<double> tangentPoint;   // {x, z} on the turn's centreline
    std::vector<double> cornerStart;    // {x, z}: where the straight meets the corner
    std::vector<double> cornerCentre;   // {x, z}
    std::vector<double> cornerEnd;      // {x, z}: where the corner meets the radial run, x = lane
    double cornerAngle = 0;             // radians, in [0, pi): past pi/2 the corner is larger than the turn's own
    double straightLength = 0;
    // The lead's copper from tangentPoint to the line the turn's front runs along (z = -(lateralHalfStraight +
    // cornerRadius), no ride): the straight, the corner, and the radial run from cornerEnd to that line -- negative
    // where the corner ends beyond it (farHalf). The radial run of every lead is measured from that line on.
    double lengthToFaceLine = 0;
    bool farHalf = false;               // spec S0: an exit at x < 0 or an entrance at x > 0 (OFF_THE_FACE_END)
    // Spec section 17: the straight meets the turn past the far side of the turn (|along| > half its
    // path); planned anyway, crossing its own turn, and reported (LeadFindingKind::CROSSES_FAR_SIDE with
    // farSideWitness, the numbers) on the route.
    bool crossesFarSide = false;
    std::string farSideWitness;
};

// ABT #2645 (Alf, 2026-12-08, "Rise only as forced"): how the wire of a return travels from the closing station of the
// layer it leaves -- where that layer's last wrap ends, on the connection plane -- to its lane, on a round column
// where that lane lies off the plane (ConnectionRoute::laneAzimuth > 0). It travels in a straight line (uniform in
// azimuth) and gains ConnectionRoute::laneClimb on the way: only as much as what is wound under it on its layer rises
// over that angle, less half of the room MKF left under it (Coil::compute_ride_placement states the rule).
enum class LaneApproach {
    // The wire rises on its way to its lane (laneClimb is not 0), or its lane is on the plane and there is no way to go.
    CLIMBING,
    // Nothing under the wire forces it up: it travels to its lane at its closing station's height (laneClimb is 0).
    LEVEL
};

// ABT #685: one connection of one conductor, as MKF drew it — the record MVB++ realises in 3D and
// the painters draw. `waypoints` is the route in the winding-window half-plane, (layer axis, turn
// axis), in path order from `fromTurn` to `toTurn`; a consumer follows it, it never invents one.
struct ConnectionRoute {
    std::string winding;
    int64_t parallel = -1;
    std::string fromTurn;
    std::string toTurn;
    ConnectionKind kind = ConnectionKind::U_ADJACENT;
    int side = 0;                                  // which face the out-of-plane part routes on
    // ABT #3536, real winding, routes of windings wound together (woundWith): the band the conductor is wound in,
    // as the name of its first winding and the conductor's place in it (Coil::get_band). The band is one bundle:
    // its terminals take their lanes as the parallels of a single winding do. Empty on a winding wound on its own.
    std::optional<std::pair<std::string, int64_t>> band;
    // ABT #2274 (Alf, 2026-11-05: "MKF owns the placement"): on a ROUND column, the azimuth off the
    // connection plane at which a route that lays a lane (Coil::compute_ride_placement: a Z dragback,
    // an inside edge continuation) lies, radians, >= 0. Frame: the bobbin frame of pinWaypoints with
    // the connection face of `side` at -Z (a face-1 route's frame is turned 180 degrees about the
    // column); the lane's centre is at x = -r sin(a), z = -r cos(a) for lane radius r. Returns of
    // one conductor share one column; columns whose copper can meet sit side by side, one coated
    // envelope apart. Empty on every other route, and on every route of a non-round column, where
    // the face is flat and the ride does not depend on where along it the lane lies.
    std::optional<double> laneAzimuth;
    // ABT #2645 (Alf, 2026-12-08, "Rise only as forced"): set with laneAzimuth. How the wire reaches that lane from its
    // closing station (LaneApproach), and the height it gains on the way along the turn axis, metres, signed like its
    // layer's advance; 0 where it travels level and on the plane. A consumer draws the layer's last wrap climbing to
    // the closing station at the connection plane, and from there a straight travel (uniform in azimuth) to the
    // closing station's height plus laneClimb at the lane.
    std::optional<LaneApproach> laneApproach;
    std::optional<double> laneClimb;
    // ABT #4076: this return's place in ConnectionLayout::rideOutlines of its side (RideOutlines::leaving, foot and landing).
    // Only on a route that lays a lane its side's turns ride over, on a round column. Filled by get_connection_layout.
    std::optional<size_t> rideReturn;
    // ABT #2274 (Alf, 2026-11-06: "MKF owns each return lane's x along the face"): on a FLAT-faced
    // column (rectangular, or a stadium's straight), the position along the connection face at which a
    // route that lays a lane (Coil::compute_ride_placement) runs, metres. Frame: the face of `side` in
    // its own frame (a face-1 route's frame is turned 180 degrees about the column), x = 0 at the
    // connection crossing, a wrap departing the crossing towards -x. Spec S0: the PRIMARY isolation
    // group's lanes lie on the -x half and every other group's on the +x half (a stadium column, whose
    // cap apex leaves no -x side to the crossing, lays every group on +x). One lane per conductor, the
    // returns of one conductor sharing it (the layer-reuse rule), lanes one lane width apart. Empty on
    // every other route, and on every route of a round column (see laneAzimuth).
    std::optional<double> laneOffset;
    // ABT #2274 (agent 22, after agent 21: "MKF publishes each dragback's x"), on a Z_DRAGBACK of a FLAT-faced column:
    // the interval along the connection face its copper takes, [from, to] in metres in the frame of laneOffset --
    // laneOffset -/+ half the lane's width (a round or litz wire's outer diameter, a flat wire's narrower outer
    // dimension: it runs on its flat). Coil's level-row judge meets a lead with a dragback only where their
    // intervals along the face overlap; a consumer draws the dragback there and refuses one drawn elsewhere.
    // Empty on every other route and on a round column (laneAzimuth).
    std::optional<std::pair<double, double>> dragbackAlongFace;
    std::vector<std::vector<double>> waypoints;    // {layerAxis, turnAxis} centres, in path order
    double routedLength = 0;                       // summed copper of the route's segments
    // A TOROIDAL terminal lead (Alf, 2026-10-30, "Build toroid routes"): its waypoints are cartesian
    // {x, y} in the core's plane, centred on the core, from the lead's window-border end to its turn
    // (an exit's reversed) -- the radial run toroidal_connection_reserved_spaces reserves. Such a lead has
    // no connection face, so no lane, slot or wrap direction; its copper is its footprint in that plane.
    bool toroidal = false;
    // ABT #2879: on a TOROIDAL Z_DRAGBACK (toroidal == true), the return of a ring wound Z, laid on the top face
    // (ToroidalReturn). Its `waypoints` are then XY {x, y}: the last turn, the lane at the start azimuth, the arc
    // sampled every 5 degrees or less, the lane at the drop azimuth, then landingWaypoints. Empty on every other route.
    std::optional<ToroidalReturn> toroidalReturn;
    // ABT #1174: the sleeve's outer diameter on a sleeved TERMINAL route, empty otherwise.
    std::optional<double> sleeveOuterDiameter;
    // ABT #1269: where this SLEEVED lead crosses the margin's INNER face, on the turn axis and in
    // the coil's own frame -- the window edge inset by the margin of the section the lead's turn is in
    // (not the widest margin in the window, which may lie inside this section's copper). It is the END CONDITION
    // the sleeve realises: AN-18 has the tubing run "from the transformer pin to inside of the
    // margin barrier", so a consumer draws the sleeve from the terminal to this crossing and on by
    // ConnectionSleeve::overlapIntoWinding, instead of guessing a length. Empty on an unsleeved
    // route, and on a sleeved one whose section states no margin (nothing to cross).
    std::optional<double> marginInnerFace;
    // Spec section 15 (Alf, 2026-10-26: "The sleeve goes only until the winding layers start; it is
    // designed to maintain insulation around the bobbin and the core, not between the wires, so the
    // terminal space should be reserved for the normal wire, without sleeve"). The sleeve's planned
    // in-window extent, as arc lengths along `waypoints` measured from the lead's WINDOW-BORDER end
    // (an entrance's first waypoint, an exit's last). `sleeveWindingEntry`: where the lead first
    // meets a wound layer, conduction or insulation ("where the layer stack starts", Alf 2026-10-26;
    // this replaces ABT #1269's end at marginInnerFace, which stays published as the margin's face).
    // Planning throws when the lead meets no layer. `sleeveSpan`: that entry plus the sleeve's
    // stated ConnectionSleeve::overlapIntoWinding, the length the sleeve covers (a span past the
    // polyline's end lies on the attach turn); empty when the sleeve states no overlap. Inside the
    // winding area the lead is sized by its bare coated wire (thick_lead_envelope, CoilPins.cpp).
    // Both empty on an unsleeved route.
    std::optional<double> sleeveWindingEntry;
    std::optional<double> sleeveSpan;
    // ABT #1172 (WP3, RFC 0013): a TERMINAL route whose winding end is assigned to a bobbin pin
    // continues past the window border to that pin. `pinName` names it (empty = no pin, the
    // route ends at the border as before); `pinWaypoints` is that continuation as 3D points in
    // the bobbin frame (MVB++ concentric frame: column axis Y, leads on the -Z front face), in the
    // same electrical order as `waypoints` (entrance: pin end first; exit: window exit first),
    // from the window exit to where the wrap starts, one coated radius (or a whole wrap level)
    // beyond the plane the pin leaves (ABT #1237, Coil::route_leads_to_pins). The last leg is level
    // and TANGENT to the wrap circle (pin radius + coated radius about the pin axis), so the wire
    // goes on round the pin without a corner (ABT #1640); the wrap's sense follows it. The exit
    // carries MKF's own slot along the flange (x, Coil::terminal_exit_slots: the x the in-window
    // run is drawn at) and ride-over lift (z). `routedLength` includes it.
    std::string pinName;
    std::vector<std::vector<double>> pinWaypoints;
    // ABT #1172: the centreline bend radius `pinWaypoints` were PLANNED for, metres -- the same
    // value as PinLeadRoute::plannedBendRadius, copied here because this is the struct a consumer
    // can actually reach (get_connection_layout().routes); PinLeadRoute is route_leads_to_pins'
    // return value and never reaches the enriched magnetic.
    //
    // A consumer that rounds these corners MUST draw a radius <= this one, or refuse. The legs
    // are offset d >= R - (R - r)/sqrt(2) off each obstacle face for exactly this R, so a larger
    // bend cuts the edge it turns around and puts copper inside the pin rail. Equals the lead's
    // own coated radius when no bend was declared, which says MKF planned SHARP corners -- so a
    // magnetic enriched by a caller that never set Settings::coil_lead_bend_radius_factor (the
    // WASM/web path, an older saved design, a plain mas_autocomplete) says so on the object
    // instead of leaving the consumer to trust an ambient setting that is no longer in scope.
    double plannedBendRadius = 0;
    // ABT #1336 (Alf, 2026-09-21: "Ramp off the helix"; real winding only). Set when this lead's
    // axial STUB, from its turn to its edge row (waypoints 0 -> 1), is shorter than the 2R its two
    // bends need -- a straight stub bends in the turn surface onto the axis and again out of it onto
    // the radial run, each taking plannedBendRadius of it. It is then drawn as a RAMP ON THE TURN'S
    // SURFACE: a cosine S, y = h (1 - cos(pi s / S)) / 2 along the turn over the extent S, tangent
    // to the turn at both ends and of continuous curvature, climbing the stub height h; then one bend
    // onto the radial run. The value is S, measured along the turn, = pi sqrt(h Rg / 2): the S's
    // curvature peaks at h pi^2 / (2 S^2) = 1/Rg, and Rg = (1/R^2 - 1/rho^2)^(-1/2) leaves room for
    // the surface's own curvature 1/rho across the wire (rho = the turn's radius on a round or
    // oblong column; a flat face adds none), so the wire's total curvature stays at 1/R. The radial
    // bend's R of level run after the S is not included. The ramp projects on this section as the
    // stub itself, so waypoints, reservations and blocking are unchanged. Empty: a straight stub, no
    // stub, contiguous layers, or not a real winding.
    std::optional<double> rampLength;
    // ABT #2274 item E (agent 48, Alf: "MKF plans what is built"): on a RAMPED terminal lead of a ROUND column, the
    // terminal corner MKF planned for it at its lane (CoilTerminalClimb.h, Coil::publish_terminal_climb): the tangent
    // length the corner takes from its lead leg and, as arc length, from its turn, and the helix-side bend angle of its
    // triarc, in degrees, at the natural-plane roll. A consumer draws exactly this corner and only VALIDATES it: one
    // that does not clear the other copper is a finding, never another corner chosen downstream. Empty on every
    // other route.
    std::optional<double> terminalClimbTangentLength;
    std::optional<double> terminalClimbPhiDegrees;
    // Spec section 18 (Alf, 2026-10-27): on a TERMINAL route whose lane moves out one for one with its
    // own span and that no ramp is consistent with, the stretch of the face from its packed slot out to
    // the FIRST slot where its stub holds both bends without a ramp. The lead runs unramped at that slot
    // and the stretch is planned as its own (lane_footprint), so its lane stays there. Never set
    // together with rampLength. Empty: no such stretch.
    std::optional<double> laneStandoff;
    // ABT #2274 (Alf, 2026-11-07, "slot-step ramp"; real winding, flat-face lanes). A terminal lead
    // whose stub is NOT drawable (|row - turn| <= half a wire at the crossing, so its route starts at
    // the row) still leaves its turn at its settled SLOT (exitSlot), where the turn stands off its
    // station by its uniform climb (station - advance * along / L). slotRampHeight is that step,
    // signed, from the turn's height at the lane to the row: row - turnY [m]. slotRampLength is the
    // cosine S that climbs it on the turn's surface, by the same rule and governing radius as
    // rampLength (lead_ramp_length), measured along the turn, ending at the lane; the lead then bends
    // onto its run at plannedBendRadius. These are NEW fields, kept apart from rampLength because the
    // stub's lane is already settled: the slot ramp moves no lane and takes no extra space (a misfit
    // is drawn as planned and reported, LANES_COLLIDE). Both empty: no such step, or a step that rounds
    // to zero on the 1 nm coordinate grid MKF emits (roundFloat), which the consumer's enamel gate
    // certifies as exact touch (half a grid cell), so no ramp is planned for it.
    std::optional<double> slotRampLength;
    std::optional<double> slotRampHeight;
    // ABT #2274 (Alf, 2026-11-07: "MVB++ must always obey MKF"): where that S ends, as MKF judged it on the
    // face straight -- slotRampEndX, the along-face lane coordinate of its far end (exitSlot + direction *
    // (slotRampLength + plannedBendRadius), the frame of exitSlot), and slotRampEndHeight, how far the turn
    // there stands below the row the lead leaves at (row - the turn's height at slotRampEndX) [m]. The
    // consumer draws the S onto exactly that point and refuses a drawing that does not end there. Set
    // together with slotRampLength.
    std::optional<double> slotRampEndX;
    std::optional<double> slotRampEndHeight;
    // ABT #2274 (Alf, 2026-11-08, after agent 20: "level row at the lane only"), on a terminal route under real
    // winding: the row the lead's radial run takes AT ITS LANE, its turn's own height there (station - advance *
    // along / L, the uniform climb on a flat face), so the spiral ends on the connection and the lead leaves it level.
    // The route's waypoints carry that row; the reserved section (ConnectionReservedSpace, the 2-D crossing) keeps
    // the lead at the crossing row. levelRowShift is what the waypoints were moved by from that section [m]
    // (waypoints = section + levelRowShift along the axis); the consumer draws the run at the waypoints' row. Empty:
    // no level row (the lead runs at its section row).
    std::optional<double> levelRowShift;
    // ABT #2274 (Alf, 2026-11-08, after agent 24: "option one", the horizontal step, "and make turn 19 -> turn 19_ending
    // face -Z in shorter" so its junction fillet meets the run directly): a terminal EXIT lead whose level row clashes keeps
    // its CROSSING row (the row its 2-D section was planned at), and its turn ends ON that row at its lane. The turn's last
    // piece on the connection face, from the end of the face straight (rowEndFromX, where the turn stands at its uniform
    // climb, rowEndFromHeight) to the lane (rowEndX == exitSlot), climbs straight to the row (rowEndHeight) instead of
    // following the uniform climb; the lead then leaves the turn level, one bend into its run at the lane, with no step
    // and no level-row shift. All in the frame of exitSlot (along-face x) and the turn axis. Empty on every other route.
    std::optional<double> rowEndX;
    std::optional<double> rowEndHeight;
    std::optional<double> rowEndFromX;
    std::optional<double> rowEndFromHeight;
    // ABT #2274 (Alf, 2026-11-07, "the bump it adds is just outer diameter"), on a Z_DRAGBACK route
    // under real winding: the centreline radius each bend of the dragback is drawn at -- the same
    // rule as a lead of that wire (lead_bend_radius, swept at the wire's coated half size) -- and the
    // angle of each of the two bends of its radial step-out from the source layer (waypoint 0's
    // radius) to the return's radius (waypoint 1's), so that the step's centreline reaches exactly
    // that radius and never past it: the step's outward excursion stays the layer step |dx|. When
    // the step holds two quarter bends (|dx| >= 2 R) the angle is pi/2; otherwise the two bends are
    // acos(1 - |dx| / (2 R)) each and meet tangentially, the step slanted along the return's run by
    // 2 R sin(angle). Empty on every other route.
    std::optional<double> dragbackBendRadius;
    std::optional<double> dragbackBendAngle;
    // ABT #3594 (Alf, 2026-12-13, EC 70 and PM 62/49: "why are you producing a bump?? the connection in U between the
    // sections ... no dragback actually uses the bump space"), on an EDGE_CONTINUATION of a round column under real
    // winding: the height the turn it lands on STARTS at, its last turn's own. The link runs straight out there and the turn's own first
    // wrap slopes from it to its next crossing (2026-08-08: vertical connections are for dragbacks; a height left over is
    // the destination turn's own helix). It climbs nowhere, so it lays no lane and no turn rides over it. The turn keeps
    // its station in the description (the row the blocking gave it). Empty: the link climbs to its turn's station.
    std::optional<double> landingRow;
    // ABT #1354: on a TERMINAL route, the SLOT along the flange this lead's in-window run leaves
    // the window at -- the x Coil::terminal_exit_slots decided for it, in the same frame and units
    // as `pinWaypoints`' x (metres, 0 = the crossing lane). It is MKF's own answer to "where, side
    // by side, does each terminal leave", taken from every route on the connection plane at once:
    // a group's members stand one PITCH apart, and the pitch is the largest coated outer diameter
    // among that side's terminal leads -- the wires' own dimensions, not a chosen constant.
    //
    // It is carried HERE, and not only inside `pinWaypoints`, because a consumer that follows no
    // pin run still has to draw the separation, and `waypoints` alone cannot express it: waypoints
    // live in the window half-plane (layer axis, turn axis) and say nothing about x. A ONE-TURN
    // OMEGA is the case that makes this load-bearing -- its entrance and exit share one edge row by
    // design, so their waypoint polylines are IDENTICAL and the slot is the ONLY thing that keeps
    // the two terminals apart. A consumer that ignores it draws a short.
    //
    // ABT #1487 (R2, Alf 2026-09-29): it ALSO carries the lane of an OUTSIDE series link -- the
    // EDGE_CONTINUATION that joins a conductor split in series over axially stacked sections (real
    // winding, concentric core), running axially OUTSIDE the winding build. Same frame: the x along
    // the connection face where that link runs, at a different angle around the column than every
    // terminal (never a terminal's slot), and where the core leaves it room (the core outline at
    // that angle, not the window's outer boundary: see Coil::set_core_geometry).
    //
    // Empty on every other non-terminal route (links, dragbacks and squeezes sit at the crossing,
    // x = 0), and on every route when there are no routes at all.
    std::optional<double> exitSlot;
    // Alf, 2026-10-25 (spec S0/S1), real winding, TERMINAL routes with a lane: the half of the
    // connection face the lead's bundle packs on, -1 (x <= 0) or +1 (x >= 0) -- in an inductor (one
    // winding) entrances on -1 and exits on +1; in a multi-winding magnetic the primary's isolation
    // group on -1 and every other isolation group on +1 -- and the rank of its bundle on that half
    // (0 = placed first, nearest the crossing), the order MKF chose because it gives the SHORTER lead
    // (Coil::terminal_lane_plan). Empty under ideal winding and on every other route.
    std::optional<int> laneHalf;
    std::optional<int64_t> laneBundleRank;
    // Spec section 22 (Alf, 2026-10-27, "Overflow to spare half"), real winding, multi-winding: true when
    // the lead's isolation group does not fit laneHalf, so this lead continues on the OTHER half, past the
    // last lane of the group that packs there. laneHalf stays its group's own half. Never set on a pinned
    // winding (spec section 12: pins decide the half) nor in an inductor (S1). Empty while undecided:
    // Coil's lane settle decides it once, on its first pass, and terminal_lane_plan keeps it after.
    std::optional<bool> laneOverflow;
    // Spec section 21 (Alf, 2026-10-27), real winding, TERMINAL routes: the direction, along the
    // connection face in the frame of `exitSlot` (+1 towards larger x, -1 towards smaller), in which
    // the lead's attach turn travels on that face -- an entrance's first turn away from its landing,
    // an exit's last turn into its lane. Every clockwise turn leaves the crossing towards -x (MVB++
    // appendRoundWrap / appendRectWrap, terminal_turn_height_at), a counter-clockwise one towards +x;
    // Coil::terminal_wrap_direction. judge_copper_overlaps reads it to place a sibling's
    // terminal-adjacent turn along the face. Empty under ideal winding and on every other route.
    std::optional<int> wrapDirection;
    // Spec P5 (Alf, 2026-10-24, "lanes only where leads can meet"), real winding, TERMINAL routes: how
    // the lane planner judged this lead's meetings when it laid the published lanes -- the axial span
    // its attach turn takes within the face's reach (laneTurnSpan) and whether the lead leaves
    // tangentially at its lane (laneTangential). Coil::terminal_leads_meet_as_planned reads them, so a
    // consumer judges two published leads exactly as the planner did. Empty under ideal winding.
    std::optional<std::pair<double, double>> laneTurnSpan;
    std::optional<bool> laneTangential;
    // Spec section 21 / lead_segments section 3 (Alf, 2026-10-27), real winding: an OFF-FACE exit (the
    // MVB++ ABT #849 stub, one coated width outward of its turn on a rectangular or oblong column)
    // leaves its turn by a LIFT -- the radial step of `waypoints` 0 -> 1, from the turn to the stub's
    // x -- planned as a cosine S in the section like rampLength: liftLength is its axial travel,
    // lead_ramp_length(step, governing radius), so the S's curvature stays at plannedBendRadius. The
    // stub then climbs at the stub's x to the edge row (waypoints 1 -> 2). 0: a plain radial step, long
    // enough for both its bends. A LIFT_TOO_SHORT finding when the stub has less axial room than the lift
    // and its bend onto the run need. Empty on every other route.
    std::optional<double> liftLength;
    // ABT #2904 (Alf, 2026-12-09: "Route it up into the window"), on a TERMINAL lead of a core whose opening for the
    // leads covers part of the window's height only (CoreLeadSlot::openFrom / openTo): the radius of the column in which
    // the lead climbs from its row into the opening. Its waypoints then run turn -> (stub) -> along its row to this
    // column -> up it to the opening's nearest row -> out on that row; a consumer draws the lead from them, at its lane.
    // Equal to the turn's own radius when the lead climbs in its own turn's column. Empty on every other route.
    std::optional<double> openingRiserX;
    // ABT #1423: set when this TERMINAL lead leaves tangentially off a lateral face straight (see
    // TangentDeparture): a consumer draws the straight lead from tangentDeparture->point along
    // ->direction and ends the turn there, and follows neither `waypoints` (then only the lead's
    // projection on the window half-plane, at the turn's own radius) nor `exitSlot` (empty).
    std::optional<TangentDeparture> tangentDeparture;
    // ABT #1907: set when this TERMINAL lead is a foil end's stated lead conductor leaving axially
    // through the end face (see AxialLead): a consumer draws the lead from it, and reads neither
    // `exitSlot` (empty) nor a radial run.
    std::optional<AxialLead> axialLead;
    // On a TERMINAL route of a CLOSED core (Coil::set_core_lead_exit), the lead's run
    // from where its in-window run ends to where it is joined to the terminal metal, as 3D points
    // in the SAME frame as `pinWaypoints` (column axis Y, the connection plane on the -Z front
    // face, x along it). Always in LEAD order: exitRun[0] is where the in-window run ends -- the
    // waypoint (radial, axial) at x = exitSlot, i.e. (exitSlot, axial, -radial) -- and the last
    // point is the joint. The segment exitRun[0] -> exitRun[1] is the circular ARC `exitRunArc`
    // about the column axis, not a chord; every later segment is straight. Empty unless the core's
    // lead exit is set. `routedLength` includes it (the arc at its arc length).
    std::vector<std::vector<double>> exitRun;
    // The arc exitRun[0] -> exitRun[1]: radius about the column axis, the start and end
    // azimuths (radians, measured from -Z towards +X, so a point is (R sin a, y, -R cos a)) and the
    // axial level it is laid at. Empty when exitRun is.
    struct ExitRunArc {
        double radius;
        double fromAzimuth;
        double toAzimuth;
        double axial;
    };
    std::optional<ExitRunArc> exitRunArc;
    // What the exit run ends on. ELECTRODE: soldered onto a drum-ring part's electrode
    // (LeadExitSolid::Kind::ELECTRODE); LEAD_FRAME_WELD: resistance-welded to a molded part's lead
    // frame (LeadExitSolid::Kind::WELD). Empty when exitRun is.
    enum class ExitRunEnd { ELECTRODE, LEAD_FRAME_WELD };
    std::optional<ExitRunEnd> exitRunEnd;
    // The ride-over the exit run's lane clears: MKF's own ride levels at the winding's
    // outer face, on the face of this lead's route (ConnectionLayout::ride_at(windingOuterRadius,
    // side)), the largest over the leads of this winding END (they share one set of lanes). The
    // arc lies at exitRunArc->radius = windingOuterRadius + exitRunRide + pitch/2 (+ one pitch per
    // lead ahead of it), so a consumer that lifts the attached turn's end by the ride finds the lead
    // one coated diameter outside it. 0 when no return lays a lane under the outer face. Empty when
    // exitRun is.
    std::optional<double> exitRunRide;
    // Spec section 17: every collision or misfit found while planning this lead, drawn and reported
    // (see LeadFinding). Empty for a lead that fits.
    std::vector<LeadFinding> findings;
};

// Smallest distance between two 3D polylines (CoilPins.cpp's segment distance).
double lead_polyline_distance(const std::vector<std::vector<double>>& a, const std::vector<std::vector<double>>& b);

// ABT #2274: the centreline of a slot-step ramp (ConnectionRoute::slotRampLength) on a flat face, as MVB++
// draws it: from the lead at its lane, the bend onto the turn (bendRadius along the face, at the row), then
// the cosine S down (or up) to the turn over rampLength. At along-face distance s in
// [0, bendRadius + rampLength] from the lane, into the side the turn's copper covers (direction), it stands
// at x = laneX + direction * s, at `radial` (the turn's radius coordinate), at the row for s <= bendRadius and
// at row - height * (1 - cos(pi (s - bendRadius) / rampLength)) / 2 beyond, `height` being row - the turn's
// height where the ramp meets it.
struct SlotRampCentreline {
    double laneX;
    double direction;   // +1 or -1
    double radial;
    double row;
    double height;      // row - the turn's height at the ramp's far end
    double rampLength;
    double bendRadius;
};
// The closest approach found between a slot ramp's centreline and another terminal lead's: its route
// (`otherWaypoints`, radial/axial) at its lane x, and its own slot ramp if it has one. Rigorous against
// `clearance`: the search is a Lipschitz branch and bound on the ramp's along-face parameter(s) (the
// centreline's speed is at most hypot(1, pi |height| / (2 rampLength))), so whenever the true minimum
// lies under `clearance` by more than half of MKF's coordinate grid (roundFloat), the returned distance
// is under `clearance` and `along`/`otherAlong` exhibit the pair (otherAlong < 0: a point of the route);
// it stops at the first such pair, so the distance returned is that pair's, not necessarily the minimum.
struct SlotRampApproach {
    double distance;
    double along;
    double otherAlong;
};
std::array<double, 3> slot_ramp_point(const SlotRampCentreline& ramp, double s);   // {x, radial, axial}
SlotRampApproach slot_ramp_closest_approach(const SlotRampCentreline& ramp, double otherLaneX,
                                            const std::vector<std::vector<double>>& otherWaypoints,
                                            const std::optional<SlotRampCentreline>& otherRamp, double clearance);

// A prism -- the polygon `xz` (in the pinWaypoints frame's x and z, counter-clockwise
// or clockwise, not self-intersecting) extruded along Y from y0 to y1 (y0 < y1).
struct ExtrudedPolygon {
    std::vector<std::array<double, 2>> xz;
    double y0;
    double y1;
};

// A solid MKF plans for the lead exit of a CLOSED core, in the pinWaypoints frame.
//   CORE_CUT    a notch cut OUT of the core (the ring's foot); `material` is empty -- a cut is the
//               absence of core, not a body.
//   ELECTRODE   the terminal metal the lead is soldered to / that carries a lead frame to the board
//               (side leg, bottom pad). Carries `boardFace` when one of its faces is the SMD pad.
//   LEAD_FRAME  a molded part's lead-frame strip, embedded in the base pressing: WINDING CONDUCTOR
//               of `material` (decision 4, Alf 2026-09-24), not copper.
//   WELD        the resistance-weld nugget joining the coil end to the lead frame.
//   BOND        the thermocompression bond joining a drum + seated-ring part's coil end to
//               its terminal leg. The bond strips the wire's coating where it is pressed onto the
//               terminal and presses the bare conductor onto it (see CoilLeadExit.cpp), so this solid
//               is the WIRE's own conductor (`material` = the wire's) from the terminal's top face up to
//               the wire's centreline, the bare conductor's width, over the length the wire lies on the
//               terminal: with the bare wire it closes the coating gap, sharing its bottom face with the
//               terminal's top face.
// `parallel` is the conductor it serves; empty when it serves every parallel of that winding end
// (a notch or electrode shared by an N-filar bundle). `entrance`: the winding's start end.
struct LeadExitSolid {
    enum class Kind { CORE_CUT, ELECTRODE, LEAD_FRAME, WELD, BOND };
    Kind kind;
    std::string name;
    std::string winding;
    std::optional<int64_t> parallel;
    bool entrance;
    ExtrudedPolygon body;
    std::string material;
    // The face soldered to the board, as a zero-height prism (y0 == y1) at the board plane.
    std::optional<ExtrudedPolygon> boardFace;
};

// Copper a CLOSED core's lead-exit plan lays where it collides. The plan lays every run
// exactly where its geometry puts it and records the collision instead of refusing the design
// (draw and report): ResultsAnalyzer reports each one (Coil::judge_lead_exit_clashes).
//   BELOW_FLOOR              a terminal lead's copper below the plate / cavity floor
//   STUB_CROSSES_OWN_TURN    a lead's stub to its plate-side row crosses a turn of its own layer
//   LANE_PAST_RING_BORE      a lead's lane round the winding (plus its bend) reaches into the ring
//   CORNER_RUN_OVER_RING     a corner run from the notch to the terminal passes through the ring
//   CORNER_RUN_OFF_PLATE     a corner run leaves the base plate's corner area
//   CORNER_RUN_OFF_TERMINAL  a corner run crosses the plate's side edge beside its terminal
//   LANE_PAST_BODY_SIDE      a molded lead's lane reaches past the body's side
//   LEADS_SHARE_COPPER       two leads' runs pass closer than their coated radii
// `leads` names the leads involved by MKF's lead names ("entrance lead of '<turn>'", "exit lead of
// '<turn>'", the names describe_lead_for_people reads); `description` says what they do, with the
// numbers, in words fit for a finding that starts by naming them.
struct LeadExitClash {
    enum class Kind {
        BELOW_FLOOR,
        STUB_CROSSES_OWN_TURN,
        LANE_PAST_RING_BORE,
        CORNER_RUN_OVER_RING,
        CORNER_RUN_OFF_PLATE,
        CORNER_RUN_OFF_TERMINAL,
        LANE_PAST_BODY_SIDE,
        LEADS_SHARE_COPPER
    };
    Kind kind;
    std::string winding;
    std::vector<std::string> leads;
    std::string description;
};

// ABT #1172 (WP3): the lead's run from the window exit to its assigned pin, see
// Coil::route_lead_to_pin.
struct PinLeadRoute {
    std::string pinName;
    std::vector<std::vector<double>> waypoints;    // 3D, bobbin frame, window exit -> the wrap's start, tangent to the wrap circle (ABT #1640)
    double length = 0;
    // ABT #1172: the centreline bend radius this run's corners were PLANNED for, metres. A
    // consumer that rounds the corners must draw this radius or refuse: the legs are placed
    // d >= R - (R - r)/sqrt(2) off each obstacle face so that a bend of exactly this R clears the
    // edge, and a larger one cuts into it. Equals the lead's own coated radius when no bend was
    // declared (Settings::set_coil_lead_bend_radius_factor / _minimum_bend_radius), which says
    // MKF planned SHARP corners — so a consumer drawing a rounded corner can see the mismatch
    // instead of silently producing copper inside the rail.
    double plannedBendRadius = 0;
    // Spec section 17: PIN_RUN_COLLIDES when no candidate run clears; the most direct one is drawn.
    std::vector<LeadFinding> findings;
};

// ABT #1237: one terminal lead to route to its pin, see Coil::route_leads_to_pins.
struct PinLeadRequest {
    std::string label;                 // names the lead in errors, e.g. "winding 'Primary' parallel 0 start"
    MAS::Pin pin;
    std::vector<double> windowExit;    // {radial, axial}, the coil's real frame
    double diameter = 0;               // coated (or sleeve) outer diameter
    // ABT #1296: the centreline radius this lead's corners are planned for, Coil::lead_bend_radius.
    // Required (>= diameter / 2); the legs are offset for exactly this radius.
    double bendRadius = 0;
    double lift = 0;                   // ride-over displacement at the exit radius (ConnectionLayout::ride_at)
    // ABT #1237: the x along the flange (bobbin frame) at which the lead's in-window run leaves the
    // window: MKF's exit slot, Coil::terminal_exit_slots. Required; the run starts there, never
    // searched. A consumer drawing the in-window lead draws its run at this x.
    std::optional<double> exitX;
    // Spec section 12: the connection face the lead leaves on, its route's ConnectionRoute::side. 0: the -Z
    // face, the run starts at bobbin x = exitX, z = -(window exit); 1: the +Z face, whose frame is the
    // bobbin frame turned 180 degrees about the column axis, so the run starts at x = -exitX, z = +(window exit).
    int side = 0;
};

// ABT #1172 (WP3): one pin of a bobbin's processedDescription.pins[] placed for pin assignment.
struct PlacedPin {
    std::string name;
    bool hangsAlongZ = false;          // false: vertical pin along -Y; true: horizontal pin along -Z
    std::vector<double> centre;        // pin centre, bobbin frame
    std::vector<double> base;          // where the pin leaves the flange face (centre + length/2 back)
    double diameter = 0;               // pin dimensions[0]
    double length = 0;                 // pin dimensions[2]
    size_t row = 0;                    // row index, rows sorted by their row coordinate
    size_t indexAlongRow = 0;          // position along the row, sorted by x ascending
    bool corner = false;               // first or last pin of its row
    bool removable = false;
    MAS::PinDescriptionType type = MAS::PinDescriptionType::THT;
};

// ABT #1172 (WP3): the smallest creepage path found between two pins of different isolation sides.
struct PinCreepagePath {
    std::string sideA;
    std::string sideB;
    std::string pinA;
    std::string pinB;
    double surfaceDistance = 0;        // straight pin base to pin base (a lower bound on the surface path)
    double throughCoreDistance = 0;    // pin base -> nearest core surface + core surface -> pin base
    double get_path() const { return std::min(surfaceDistance, throughCoreDistance); }
};

// ABT #1172 (WP3): what Coil::assign_pins did, beyond the connections it wrote.
struct PinAssignmentResult {
    bool skipped = false;              // the bobbin has no pins[]: nothing assigned (today's behaviour)
    std::string skippedReason;
    std::optional<double> requiredCreepage;   // from InsulationCoordinator; absent when not checkable
    std::string creepageNotCheckedReason;     // why requiredCreepage is absent
    std::optional<PinCreepagePath> worstPath; // absent when fewer than two isolation sides use pins
    std::vector<std::string> notes;           // design notes, e.g. "shorted on PCB", "buried shield end"
};

// What laying the connections out derives about the winding itself, beside the reserved spaces:
// the edge each conductor chain's terminal row enters at (fed back into the next wind's direction
// choice) and the outside series links laid beyond the room the core leaves them. Computing the
// layout never stores these on the coil; the winding's own passes record them
// (Coil::record_connection_layout).
struct ConnectionLayoutRecords {
    std::map<std::pair<std::string, int64_t>, bool> entranceAtTop;
    std::map<std::string, std::string> outsideLinkOverflows;
    // ABT #3536: the turns whose copper a lead met at its level row, the height its own turn has at its lane. The plan then
    // lays that lead on its row at the crossing instead, so no route carries them.
    std::vector<LeadRoomShortfall> levelRowShortfalls;
};

// ABT #685: the whole connection layout of a wound coil — every conductor's routes, plus the ride
// levels those routes impose. ONE computation, shared by the painters and by MVB++'s 3D builder,
// so the three can no longer disagree about what the winder does.
struct ConnectionLayout {
    std::vector<ConnectionRoute> routes;
    std::vector<ConnectionRideLevel> rideLevels;
    // The notches, electrodes, lead frames and welds of a CLOSED core's lead exit
    // (Coil::set_core_lead_exit). Empty for every other core.
    std::vector<LeadExitSolid> leadExitSolids;
    // Where that plan lays copper that collides (LeadExitClash). Empty for every other core.
    std::vector<LeadExitClash> leadExitClashes;
    // ABT #2274 (Alf, 2026-11-13: "use round corners everywhere!"): the centreline radius a bend of each winding's OWN
    // wire is drawn at, by winding name -- Coil::lead_bend_radius for that wire swept at its coated half size, the rule
    // ConnectionRoute::dragbackBendRadius carries for a dragback. It is the radius of every corner MKF does not plan
    // on a route of its own: a U layer link's two bends, a toroidal turn's corners and its ring transitions. A consumer
    // draws a corner at exactly this radius where its tangent fits the space the corner has, and otherwise sharp; it
    // never picks a radius of its own. Filled by get_connection_layout for every winding.
    std::map<std::string, double> wireBendRadius;
    // ABT #2879: every turn of a toroid whose top-face run rides over a Z return (ToroidalTurnLift), in turn
    // order. Empty for every other coil, and for a toroid with no stated Z.
    std::vector<ToroidalTurnLift> toroidalTurnLifts;
    // ABT #2904: the heights (turn axis, the window's frame) between which the core's opening for the terminal leads is
    // open, when it covers part of the window's height only (CoreLeadSlot::openFrom / openTo: an RS set's slab half).
    // Every terminal lead leaves on a row inside it, or carries a LEAD_OUTSIDE_CORE_OPENING finding. Empty for a core
    // open over the window's whole height.
    std::optional<std::pair<double, double>> coreLeadOpening;
    // ABT #4076: every layer of a round column as it lies over the returns of a face, by face (ConnectionRideLevel::side):
    // the wire pulled taut over them (RideShape::LOCAL_BUMP). A consumer draws these outlines; it computes none of its own.
    // Empty where no return lifts a turn, on a column that is not round, and with RideShape::HALF_TURN, where a turn's
    // half on the face is displaced by ride_at instead.
    std::map<int, RideOutlines> rideOutlines;
    // Total displacement a turn at `radius` on `side` rides over.
    double ride_at(double radius, int side) const {
        double ride = 0;
        for (const auto& level : rideLevels) {
            if (level.side == side && level.radius <= radius + 0.5 * level.height) {
                ride += level.rise;
            }
        }
        return ride;
    }
};

// A connection of type junction (PEAS connectionType "junction") has no terminal: its wire end is
// spliced, inside the part, to every other connection carrying the same pinName, which names the
// node. It gets no pin and no lead to the outside.
inline bool is_junction_connection(const ConnectionElement& connection) {
    return connection.get_type() && connection.get_type().value() == ConnectionType::JUNCTION;
}

// ABT #1175: the wire that crosses from one chamber of a split bobbin to the next. Two windings
// placed in different chambers and spliced in series (they share a junction node: connections of
// type junction with one pinName, see is_junction_connection), or one winding whose sections
// sit in two chambers, have to pass the divider between them. The crossover reserves the divider's
// crossingSlot when the divider has one, or the gap over a divider that stops short of the flanges;
// a full-height divider with no slot has no route and Coil::get_chamber_crossovers throws. MVB++
// replays `waypoints`; it never invents a route over a wall.
struct ChamberCrossover {
    std::string fromWinding;                        // winding (or the winding itself) whose end leaves chamber `fromWindingWindow`
    std::string toWinding;                          // winding that continues in chamber `toWindingWindow`
    size_t fromWindingWindow = 0;
    size_t toWindingWindow = 0;
    size_t dividerIndex = 0;                        // index in bobbin processedDescription.dividers
    bool throughSlot = false;                       // true: through crossingSlot; false: over a short divider
    // Reserved rectangle in the winding-window cross-section, cartesian {x, y} centre and
    // {x extent, y extent}: one wire wide radially, the divider's thickness along the column.
    std::vector<double> coordinates;
    std::vector<double> dimensions;
    std::optional<double> slotAngle;                // degrees from +x around the column, when through a slot
    // {x, y} path from the leaving chamber's face of the divider to the entering one, at the
    // reserved radius. The legs from the last/first turn to these points belong to the terminal
    // leads of the two sections and are not duplicated here.
    std::vector<std::vector<double>> waypoints;
    double routedLength = 0;
};

// The column a section's turns are wound around, in the winding frame (+x side of
// the main column). Follows the bobbin scalar convention: columnWidth/columnDepth are
// HALF the physical column dimension plus any bobbin/coating thickness, and axisX is
// the x-coordinate of the column's axis (0 for the main column).
struct WoundColumnFrame {
    MAS::ColumnShape shape;
    double columnWidth;
    double columnDepth;
    double axisX;
    // Radius of the former's corners, which is what a turn actually bends around (see
    // WireBend). Only read under the real-winding flag: the classic model treats the
    // column as a mathematically sharp rectangle, so the turn's corner radius there is
    // just its standoff, and every existing result depends on that.
    double cornerRadius = 0;
};

// ABT #1290 / #2004: one winding whose drawn corners fall below its wire's FLEXIBILITY radius
// (IEC 60317-0-1 / -0-2 Table 6 read through IEC 60851-3 5.1.1), reported at its worst corner --
// the one furthest short of the wire's own limit.
struct WindingBendBelowFlexibility {
    std::string windingName;
    std::string turnName;            // the winding's worst corner
    double bendRadius = 0;           // drawn centreline radius at that corner [m]
    double formerCornerRadius = 0;   // the former's corner it bends around [m]
    double standoff = 0;             // the turn's standoff from the former's face [m]
    WoundCorner asLaid;              // WireBend::evaluate of the drawn radius
    BendAxis axis = BendAxis::ROUND; // ROUND, FLATWISE or EDGEWISE, as the coil lays the wire
    Wire wire;
    size_t numberTightCorners = 0;   // turns of this winding bent below the limit
};

// ABT #2012: one terminal lead of rectangular wire planned (and drawn) at a bend radius below its
// wire's EDGEWISE FLEXIBILITY radius (IEC 60317-0-2 Table 6). A lead turns in 3D, so it bends on both
// axes somewhere along its run; its FLATWISE limit is planned for, its edgewise one is not.
struct LeadBendBelowFlexibility {
    std::string leadName;            // "entrance lead of '<turn>'" / "exit lead of '<turn>'"
    double plannedBendRadius = 0;    // the centreline radius its corners are planned for [m]
    WoundCorner asLaid;              // WireBend::evaluate of that radius, EDGEWISE
    Wire wire;                       // the lead's own wire (its lead conductor, else the winding's)
};

struct WindingLeadsBelowFlexibility {
    std::string windingName;
    std::vector<LeadBendBelowFlexibility> leads;
};

// Every corner of a real-winding layout judged against its wire's FLEXIBILITY radius.
struct CoilBendJudgement {
    size_t numberTurns = 0;
    size_t numberCornersJudged = 0;
    // The smallest drawn / limit ratio over every judged corner; empty when none was judged.
    std::optional<double> tightestRatioJudged;
    std::vector<WindingBendBelowFlexibility> windingsBelowFlexibility;
};

struct CoilAtAzimuth;

class Coil : public MAS::Coil {
    private:
        std::shared_ptr<const Coil> _drawnCoil;
        std::map<std::pair<size_t, size_t>, Section> _insulationSections;
        std::map<std::pair<size_t, size_t>, std::vector<Layer>> _insulationInterSectionsLayers;
        std::map<size_t, Layer> _insulationInterLayers;
        std::map<std::pair<size_t, size_t>, CoilSectionInterface> _coilSectionInterfaces;
        std::map<std::string, size_t> _windingIndexByName;
        std::map<std::string, size_t> _turnIndexByName;
        std::map<std::string, Turn> _turnByName;
        // ABT #720: keyed by CONDUCTION-section ordinal — one {topOrLeft, bottomOrRight}
        // entry per conduction section, in wound order flat across all groups. Insulation
        // sections carry no margin entry. Section::margin on the wound sections is the
        // persisted truth; this vector is the transient winding-time input.
        std::vector<std::vector<double>> _marginsPerSection;
        // ABT #1734 (Alf 2026-10-11): the angular territory each CONDUCTION section of a CONTIGUOUS
        // round-window layout was ALLOCATED by wind_by_sections (its sector plus half of each
        // adjacent insulation section), name -> {start deg, span deg}. Recorded before
        // delimit_and_compact_round_window rebuilds the section extents from the turns. The
        // real-winding ring re-spread is bounded by it (align_blocked_ring_turns).
        std::map<std::string, std::pair<double, double>> _allocatedSectionTerritories;
        // ABT #724 (owner ruling): margins recovered from a previous wind FOLLOW THE WINDING.
        // Which winding each recovered ordinal belonged to, and each winding's merged
        // {topOrLeft, bottomOrRight}; plan_section_group re-maps mismatched ordinals when the
        // re-wind changes the layout. Cleared whenever explicit margins arrive
        // (preload_margins / add_margin_to_section_by_index / reset_margins_per_section).
        std::vector<std::string> _recoveredMarginWindings;
        std::map<std::string, std::vector<double>> _recoveredMarginPerWinding;
        // A windingOrder stated on a conduction section (U serpentine / Z dragback), keyed by
        // section name. Every wind rebuilds the sections from scratch, so the order the input
        // stated is read here before they are cleared and written back onto the section of the
        // same name once they are rebuilt. Without it a stated U was silently wound as Z.
        std::map<std::string, WindingOrder> _statedSectionWindingOrders;
        void capture_stated_section_winding_orders();
        void record_allocated_section_territories();
        std::vector<double> get_contiguous_toroid_proportion_per_winding_by_needed_angle(const Group& group,
                                                                                          const std::vector<double>& proportionPerWinding,
                                                                                          const std::vector<size_t>& pattern,
                                                                                          size_t repetitions, bool multiGroup);
        void restore_stated_section_winding_orders();
        // ABT #724: reset_margins_per_section() means "the next wind is margin-free"; the
        // empty vector alone cannot express that, because wind()'s ABT #676 recovery treats
        // empty as "recover the persisted margins from the sections". Re-armed to false when
        // margins are explicitly handed in again (preload_margins /
        // add_margin_to_section_by_index).
        bool _marginsExplicitlyCleared = false;
        size_t _interleavingLevel = 1;
        WindingOrientation _windingOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation _layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment _turnsAlignment = CoilAlignment::CENTERED;
        CoilAlignment _sectionAlignment = CoilAlignment::INNER_OR_TOP;
        bool _sectionAlignmentExplicit = false;
        std::optional<Inputs> _inputs;
        std::map<std::string, CoilAlignment> _turnsAlignmentPerSection;
        std::map<std::string, WindingOrientation> _layersOrientationPerSection;
        // ABT #2899: the number of layers the user FORCED on a section, by section name. wind_by_sections
        // writes it onto the section it builds as section.numberLayers and apply_custom_section_rects keeps
        // it on a drawn rect, so every wind honours it (wind_by_layers sizes the section to hold it).
        std::map<std::string, size_t> _numberLayersPerSection;
        // True while wind_by_layers winds a virtualized (woundWith) description, whose sections are put back
        // afterwards: a section resized there for its forced layers would be lost, so it is refused instead.
        bool _windingVirtualizedLayers = false;
        // ABT #1531: per litz winding, the oval footprint {width, height} a flattened wind laid it at
        // and its k. get_wires() and resolve_wire(index) hand the footprint to the wire.
        std::map<size_t, std::pair<double, double>> _litzWoundFootprintPerWinding;
        std::map<size_t, double> _litzFlatteningPerWinding;
        // Real-winding turn blocking (global to the winding window). Filled by wind() between
        // re-wind iterations: maps a conduction layer name to the number of connection-lead slots
        // blocked at its {top, bottom}. Consumed by wind_by_rectangular_layers when
        // _applyConnectionBlocking is set. Both stay empty/false unless real winding geometry is on.
        std::map<std::string, std::pair<uint64_t, uint64_t>> _connectionBlockedSlotsPerLayer;
        // The CONTINUOUS depths those slot counts were quantized from: per crossed layer, the deepest
        // crossing run's edgeDepth (insulation included) at its {high, low} edge, in metres along its
        // turn axis, accumulated monotonically like the slots. Slots stay the CAPACITY currency
        // (integer turns freed, ceil-conservative); these depths are the PLACEMENT currency —
        // align_blocked_layer_turns lets turns reach exactly to the crossing runs instead of stopping
        // at the whole-slot grid, which parked up to one pitch of dead band against every run row.
        std::map<std::string, std::pair<double, double>> _connectionBlockedDepthPerLayer;
        // ABT #608 (final form): the U landing placement depths, kept SEPARATE from the marker
        // depths above because they are RECOMPUTED (replaced) each blocking iteration, never
        // max-merged: the depth is capped by the layer's own turn count (a full layer cannot
        // descend without overflowing), and that count moves while the fixpoint redistributes —
        // an early uncapped value locked in by a monotone merge squeezed the span below the
        // layer's copper and pushed turns into the terminal-lead rows. Converges because the
        // slot counts (monotone) pin the per-layer copper, after which this map is a pure
        // function of settled state. align_blocked_layer_turns spreads against the element-wise
        // max of both maps.
        std::map<std::string, std::pair<double, double>> _uLandingDepthPerLayer;
        // ABT #685: the EDGE a U layer's wire arrives at, recorded separately from the depth above.
        // The depth alone cannot carry it: a landing level with a turn that already sits at the
        // window edge needs a depth of exactly ZERO, and "no depth on either side" is
        // indistinguishable from "not a landing at all" — which dropped that layer back to the
        // fence-post spread, opened bundle gaps the arriving wire then had to dive through, and
        // put a parallel's descent 0.81 mm from its sibling's link.
        std::map<std::string, bool> _uLandingAtHighSidePerLayer;
        // ABT #685 (Alf, 2026-08-16): whether the LAST wind actually applied real-winding
        // connection blocking. False when the flag was off OR when the ideal wind did not fit
        // (the ABT #650 gate declined). Consumers that require blocked geometry — the 3D
        // ConductorBuilder above all — must ASK instead of discovering it as a collision.
        bool _realWindingBlockingApplied = false;
        // Alf, 2026-11-02: "lead planning should only be for the final survivor candidates, the ones
        // that are accepted and will be returned to the user". With real winding geometry on and this
        // false, wind() lays the real geometry (one crossing station per layer and parallel, the
        // closing stations) but plans no connection lead into it: no lead blocking fixpoint, no
        // tangent-departure charge, so is_real_winding_blocking_applied() stays false (and a lead
        // layout asked of it, e.g. for lead lengths, is the untied one of an unblocked wind).
        // The coil adviser ranks its candidates wound this way and winds the ones it returns again
        // with it true. An explicit mode, not a setting: it belongs to the coil being wound, and a
        // coil built any other way (constructor, JSON) plans its leads.
        bool _connectionLeadPlanning = true;
        // ABT #2071 (Alf, 2026-10-26): the blocking now running lays out a wind whose IDEAL layout does
        // not fit. Its blocked layout overflows the window rather than being refused (see
        // wind_by_rectangular_layers for the rule).
        bool _blockingAnUnfitWind = false;
        // ABT #2096 (Alf, 2026-10-26): TURN-AXIS OVERFLOW OF A GIVEN LAYOUT, as a last resort. A layout
        // is given when the design states it (magnetic_autocomplete preloads that, see
        // preload_layout_is_given) or when the caller asks to wind even if it does not fit (Settings
        // coilWindEvenIfNotFit, the web's manual wind). A layout MKF plans (advisers, searches) never
        // overflows: the ABT #1890 refusal of a layer that holds only its own closing station stays
        // the signal its search reads. wind() winds every layout as before; only when a given layout
        // ends in that refusal does it wind again with _overflowGivenLayout on, which grows the
        // starved layers past the window as an unfit wind's are.
        bool _layoutGivenPreload = false;
        bool _overflowGivenLayout = false;
        // The last wind was allowed to overflow (is_turn_axis_overflow_allowed when it ran). Read by the
        // lead router: only such a layout's exit leaves out over the copper (see get_connection_reserved_spaces).
        bool _woundWithOverflowAllowed = false;
        // The last blocked fill refused a layer that holds only its own closing station (ABT #1890).
        bool _closingStationRefused = false;
        // ABT #3536: the turns this coil holds were laid by its own last wind in real winding geometry, with or
        // without connection lead planning: a delimit_and_compact() after that wind lays them again by its rules.
        bool _laidInRealGeometry = false;
        // ABT #3667: the layout the last wind handed back, when that wind compacted it in real winding geometry: a
        // fingerprint of the coordinates and dimensions of its turns, layers and sections, taken after its last passes
        // (layout_fingerprint). A delimit_and_compact() asked for after the wind leaves that layout as it is.
        std::optional<size_t> _layoutCompactedByItsWind;
        // ABT #3536: the room the terminal leads of the last finished layout still need (measure_room_for_the_leads), and
        // the room the wind in hand gives them on top of what it plans itself (rewind_with_room_for_the_leads): the pitch
        // inside the bundles of a band, by its first winding, and the depth of a layer's edges, by its name, {top, bottom}.
        struct RoomForLeads {
            std::map<size_t, double> bundlePitch;
            std::map<std::string, std::pair<double, double>> edgeDepth;
        };
        RoomForLeads _roomLeadsNeed;
        RoomForLeads _roomGivenToLeads;
        bool _leadsShortOfRoom = false;           // a lead of the last finished layout carries a finding more room can settle
        bool _tangentDeparturesCharged = false;   // charge_tangent_departures changed a length of this layout (ABT #3576)
        // ABT #2096: the layers of an overflowing given layout that had connection corridors on both
        // edges, crossed only by other windings' leads, and were grown past one of them over those
        // leads (drawn as laid, the lead-turn overlaps reported by judge_copper_overlaps).
        std::vector<std::string> _layersGrownOverOtherLeads;
        // ABT #2096: the layers of an overflowing given layout that had this winding's own leads on
        // both edges and were grown past the edge its own exit lead crosses; the own leads on that
        // edge leave out over the grown copper (see get_connection_reserved_spaces).
        std::vector<std::string> _layersGrownOverOwnLeads;
        // ABT #2071/#2096: the layers that the blocked fill grew ALONG THE TURN AXIS, past
        // the window, keyed by layer name: how many turn slots each was given beyond the ones the
        // window holds. Written by wind_by_rectangular_layers (cleared at each fill), read by
        // align_blocked_layer_turns, which extends the layer's span past the window by that much.
        std::map<std::string, uint64_t> _turnAxisOverflowSlotsPerLayer;
        // Alf (2026-10-27, "Layer 0 like the others"): the first layers of a section that the fill
        // grew to the share of its grown later layers. Such a layer is crossed by no corridor; it
        // keeps the edge its first wound turn starts at inside the window and grows past the other
        // one, so its closing station is the copper pushed out (align_blocked_layer_turns).
        std::set<std::string> _turnAxisOverflowFromStartLayers;
        // ABT #2096: why the first of those layers could not close inside the window, with the
        // numbers; cleared with the map at each fill, merged into _lastFitFailure by wind().
        std::string _turnAxisOverflowReason;
        // ABT #2107 (refill until it settles): per section, the fewest layers the refill in wind() found
        // the section to need (a fill with fewer did not fit under the corridors it drew itself). Only
        // ever raised during one wind, cleared at its start; wind_by_rectangular_layers keeps that many.
        // Each minimum is stored with the section's physical turn count it was measured at (first =
        // layers, second = turns): it holds only for that many turns, so the refill drops it when a
        // re-split hands the section fewer.
        std::map<std::string, std::pair<size_t, size_t>> _refillMinimumLayersPerSection;
        // ABT #1290 follow-up: the bend radius each turn's LENGTH was charged for, keyed by the
        // turn's final name. Written where the length is written, re-keyed when
        // name_turns_by_beginning renames the stations, cleared at the start of every wind.
        std::map<std::string, double> _turnBendRadiusByTurnName;
        // ABT #978: set by wind_planar when real winding geometry places planar turns left-justified from the
        // column (pcb.designRules), consumed by wind_by_planar_turns.
        bool _planarLeftJustifyTurns = false;
        // ABT #685 (Alf, 2026-08-15): conductors whose LAST turn is a STEEP EXIT LANDING — "when a
        // turn is the last one of the section and must go out [at the far side], they must reach
        // the other side in one full pitch". The last turn's station is placed at the FAR edge of
        // its layer's band, so the 3D revolution spirals the whole height in one turn and the exit
        // leaves right there — no full-height vertical, no level ring blocking every azimuth.
        // Set by align_blocked_layer_turns, read by the terminal-lead emission (the exit edge is
        // then simply the station's own, nearest edge). Cleared with the other blocking state.
        std::set<std::pair<std::string, int64_t>> _steepExitLandingByConductor;
        // ABT #685: the same landing depth BEFORE the pigeonhole cap. The capped value cannot size
        // the layer's capacity — the cap is computed from the turn count that the capacity decides,
        // so charging it is circular and converges on the over-filled layer it was meant to
        // prevent. The ideal is what the geometry actually requires.
        std::map<std::string, std::pair<double, double>> _uLandingIdealDepthPerLayer;
        // ABT #616 (Alf, 2026-08-09): the edge (top/bottom) each winding's ENTRANCE terminal
        // row was allocated on in the previous blocking iteration. The winding's first
        // section/layer starts winding FROM that edge, so the entrance connects to the turn
        // adjacent to its own row (stage-2's arrival-edge rule extended to terminals).
        // Keyed per (winding, parallel): each CONDUCTOR CHAIN keeps its own edge. A chain is led by
        // the lowest parallel present in a layer, so an N-filar winding (every layer holds parallel
        // 0) has the one chain it always had, while a parallel wound alone in its own section (the
        // web flyback's Secondary parallel 1) starts its first layer at ITS entrance edge, not at
        // parallel 0's.
        std::map<std::pair<std::string, int64_t>, bool> _terminalEntranceAtTop;
        // ABT #430: the room each layer ACTUALLY surrendered to those leads, in metres along its turn
        // axis, as applied by wind_by_rectangular_layers (blocked slots * the layer's own wire, after
        // the one-slot-minimum cap). The layer's extent — and so its filling factor — already excludes
        // this, so apply_connection_reserved_space charges only what is left over. Recorded by the
        // producer rather than recomputed by the consumer, so the two can never drift.
        std::map<std::string, double> _connectionBlockedRoomPerLayer;
        bool _applyConnectionBlocking = false;
        std::string coilLog;
        InsulationCoordinator _standardCoordinator = InsulationCoordinator();
        // ABT #1174: the coordinator's lead-sleeve decision per (winding, crossesMargin), memoised
        // because get_connection_reserved_spaces() runs inside wind()'s blocking fixpoint. Cleared by
        // set_inputs() and at the start of every wind.
        std::map<std::pair<std::string, bool>, std::optional<ConnectionSleeve>> _leadSleeveCache;
        std::vector<double> _currentProportionPerWinding;
        std::vector<size_t> _currentPattern;
        size_t _currentRepetitions = 1;
        // ABT #1496: how a winding's share of the window is divided among ITS sections, for the one
        // split (proportions, pattern, repetitions) it was computed for. Without it every section of a
        // winding gets an equal part (get_ordered_sections). The whole-layer re-split
        // (get_proportion_per_winding_for_whole_layers) sets it when the sections of one winding need
        // different numbers of whole layers and only unequal sections fit; any wind laid out with
        // another split ignores it, and every wind() / fast_wind() starts without it.
        struct SectionSharesOfSplit {
            std::vector<double> proportionPerWinding;
            std::vector<size_t> pattern;
            size_t repetitions = 1;
            // Winding name -> its share of the winding's space per section, in wound order, summing to 1.
            std::map<std::string, std::vector<double>> sharesPerWinding;
        };
        std::optional<SectionSharesOfSplit> _sectionSharesOfSplit;
        // ABT #1496: redistribute_section_turns_for_blocking lets an interior section take more of
        // its own whole layers than its fair share only once the blocked layout has actually
        // overflowed (a section over-full or a turn outside the window). Set by the blocking
        // fixpoint in wind_inner, cleared at the start of every wind.
        bool _redistributeToWholeLayersOnOverflow = false;
        bool _strict = true;
        bool _bobbin_resolved = false;
        // True while sections/layers/turns sit at their FINAL multi-window positions
        // (apply_group_window_sides ran); false while they are in the +x winding frame.
        bool _groupWindowSidesApplied = false;
        // Multi-column winding support: the core's columns, injected via
        // set_core_columns by callers that hold the core (autocomplete, advisers,
        // tests). Needed to compute turn lengths around non-main columns — the
        // bobbin only carries the main column's scalar dimensions. Transient
        // (not part of the MAS coil); winding a section placed in a non-main
        // winding window without it throws.
        std::optional<std::vector<ColumnElement>> _coreColumns;
        // ABT #1487 (R3): see set_core_geometry. Shared (ABT #1533): every Magnetic that holds a
        // core gives it to its coil, and coils are copied freely (loss models take them by value),
        // so a copy shares the one immutable core instead of duplicating it.
        std::shared_ptr<const Core> _coreGeometry;
        // ABT #1487 (R5): see preload_stored_section_heights_from_sections.
        std::map<std::string, double> _storedSectionHeights;
        // ABT #3604: the conducting height MKF itself gave each winding's foil (by winding name), when it cut a
        // foil with no stated height to its section. The cut height is written back into the wire, so this is
        // what tells MKF's own height (re-cut when the lead corridors grow) from a height the user stated
        // (kept, or refused with COIL_STATED_FOIL_HEIGHT_DOES_NOT_FIT when it does not fit).
        std::map<std::string, double> _foilHeightsCutByMkf;
        // See set_core_lead_exit.
        std::optional<CoreLeadExitGeometry> _coreLeadExit;
        // ABT #2904: the slot in a pot core's wall the terminal leads leave through (Core::get_lead_slot), empty for every
        // other core. See set_core_lead_slot.
        std::optional<CoreLeadSlot> _coreLeadSlot;
        std::optional<std::string> _coreLeadExitRefusal;
        // Hand-drawn section rectangles (winding studio): section name ->
        // {coordinates, dimensions}, re-imposed at the end of every wind.
        std::map<std::string, std::pair<std::vector<double>, std::vector<double>>> _customSectionRects;
        std::map<std::string, std::vector<PartialWinding>> _customSectionPartialWindings;
        // How many internal winders (wind, fast_wind, wind_planar, try_rewind, margin re-winds) are
        // running. Those call wind_by_layers/wind_by_turns on layouts that may transiently not fit
        // and own the fit verdict themselves; a DIRECT call (depth 0) has no such owner, so it
        // throws on an overflowing section instead of returning copper outside its section.
        size_t _internalWindDepth = 0;
        struct InternalWindScope {
            Coil& coil;
            explicit InternalWindScope(Coil& c) : coil(c) { ++coil._internalWindDepth; }
            ~InternalWindScope() { --coil._internalWindDepth; }
        };
        void throw_if_direct_wind_overflows(const std::string& caller);
        double computed_filling_factor(const std::string& name, const std::vector<PartialWinding>& partialWindings,
                                       const std::vector<double>& dimensions);
        // Winding-style overrides (winding studio), keyed by winding name.
        std::map<std::string, WindingStyle> _windingStyleOverridePerWinding;
        // ABT #1487: real-winding crossing stations currently added to each winding's numberTurns
        // for the duration of a wind (mirrors wind_inner's RealWindingCrossingBump; empty outside
        // a real-winding wind). A station is a cross-section, not a turn, so the winding-style
        // choice must not see it -- see get_number_turns_for_winding_style.
        std::vector<size_t> _realWindingStationsPerWinding;
        // The stations each PARALLEL needs: one per layer that parallel itself spans. Parallels of one
        // winding may live in different sections with different layer counts (an interleaved
        // P-S-P-S flyback lays Secondary parallel 0 in one section and parallel 1 in another), so the
        // stations are counted per parallel. The winding's numberTurns carries the largest of them
        // (_realWindingStationsPerWinding); get_number_turns(windingIndex, parallelIndex) gives each
        // parallel its own count. Empty outside a real-winding wind.
        std::vector<std::vector<size_t>> _realWindingStationsPerParallel;
        // ABT #3536: the station tables above are the REAL windings'. While a virtualized description
        // (windings wound together merged into one band, see _virtualBand) is wound, virtual parallel q
        // carries the stations of the real conductor it is, and the virtual winding the most stations of
        // any member: returns those tables, read with the band and the real description.
        std::pair<std::vector<std::vector<size_t>>, std::vector<size_t>> virtualize_real_winding_stations() const;
        // ABT #3536: while a virtualized description is wound, the turns each virtual parallel declares
        // (its real conductor's, stations excluded), per virtual winding; get_number_turns(w, p) reads it.
        // Empty outside a virtualized wind.
        std::vector<std::vector<uint64_t>> _virtualDeclaredTurnsPerParallel;
        std::vector<std::vector<uint64_t>> virtualize_declared_turns_per_parallel() const;
        Bobbin _bobbin;
        BobbinDataOrNameUnion bobbin;
        // MAS coil.bobbin ARRAY form (Convention A: element i is mounted on
        // core.columns[i]; element 0 = centre/main column). Kept verbatim so
        // to_json re-emits the honest per-column BOM; the scalar `bobbin`
        // member holds the MERGED effective bobbin (element 0 + every
        // element's winding windows concatenated, built once at parse), which
        // is what every wind/paint/model path operates on.
        std::optional<std::vector<BobbinDataOrNameUnion>> perColumnBobbins;
        std::vector<Winding> functional_description;

        // ABT #720: shared per-group orchestration for wind_by_rectangular_sections /
        // wind_by_round_sections — pattern subsetting, proportion renormalization, ordered
        // sections + insulation, wound_with/virtualization slot inheritance, winding styles,
        // and margin application (keyed by conduction ordinal). The winders keep only the
        // shape-specific geometry emission; this is the one copy of the orchestration to
        // keep right (it had drifted between the two ~80% copy-paste siblings repeatedly).
        struct SectionGroupPlan {
            Group group;                              // +x window-local frame for rectangular multi-column
            std::optional<size_t> groupWindowIndex;   // rectangular multi-column only
            std::set<size_t> groupWindingIndexes;
            std::vector<std::pair<ElectricalType, std::pair<size_t, double>>> orderedSectionsWithInsulation;
            std::vector<size_t> numberSectionsPerWinding;
            std::vector<WindingStyle> windByConsecutiveTurns;
            bool skip = false;                        // multi-group group without windings
        };
        SectionGroupPlan plan_section_group(Group group, const std::vector<double>& proportionPerWinding,
                                            const std::vector<size_t>& pattern, size_t repetitions,
                                            bool multiGroup, WindingWindowShape windowShape,
                                            size_t conductionSectionOffset);
        bool wind_by_rectangular_sections(std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions);
        // ABT #1487 (R5): the heights the conduction sections of one axially stacked (contiguous)
        // group are wound at, keyed by position in orderedSectionsWithInsulation: each the stored
        // height of the section of the same name (preload_stored_section_heights_from_sections),
        // except a section whose crossing stations need more -- that one grows by exactly its need,
        // taken from its neighbouring conduction sections. Throws on a section the store does not
        // name. When the neighbours cannot give the height without falling below their own need, the
        // section still grows by its full need (the stack then runs past the window) and the
        // overflow is recorded in _storedHeightOverflows, so wind() returns false.
        std::map<size_t, double> keep_stored_section_heights(
            const std::vector<std::pair<ElectricalType, std::pair<size_t, double>>>& orderedSectionsWithInsulation,
            const std::vector<size_t>& numberSectionsPerWinding, const std::vector<WindingStyle>& windByConsecutiveTurns,
            const std::vector<std::vector<double>>& remainingParallelsProportion, size_t conductionSectionOffset,
            double availableWidth, const std::vector<Wire>& wirePerWinding);
        bool wind_by_round_sections(std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions);
        bool wind_by_rectangular_layers();
        // ABT #2899: grows a section forced to N layers (section.numberLayers) until it holds them, within its
        // group's rect; refuses with COIL_FORCED_LAYERS_DO_NOT_FIT when even that cannot. True when it resized.
        bool fit_section_to_forced_layers(Section& section, size_t windingIndex, uint64_t physicalTurnsInSection,
                                          uint64_t parallelsInSection, const Wire& wire);
        // ABT #2899: what laying a section's turns in exactly `layers` layers takes, as
        // wind_by_rectangular_layers lays them: the depth across the layers (wire plus interlayer insulation) and the
        // turn slots along a layer (whole rows of every parallel, plus the real-winding corridors of the previous pass).
        struct ForcedLayersNeed {
            uint64_t layers = 0;
            size_t acrossAxis = 0;
            size_t alongAxis = 1;
            double wireAcross = 0;
            double wireAlong = 0;
            double insulationThickness = 0;
            double neededAcross = 0;
            bool oneTurnPerLayer = false;
            uint64_t turnsPerLayer = 0;
            uint64_t corridorSlots = 0;
            uint64_t slotsNeeded = 0;
            double neededAlong = 0;
        };
        ForcedLayersNeed forced_layers_need(const Section& section, size_t windingIndex, uint64_t layers,
                                            uint64_t physicalTurnsInSection, uint64_t parallelsInSection, const Wire& wire);
        // ABT #2899 (Alf, 2026-12-05): on a full wind, the stacking space of a rectangular group's sections when some
        // are forced to a layer count their share cannot hold. Forced sections get the size their count needs; the
        // unforced ones share what is left, shrunk as needed. Refuses with COIL_FORCED_LAYERS_DO_NOT_FIT when the
        // forced sections alone exceed the window, or when a shrunk unforced section cannot hold its turns. Empty
        // (nothing changes) when no forced section needs more than its share. Keyed by position in
        // orderedSectionsWithInsulation, like keep_stored_section_heights.
        std::map<size_t, double> share_rectangular_window_with_forced_sections(
            const Group& group,
            const std::vector<std::pair<ElectricalType, std::pair<size_t, double>>>& orderedSectionsWithInsulation,
            const std::map<size_t, double>& keptSectionHeights, const std::vector<size_t>& numberSectionsPerWinding,
            const std::vector<WindingStyle>& windByConsecutiveTurns,
            const std::vector<std::vector<double>>& remainingParallelsProportion, size_t conductionSectionOffset,
            const std::vector<Wire>& wirePerWinding);
        // ABT #2899: the toroid sibling for a CONTIGUOUS arrangement: shares the window's angle the same way.
        // sectionAngles (one per conduction section, in order) is rewritten in place; true when it changed.
        bool share_round_window_with_forced_sections(
            const Group& group,
            const std::vector<std::pair<ElectricalType, std::pair<size_t, double>>>& orderedSectionsWithInsulation,
            std::vector<double>& sectionAngles, const std::vector<size_t>& numberSectionsPerWinding,
            const std::vector<WindingStyle>& windByConsecutiveTurns,
            const std::vector<std::vector<double>>& remainingParallelsProportion, size_t conductionSectionOffset,
            const std::vector<Wire>& wirePerWinding);
        // ABT #2899: the turn slots real winding keeps free in each ring of a toroid section (the input corridor of
        // every ring after the first, plus the connection corridors of the previous pass), as wind_by_round_sections
        // and wind_by_round_layers count them. Empty when real winding is off.
        std::vector<int64_t> round_section_blocked_slots(size_t windingIndex, const std::string& sectionName);
        // ABT #2899: the toroid sibling of fit_section_to_forced_layers: grows a section forced to N rings (its
        // angle within its group, its depth within the window) until the rings hold its turns, and returns whether
        // it resized plus the turns each of the N rings takes. Refuses with COIL_FORCED_LAYERS_DO_NOT_FIT when even
        // the window cannot hold them.
        std::pair<bool, std::vector<int64_t>> fit_round_section_to_forced_layers(Section& section, size_t windingIndex,
                                                                                uint64_t physicalTurnsInSection, const Wire& wire,
                                                                                double windingWindowRadialHeight,
                                                                                const std::vector<int64_t>* blockedSlotsPerLayer);
        bool wind_by_round_layers();
        bool wind_by_rectangular_turns();
        bool wind_by_round_turns();
        bool wind_toroidal_additional_turns();
        // Special case: toroid with exactly one physical turn whose wire
        // outer diameter exceeds the inner-hole radius (so it cannot be
        // wound on the inner wall). Builds sections / layers / turns with
        // the wire placed at the geometric centre of the inner hole and
        // returns true on success; returns false if the case does not
        // apply or the wire physically cannot fit inside the hole.
        bool can_build_centered_single_turn_toroidal();
        bool build_centered_single_turn_toroidal();
        bool delimit_and_compact_rectangular_window();
        bool delimit_and_compact_round_window();
        bool create_default_group(Bobbin bobbin, WiringTechnology coilType = WiringTechnology::WOUND, double coreToLayerDistance = 0);
        // Multi-window dispatcher: calls create_default_group for single-window
        // bobbins, or creates one Group per winding window for multi-window
        // bobbins (all windings placed in column 0 by default — call
        // assign_windings_to_columns() to override).
        bool create_default_groups(Bobbin bobbin, WiringTechnology coilType = WiringTechnology::WOUND, double coreToLayerDistance = 0);
        // Look up which winding window a group is anchored to: the group's
        // explicit windingWindow reference when present, else by matching the
        // group's coordinates against each winding window. Returns 0 for
        // single-window bobbins; throws for multi-window bobbins when the
        // group cannot be resolved (a silent 0 would wind into the wrong
        // window).
        size_t find_window_index_for_group(const std::string& groupName) const;
        // Region sharing: when main-column and lateral-column windings coexist, the
        // main winding's annulus occupies the inner side of every window region and
        // each lateral winding the outer side of its own — halve and anchor each
        // wound group accordingly so they can never claim overlapping space.
        void split_shared_window_groups(std::vector<Group>& groups, const std::vector<WindingWindowElement>& windingWindows);
        // Multi-column winding support: every group is wound in a window-local
        // frame on the +x side of the main column, so the whole section/layer/
        // turn machinery keeps a single geometry. This final winding step
        // mirrors the elements of groups whose window sits on the negative-x
        // side into their real position.
        // inverse=true undoes the placement transform (used by delimit_and_compact,
        // whose cursor math lives in the +x winding frame, to unwrap/rewrap when a
        // caller re-compacts an already-placed multi-window coil).
        void apply_group_window_sides(bool inverse = false);

    public:
        // ABT #1424: sibling parallels' radial layer links (drawn in the connection plane from each
        // departure station to the arrival station) must keep their centrelines one coated OD apart,
        // the invariant ABT #1401 enforces for wraps; sibling Z dragbacks, laid side by side along
        // their lane, must fit around it one coated OD apart. What is a link and what a dragback is
        // the connection layout's own kind. Throws, naming the pair, when they do not. Public so a
        // caller holding an edited layout can re-judge it; wind() calls it on every real winding.
        void refuse_sibling_layer_links_closer_than_the_wire();
        // ABT #1424: the kind MKF's own connection layout (get_connection_reserved_spaces) gives every
        // connection between two electrically consecutive turns in different layers, keyed by
        // (fromTurn, toTurn). The single source both the #1424 refusal and the LINK-PITCH pass read,
        // so neither re-derives a link from the slope between two stations.
        std::map<std::pair<std::string, std::string>, ConnectionKind> connection_kind_by_transition();
        // ABT #2257: every revolution of every conductor, in turns-description order of its first
        // station, with the point half way round (RevolutionHalfPath). Real winding only, where the turns
        // description holds stations; throws under ideal winding, on a planar coil (a printed trace is a
        // spiral on its board, not a revolution round a column), when the turns are not wound, and on a
        // station that names no layer.
        std::vector<RevolutionHalfPath> get_revolutions_at_half_path();
        // ABT #1424: the kinds drawn as ONE step in the connection plane, pinned there (MVB++
        // registers them as pinned verticals): the U turnaround, the same-section tangential link
        // and the final landing. Sibling parallels' copies of these share the plane.
        static bool is_connection_plane_link(ConnectionKind kind);
        // Column frame turns of the given section wrap around, in the winding
        // frame. Window 0 resolves to the historical bobbin column scalars;
        // other windows resolve their column edge against the core columns
        // provided via set_core_columns (throws if those are missing).
        WoundColumnFrame get_wound_column_frame_for_section(const std::string& sectionName);
        // ABT #1290 / #2004: judge every corner of the REAL-WINDING layout against its wire's own
        // FLEXIBILITY radius (WireBend), per winding. The one judgement both consumers read:
        // refuse_turns_bent_tighter_than_the_wire_allows refuses round and flatwise bends below
        // it, and ResultsAnalyzer reports edgewise ones (Alf, 2026-10-22). Empty with the flag
        // off, on planar, dummy and round-window coils, and for wires the standards do not cover.
        CoilBendJudgement judge_corners_against_wire_flexibility();
        // ABT #2012: the terminal leads of the REAL-WINDING layout whose planned bend radius is below
        // their rectangular wire's EDGEWISE flexibility radius, per winding (in route order). Never a
        // refusal: ResultsAnalyzer reports them with the winding's edgewise finding. Empty for an
        // ideal layout, which plans no lead bends.
        std::vector<WindingLeadsBelowFlexibility> judge_leads_against_wire_flexibility();
        // The terminal leads of the REAL-WINDING layout that are drawn across other turns (a tangent
        // departure whose straight another turn's corner crosses), each with the turns it hits. Never
        // a refusal: the lead is drawn along its route and ResultsAnalyzer reports the collision.
        // Empty for an ideal layout.
        struct LeadCollisionJudgement {
            std::string windingName;
            std::string leadName;   // "entrance lead of '<turn>'" / "exit lead of '<turn>'"
            std::vector<LeadTurnCollision> collisions;
        };
        std::vector<LeadCollisionJudgement> judge_lead_collisions();
        // Alf, 2026-10-25: the terminal leads of the REAL-WINDING layout drawn on a tangent route MKF
        // does not model in full (TangentLeadCondition), each with its conditions. Never a refusal:
        // ResultsAnalyzer reports them. Empty for an ideal layout.
        struct UnmodelledLeadJudgement {
            std::string windingName;
            std::string leadName;   // "entrance lead of '<turn>'" / "exit lead of '<turn>'"
            double plannedBendRadius = 0;
            double connectionFaceHalfStraight = 0;
            std::vector<TangentLeadUnmodelled> conditions;
        };
        std::vector<UnmodelledLeadJudgement> judge_unmodelled_tangent_leads();
        // Where a CLOSED core's lead-exit plan lays copper that collides (LeadExitClash),
        // the same records get_connection_layout().leadExitClashes carries. Never a refusal: the
        // runs are drawn as planned and ResultsAnalyzer reports them. Empty when the core has no
        // lead exit (set_core_lead_exit).
        std::vector<LeadExitClash> judge_lead_exit_clashes();
        // Alf, 2026-10-25 (ABT #2071): every place the drawn design's copper overlaps other copper in
        // the winding-window section -- turn stations overlapping each other (a wind that does not fit
        // its window still produces its turns), terminal leads drawn across turns (a tangent lead's
        // collisions, and a radial lead's reserved run over a turn's outline), and terminal leads
        // drawn through each other. ONE source for ResultsAnalyzer's findings and the Painter's red
        // overlaps. A turn is drawn with the cross-section it stores, or, storing no shape or no
        // dimensions, with its winding's wire's (ABT #2109: a round or litz wire's outer diameter, a
        // rectangular, planar or foil wire's outer width and height). Throws when neither gives it;
        // turn_outlines_unknown_reason says so first.
        // ABT #2478: throws CoincidentTurnsException, naming them, when two turns of the turns description are at
        // the same position (to 1e-9 of the coordinates' unit). A turn overlapping another only in part is a
        // finding (judge_copper_overlaps), not this.
        void check_no_coincident_turns() const;
        // ABT #3574: with real winding geometry a layer of n turns is stored as its n + 1 crossings of the winding-window
        // plane: an opening crossing of length 0 and, per turn, the crossing that turn ENDS at, which carries the turn's
        // length. The crossings are what is drawn and routed; they are not n + 1 conductors. A turn climbs from one
        // crossing to the next all the way round the column, so the section at a fraction f of the way round (0 = the plane
        // itself) holds n conductors, each at (1 - f) x its opening + f x its ending crossing. The 2D models take their
        // conductors from that section, and average what they compute over azimuthSamples.
        bool has_opening_crossings() const;
        CoilAtAzimuth section_at_azimuth(double fraction) const;
        // The coil a section was taken from by section_at_azimuth (null on any other coil): its crossings are what the leads and the
        // links between layers are routed between, so the connection copper is read from it.
        const std::shared_ptr<const Coil>& get_drawn_coil() const { return _drawnCoil; }
        // The two-point Gauss rule on [0, 1], equal weights.
        static constexpr std::array<double, 2> azimuthSamples = {0.21132486540518713, 0.78867513459481287};
        // The section a single picture of the coil shows.
        static constexpr double azimuthShown = 0.5;
        std::vector<CopperOverlap> judge_copper_overlaps();
        // ABT #3536: every pair of wires that change layer across each other (their routes meet in the winding-window
        // section) on one face without the room between their lanes for one to step over the other, as a
        // LAYER_STEPS_COLLIDE finding with the index of the route it belongs to. get_connection_layout puts them on its
        // routes; given routes, so a test can judge lanes it changed itself.
        std::vector<std::pair<size_t, LeadFinding>> judge_layer_step_crossings(const std::vector<ConnectionRoute>& routes);
        // The same judgement of a given connection layout (the routes and reserved spaces that
        // get_connection_reserved_spaces returns): judge_copper_overlaps() passes the coil's own. Lets a
        // test judge the coil's own layout with lanes it changed itself.
        std::vector<CopperOverlap> judge_copper_overlaps(const std::vector<ConnectionRoute>& routes,
                                                         const std::vector<ConnectionReservedSpace>& spaces);
        // Alf, 2026-10-27 (ABT #2109): why the turns' outlines judge_copper_overlaps and
        // judge_turns_outside_window draw with are unknown -- a turn that stores no cross-section and
        // whose wire does not give it either (the turn, its winding, the wire and what it lacks) --
        // or nullopt when every turn's outline is known. analyze_results reports it as ONE finding
        // (TURN_OUTLINES_NOT_EVALUABLE) instead of judging the overlaps.
        std::optional<std::string> turn_outlines_unknown_reason();
        // Alf, 2026-10-25 (ABT #2071): every turn station of the drawn coil whose copper lies outside the
        // rectangular winding window it belongs to, with how far and on which side (TurnOutsideWindow).
        // ONE source for ResultsAnalyzer's TURNS_OUTSIDE_WINDOW finding and the Painter's red copper.
        // Empty for a coil without turns, and for round (toroidal) windows, which block angularly and
        // are judged by the toroidal fill, as in are_turns_inside_winding_window. Turns are drawn as in
        // judge_copper_overlaps; throws when a turn's outline is unknown, or the bobbin lacks its windows.
        std::vector<TurnOutsideWindow> judge_turns_outside_window();
        // ABT #2274: every turn of a real-winding layout whose ride over the Z returns (the ride levels of
        // get_connection_layout) puts its copper into an outer leg of the core given with set_core_geometry
        // (RideOverCoreContact), one per turn and face. Empty when the layout lays no return a turn rides
        // over, or the coil was given no core. Throws COIL_WINDING_ERROR when the core's legs are not known
        // to MKF's core room, or the coil is toroidal (no face to lift).
        std::vector<RideOverCoreContact> judge_ride_over_core_contacts();
        // ABT #1290 (Alf, 2026-09-20): under REAL WINDING, refuse a layout that draws a corner
        // tighter than the wire itself can be bent. ABT #2004 (Alf, 2026-10-22): an EDGEWISE bend
        // of rectangular wire is not refused -- IEC 60317-0-2 Table 6 qualifies the coating, it is
        // not a forming limit for edgewise winding -- and analyze_results warns about it instead. The limit is the wire's own, from its
        // requirement standard (WireBend / IEC 60317-0-1 Table 6 for round copper, -0-2 Table 6
        // for rectangular) -- never a constant. A turn laid against a rectangular former bends
        // around exactly the radius get_turn_length_in_frame charges it for, former corner plus
        // standoff, so that is the radius judged. Throws UnwindableBendException naming the
        // winding, the turn, the drawn radius, the wire's limit and the criterion; per the
        // no-fallbacks rule it never clamps the radius up to the floor and never drops the turn.
        // Ideal winding is untouched: the classic 2D layout is a separate contract.
        void refuse_turns_bent_tighter_than_the_wire_allows();
        // Length of one turn at radial position turnX wrapped around the given
        // column frame; nullopt when the geometry is invalid (negative length),
        // matching the winder's historical soft-failure.
        // turnBendRadius: the centreline radius the turn's corners actually achieve, when the
        // caller has solved it (WireBend). Only consulted under the real-winding flag, and only
        // needed for a turn that LIFTS OFF the former -- a conforming turn's bend is simply the
        // former's corner plus its standoff, which the frame already carries.
        // chargedBendRadius: when non-null and the frame HAS a corner to bend around (a
        // rectangular/irregular column under real winding), the centreline radius this call
        // actually charged the length for is written here. That is how a caller records which
        // radius it paid for instead of having to re-derive it and hope the two agree.
        std::optional<double> get_turn_length_in_frame(const WoundColumnFrame& frame, double turnX,
                                                       std::optional<double> turnBendRadius = std::nullopt,
                                                       double* chargedBendRadius = nullptr);
        // ABT #1290 follow-up: THE single derivation of a turn's corner radius. The caller's own
        // solved radius when it has one (WireBend), otherwise the former's corner plus the turn's
        // standoff. get_turn_length_in_frame charges exactly this number, and what the coil
        // retains per turn is exactly what this returned, so the charged length, the retained
        // radius and the bend verdict can never become three models of one corner.
        double get_turn_bend_radius_in_frame(const WoundColumnFrame& frame, double turnX,
                                             std::optional<double> turnBendRadius = std::nullopt) const;
        // The centreline bend radius the wind actually charged this turn for, by turn name.
        // nullopt when that turn was never charged one: ideal winding, or a round/oblong column,
        // where the turn has no corner distinct from itself and MKF chooses no corner radius.
        // Internal to MKF and to anything linking it -- nothing is written to MAS.
        std::optional<double> get_turn_bend_radius(const std::string& turnName) const;
        // Winding window a section is placed in: the section's explicit
        // windingWindow reference when present, else its group's, else 0. Public:
        // non-member consumers that place per-window geometry against a section
        // (e.g. the painter framing a margin rectangle, ABT #227.7) need this same
        // resolution, not just Coil's own internal winding/placement machinery.
        size_t resolve_section_winding_window_index(const Section& section) const;
        // ABT #1346: the winder's rule for the sense a winding is wound around its column. Every group
        // is wound in the +x winding frame with its turns CLOCKWISE; apply_group_window_sides mirrors
        // a section whose window sits on the negative-x side into place, which winds it the opposite
        // way (COUNTER_CLOCKWISE). The one rule both the winder and the reluctance network's MMF sign
        // read. Throws when the window has no coordinates.
        static bool is_mirrored_winding_window(const WindingWindowElement& windingWindow);
        static TurnOrientation get_turn_orientation_in_winding_window(const WindingWindowElement& windingWindow);
        // Distribute windings across the bobbin's winding windows. Creates one
        // Group per winding window in the bobbin and assigns windings to
        // groups per the provided indices. The outer vector size MUST equal
        // the number of winding windows; each inner vector lists the
        // functionalDescription indices to place in that column. Sets
        // groupsDescription. Must be called BEFORE wind_by_sections() if you
        // want non-default column placement.
        void assign_windings_to_columns(const std::vector<std::vector<size_t>>& windingIndicesPerColumn);
        // ABT #1175: default chamber of each winding on a multi-chamber bobbin (windows sharing one
        // column, separated by dividers) when the winding declares no windingWindow. Isolation sides
        // take one chamber each: the PRIMARY side chamber 0 (the top of the stack), then every
        // other side in the build order its first winding appears in. A winding's own windingWindow
        // always wins. Throws when there are more isolation sides than chambers (two sides in one
        // chamber need tape the chamber was bought to avoid; the caller must place them).
        std::vector<size_t> get_default_chamber_per_winding(Bobbin bobbin);
        // ABT #1175: winding windows each winding is placed in, from the groups when they exist,
        // else from windingWindow / the default chamber distribution / window 0.
        std::vector<std::set<size_t>> get_winding_windows_per_winding();
        // ABT #1175: the coordination record of a winding pair (see CoilSectionInterface), if the
        // insulation pass produced one.
        std::optional<CoilSectionInterface> get_coil_section_interface(size_t firstWindingIndex, size_t secondWindingIndex) const;
        // ABT #1175: every chamber-to-chamber crossover the wound coil needs, with its reserved
        // slot (see ChamberCrossover). Empty for a bobbin without dividers. Throws when a crossover
        // is needed and the divider offers no route, or the slot is narrower than the wire.
        std::vector<ChamberCrossover> get_chamber_crossovers();
        // The junction nodes of the coil (connections of type junction, grouped by pinName). Throws
        // InvalidInputException: COIL_JUNCTION_UNNAMED for a junction without pinName,
        // COIL_JUNCTION_SINGLE_MEMBER for a node joining fewer than two connections, and
        // COIL_JUNCTION_NAMED_AS_TERMINAL when the node's name is a bobbin pin's or is also carried by
        // a connection that is not a junction.
        void validate_junctions();
        // Multi-column winding support: inject the core's columns so turn lengths
        // around non-main columns can be computed (the bobbin only describes the
        // main column). Callers that hold the core (autocomplete, advisers) must
        // call this before winding a coil whose placement uses non-main windows.
        void set_core_columns(std::vector<ColumnElement> columns) { _coreColumns = columns; }
        // ABT #1487 (R3): the core the coil is wound on, for the room AROUND the winding build: an
        // outside series link (real winding, axially stacked sections) is checked against the core
        // outline at its angle -- where the core has no outer leg it may run beyond the window up to
        // the core outline. Callers that hold the core (autocomplete, advisers) set it; winding such
        // a link without it throws. Transient, like set_core_columns: not part of the MAS coil.
        // ABT #1533: a Magnetic gives its coil its core (Magnetic::set_core / set_coil); only a
        // coil used on its own has to be given one here.
        void set_core_geometry(Core core) { _coreGeometry = std::make_shared<const Core>(std::move(core)); }
        const std::shared_ptr<const Core>& get_core_geometry() const { return _coreGeometry; }
        // The lead exit of a CLOSED core (Core::get_lead_exit_geometry), set by callers
        // that hold the core (autocomplete) BEFORE wind(), so the terminal leads are laid on the
        // plate-side edge and the reservations include their runs. nullopt: the core's window is
        // open and the leads leave through it (the default). Transient, like the core columns.
        void set_core_lead_exit(std::optional<CoreLeadExitGeometry> leadExit) { _coreLeadExit = leadExit; _coreLeadExitRefusal.reset(); }
        const std::optional<CoreLeadExitGeometry>& get_core_lead_exit() const { return _coreLeadExit; }
        // ABT #2904: handed over by magnetic_autocomplete before wind(), as the closed core's lead exit is. The terminal lanes
        // are then planned to fit the slot (CoilLanePlanJudge.h lane_core_slot_width). A coil that is not told plans as
        // for an open core.
        void set_core_lead_slot(std::optional<CoreLeadSlot> slot) { _coreLeadSlot = slot; }
        const std::optional<CoreLeadSlot>& get_core_lead_slot() const { return _coreLeadSlot; }
        // The core encloses the winding but has no lead exit (Core::get_lead_exit_refusal,
        // a catalogue drumRing). get_connection_layout throws this message; nothing else changes.
        void set_core_lead_exit_refusal(std::string refusal) { _coreLeadExit.reset(); _coreLeadExitRefusal = refusal; }
        // Serialized wound coils always carry their sections/layers/turns at the
        // FINAL multi-window positions (the +x winding frame exists only
        // transiently inside wind()). Entry points that install descriptions
        // from outside (JSON, MAS::Coil) must mark the placement transform as
        // applied, or a later delimit_and_compact() re-compacts mirrored-window
        // sections as if they were still frame-local.
        void set_group_window_sides_applied(bool value) { _groupWindowSidesApplied = value; }
        // Hand-drawn section rectangles (winding studio), keyed by section name:
        // {coordinates, dimensions} in the final frame. Preload before wind();
        // after the standard placement (including compaction and mirroring),
        // matching sections are overridden with their drawn rect and layers+
        // turns re-flowed inside it — compaction never moves a drawn section.
        // Transient, like preload_margins: not part of the MAS coil.
        void preload_custom_section_rects(std::map<std::string, std::pair<std::vector<double>, std::vector<double>>> rects) { _customSectionRects = rects; }
        // Stated sections (magnetic_autocomplete over a sectionsDescription without turns): the
        // partial windings each stated section carries, keyed by section name, imposed together
        // with its rect by apply_custom_section_rects so the stated turn split is kept as well as
        // the stated position. Transient, like preload_custom_section_rects.
        void preload_custom_section_partial_windings(std::map<std::string, std::vector<PartialWinding>> partialWindings) { _customSectionPartialWindings = partialWindings; }
        bool apply_custom_section_rects();
        // The first conduction layer or section whose copper overflows its extent, named with the
        // size it needs and the size it has; empty when every layer fits. Same axes and limits as
        // are_sections_and_layers_fitting (turn axis per layer, layer-stack axis per section).
        std::string describe_first_section_overflow();
        // ABT #978/#982: stack-up for a planar PCB from the printed group's pcb rules — one copper layer per
        // (winding, parallel) group, windings interleaved (port of the auto_planar/MPB layerer).
        std::vector<size_t> plan_planar_stackup();
        bool wind_by_planar_sections(std::vector<size_t> stackUp, std::map<std::pair<size_t, size_t>, double> insulationThickness = {}, double coreToLayerDistance = 0);
        bool wind_by_planar_layers();
        bool wind_by_planar_turns(double borderToWireDistance, std::map<size_t, double> wireToWireDistance);

        Coil(json j, size_t interleavingLevel = 1,
                       WindingOrientation windingOrientation = WindingOrientation::OVERLAPPING,
                       WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING,
                       CoilAlignment turnsAlignment = CoilAlignment::CENTERED,
                       CoilAlignment sectionAlignment = CoilAlignment::INNER_OR_TOP);
        Coil(const MAS::Coil coil);
        // Builds the coil without winding it, so the caller can give it its core
        // (set_core_columns / set_core_geometry) first and then call wind_as_described(): a coil
        // wound before it knows its core cannot follow the core column with its bobbin's bore
        // (Magnetic(const MAS::Magnetic) builds its coil this way).
        Coil(const MAS::Coil coil, bool windInConstructor);
        // The wind Coil(const MAS::Coil) makes in its constructor: only when the coil does not
        // already carry its sections, layers and (fitting) turns.
        void wind_as_described();
        Coil(json j, bool windInConstructor);
        Coil() = default;
        virtual ~Coil() = default;
        // Declared because the virtual destructor suppresses the implicit move: a std::move of a Coil copied it.
        Coil(const Coil&) = default;
        Coil(Coil&&) = default;
        Coil& operator=(const Coil&) = default;
        Coil& operator=(Coil&&) = default;
        bool fast_wind();
        bool fast_wind_inner();
        bool unwind();
        bool wind();
        bool wind(std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions=1);
        // ABT #850: the winding body, wrapped by wind() so that a wind which FAILS and
        // produces no turns restores every piece of state it mutated (margin-recovery
        // members, section/layer/turn/group descriptions). Before this, one failed
        // sectioned wind poisoned the object: the ABT #676 recovery had loaded the
        // infeasible margins into _marginsPerSection, which survived clearing the
        // descriptions, so every later wind re-applied them and failed too.
        bool wind_inner(std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions);
        // The insulation a wind lays between sections, computed before the sections are wound: the
        // insulation coordination of the inputs when they have it, mechanical insulation otherwise.
        // Does nothing when the insulation sections are already known.
        void calculate_insulation_for_wind();
        // One wind at the litz footprints currently set (wind() without the ABT #1531 search).
        bool wind_at_current_footprints(std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions);
        // ABT #1531: the flattening k each litz winding was wound at (absent: a round bundle).
        std::optional<double> get_litz_flattening(size_t windingIndex) const;
        bool wind(std::vector<size_t> pattern, size_t repetitions=1);
        bool wind(size_t repetitions);
        bool wind_planar(std::vector<size_t> stackUp, std::optional<double> borderToWireDistance = std::nullopt, std::map<size_t, double> wireToWireDistance = {}, std::map<std::pair<size_t, size_t>, double> insulationThickness = {}, double coreToLayerDistance = 0);
        void try_rewind();
        void clear();
        bool are_sections_and_layers_fitting();
        // ABT #685: did the last wind apply real-winding connection blocking? (see the member)
        bool is_real_winding_blocking_applied() const { return _realWindingBlockingApplied; }
        // Whether the next wind plans the connection leads under real winding geometry (see the member).
        void set_connection_lead_planning(bool value) { _connectionLeadPlanning = value; }
        // ABT #3536: everything wind(proportionPerWinding, pattern, repetitions) reads of this coil and of the Settings, written
        // out: two coils of one core and one set of inputs with equal keys wind alike, with the same refusal. The pattern is
        // taken as the wind takes it, the windings wound together counted as one, so orders that only swap the halves of a
        // pair share a key. Not in it: the core and the inputs, which the caller holds fixed, the members every wind
        // starts by clearing, and the lookup caches.
        std::string describe_wind_request(const std::vector<double>& proportionPerWinding, const std::vector<size_t>& pattern,
                                          size_t repetitions) const;
        // The same for a coil as it stands wound: the above and what its last wind left for whoever reads the layout (its
        // leads, its ride, its losses). Two coils of one core with equal keys are the same wound coil.
        std::string describe_wound_coil(const std::vector<double>& proportionPerWinding, const std::vector<size_t>& pattern,
                                        size_t repetitions) const;
        bool get_connection_lead_planning() const { return _connectionLeadPlanning; }
        // ABT #624: every turn's copper inside the winding window (final wind verdict only).
        bool are_turns_inside_winding_window();
        // ABT #838: every INSULATION section and insulation layer inside a winding window too (the
        // turns check above sees copper only). False names the worst escape in get_last_fit_failure().
        bool are_insulation_layers_inside_winding_window();

        const BobbinDataOrNameUnion & get_bobbin() const { return bobbin; }
        BobbinDataOrNameUnion & get_mutable_bobbin() { return bobbin; }
        // ABT #611 (same shadow class as Winding::wire): keep the MAS::Coil base's bobbin in
        // sync, or base-class to_json emits the default in place of the resolved bobbin.
        void set_bobbin(const BobbinDataOrNameUnion & value) {
            this->bobbin = value;
            _bobbin_resolved = false;
            if (std::holds_alternative<std::string>(value)) {
                MAS::Coil::set_bobbin(std::get<std::string>(value));
            }
            else {
                MAS::Coil::set_bobbin(static_cast<MAS::Bobbin>(std::get<Bobbin>(value)));
            }
        }

        const std::optional<std::vector<BobbinDataOrNameUnion>> & get_per_column_bobbins() const { return perColumnBobbins; }
        void set_per_column_bobbins(const std::optional<std::vector<BobbinDataOrNameUnion>> & value) { this->perColumnBobbins = value; }
        // Assigns coil.bobbin from raw MAS JSON, handling BOTH the scalar form
        // and the per-column ARRAY form. Every JSON boundary that sets a bobbin
        // from user data must go through this — a plain set_bobbin(json) call
        // silently ignores the array form (the variant serializer matches
        // neither string nor object).
        void set_bobbin_from_json(const json & bobbinJson);
        // Resolves every element (names via the bobbin database) and returns
        // element 0 with all elements' winding windows concatenated in array
        // order. Throws when an element is Dummy or lacks a processedDescription.
        static Bobbin merge_per_column_bobbins(const std::vector<BobbinDataOrNameUnion> & perColumnBobbins);

        const std::vector<Winding> & get_functional_description() const { return functional_description; }
        std::vector<Winding> & get_mutable_functional_description() { return functional_description; }
        void set_functional_description(const std::vector<Winding> & value) { this->functional_description = value; }
        // ABT #1626: the turns can only change through this setter (MAS::Coil hands them out by
        // value), so it drops the turn caches built from the previous turns. get_turn_by_name kept
        // a copy of each turn and returned it unchanged after a rewind moved the turn.
        // The three description setters move their argument into the member (MAS::Coil's copy it).
        void set_turns_description(std::optional<std::vector<Turn>> value);
        void set_layers_description(std::optional<std::vector<Layer>> value);
        void set_sections_description(std::optional<std::vector<Section>> value);


        std::vector<WindingStyle> wind_by_consecutive_turns(std::vector<uint64_t> numberTurns, std::vector<uint64_t> numberParallels, std::vector<size_t> numberSlots);
        WindingStyle wind_by_consecutive_turns(uint64_t numberTurns, uint64_t numberParallels, size_t numberSlots, std::optional<size_t> windingIndex = std::nullopt);
        // Winding-style overrides (winding studio): winding name → forced
        // WIND_BY_CONSECUTIVE_PARALLELS (multifilar bundle) or _TURNS (each
        // parallel wound separately). Transient, like preload_margins. The
        // physical must-case (turns < slots with parallels > 1) still wins —
        // honoring the override there would leave slots empty.
        void preload_winding_style_overrides(std::map<std::string, WindingStyle> overrides) { _windingStyleOverridePerWinding = std::move(overrides); }
        const std::map<std::string, WindingStyle>& get_winding_style_overrides() const { return _windingStyleOverridePerWinding; }
        // ABT #1487: re-winding a STORED design (the real-winding re-wind of magnetic_autocomplete)
        // must keep the way its parallels were wound, whoever chose it -- a winding-studio override
        // is transient and never saved, so the stored sections are the only record of it. Read from
        // the stored parallelsProportion, not the windingStyle label (MKF stamps a label on every
        // section, and it does not decide the split: E16's sections read windByConsecutiveTurns yet
        // carry both parallels): sections that each carry every parallel in equal share are side by
        // side (WIND_BY_CONSECUTIVE_PARALLELS); sections splitting the parallels between them
        // (disjoint sets) are one parallel after another (WIND_BY_CONSECUTIVE_TURNS). A mix of the
        // two is neither, and is left to the heuristic. Overrides already preloaded win.
        void preload_winding_style_overrides_from_stored_sections();
        // ABT #2071 (Alf, 2026-10-25): a STORED design is re-wound with the layers orientation each of
        // its conduction sections states (sections[].layersOrientation), not the coil-wide default: a
        // stored CONTIGUOUS section came back OVERLAPPING. Keyed by the name the wind gives the section
        // ("<winding> section <k>", k counting that winding's sections, as magnetic_autocomplete's
        // stated rects are); a section of several windings has no such name and is not preloaded.
        // Per-section orientations already set win. Returns the map as it was before, for the caller
        // to restore once its wind is done (the orientations belong to THAT re-wind).
        std::map<std::string, WindingOrientation> preload_layers_orientation_from_stored_sections();
        void restore_layers_orientation_per_section(std::map<std::string, WindingOrientation> perSection) {
            _layersOrientationPerSection = std::move(perSection);
        }
        // ABT #2899 (Alf, 2026-12-05): a STORED design keeps the layer count its sections were forced to: every
        // conduction section that states numberLayers is wound in exactly that many layers, as if
        // set_number_layers had been called for it. Keyed by the wound name, as the orientations above; counts
        // already forced win. Returns the map as it was before, for the caller to restore after its wind.
        std::map<std::string, size_t> preload_number_layers_from_stored_sections();
        void restore_number_layers_per_section(std::map<std::string, size_t> perSection) {
            _numberLayersPerSection = std::move(perSection);
        }
        // ABT #1487 (R5, Alf 2026-09-29): MKF sizes sections by need when it CREATES a design, but a
        // STORED design's section heights (a customer may have corrected them) are kept when
        // magnetic_autocomplete re-winds it for real winding. Records, by section name, the stored
        // height of every conduction section of a coil whose sections are stacked axially
        // (contiguous); wind_by_rectangular_sections then keeps them, growing ONLY a section whose
        // real-winding crossing stations need more height, by exactly that need, taken from its
        // neighbouring sections (when they cannot give it all the stack overflows the window and the
        // wind returns false). Does nothing for other coils.
        // Transient, like preload_margins; clear_stored_section_heights ends it.
        void preload_stored_section_heights_from_sections();
        void clear_stored_section_heights() { _storedSectionHeights.clear(); }
        // ABT #2096: the layout about to be wound is GIVEN (stated in the design), so a wind that can
        // only end in the closing-station refusal may overflow the window along the turn axis instead
        // (see _overflowGivenLayout). Transient, like preload_stored_section_heights_from_sections:
        // magnetic_autocomplete sets it around its wind and clears it however the wind leaves.
        void preload_layout_is_given(bool given) { _layoutGivenPreload = given; }
        void clear_layout_is_given() { _layoutGivenPreload = false; }
        // Whether this wind may overflow along the turn axis: a given layout, or Settings
        // coilWindEvenIfNotFit (the caller asks to see a layout that does not fit).
        bool is_turn_axis_overflow_allowed() const;
        // The layers grown over other windings' lead corridors by the last wind (ABT #2096).
        const std::vector<std::string>& get_layers_grown_over_other_leads() const { return _layersGrownOverOtherLeads; }
        // The layers grown past the edge their own exit lead crosses by the last wind (ABT #2096).
        const std::vector<std::string>& get_layers_grown_over_own_leads() const { return _layersGrownOverOwnLeads; }
        const std::map<std::string, double>& get_stored_section_heights() const { return _storedSectionHeights; }
        std::optional<WindingStyle> get_winding_style_override(size_t windingIndex) const;
        std::vector<std::pair<size_t, double>> get_ordered_sections(double spaceForSections, std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions=1);
        std::vector<std::pair<ElectricalType, std::pair<size_t, double>>> add_insulation_to_sections(std::vector<std::pair<size_t, double>> orderedSections);
        void remove_insulation_if_margin_is_enough(const std::vector<std::pair<size_t, double>>& orderedSections, size_t conductionSectionOffset);
        // conductionSectionOffset: same conduction-ordinal margin keying as apply_margin_tape.
        void equalize_margins(const std::vector<std::pair<ElectricalType, std::pair<size_t, double>>>& orderedSectionsWithInsulation, size_t conductionSectionOffset = 0);

        std::vector<double> get_proportion_per_winding_based_on_wires();
        // Proportions that give every winding the whole layers its turns need in the sections
        // wind_by_sections() just laid out (see fast_wind), or nullopt when the current split
        // already holds them, or when the window cannot hold them at all.
        struct WholeLayerSplit {
            std::vector<double> proportionPerWinding;
            // Empty when every section of a winding gets an equal part of its space; otherwise, per
            // winding name, the share of each of its sections (see SectionSharesOfSplit).
            std::map<std::string, std::vector<double>> sectionSharesPerWinding;
        };
        std::optional<WholeLayerSplit> get_proportion_per_winding_for_whole_layers();
        // Lays the sections out with a whole-layer split: records its section shares for exactly this
        // split, then wind_by_sections().
        bool wind_by_sections_with_whole_layer_split(const WholeLayerSplit& split);
        // conductionSectionOffset: number of conduction sections wound by previous groups
        // (_marginsPerSection is keyed by conduction ordinal flat across all groups;
        // single-group coils pass 0).
        void apply_margin_tape(const std::vector<std::pair<ElectricalType, std::pair<size_t, double>>>& orderedSectionsWithInsulation, size_t conductionSectionOffset = 0);
        std::vector<double> get_aligned_section_dimensions_rectangular_window(size_t sectionIndex);
        std::vector<double> get_aligned_section_dimensions_round_window(size_t sectionIndex);
        size_t convert_conduction_section_index_to_global(size_t conductionSectionIndex);
        std::vector<double> cartesian_to_polar(std::vector<double> value);
        static std::vector<double> cartesian_to_polar(std::vector<double> value, double radialHeight);
        std::vector<double> polar_to_cartesian(std::vector<double> value);
        static std::vector<double> polar_to_cartesian(std::vector<double> value, double radialHeight);
        void convert_turns_to_cartesian_coordinates();
        void convert_turns_to_polar_coordinates();
        std::vector<std::pair<double, std::vector<double>>> get_collision_distances(const std::vector<double>& turnCoordinates, const std::vector<std::vector<double>>& placedTurnsCoordinates, double wireHeight);

        // Custom-rectangle re-flow (winding studio): re-run layers+turns INSIDE the
        // current section rectangles, without recomputing the sections and without
        // the compaction pass that would undo a hand-edited placement. Handles the
        // final-frame/+x-frame wrap like delimit_and_compact does.
        bool rewind_layers_and_turns();
        // ABT #1886: a coil described by its sections and its turns but not its layers gets its
        // layers rebuilt from its sections by the winder's own layer step (wind_by_layers), with the
        // insulation a wind lays between the sections. The turns are left as given. Throws, naming
        // the turn, layer or section, when the rebuilt layers are not the ones the turns name (same
        // names, sections, windings and parallels) or the insulation does not fill an insulation
        // section the coil states.
        void rebuild_layers_description_from_turns();
        // Rebuild the outer return crossings of toroidal turns
        // (additionalCoordinates) for paths that skip
        // delimit_and_compact_round_window, the only pass that normally
        // generates them. No-op for non-round windows or when the
        // include-additional-coordinates setting is off.
        void generate_toroidal_additional_coordinates();
        bool wind_by_sections();
        bool wind_by_sections(size_t repetitions);
        bool wind_by_sections(std::vector<double> proportionPerWinding);
        bool wind_by_sections(std::vector<size_t> pattern, size_t repetitions);
        bool wind_by_sections(std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions);
        bool wind_by_sections_inner(std::vector<double> proportionPerWinding, std::vector<size_t> pattern, size_t repetitions);
        bool wind_by_layers();
        bool wind_by_layers_inner();
        bool wind_by_turns();
        bool calculate_insulation(bool simpleMode = false);
        bool calculate_custom_thickness_insulation(double thickness);
        bool calculate_mechanical_insulation();
        bool delimit_and_compact();

        void log(std::string entry);
        std::string read_log();
        void set_strict(bool value);
        void set_inputs(Inputs inputs);  // TODO: change to DesignRequirements?

        void set_interleaving_level(uint8_t interleavingLevel);
        void reset_margins_per_section();
        void reset_insulation();
        size_t get_interleaving_level() const;
        // Repetitions actually used by the LAST wind (was returned by get_interleaving_level
        // until 2026-08: that getter now reflects set_interleaving_level as its name promises).
        size_t get_current_repetitions() const;
        void set_winding_orientation(WindingOrientation windingOrientation);
        void set_layers_orientation(WindingOrientation layersOrientation, std::optional<std::string> sectionName = std::nullopt);
        void set_turns_alignment(CoilAlignment turnsAlignment, std::optional<std::string> sectionName = std::nullopt);
        void set_section_alignment(CoilAlignment sectionAlignment);
        // ABT #2899: force the number of layers of the section named sectionName (MAS section.numberLayers).
        // Every later wind lays that section in exactly numberLayers layers, resizing the section within its
        // winding window when the layers do not fit it, and refusing with COIL_FORCED_LAYERS_DO_NOT_FIT when
        // even the window cannot hold them. Zero layers is not a layer count and throws.
        void set_number_layers(size_t numberLayers, const std::string& sectionName);
        // Forget the forced count of one section, or of every section when no name is given.
        void clear_number_layers(std::optional<std::string> sectionName = std::nullopt);
        std::optional<size_t> get_forced_number_layers(const std::string& sectionName) const;
        const std::map<std::string, size_t>& get_forced_number_layers_per_section() const { return _numberLayersPerSection; }

        WindingOrientation get_winding_orientation();
        WindingOrientation get_layers_orientation(std::optional<std::string> sectionName = std::nullopt) const;
        CoilAlignment get_turns_alignment(std::optional<std::string> sectionName = std::nullopt) const;
        CoilAlignment get_section_alignment();

        // Resolves the U/Z winding order for a section: the section's own windingOrder if set,
        // else the bobbin winding window's windingOrder, else WindingOrder::Z (current behaviour).
        WindingOrder get_winding_order(const std::string& sectionName) const;
        // ABT #2879: the U/Z order the design STATES for a section (the section's own, else the bobbin
        // winding window's), empty when neither states one. get_winding_order resolves an unstated order
        // to Z; a toroid's rings, which have been wound as U since ABT #1253, keep that unless Z is stated.
        std::optional<WindingOrder> get_stated_winding_order(const std::string& sectionName) const;
        // ABT #2879 (Alf, 2026-12-03): under real winding, a toroidal section whose stated order is Z
        // winds every ring forward from its own start, and each ring returns to the next ring's start on
        // the top face (+Z): the ring's last turn rises one wire OD above its own top at its own radius
        // and runs azimuthally back at that radius (ConnectionKind::Z_DRAGBACK, RoutePlane::TOROID_TOP_FACE).
        bool toroidal_rings_return_on_top_face(const std::string& sectionName, bool realWinding) const;

        // Real winding geometry (only meaningful when there is more than one conduction layer in a
        // section). Returns the rectangles of space reserved by terminal/connection leads crossing
        // layer boundaries. Computed from the wound layers; independent of the real-geometry
        // setting so the Painter can also overlay it for debugging.
        // ABT #685: `routesOut`, when given, also receives the ROUTES — one per (conductor,
        // transition), with the waypoints recorded AT THE POINT OF DRAWING. Recording them here
        // rather than reconstructing them from the rectangles is deliberate: a rectangle does not
        // say which of its axes is the run (a stub of a tall RECTANGULAR wire is shorter than the
        // wire's own width), which is the same trap routedLength exists to avoid.
        // `leadExitSolidsOut`, when given, receives the lead-exit solids of a CLOSED core
        // (set_core_lead_exit); the routes' exitRun is filled either way.
        // `planLeadExit` false skips that plan: wind()'s own blocking fixpoint reads only the
        // in-window rectangles, and its intermediate layouts are not the finished wind the exit is
        // planned for (compute_connection_blocked_slots_per_layer, align_blocked_ring_turns and
        // apply_connection_reserved_space pass false). Every other caller gets the exit's copper
        // in routedLength.
        // `planTerminalLeads` false lays out only the connections between turns (no terminal lead,
        // so none of its planning or refusals): connection_kind_by_transition, which asks what each
        // layer change is while the coil is still being wound.
        std::vector<ConnectionReservedSpace> get_connection_reserved_spaces(
            std::vector<ConnectionRoute>* routesOut = nullptr,
            std::vector<LeadExitSolid>* leadExitSolidsOut = nullptr,
            bool planLeadExit = true,
            std::vector<LeadExitClash>* leadExitClashesOut = nullptr,
            ConnectionLayoutRecords* recordsOut = nullptr,
            bool planTerminalLeads = true);
        // Stores what a layout derived about the winding (ConnectionLayoutRecords) on the coil: the
        // outside-link overflows (when `overflows`) and the entrance edges. Called by the winding's
        // own passes only; get_connection_reserved_spaces changes no coil state.
        void record_connection_layout(const ConnectionLayoutRecords& records, bool overflows = true);
        // The closed-core lead exit (src/constructive_models/CoilLeadExit.cpp). Called at
        // the end of get_connection_reserved_spaces, after the exit slots, when set_core_lead_exit
        // holds a geometry: fills each terminal route's exitRun / exitRunArc / exitRunEnd, adds the
        // run to the route's and its reservation's routedLength, and returns the solids. Throws on
        // missing data and on a construction it cannot lay out at all; copper it lays where it
        // collides is appended to `clashes` (draw and report). It never shrinks, moves or skips
        // anything to make it fit.
        // `terminalSpaceIndexByRoute` maps each terminal route to the reservation carrying its run.
        // `rideLevels` are compute_ride_levels(routes): the lanes clear the ride-over those returns
        // impose at the winding's outer face (ConnectionRoute::exitRunRide).
        std::vector<LeadExitSolid> plan_closed_core_lead_exits(std::vector<ConnectionRoute>& routes,
                                                               std::vector<ConnectionReservedSpace>& spaces,
                                                               const std::map<size_t, size_t>& terminalSpaceIndexByRoute,
                                                               const std::vector<ConnectionRideLevel>& rideLevels,
                                                               std::vector<LeadExitClash>& clashes);
        // ABT #685: the same connections, GROUPED into one route per (conductor, transition) and
        // classified (see ConnectionKind), together with the ride levels — the bumps — those
        // routes impose on the turns outside them. This is the contract MVB++'s 3D builder and
        // the YZ/XZ painters read; none of them may re-derive a connection's kind, its route or
        // its bump from turn coordinates. Derived from get_connection_reserved_spaces(), so it
        // carries MKF's own decision rather than a reconstruction of it.
        // ABT #1354: nor its EXIT SLOT -- ConnectionRoute::exitSlot, the x along the flange each
        // terminal lead leaves the window at, decided for every wind whether or not pins are
        // declared. A consumer separates two terminals by that, never by a rule of its own.
        ConnectionLayout get_connection_layout();
        // ABT #685/#1237: the ride levels the laned routes impose (see get_connection_layout).
        std::vector<ConnectionRideLevel> compute_ride_levels(const std::vector<ConnectionRoute>& routes);
        // ABT #3004: how much longer a turn's wrap is for riding over the returns under it: on a flat-faced column the two
        // lateral faces are longer by the ride on the connection face and by the ride on the back face, each twice. 0 on a
        // round column, whose turn MKF charges its circle alone (terminal_turn_path).
        double get_turn_ride_length(const Turn& turn, const ConnectionLayout& rides);
        // ABT #2274: the placement of every lane-laying return (its ConnectionRoute::laneAzimuth, one
        // entry per route, empty where the route lays no lane or the column is not round) and the
        // ride levels computed from it. compute_ride_levels returns its `levels`.
        struct RidePlacement {
            std::vector<ConnectionRideLevel> levels;
            std::vector<std::optional<double>> laneAzimuth;
            std::vector<std::optional<LaneApproach>> laneApproach;   // ConnectionRoute::laneApproach, set with laneAzimuth
            std::vector<std::optional<double>> laneClimb;            // ConnectionRoute::laneClimb, set with laneAzimuth
            // ABT #2645: where the wire's travel to its lane has no room (LeadFindingKind::LANE_TRAVEL_NO_ROOM), its witness.
            std::vector<std::optional<std::string>> laneTravelWitness;
            std::vector<std::optional<double>> laneOffset;   // ConnectionRoute::laneOffset, flat-faced columns
            std::vector<std::optional<std::pair<double, double>>> alongFace;   // ConnectionRoute::dragbackAlongFace
            bool roundColumn = false;
            std::vector<bool> laysLane;   // the routes whose lane the turns at or outside it ride over
            std::vector<double> step;     // of those, the lane's wire as it lies along the depth (0 for every other route)
        };
        // ABT #4076: ConnectionLayout::rideOutlines for these routes. `lanes` holds each terminal route's lane x along the
        // face (its row end's where it has one), empty where the lead does not leave square to the face.
        std::map<int, RideOutlines> compute_ride_outlines(const std::vector<ConnectionRoute>& routes, const RidePlacement& placement,
                                                          const std::vector<std::optional<double>>& lanes);
        // `lanes`: each terminal route's lane x along the face, as compute_ride_outlines takes them, where they are settled:
        // a lead changes a little how its lifted layer lies, and with it where along the lap a return leaves that layer.
        RidePlacement compute_ride_placement(const std::vector<ConnectionRoute>& routes, const std::vector<std::optional<double>>& lanes = {});
        // The place of a route that lays a lane among the returns of its face, the order compute_ride_outlines states them in.
        static size_t ride_return_index(const std::vector<ConnectionRoute>& routes, const RidePlacement& placement, size_t routeIndex);
        // ABT #3536: per route, whether it is a link that steps straight from one layer to the next at the connection
        // crossing and lays no lane: one radial step (is_one_radial_step) that no other conductor's layer change crosses.
        std::vector<bool> links_stepping_without_lane(const std::vector<ConnectionRoute>& routes, const std::vector<Turn>& turns,
                                                      const std::vector<Layer>& layers);
        // ABT #685: name every station for the turn that BEGINS there, and the station closing a
        // layer "<last turn>_ending". Real winding only; ideal winding has no closing stations.
        void name_turns_by_beginning();
        // Record the radius a turn's length was charged for. NaN means get_turn_length_in_frame
        // chose no corner radius for this frame, and nothing is recorded.
        void record_turn_bend_radius(const std::string& turnName, double chargedBendRadius);
        // Adds the reserved-connection area into the affected section filling factors. Called at the
        // end of wind() when Settings::get_coil_use_real_winding_geometry() is true.
        void apply_connection_reserved_space();
        // Counts, per conduction layer, how many connection leads cross its {top, bottom} — derived
        // from get_connection_reserved_spaces() and the wound layer centres. This is the global
        // (window-wide) turn-blocking incidence wind() iterates on; a lead blocks any layer it
        // crosses regardless of section/winding. When freshDepths is given, it also receives the
        // continuous per-edge run depths the slot counts were quantized from (same keys), for the
        // caller to accumulate into _connectionBlockedDepthPerLayer.
        std::map<std::string, std::pair<uint64_t, uint64_t>> compute_connection_blocked_slots_per_layer(
            std::map<std::string, std::pair<double, double>>* freshDepths = nullptr);
        // Real-winding blocking makes a section's interior layers lose top/bottom slots, so an even
        // interleaving turn split leaves orphan turns in a near-empty spillover layer. Re-split each
        // winding's turns across its conduction sections (radial order) so interior sections fill
        // complete blocked layers and the remainder is pushed to the outermost section. Single
        // parallel only (bifilar needs per-parallel connections). Called in the wind() blocking pass.
        void redistribute_section_turns_for_blocking();
        // ABT #3536: the pass itself, on the description the sections are wound with. Windings wound together are one
        // band there, so redistribute_section_turns_for_blocking calls it on the virtualized coil.
        void redistribute_wound_section_turns_for_blocking();
        // ABT #608 (final form, Alf 2026-08-08): in a U (serpentine) section, every layer after the
        // first receives its wire over the TANGENTIAL link from the previous layer's last turn, and
        // that landing turn "must already include the decrease of the pitch": it starts at the
        // arrival height and its own revolution descends, so its STATION sits one wire OD into the
        // layer from the arrival — NOT level with it (level is legal only when the landing turn is
        // the section's last, where nothing follows it). This returns, per landing layer, the extra
        // {top, bottom} span depth (from the window edge on the layer's turn axis) that places its
        // first station exactly one OD past the arrival. It is PLACEMENT ONLY — merged into
        // _connectionBlockedDepthPerLayer (which align_blocked_layer_turns spreads against), never
        // into the slot counts: no capacity is charged, no reserved-space marker is emitted, no
        // filling factor moves (the N_layer+1 reservation model was retracted — the arrival IS the
        // landing turn's own copper, already accounted).
        std::map<std::string, std::pair<double, double>> compute_u_landing_extra_depths();
        // After delimit (which re-centres every layer), shift each blocked conduction layer's turns to
        // the UNblocked edge, so the slots freed by turn-blocking sit exactly where the connection
        // leads run (top edge for top-crossing leads, bottom for bottom) and no window space is wasted
        // with an empty gap on the unblocked side. Real winding geometry only.
        void align_blocked_layer_turns();
        void recharge_turns_moved_since(std::vector<Turn>& turns, const std::vector<Turn>& before);
        // ABT #1401: re-lay every real-winding overlapping round/litz layer at the pitch its wraps
        // need at the radius the layer FINALLY sits at. The winder derives the helical pitch from
        // the turn length at the radius it winds the layer at, and delimit_and_compact then moves
        // the layer radially inward, shortening every turn and steepening every wrap; this
        // re-derives the pitch from the turns' own (final) length and the stations' realised
        // advance, over the same span the winder spread across. Throws when a layer's turns carry
        // no length.
        void respace_helical_layers_at_final_radius();
        // ABT #685/#1424: a winding's parallels keep the FIRST-wound layer's spatial order in every
        // layer (a permutation of stations within each bundle). Run on every real-winding layout.
        void keep_parallel_order_in_every_layer(std::vector<Turn>& turns, const std::vector<Layer>& layers);
        // ABT #1422: a radial step (U layer link, or an inter-section return laid as one step) and a
        // sibling's wrap beside one of its ends: the minimum centreline distance, as drawn -- against
        // the wrap's true path round the column (ABT #969), not its tangent at the crossing.
        // ONE RADIAL STEP: the link between two consecutive stations of a conductor in different layers that is laid as a
        // single step at the crossing, with no vertical stub and no lane. The two stations are within half a wire of one
        // row (the connection layout's own `needVertical` test), and no turn of a layer between them sits in that row.
        // ABT #2274 (Alf, 2026-11-15, PSPS E16 Primary 7_ending -> 8, "MKF: level step, no lane"): a link over other
        // layers was always a band route with a lane here, while it is drawn as this one step when the row is free.
        bool is_one_radial_step(const std::vector<Turn>& turns, const std::vector<Layer>& layers, const std::vector<Wire>& wires,
                                size_t from, size_t to);   // wires: get_wires()
        struct RadialStepClearance {
            size_t stepFrom = 0, stepTo = 0;   // the step's two stations (turn indices)
            size_t stepEnd = 0;                // the end whose layer holds the sibling
            size_t neighbour = 0;              // the sibling's station beside it
            bool leaving = true;               // the sibling's wrap leaving (true) or reaching its station
            bool sameBundle = false;           // both stations in one bundle: the bundle pitch can fund it
            double distance = 0;
            double od = 0;
        };
        std::vector<RadialStepClearance> measure_radial_step_clearances(const std::vector<Turn>& turns,
                                                                        const std::vector<Layer>& layers);
        // ABT #1422: widen the bundles of each layer whose stations a radial step's clearance needs.
        void fund_radial_steps_against_sibling_wraps(std::vector<Turn>& turns, std::vector<Layer>& layers);
        // The widening itself, to the nm-grid fixpoint of whatever `measure` reads off the turns as they stand.
        void fund_bundles_against_sibling_wraps(std::vector<Turn>& turns, std::vector<Layer>& layers,
                                                const std::function<std::vector<RadialStepClearance>()>& measure,
                                                const std::string& what);
        // ABT #2274 (Alf, 2026-11-15, realwinding_round_2p: "MKF leaves the room"): a terminal lead that leaves its turn
        // level at its lane on a ROUND column, with the one bend it is drawn with, against the sibling wraps beside its
        // attach station. Reported as a RadialStepClearance whose step is the attach turn (stepFrom == stepTo == stepEnd).
        std::vector<RadialStepClearance> measure_terminal_bend_clearances(const std::vector<Turn>& turns,
                                                                          const std::vector<Layer>& layers,
                                                                          const std::vector<ConnectionRoute>& routes);
        // Widens the bundles for those bends on the finished layout (the leads exist only once the turns are laid).
        void fund_terminal_bends_against_sibling_wraps();
        // ABT #3536: what the terminal leads of a finished layout are short of, filled into _roomLeadsNeed. A first or last
        // turn that passes the lead of a sibling in its own bundle is also returned, as a clearance the bundle's widening
        // funds (fund_bundles_against_sibling_wraps).
        std::vector<RadialStepClearance> measure_room_for_the_leads(const std::vector<Turn>& turns, const std::vector<Layer>& layers,
                                                                    const std::vector<ConnectionRoute>& routes,
                                                                    const ConnectionLayoutRecords& records);
        // ABT #3536: the bundles laid closer than _roomGivenToLeads asks.
        std::vector<RadialStepClearance> measure_bundles_against_the_room_for_leads(const std::vector<Turn>& turns);
        // ABT #3536: a layout that fits but leaves its terminal leads short of room is wound again with that room reserved.
        // It replaces the layout only when it fits and no lead is short any more; otherwise the first one stands, with its
        // findings.
        void rewind_with_room_for_the_leads(const std::function<bool()>& windAgain);
        // ABT #1422: logs a warning when a finished layout still has a radial step inside a sibling's
        // envelope (ABT #2289: it used to throw).
        void warn_about_radial_steps_closer_than_the_wire_to_sibling_wraps();
        // ABT #1423: the tangent departure of a terminal route, or none when its radial bend fits on
        // the connection face straight. Throws when the bend does not fit and the tangent exit
        // cannot be laid either.
        std::optional<TangentDeparture> plan_tangent_departure(const ConnectionRoute& route,
                                                               const std::vector<ConnectionRoute>& routes,
                                                               const std::vector<Turn>& turns);
        // ABT #1423: take the tangent departures' cut-off copper off the revolutions that lost it.
        void charge_tangent_departures();
        // ABT #3667: a hash of the exact coordinates, dimensions, lengths and rotations of the turns, layers and sections.
        size_t layout_fingerprint() const;
        bool restore_lengths_after_compaction(const std::vector<Turn>& before);
        // ABT #1496: for a coil wound without connection lead planning, the one lead refusal that does
        // not depend on planning: throws (COIL_WINDING_ERROR, from get_connection_reserved_spaces) when a
        // foil end crosses outer layers with no lead conductor stated. Applies nothing to the coil.
        void refuse_foil_ends_without_lead_conductor();
        // ABT #187: toroidal analog of align_blocked_layer_turns. Radial terminal leads emit angular
        // crossing markers on every ring they pass over (toroidal_connection_reserved_spaces); this
        // re-spreads each crossed ring's turns over the angular space OUTSIDE those corridors —
        // within the ring's own SECTION span, so sector windings stay in their sector — keeping the
        // 2D geometry (field, painter, 3D consumers) free of leads running through turns.
        // Displacement-only (no re-wind). Returns, per ring that could NOT be cleared by
        // displacement, the CAPACITY deficit in that ring's own turn slots; wind()'s toroidal
        // blocking loop reserves those slots (turns spill inward) and re-winds, after which
        // displacement succeeds. Round windows only; no-op (empty map) otherwise.
        std::map<std::string, uint64_t> align_blocked_ring_turns(bool forceSpreadBaseline = false);

        std::vector<Section> get_sections_description_conduction() const;
        std::vector<Layer> get_layers_description_conduction() const;
        std::vector<Section> get_sections_description_insulation() const;
        std::vector<Layer> get_layers_description_insulation() const;

        std::string get_name(size_t windingIndex) const;

        WiringTechnology get_coil_type(size_t groupIndex = 0) const;

        std::vector<uint64_t> get_number_turns() const;
        uint64_t get_number_turns(size_t windingIndex) const;
        // Physical cross-sections of ONE parallel of the winding: its declared turns plus the crossing
        // stations of that parallel's own layers while a real-winding wind is in progress; equal to
        // get_number_turns(windingIndex) otherwise.
        uint64_t get_number_turns(size_t windingIndex, size_t parallelIndex) const;
        std::vector<uint64_t> get_number_turns_per_parallel(size_t windingIndex) const;
        // The declared (electrical) turn count, without the real-winding crossing stations a wind
        // in progress has added: what the winding-style choice is made on (ABT #1487).
        uint64_t get_number_turns_for_winding_style(size_t windingIndex) const;
        std::vector<uint64_t> get_number_turns_for_winding_style() const;
        uint64_t get_number_turns(Section section);
        uint64_t get_number_turns(Layer layer);
        void set_number_turns(std::vector<uint64_t> numberTurns);
        std::vector<IsolationSide> get_isolation_sides() const;
        void set_isolation_sides(std::vector<IsolationSide> isolationSides);

        /**
         * @brief Assign every winding end to a bobbin pin (ABT #1172, WP3, MAS RFC 0013 section 3).
         *
         * Runs after winding (turn positions final) and before connection lengths are read. Fills
         * `connections[]` per winding with `pinName`, `end` (start/finish/tap), `parallel` (when
         * the strands take separate pins), `type` (THT/SMT from the pin) and `diameter`. It never
         * overrides a user-given `pinName`; it validates it and throws on a name the bobbin does
         * not have, on a pin on a row that belongs to another isolation side, and on a creepage
         * shortfall (naming the pin pair and the shortfall in mm).
         *
         * A bobbin without processedDescription.pins[] is skipped (result.skipped), which is the
         * behaviour of every design before WP3: leads end at the window border.
         *
         * @param bobbin the processed bobbin carrying pins[]
         * @param core   the processed core: its bounding box gives the through-core creepage path
         */
        PinAssignmentResult assign_pins(const Bobbin& bobbin, const Core& core);
        /// assign_pins' plan. `core` null: the pins are assigned without the creepage check (which
        /// decides no pin, it only refuses a plan), as terminal_pin_sides needs on a copy of the coil.
        PinAssignmentResult assign_pins_impl(const Bobbin& bobbin, const Core* core);
        /**
         * @brief Spec section 12 (Alf, 2026-10-25, "pins decide the side"), real winding: the connection face
         * and half each winding end leaves on, from its pin. Precedence: (i) a winding end on a named pin
         * (connection pinName + end + parallel, RFC 0013) leaves on the face toward its pin's rail -- face 0
         * (-Z) for a pin at z < 0, face 1 (+Z) for one at z > 0 -- on the half of that face its pin's x lies on,
         * in the face's own frame (face 1 is the bobbin frame turned 180 degrees about the column axis, so
         * its x is the bobbin's -x); (ii) a bobbin with pins but ends with none named: the pins
         * Coil::assign_pins would give them (planned on a copy, without the creepage check, which decides no
         * pin), then (i); (iii) no pins: nothing here, the S0/S1 default. It does not depend on
         * Settings::coil_connect_leads_to_pins: with it off the leads end in free air on the same face and
         * half, so turning it on moves no lane. A winding whose pinned ends lie on both faces throws; an end
         * whose pin lies on the crossing (x = 0) gets no half (0: the S0/S1 half).
         */
        struct TerminalPinSides {
            std::map<std::string, int> faceByWinding;
            std::map<std::tuple<std::string, int64_t, bool>, int> halfByEnd;   // (winding, parallel, entrance)
            std::map<std::tuple<std::string, int64_t, bool>, std::string> pinByEnd;
        };
        TerminalPinSides terminal_pin_sides();
        /// True when every winding already terminates on named pins at both ends (nothing to assign).
        bool has_complete_pin_connections() const;
        /// The pins of a bobbin placed into rows (row coordinate ascending, x ascending in a row).
        static std::vector<PlacedPin> place_pins(const std::vector<MAS::Pin>& pins);
        /**
         * @brief The exit slot of every terminal lead: the x along the flange (bobbin frame) at which
         * its in-window run lies where it leaves the window (ABT #1237). MKF owns it: the pin runs
         * start there (route_leads_to_pins) and a consumer drawing the lead inside the window
         * (MVB++) draws its run at this x.
         *
         * The rule, per isolation side (route.side), along +x from x = 0, with pitch = the largest
         * coated diameter of that side's terminal leads:
         *   1. x = 0 already holds the routes MKF draws on the connection plane: Z dragbacks and
         *      edge continuations (against every lead) and U turnarounds / tangential links (against
         *      other windings' leads only: a winding's leads never yield to its own links).
         *   2. A winding's leads of one end (its ENTRANCE block, then its EXIT block; windings in
         *      route order) are one bundle standing side by side from its anchor a0, one pitch apart (plus any #1336 ramp
         *      lying between two of them). Members are ordered as
         *      MVB++'s fan orders a same-radius bundle (every attach radius, the smallest radial
         *      waypoint, within the first member's coated radius of the first member's): by the
         *      route's axial span (entrance ascending, exit descending), ties by the attach turn's
         *      axial coordinate ascending; otherwise by parallel index.
         *   3. The anchor a0 is the lowest x >= 0 -- solved exactly, not stepped in pitches (ABT #1705)
         *      -- at which no member's footprint along the face stands closer than the required gap to
         *      anything already placed (rule 1 plus every bundle before) whose 2D route (radial,
         *      axial) comes within reach of the member's: the two coated radii, or under rule 4 the
         *      wider gap and reach given there.
         *   4. ABT #1705, REAL WINDING ONLY: two terminal leads of DIFFERENT bundles that CAN MEET in
         *      3D (terminal_leads_can_meet, rule 5's turn spans) never share the face: their footprints
         *      along it stand their two half extents along the lane apart, and no more (Alf,
         *      2026-10-25, spec C3: "no extra gap between bundles unless there is a stated reason, such
         *      as a standard requiring the clearance"; the clearance comes from the real geometry, the
         *      can-meet envelopes with their bend arcs, never a blanket bend radius -- the
         *      "+ max(R_a, R_b)" this rule carried until then is gone). Two bundles whose drawn paths
         *      merely touch (14_dab: an inner-layer entrance row 0.855 mm below the outer-layer exit
         *      row) collide in 3D wherever they share x.
         *   5. ABT #1705 (Alf, 2026-10-24, "lanes only where leads can meet"), REAL WINDING ONLY: inside
         *      a bundle, a member stands one pitch (plus the ramp between) beyond every earlier member
         *      it can meet (terminal_leads_can_meet, each turn span the heights its attach turn climbs
         *      within one pitch plus the side's largest bend radius and ramp span of the crossing),
         *      and shares the lane of the members it cannot meet: section-local leads
         *      leaving at different heights stay on the crossing (x = 0), leave radially and need no
         *      tangent. Members that all meet their predecessors keep rule 2's side-by-side pitch.
         * Then check_terminal_lanes proves the result and throws on a collision.
         * @param routes          the coil's connection routes (get_connection_reserved_spaces)
         * @param diameters       coated (or sleeve) outer diameter per route, same size as routes
         * @param attachAxial     per route, the axial coordinate of the turn a terminal route attaches to
         *                        (ignored for other routes), same size as routes
         * @param realWinding     Coil::is_real_winding_blocking_applied(): rule 4 applies, and every
         *                        terminal route must carry its plannedBendRadius (else it throws)
         * @param attachAdvance   per route, the axial advance per revolution of a terminal route's attach
         *                        turn in the wire's direction (entrance: to the next turn; exit: from the
         *                        previous one, a FINAL_LANDING's full-height pitch included), 0 for a
         *                        one-turn conductor (ignored for other routes)
         * @param turnPaths       per route, the path of a terminal route's attach turn along the connection
         *                        face (terminal_turn_path; required for every terminal route under real
         *                        winding, ignored otherwise): where a turn stands at a lane is
         *                        terminal_turn_height_at's answer for it (terminal_lead_along: at the lane on
         *                        the face, at the tangent point of a tangential lead off it)
         * @param windings       the magnetic's windings, (name, isolation side) in functional-description
         *                        order (used under real winding only): they decide the HALF of the face
         *                        each bundle packs on (terminal_lane_halves).
         * Under real winding (Alf, 2026-10-25, spec S0/S1) each bundle packs outwards from the crossing on
         * its own half: in an INDUCTOR (one winding) entrance bundles at x <= 0 and exit bundles at x >= 0;
         * in a MULTI-WINDING magnetic the halves isolate the windings -- the windings on the PRIMARY
         * isolation side on x <= 0, every other isolation group on x >= 0 -- and on its half a winding's
         * entrance and exit bundles are placed in the order that gives the SHORTER lead
         * (terminal_lead_length summed over both bundles' leads; an exact tie keeps the entrance first),
         * stated in the plan (terminal_lane_plan, ConnectionRoute::laneBundleRank). An order MKF cannot plan
         * (a lead that cannot leave its turn there) is not taken while the other can be, nor one whose tie no
         * order clears while the other's does; when neither can be planned the entrance-first order's
         * refusal is thrown.
         * Under real winding every distance ALONG THE FACE uses each lead's REAL extent along the lane (Alf,
         * 2026-10-25, spec RW-size; lead_lane_extent in CoilPins.cpp): a round lead its coated (or sleeve)
         * diameter; a rectangular one the extent of its section along the leg it leaves its turn by (its
         * axial height for a stub, its radial width for a lead leaving radially at once or tangentially),
         * never max(width, height). Two siblings stand their half extents apart (rule 2's pitch is the
         * ideal winding's), and the envelopes of rule 5 carry each lead's real thickness in the section.
         * Spec section 17: a tie that no order clears keeps its closest order, and it and every collision
         * check_terminal_lanes finds are reported in TerminalLanePlan::findings, never thrown.
         * Under real winding, members whose stubs TIE are ordered quantitatively (ABT #1336): an exit's
         * last turn passes the leads that leave upstream of its own (further out on +x, or off the back),
         * an entrance's first turn those that leave downstream of it (further out on -x), and at each
         * such sibling lead the member's turn -- at its pitch-true height there -- must stand
         * the two coated radii clear of the sibling's lead (its pitch-true stub and its run). The first
         * order, from ascending by attach height, whose lanes clear every such pair is taken; when none
         * does it throws, naming the order that came closest, the pair and the shortfall.
         * @return per route: its exit x for a TERMINAL_ENTRANCE / TERMINAL_EXIT route, empty otherwise
         */
        static std::vector<std::optional<double>> terminal_exit_slots(const std::vector<ConnectionRoute>& routes,
                                                                      const std::vector<double>& diameters,
                                                                      const std::vector<double>& attachAxial,
                                                                      bool realWinding,
                                                                      const std::vector<double>& attachAdvance,
                                                                      const std::vector<std::optional<TerminalTurnPath>>& turnPaths,
                                                                      const std::vector<std::pair<std::string, IsolationSide>>& windings);
        /// Alf, 2026-10-25 (spec S0/S1): terminal_exit_slots' plan in full -- the slots, the half each
        /// terminal lead packs on and its bundle's rank there (TerminalLanePlan). Same arguments.
        static TerminalLanePlan terminal_lane_plan(const std::vector<ConnectionRoute>& routes, const std::vector<double>& diameters,
                                                   const std::vector<double>& attachAxial, bool realWinding,
                                                   const std::vector<double>& attachAdvance,
                                                   const std::vector<std::optional<TerminalTurnPath>>& turnPaths,
                                                   const std::vector<std::pair<std::string, IsolationSide>>& windings,
                                                   const std::vector<int>& pinHalves = {});
        /**
         * @brief Alf, 2026-10-25 (spec S0/S1): the half of the connection face each terminal route packs on,
         * -1 (x <= 0) or +1 (x >= 0); 0 for any other route. Ideal winding: +1 for every terminal. Real
         * winding, ONE winding (an inductor): entrances -1, exits +1. Real winding, several windings: the
         * windings on the PRIMARY isolation side (the primary's isolation group, MAS
         * functionalDescription[].isolationSide) -1, every other winding +1. Throws when no winding is
         * given, when a terminal route's winding is not among `windings` (its isolation side is not
         * stated), or when a multi-winding magnetic has no winding on the PRIMARY side.
         */
        /// Spec section 12: `pinHalves`, when given, holds one entry per route; a non-zero entry is the half
        /// that route's pin puts it on (Coil::terminal_pin_sides) and overrides the S0/S1 half, under real
        /// winding only.
        static std::vector<int> terminal_lane_halves(const std::vector<ConnectionRoute>& routes,
                                                     const std::vector<std::pair<std::string, IsolationSide>>& windings,
                                                     bool realWinding, const std::vector<int>& pinHalves = {});
        /// Alf, 2026-10-25 (spec S0): the copper length of a terminal lead leaving at `lane`, as MKF plans it
        /// drawn: its route in the section from where its own turn stands at the lane (pitch-true, the
        /// polyline worst_tie_pair measures against), plus, at or beyond the turn's half extent, its
        /// tangential straight and its corner (plan_terminal_tangential_lead), plus the turn copper the
        /// lane adds or saves against a turn that ends at the crossing: an exit's last turn stops short of
        /// the crossing at a lead on x > 0 and runs on past it to a lead on x < 0 (an entrance's first turn
        /// the other way round), by the path length along the turn (terminal_lead_along). So it compares the
        /// copper of two lane orders; it can be negative. A #1336 ramp is counted as the stub it replaces.
        /// Real winding; throws as terminal_lead_along does.
        static double terminal_lead_length(const ConnectionRoute& route, double advance, const TerminalTurnPath& path, double lane);
        /**
         * @brief ABT #1336 (Alf, 2026-10-19: "MKF plans pitch-true"): the axial height of a terminal
         * route's own attach turn at lane x of the connection face. The connection plane is x = 0,
         * where the turn stands at its 2-D station (the route's attach waypoint). The turn climbs its
         * `advance` uniformly over its whole path (MVB++ appendRoundWrap / appendRectWrap: slope =
         * advance / path length, measured from the crossing), so at lane x it stands at
         * station - advance * s(x) / path.length, s(x) the signed path length from the crossing to x:
         * x itself along the face straight, then path.cornerRadius * asin(...) round the arc beyond
         * it. ROUND: no straight, the arc is the turn (station - advance asin(x / r) / 2 pi). OBLONG:
         * the connection face is the cap, an arc of the turn's radius. RECTANGULAR / IRREGULAR: the
         * face straight, then the corner. Throws when |x| lies beyond the straight plus the arc: the
         * turn does not pass there.
         */
        static double terminal_turn_height_at(const ConnectionRoute& route, double advance, const TerminalTurnPath& path, double x);
        /// ABT #1336/#1705: the signed path length along the attach turn from the crossing to lane x of its
        /// connection face (positive towards +x, upstream of the crossing: every turn leaves the crossing
        /// towards -x). Throws when |x| lies beyond the face straight plus its arc.
        static double terminal_lane_along(const TerminalTurnPath& path, double x);
        // ABT #2274 item E (agent 48): sets route.terminalClimbTangentLength / terminalClimbPhiDegrees to the climb
        // MKF plans for a ramped round-column terminal lead at lane x (CoilTerminalClimb.h); clears them otherwise.
        static void publish_terminal_climb(ConnectionRoute& route, const TerminalTurnPath& path, double x);
        // ABT #2274 item E (agent 48): what a terminal lead at lane x occupies along its face (CoilPins.cpp lane_footprint:
        // a ramped round-column lead's BUILT climb, terminal_climb_span), for Coil.cpp's own lane decisions.
        static std::pair<double, double> terminal_lane_footprint(const ConnectionRoute& route, const TerminalTurnPath* path, double x);
        /// ABT #1705: the height of a terminal route's attach turn at signed path length `along` from the
        /// crossing (station - advance * along / path.length), on the face or off it.
        static double terminal_turn_height_along(const ConnectionRoute& route, double advance, const TerminalTurnPath& path,
                                                 double along);
        /**
         * @brief ABT #1705 (Alf, 2026-10-24, "lanes only where leads can meet"): whether two terminal
         * leads can meet in 3D, wherever along the connection face they leave. Each lead's ENVELOPE is
         * its drawn path projected on the winding window's section (radial, axial):
         *   - its route polyline from its attach turn's station to its window exit (the stub its #1336
         *     ramp climbs included; the ramp's extent ALONG the face is its lane footprint);
         *   - at every corner where it turns inside the section, the arc of its plannedBendRadius it is
         *     drawn with (tangent to both legs, cutting the corner); the bend off its helix onto its
         *     first leg lies in the plane of the face and that leg, so in the section it falls on it;
         *   - its attach turn's own run past the other leads: the segment at the attach radius over
         *     `turnSpan` = {lowest, highest} axial height that turn stands at where the other leads and
         *     their bends lie (pitch-true: a steep landing climbs over a sibling's bend there).
         * Two leads can meet when their envelopes come within their two coated radii (`diameterA`,
         * `diameterB`: coated or sleeve outer diameters of round leads and turns), an exact touch included.
         * terminal_exit_slots and check_terminal_lanes judge the same envelopes with each piece's real
         * thickness in the section (a rectangular lead's and its turn's, spec RW-size). Every point of a
         * lead's copper projects into its envelope, so two leads that cannot meet in the section cannot
         * meet anywhere along the face and need no disjoint lanes. Throws on a route that is not a
         * terminal route with legs.
         */
        static bool terminal_leads_can_meet(const ConnectionRoute& a, double diameterA, const std::pair<double, double>& turnSpanA,
                                            const ConnectionRoute& b, double diameterB, const std::pair<double, double>& turnSpanB);
        /// Spec P5: whether two published terminal leads can meet, judged exactly as the lane planner
        /// judged them (their real sections, sleeves and bend arcs, and the turn spans and tangential flags
        /// it recorded on the routes: laneTurnSpan, laneTangential). `pathA`/`pathB` are their turns'
        /// paths (terminal_turn_path). Throws when a route carries no planner record.
        static bool terminal_leads_meet_as_planned(const ConnectionRoute& a, const TerminalTurnPath& pathA,
                                                   const ConnectionRoute& b, const TerminalTurnPath& pathB);
        /// ABT #1705: the tangential lead of a terminal route at `lane` (see TerminalTangentialLead), for
        /// |lane| >= path.laneBound. An entrance at x < 0 or an exit at x > 0 leaves off the back of its
        /// turn (the plan mirrors for the entrance); since spec S0 (Alf, 2026-10-25) an exit at x < 0 or an
        /// entrance at x > 0 is accepted too and leaves off the end of the face straight (farHalf, see
        /// TerminalTangentialLead). Throws when the lane lies inside the turn's half extent, when no
        /// straight tangent to the turn's back corner reaches a corner of plannedBendRadius onto the lane,
        /// or, on the far half, when the lane lies closer to the crossing than one bend radius.
        static TerminalTangentialLead plan_terminal_tangential_lead(const ConnectionRoute& route, const TerminalTurnPath& path,
                                                                     double lane);
        /// ABT #1705: where along its attach turn a terminal lead at `lane` leaves (signed path length from
        /// the crossing): at the lane itself on the face, else at its tangential lead's tangent point.
        static double terminal_lead_along(const ConnectionRoute& route, const TerminalTurnPath& path, double lane);
        /// Spec section 21: ConnectionRoute::wrapDirection of a terminal lead attached to `turn` -- -1 for a
        /// clockwise turn (it leaves the crossing towards -x), +1 for a counter-clockwise one. Throws when the
        /// turn states no orientation.
        static int terminal_wrap_direction(const Turn& turn);
        /**
         * @brief ABT #1336: the path along the connection face of the turn a terminal route attaches
         * to (see TerminalTurnPath). Round: from the attach waypoint's radius. Rectangular /
         * irregular: the face straight and corner the wind charged the turn for
         * (get_turn_length_in_frame with get_turn_bend_radius), its length plus the dragback rides
         * (ConnectionLayout::ride_at) that lengthen its lateral faces, as MVB++ draws it. Oblong: the
         * cap of the turn's radius, its length plus the rides. Throws when the turn is unknown or was
         * charged no corner on a rectangular column.
         */
        // `ridesOfRoutes`, when given, keeps the ride levels and outlines of `routes` for a caller that asks several turns of
        // the same routes: it is filled by the first turn that needs it.
        TerminalTurnPath terminal_turn_path(const ConnectionRoute& route, const Turn& attachTurn,
                                            const std::vector<ConnectionRoute>& routes,
                                            std::optional<ConnectionLayout>* ridesOfRoutes = nullptr);
        // The rides alone of `routes` (ConnectionLayout::rideLevels and, without the leads' level stretches, rideOutlines).
        ConnectionLayout compute_rides(const std::vector<ConnectionRoute>& routes);
        /**
         * @brief ABT #1705 (Alf, 2026-10-11 / 2026-10-24; it replaces the face-bound refusal): every
         * terminal lead whose lane lies at or beyond its turn's half extent along the connection face
         * leaves tangentially off the back of its turn (plan_terminal_tangential_lead), recorded as an
         * OFF_THE_BACK TangentDeparture. Its straight, its corner and its radial run must clear the
         * core's outer legs (the G opening of the shape: Coil::set_core_geometry, the room of ABT #1487
         * R3) and every other terminal lead of its face by their coated radii; otherwise it THROWS with
         * the lead, what it needs and what it has. No clamping. Real winding only.
         * The half extent is faceHalfStraight + cornerRadius on round AND rectangular columns (Alf,
         * 2026-10-24, "Half extent: leave off the arc"): a lane within the face straight attaches on
         * the flat, one within the straight plus the corner radius on the corner arc, and only a lane
         * at or beyond the full half extent goes tangential. The copper the tangential lead cuts off
         * its turn (|alongTurn|) is charged off that turn's length.
         * A coil given NO core (Coil::set_core_geometry never called) still plans its tangential leads
         * and proves them against each other, with the radial runs followed to the bobbin winding
         * window's border; the core-leg check is skipped. This is the user's explicit decision
         * (Alf, 2026-10-24: "add the core-leg check only when a core exists"), not a fallback.
         */
        void plan_terminal_tangential_departures(std::vector<ConnectionRoute>& routes, const std::vector<double>& diameters,
                                                 const std::vector<double>& attachAdvance,
                                                 const std::vector<std::optional<TerminalTurnPath>>& turnPaths);
        /**
         * @brief ABT #1705: proves a set of terminal lanes (terminal_exit_slots' answer, or any other)
         * and THROWS on the first pair that collides, naming both leads, their lanes and the shortfall.
         * Per isolation side, every pair of terminal leads with a slot:
         *   - no two leads within their summed coated radii: when their footprints along the face
         *     (the lane, plus a ramp's span on its turn side) come closer than (d_i + d_j)/2, their 2D
         *     routes must not -- whether the two are siblings of one bundle or not;
         *   - under real winding, two leads that can meet (terminal_leads_can_meet's envelopes, with each
         *     piece's real section thickness, turn spans at their stations) -- siblings of one bundle or
         *     leads of DIFFERENT bundles (terminal_exit_slots rule 4) -- must stand their half extents
         *     along the lane (e_i + e_j)/2 apart along the face (spec C3: no bend-radius gap; spec
         *     RW-size: e the lead's real extent along the lane). This is the check that catches an
         *     inner-layer lead crossing the outer layer where its own winding's exits attach.
         * Under real winding `diameters` are used where the ideal rule needs them (the first check's
         * section distance against links) and `turnPaths` (required for every terminal route with a slot)
         * give each lead's real sections. Spec section 17: under real winding a collision is returned, per
         * route (LANES_COLLIDE on both leads), never thrown; under ideal winding it is a planner defect and
         * throws std::logic_error.
         */
        static std::vector<std::vector<LeadFinding>> check_terminal_lanes(const std::vector<ConnectionRoute>& routes, const std::vector<double>& diameters,
                                         const std::vector<std::optional<double>>& slots, bool realWinding,
                                         const std::vector<std::optional<TerminalTurnPath>>& turnPaths);
        /**
         * @brief Every terminal lead's run from the window exit to its pin, planned together so no
         * two runs share copper (ABT #1172 WP3, ABT #1237).
         *
         * Frame: the bobbin frame (column axis Y, leads on the -Z front face). Each lead's
         * `windowExit` is its end at the window border, {radial, axial} in the coil's real frame,
         * so it leaves the coil at depth z = -(radial + frontFaceOffset + lift) (`lift` = the
         * ride-over displacement MKF's own ride levels put on that radius). The run is, in order:
         *   E exit slot      (x0, ey, zExit)          x0 = the lead's exitX (terminal_exit_slots), fixed
         *   L lane           (x0, ey, zLane)          zLane = zExit - lane * pitch (outward)
         *   R beside its pin (xd, ey, zLane)          xd = xPin + side * (pinRadius + r + d + offset * pitch)
         *   D rail level     R with the pin-axis coordinate = level
         *   W pin row        D with the row coordinate = the pin's row
         *   T pin axis       (xPin, W)                the wrap starts here
         * level = base - r - wrapLevel * pitch: one coated radius beyond the plane the pin leaves
         * (the wire rests on the rail face, never inside it). r, d: the lead's coated radius and
         * diameter (sleeve when sleeved); pitch: the largest d of all the leads.
         *
         * Leads are planned inner pins first (Wuerth DFM: inner pins are wound first and outer
         * leads pass outside them). For each lead the candidates are tried in order wrap level,
         * approach side (away from the row centre first), drop offset, lane, and the
         * first one is taken whose every segment keeps (a) r_i + r_j from every other planned run
         * and from every other lead's in-window run (x0_j, ey_j, from the window border to its exit depth),
         * (b) pinRadius + r + d from the axis of every pin but its own (so it also clears any wrap
         * of the same wire), (c) coated clearance from every planned wrap (wrapTurns x d along the
         * pin axis at radius pinRadius + r), with its own wrap on the pin, and (d) its drop at an x
         * at least r_i + r_j from every other lead's drop. When no candidate fits, the most direct
         * candidate is drawn and PinLeadRoute::findings carries PIN_RUN_COLLIDES, naming the lead and what
         * it collides with (spec section 17); it throws only when no candidate run exists at all. Pins are not
         * re-assigned: the candidates already cover every side, lane and level a lead to
         * that pin can take, and another pin would break the RFC 0013 row conventions.
         *
         * Every segment also keeps r clear of the pin rails (Bobbin::get_pin_rails, ABT #1249): the drop
         * passes outside them (lanes include the rail faces) and the run to the pin passes under them,
         * resting on the standoff. The flange outline above the rails is not checked.
         *
         * ABT #2268 (Alf, 2026-11-04): PARKED. Nothing calls this (Coil.cpp, kRouteTerminalLeadsToPins)
         * and no test covers it; kept until the lead-to-pin connection is designed properly.
         */
        static std::vector<PinLeadRoute> route_leads_to_pins(const std::vector<MAS::Pin>& bobbinPins,
                                                             const std::vector<PinLeadRequest>& leads,
                                                             double frontFaceOffset, int64_t wrapTurns,
                                                             const std::vector<Bobbin::PinRailBlock>& pinRails = {});
        /**
         * ABT #1296: the centreline radius a terminal lead's corners are planned for, metres. The
         * LARGEST of what bounds it:
         *   - the wire's own FLEXIBILITY minimum (IEC 60317-0-1/-0-2 via WireBend), when the
         *     standards cover the wire. A rectangular wire's lead turns in 3D, so both axes apply
         *     and the larger rules. Litz, foil, planar and round copper above the 1,600 mm table
         *     have none: they are bounded by buildability alone and not judged.
         *   - the sleeve's RATED minimum bend radius (MAS insulation material minimumBendRadius)
         *     when its material sources one, at the smallest rated tubing that holds this sleeve
         *     (inner diameter and wall both at least the sleeve's); a material rating no such size
         *     throws. A material with no rating contributes nothing.
         *   - the consumer's declared buildability (Settings::resolve_lead_bend_radius) on the
         *     radius the corner sweeps, `sweptRadius`: the sleeve's outer radius when sleeved,
         *     else the coated wire's.
         */
        /// ONLY UNDER REAL WINDING (Alf, 2026-09-21): `realWinding` false returns the pre-#1296 radius,
        /// the declared buildability alone (Settings::resolve_lead_bend_radius), physics untouched.
        static double lead_bend_radius(const Wire& wire, const std::optional<ConnectionSleeve>& sleeve, double sweptRadius,
                                       bool realWinding);
        /**
         * @brief ABT #1336: THE radius one terminal lead -- (winding, end, parallel) -- bends at:
         * lead_bend_radius of the wire the lead IS (its stated lead conductor, else the winding's own
         * wire), its sleeve, and the radius it sweeps (the sleeve's outer radius when sleeved, else
         * the coated wire's larger outer dimension), under is_real_winding_blocking_applied(). It is
         * the ConnectionRoute::plannedBendRadius every concentric terminal route carries, and the
         * plan for a lead that has no route: the TOROIDAL emitter records none (its frame is polar),
         * yet a consumer bends those leads too and must bend them at MKF's radius, not its own.
         * Throws when the winding is unknown or the lead has no outer dimension.
         */
        double terminal_lead_bend_radius(const std::string& windingName, End end, int64_t parallel);
        /// A lead sleeve's outer diameter: its bore plus its wall on both sides, per layer.
        static double lead_sleeve_outer_diameter(const ConnectionSleeve& sleeve);
        /// The part of lead_bend_radius that holds the same in every direction: the declared
        /// buildability and the sleeve's rating, without the wire's own IEC minimum. A round
        /// tube bends alike on every axis; a rectangular wire does not, so a caller that knows
        /// which of the wire's axes a bend is about takes that axis's minimum separately.
        static double lead_isotropic_bend_radius(const std::optional<ConnectionSleeve>& sleeve, double sweptRadius,
                                                 bool realWinding);
        /// The radius Rg a terminal lead's S ramp (ConnectionRoute::rampLength) is planned at. The S
        /// lies ON the turn's surface, so what bends alike on every axis, `isotropicRadius`, sees the
        /// S combined with the surface's own curvature across it, `surfaceCurvature` (1/rho on a round
        /// or oblong column, 0 on a flat face): 1/Rg^2 = 1/isotropicRadius^2 - surfaceCurvature^2.
        /// A rectangular wire's own minimum is per axis, and the S bends it about the RADIAL axis
        /// only, with the wire's height in the bend plane, so Rg is raised to THAT axis's minimum
        /// alone, never to the tighter of both (ABT #1481). A round wire's minimum is already in
        /// `isotropicRadius`. Throws when the surface is curved tighter than `isotropicRadius`.
        static double lead_ramp_governing_radius(const Wire& leadWire, double isotropicRadius, double surfaceCurvature);
        /// The extent S, along the turn, of the cosine S ramp y = h (1 - cos(pi s / S)) / 2 that
        /// climbs `stubHeight` h: its curvature peaks at h pi^2 / (2 S^2), which is 1/Rg at
        /// S = pi sqrt(h Rg / 2), Rg = `governingRadius` (lead_ramp_governing_radius).
        static double lead_ramp_length(double stubHeight, double governingRadius);
        /// RFC 0013 R4's wrap turns per wire end, from src/data/dfm_rules.json.
        static int64_t pin_wrap_turns();
        /// How much deeper the front face lies than MKF's radial coordinate: 0 for a round column,
        /// columnDepth - columnWidth (half dimensions) for a rectangular one, as MVB++ maps it.
        static double lead_front_face_offset(Bobbin bobbin);
        std::vector<uint64_t> get_number_parallels() const;
        uint64_t get_number_parallels(size_t windingIndex) const;
        void set_number_parallels(std::vector<uint64_t> numberParallels);

        void set_interlayer_insulation(double layerThickness, std::optional<std::string> material = std::nullopt, std::optional<std::string> windingName = std::nullopt, bool autowind=true);
        void set_intersection_insulation(double layerThickness, size_t numberInsulationLayers, std::optional<std::string> material = std::nullopt, std::optional<std::pair<std::string, std::string>> windingNames = std::nullopt, bool autowind=true);

        std::vector<Section> get_sections_by_group(std::string groupName) const;
        const std::vector<Section> get_sections_by_type(ElectricalType electricalType) const;
        const Section get_section_by_name(std::string name) const;
        Turn get_turn_by_name(std::string name);
        const std::vector<Section> get_sections_by_winding(std::string windingName) const;

        std::vector<Layer> get_layers_by_section(std::string sectionName) const;
        const std::vector<Layer> get_layers_by_type(ElectricalType electricalType) const;
        std::vector<Layer> get_layers_by_winding_index(size_t windingIndex);
        const Layer get_layer_by_name(const std::string& name) const;

        std::vector<Turn> get_turns_by_layer(std::string layerName) const;
        std::vector<Turn> get_turns_by_section(std::string sectionName) const;
        std::vector<Turn> get_turns_by_winding(std::string windingName) const;

        std::vector<std::string> get_layers_names_by_winding(std::string windingName) const;
        std::vector<std::string> get_layers_names_by_section(std::string sectionName) const;
        std::vector<std::string> get_turns_names_by_layer(std::string layerName) const;
        std::vector<std::string> get_turns_names_by_section(std::string sectionName) const;
        std::vector<std::string> get_turns_names_by_winding(std::string windingName) const;

        std::vector<size_t> get_turns_indexes_by_layer(std::string layerName) const;
        std::vector<size_t> get_turns_indexes_by_section(std::string sectionName) const;
        std::vector<size_t> get_turns_indexes_by_winding(std::string windingName) const;

        Winding get_winding_by_name(std::string name) const;


        size_t get_winding_index_by_name(const std::string& name);
        static size_t get_winding_index_by_name(const std::vector<Winding>& functionalDescription, const std::string& name);
        size_t get_turn_index_by_name(std::string name);
        size_t get_layer_index_by_name(std::string name) const;
        size_t get_section_index_by_name(std::string name) const;

        std::vector<Wire> get_wires();
        void set_wires(std::vector<Wire> wires);
        WireType get_wire_type(size_t windingIndex);
        std::vector<double> get_wires_length() const;
        static WireType get_wire_type(Winding winding);
        std::string get_wire_name(size_t windingIndex);
        static std::string get_wire_name(Winding winding);
        Wire resolve_wire(size_t windingIndex);
        static Wire resolve_wire(Winding winding);
        // ABT #1174 (WP5, MAS-RFC 0016) — lead sleeving.
        // True when the winding's terminal leads cross a margin: some conduction section in a winding
        // window holding this winding carries a non-zero margin on either side (AN-18: every start
        // and finish lead of a margin-wound transformer is sleeved).
        bool winding_leads_cross_margin(const std::string& windingName);
        // The widest margin (either side) of any conduction section in a window holding the winding:
        // the band its leads cross. 0 when unwound or margin-free.
        double get_winding_lead_margin(const std::string& windingName);
        // The sleeve recorded on the winding's connections[] for `end` (and `parallel`, or a
        // connection naming no parallel), regardless of inputs.
        std::optional<ConnectionSleeve> get_recorded_lead_sleeve(const std::string& windingName, End end, int64_t parallel);
        // The sleeve on one terminated end. With inputs that carry an insulation requirement, the
        // InsulationCoordinator decides (calculate_lead_sleeve_requirements); without them, the
        // sleeve recorded on the winding's connections[] (matching `end`, and `parallel` or none) is
        // replayed as data.
        std::optional<ConnectionSleeve> resolve_lead_sleeve(const std::string& windingName, End end, int64_t parallel);
        // ABT #1496: the conductor that carries one terminated end to its terminal when it is a
        // separate piece joined to the winding's own conductor -- a wire soldered to a foil end, a
        // strip welded across it -- recorded on the winding's connections[] as leadConductor
        // (matching `end`, and `parallel` or none). Empty: the winding's own wire is the lead,
        // which is what a round, litz or rectangular wire is. A foil or planar sheet is not
        // routed out as its own lead, so get_connection_reserved_spaces throws when such an end
        // crosses outer layers without one.
        std::optional<Wire> resolve_lead_conductor(const std::string& windingName, End end, int64_t parallel);
        // The path one terminated end leaves the winding by (connections[].exit): RADIAL across the
        // layers wound over it, AXIAL along its own column out through the end face. Empty: radial.
        std::optional<LeadExit> resolve_lead_exit(const std::string& windingName, End end, int64_t parallel);
        // Writes the coordinator's decision into every winding's connections[]: the connection for
        // each end (start, finish) gets the sleeve, or loses a stale one; a connection is appended
        // for an end that needs a sleeve and has none. Requires inputs with an insulation
        // requirement (throws otherwise). Called at the end of every successful wind that has them.
        void assign_lead_sleeves();
        // MKF's insulation-coordination result: the standards' figures plus one LeadInsulation per
        // winding end. Requires inputs with an insulation requirement (throws otherwise).
        InsulationCoordinationResult calculate_insulation_coordination_result();
        // ABT #684, conditional since ABT #1174: margin tape is reserved for tape, so an UNSLEEVED
        // lead's run may not enter the margin band [edge, edge -/+ margin]; a sleeved one may. Throws
        // for an unsleeved run whose band reaches into it. `edgeCoordinate` is the window edge on the
        // turn axis, `atTop` whether that is the high side, `runCenter`/`runHeight` the run's band.
        static void check_lead_margin_keep_out(double edgeCoordinate, double margin, bool atTop,
                                               double runCenter, double runHeight, bool sleeved,
                                               const std::string& leadDescription);
        std::vector<double> resolve_margin(size_t sectionIndex);
        static std::vector<double> resolve_margin(const Section& section);
        static std::vector<double> resolve_margin(const Margin& marginVariant);
        MarginInfo resolve_margin_info(size_t sectionIndex);
        static MarginInfo resolve_margin_info(const Section& section);
        static MarginInfo resolve_margin_info(const Margin& marginVariant);

        // FLAT-BAR SECTION MARGIN on a round (toroidal) winding window with contiguous sections
        // (user ruling 2026-10-03). The sections of a toroid are separated by a plastic bar that
        // crosses the window; a section's margin on one side (MAS Section.margin, metres) is the
        // half-thickness of that bar, a slab about the radial line at the section boundary.
        //
        // toroidal_bar_clearance_angle: the smallest angle (degrees) between that radial line and
        // the centre of a turn whose centre lies at turnCentreRadius (metres from the ring axis)
        // so that the turn clears the bar's face. Round/litz: asin((m + r_w) / rho). Rectangular
        // (radially oriented, width w radial, height h tangential): the inner corner touches the
        // face, atan2(h/2, rho - w/2) + asin(m / hypot(h/2, rho - w/2)). Throws when the bar and
        // the turn leave no room at that radius (m + r_w >= rho for a round turn).
        static double toroidal_bar_clearance_angle(double halfBarThickness, double turnCentreRadius, Wire wire);
        // The angle the bar takes from a ring of radius turnCentreRadius, over the half-pitch a
        // turn takes with no margin: clearance(m) - clearance(0). Zero when m is zero.
        static double toroidal_bar_margin_angle(double halfBarThickness, double turnCentreRadius, Wire wire);
        // The angles (degrees) from the section's angular start / end to the bar's centre plane
        // on that side: the smallest values for which every turn of the section clears the bar.
        // Taken from the turns when the coil has them, else from the layers (first and last turn
        // of each ring), else from the section's outermost ring.
        std::pair<double, double> toroidal_section_margin_angles(const Section& section);

        double overlapping_filling_factor(const Section& section);

        double contiguous_filling_factor(const Section& section);

        /**
         * @brief Fill factors of a wound coil, plus whether it actually fits.
         *
         * ABT #245: areaFillingFactor used to be max(largest per-layer factor, wound
         * area / available area), which put an OVERFILL RATIO in the AREA-FRACTION slot
         * — a corrupt coil reported 6077% (and 43264% on a degenerate section) for a
         * winding whose real areal fill was 2.35%, and the builder printed it as a
         * percentage. The two quantities answer different questions and are now
         * reported separately: areaFillingFactor is always the true fraction, and
         * windingFits carries the verdict.
         */
        struct FillingFactorsOutput {
            double areaFillingFactor;        ///< wound area / available window area
            double maxLayerFillingFactor;    ///< largest per-layer factor; > 1 = that layer overflows
            double overlappingFillingFactor; ///< radial (or width) extent used / available
            double contiguousFillingFactor;  ///< angular (or height) extent used / available
            bool windingFits;                ///< false when any of the above overflows its dimension
        };

        FillingFactorsOutput calculate_filling_factor(size_t groupIndex = 0);

        Bobbin resolve_bobbin();

        void preload_margins(std::vector<std::vector<double>> marginPairs);
        void add_margin_to_section_by_index(size_t sectionIndex, std::vector<double> margins);
        void add_margin_to_section_by_index_inner(size_t sectionIndex, std::vector<double> margins);
        static double calculate_external_proportion_for_wires_in_toroidal_cores(Core core, Coil coil);

        void set_insulation_layers(std::map<std::pair<size_t, size_t>, std::vector<Layer>> insulationLayers);

        static InsulationMaterial resolve_insulation_layer_insulation_material(const Coil& coil, const std::string& layerName);
        InsulationMaterial resolve_insulation_layer_insulation_material(std::string layerName);
        InsulationMaterial resolve_insulation_layer_insulation_material(Layer layer) const;
        // Sets every layer's insulation material to its resolved material, in one pass over the
        // layers (ABT #1471). Same result as resolving each layer by name with the static overload
        // above, which copies the whole coil per call and so was quadratic in the layer count.
        void resolve_layers_insulation_materials();
        double get_insulation_section_thickness(std::string sectionName);
        static double get_insulation_section_thickness(Coil coil, std::string sectionName);

        double get_insulation_layer_thickness(Layer layer);
        double get_insulation_layer_thickness(std::string layerName);
        static double get_insulation_layer_thickness(Coil coil, std::string layerName);

        double get_insulation_layer_relative_permittivity(Layer layer);
        double get_insulation_layer_relative_permittivity(std::string layerName);
        static double get_insulation_layer_relative_permittivity(Coil coil, std::string layerName);
        double get_insulation_section_relative_permittivity(std::string sectionName);
        static double get_insulation_section_relative_permittivity(Coil coil, std::string sectionName);

        std::vector<double> get_turns_ratios() const;
        std::vector<double> get_maximum_dimensions();
        std::vector<double> get_toroidal_maximum_dimensions();

        static std::vector<std::vector<size_t>> get_patterns(Inputs& inputs, CoreType coreType);
        static std::vector<size_t> get_repetitions(Inputs& inputs, CoreType coreType);
        std::pair<std::vector<size_t>, size_t> check_pattern_and_repetitions_integrity(std::vector<size_t> pattern, size_t repetitions);

        bool is_edge_wound_coil();

        std::vector<Wire> guess_round_wire_from_dc_resistance(std::vector<double> dcResistances, double maxError=0.05);

        // Virtualization
        std::map<size_t, std::string> _windingNames;
        std::map<size_t, std::string> _virtualWindingNames;
        std::map<size_t, std::vector<size_t>> _virtualizationMap;
        // ABT #3536 (Alf, 2026-12-11): windings wound together are wound as ONE multifilar band, a virtual
        // winding whose parallels are every real conductor of every member. _virtualBand[v][q] is the real
        // (winding index, parallel index) that virtual parallel q of virtual winding v is. Order: by
        // parallel, then member (H1p0, H2p0, H1p1, H2p1, ...), so the members alternate side by side across
        // the band; a member with fewer parallels drops out of the later positions. When every member is
        // wound by consecutive parallels (winding-style override), by member, then parallel (all of H1, then
        // all of H2), so each winding's conductors sit together. Built by create_virtualization_map.
        std::map<size_t, std::vector<std::pair<size_t, size_t>>> _virtualBand;
        // The bands the caller asked to be wound in blocks (every member with the WIND_BY_CONSECUTIVE_PARALLELS
        // override, Alf 2026-10-28): the pair rule below is not theirs.
        std::set<size_t> _virtualBlockBands;
        bool are_wound_by_consecutive_parallels(const std::vector<size_t>& windingIndexes) const;
        // ABT #3536: the conductors (winding index, parallel index) wound side by side with a winding, in _virtualBand's
        // order: every parallel of every winding it is wound together with. Its own parallels when it is wound on its
        // own, and on a virtualized description, where the band is one winding.
        std::vector<std::pair<size_t, size_t>> get_band(size_t windingIndex);
        // The place in its band a terminal lead counts as when the lanes are dealt. A layer whose conductors are laid in the
        // band's order keeps each one's own; in a reversed layer (get_band_laying_order) the conductor laid first takes
        // the first place, so the lanes follow the heights the leads attach at. `first`: by the conductors' first turns
        // in the layer (an entrance), else by their last (an exit).
        size_t band_place_at_turn(const std::vector<std::pair<size_t, size_t>>& band, const std::vector<Turn>& turns,
                                  const std::string& turnName, size_t ownPlace, bool first);
        // Whether a winding of the virtualized description is a band of several windings (woundWith) laid side by side, and
        // whether it is one laid in blocks (_virtualBlockBands).
        bool is_wound_together(size_t windingIndex) const;
        bool is_wound_in_blocks(size_t windingIndex) const;
        // ABT #3536 (Alf, 2026-12-12): "two center tapped secondaries must be wound in bifilar mode, as if they were two
        // secondaries". The wires of one parallel of every member (H1p0 H2p0) are a group that runs side by side everywhere:
        // no section, layer or ring splits it. get_wire_groups gives the group of each conductor of the band (empty for a
        // winding wound on its own), get_wires_per_group the wires of the largest one (1 on its own).
        std::vector<size_t> get_wire_groups(size_t windingIndex) const;
        // The share of each parallel that section `sectionIndex` of the winding's `numberSections` takes (the first: the
        // section's turns). The split is made on the winding's turn count, the same for every parallel, so that a parallel's
        // own crossing stations do not move it into another section. ABT #3536: the parallels (a band's conductors) can carry
        // different stations, and rounding each one's equal shares of its own count can then give it a turn too many or too
        // few (4.5 of 9 in each of two sections): such a winding is dealt every parallel's own turns, largest remainder
        // first, over the sections in winding order.
        std::pair<uint64_t, std::vector<double>> get_section_parallels_proportions(size_t windingIndex, size_t sectionIndex, size_t numberSections,
                                                                                   const std::vector<double>& remainingParallelsProportion,
                                                                                   WindingStyle windByConsecutiveTurns) const;
        int64_t get_wires_per_group(size_t windingIndex) const;
        // Refuses (WindingRefusedException, with reason) when a band's turns make fewer groups than the slots (sections, or
        // the layers of one) it is split over. turnsPerConductor: the turns to split; where names the slots in the message.
        void refuse_slots_without_wire_group(size_t windingIndex, const std::vector<uint64_t>& turnsPerConductor, uint64_t slots,
                                             WindingRefusalReason reason, const std::string& where) const;
        // ABT #3536 (Alf, 2026-12-12), real winding: a band split over EXACTLY two sections has another member outermost in the
        // second, at the window end that section is packed against, so that each member is as often the outer wire as the other.
        // Each group trades places within itself (in reverse order: with three members or more the middle ones stay). Where
        // the same wire goes on from one section to the next its links then cross its siblings': Alf allows that here, the
        // one exception to the rule that the wires in the hand are not twisted (ABT #849). With more sections the order of the
        // first is kept: turning every second one over made four sections less equal (5 -> 40 % in loss). Returns the layers it
        // changed. The ideal layout does the same while it lays the turns (wind_by_rectangular_turns).
        std::set<std::string> start_second_band_section_with_the_other_member(std::vector<Turn>& turns, const std::vector<Layer>& layers,
                                                                              const std::array<double, 2>& windowCenter,
                                                                              const std::array<double, 2>& windowHalfSize);
        // ABT #3536 (Alf, 2026-12-12): "the turns should alternate, so as to make each secondary as equal to the other as
        // possible". The order in which the conductors of a band are laid in one layer, row by row, given the turns
        // each has in it. Two rules:
        //  - reversed, when the layer before ran the other way across the window (ABT #1554): H1 H2 H1 H2 in one layer, H2 H1
        //    H2 H1 in the next, seen from the same end. Otherwise one member is a wire pitch nearer the primary in all
        //    of them;
        //  - a layer with room for part of a row only starts with that part, so the alternation goes on without a
        //    break (H2 H1 H2 after H1 H2 H1).
        // Under real winding a layer that holds whole rows of the band keeps the order of the layer before, reversed or not
        // (keep_parallel_order_in_every_layer, ABT #849: the wires in the hand are not twisted); the reversal then holds
        // only where a layer takes part of a row, and between the two sections of a band
        // (start_second_band_section_with_the_other_member).
        static std::vector<size_t> get_band_laying_order(const std::vector<int64_t>& turnsInLayer, bool reversed);
        // The real (winding name, parallel) a conductor of the current description is: itself, or the band position's
        // conductor while a virtualized description is wound.
        std::pair<std::string, int64_t> real_conductor_of(size_t windingIndex, size_t parallelIndex) const;
        // Whether two turns belong to different conductors of one band (siblings wound side by side).
        bool are_band_siblings(const Turn& turn, const Turn& other);
        bool needs_virtualization();
        std::map<size_t, std::vector<size_t>> create_virtualization_map();
        size_t get_winding_group_minimum_index(size_t currentWindingIndex);
        std::vector<size_t> virtualize_pattern(std::vector<size_t> pattern);
        std::vector<Winding> virtualize_functional_description();
        std::vector<size_t> compress_pattern(std::vector<size_t> pattern);
        std::vector<double> virtualize_proportion_per_winding(std::vector<double> proportionPerWinding);
        PartialWinding devirtualize_partial_winding(const PartialWinding& virtualPartialWinding, size_t virtualWindingIndex, size_t windingIndex);
        PartialWinding virtualize_partial_winding(const std::vector<PartialWinding>& partialWindings, size_t virtualWindingIndex);
        Section devirtualize_section(Section section);
        Layer devirtualize_layer(Layer layer);
        // ABT #3536: turn turnIndex of parallel parallelIndex of windingName (a turn of a virtual winding given back to one
        // of the windings wound together in it).
        Turn devirtualize_turn(Turn turn, const std::string& windingName, size_t parallelIndex, size_t turnIndex);
        Section virtualize_section(Section section);
        Layer virtualize_layer(Layer layer);
        Turn virtualize_turn(Turn turn, std::string virtualWindingName, std::string windingName);
        void devirtualize_sections_description();
        void devirtualize_layers_description();
        void devirtualize_turns_description();
        std::vector<Section> virtualize_sections_description();
        std::vector<Layer> virtualize_layers_description();
        std::vector<Turn> virtualize_turns_description();
        std::map<std::pair<size_t, size_t>, std::vector<Layer>> virtualize_insulation_intersections_layers();

        static Coil create_quick_coil(std::string coreShapeName,
                                      std::vector<int64_t> numberTurns,
                                      std::vector<int64_t> numberParallels = {},
                                      std::vector<OpenMagnetics::Wire> wires = {},
                                      WindingOrientation windingOrientation = WindingOrientation::OVERLAPPING,
                                      WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING,
                                      CoilAlignment turnsAlignment = CoilAlignment::CENTERED,
                                      CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP,
                                      uint8_t interleavingLevel = 1,
                                      bool useBobbin = true,
                                      int numberStacks = 1);

        std::vector<size_t> extract_stack_up(std::vector<Section> sections);
        bool is_planar();
        // ABT #650: what last failed are_sections_and_layers_fitting(), so a coil that silently
        // loses real-winding blocking can say WHY instead of just not doing it. Diagnostic text
        // only — never a control input.
        std::string _lastFitFailure;
        // Set by get_proportion_per_winding_for_whole_layers when the whole layers every section
        // needs do not fit side by side in the window, with the numbers; cleared at the start of
        // each wind. A wind that fails says this first, because no split of the window helps then.
        std::string _wholeLayerShortfall;
        // ABT #1487 (owner decision, Alf 2026-09-29): what a real-winding layout of axially stacked
        // sections overflowed, instead of refusing it -- outside series links laid beyond the room
        // the core leaves them (keyed by link), stored section heights grown past what their
        // neighbours could give (keyed by section). wind() turns either into a false return with
        // get_last_fit_failure() naming them.
        std::map<std::string, std::string> _outsideLinkOverflows;
        std::map<std::string, std::string> _storedHeightOverflows;
        // Litz deformation for a stored layout: each conduction section's stored height and the height
        // its turns and crossing stations need at the wire size of the wind that measured it, with the
        // winding it belongs to, and what that need is made of -- the width its layers share, the
        // turns it holds and the parallels it carries -- so the need can be recomputed for any other
        // bundle shape (filled by keep_stored_section_heights).
        struct StoredSectionNeed {
            size_t windingIndex;
            double height;
            double need;
            double width;
            uint64_t turnsHere;
            uint64_t parallelsCarried;
        };
        std::map<std::string, StoredSectionNeed> _storedSectionNeeds;
        // ABT #930: fills _lastFitFailure when a wind produced no turns at all.
        void diagnose_empty_wind();
        std::vector<Turn> get_turns_touching_bobbin_column();
        std::vector<Turn> get_turns_touching_bobbin_walls();
        std::vector<Turn> get_turns_touching_bobbin_column(std::vector<Turn> turns);
        std::vector<Turn> get_turns_touching_bobbin_walls(std::vector<Turn> turns);
        std::vector<Turn> get_turns_touching_bobbin_column(std::vector<size_t> turnIndexes);
        std::vector<Turn> get_turns_touching_bobbin_walls(std::vector<size_t> turnIndexes);

        // ABT #930: why the last wind failed to fit, in words, for callers that discard wind()'s
        // bool (magnetic_autocomplete, the Impedance / StrayCapacitance scoring paths). Empty when
        // the last wind succeeded or the reason could not be determined. Diagnostic only.
        const std::string& get_last_fit_failure() const { return _lastFitFailure; }

        // ABT #3536: the rule by which the last wind (wind, fast_wind, wind_by_sections, wind_by_layers, a margin re-wind)
        // refused the layout: it then returned false and the coil holds no layers or turns. nullopt when that wind fitted or
        // failed for any other reason. Decide on this value; get_last_fit_failure() has the words.
        std::optional<WindingRefusalReason> get_winding_refusal_reason() const { return _windingRefusalReason; }

    private:
        std::optional<WindingRefusalReason> _windingRefusalReason;
        // Runs one winding step. The outermost one turns a refusal by rule (WindingRefusedException) into false, as any
        // layout that does not fit, and records its reason; a step inside a larger wind lets it through to that wind.
        bool answer_refusal_as_unfit(const std::function<bool()>& step);

};

// The conductors of a coil with opening crossings at a fraction of the way round (Coil::section_at_azimuth): the same coil, its
// turns description holding one turn per revolution, under the name of the crossing that revolution ends at.
struct CoilAtAzimuth {
    Coil coil;
    // Per turn of `coil`, its index in the original coil.
    std::vector<size_t> originalTurn;
    // Per turn of the original coil, its index in `coil`; an opening crossing gives the revolution that starts at it, and a
    // station alone in its layer (no revolution of its conductor runs there) the conductor's neighbouring revolution.
    std::vector<size_t> turnPerOriginalTurn;
};

}
namespace OpenMagnetics {

void from_json(const json & j, Coil & x);
void to_json(json & j, const Coil & x);
void from_json(const json & j, Winding & x);
void to_json(json & j, const Winding & x);
} // namespace OpenMagnetics


namespace nlohmann {
template <>
struct adl_serializer<std::variant<OpenMagnetics::Bobbin, std::string>> {
    static void from_json(const json & j, std::variant<OpenMagnetics::Bobbin, std::string> & x);
    static void to_json(json & j, const std::variant<OpenMagnetics::Bobbin, std::string> & x);
};

template <>
struct adl_serializer<std::variant<OpenMagnetics::Wire, std::string>> {
    static void from_json(const json & j, std::variant<OpenMagnetics::Wire, std::string> & x);
    static void to_json(json & j, const std::variant<OpenMagnetics::Wire, std::string> & x);
};
} // namespace nlohmann


namespace OpenMagnetics {
inline void Coil::set_bobbin_from_json(const json & bobbinJson) {
    if (bobbinJson.is_array()) {
        // MAS array form: per-column bobbins (Convention A). Keep the raw
        // array for serialization; install the merged effective bobbin as
        // the scalar member so every downstream path winds/paints it like a
        // multi-window bobbin. Merging happens ONCE here — wind-time
        // normalization (set_bobbin at the end of section placement) must
        // not be re-merged away.
        if (bobbinJson.empty()) {
            throw std::invalid_argument("coil.bobbin is an empty array: the per-column form needs at least the centre-column bobbin (element 0)");
        }
        std::vector<OpenMagnetics::BobbinDataOrNameUnion> parsedPerColumnBobbins;
        for (const auto & elementJson : bobbinJson) {
            parsedPerColumnBobbins.push_back(elementJson.get<OpenMagnetics::BobbinDataOrNameUnion>());
        }
        set_bobbin(Coil::merge_per_column_bobbins(parsedPerColumnBobbins));
        set_per_column_bobbins(parsedPerColumnBobbins);
    }
    else {
        set_bobbin(bobbinJson.get<OpenMagnetics::BobbinDataOrNameUnion>());
    }
}

// ABT #829: a missing required field used to escape as nlohmann's own
// "[json.exception.out_of_range.403] key 'bobbin' not found". That names the key but not the
// object, and a key like "name" is ambiguous across the magnetic, the core, the shape, the
// bobbin, manufacturerInfo and every winding — so a caller loading a catalogue could not tell
// which record, or even which kind of object, had failed. Say which object is missing what.
inline const json& required_field(const json& j, const char* key, const char* owner) {
    auto field = j.find(key);
    if (field == j.end()) {
        throw std::invalid_argument(std::string(owner) + " is missing required field '" + key + "'");
    }
    return *field;
}

inline void from_json(const json & j, Coil& x) {
    x.set_bobbin_from_json(required_field(j, "bobbin", "coil"));
    x.set_functional_description(required_field(j, "functionalDescription", "coil").get<std::vector<Winding>>());
    x.set_layers_description(get_stack_optional<std::vector<Layer>>(j, "layersDescription"));
    x.set_sections_description(get_stack_optional<std::vector<Section>>(j, "sectionsDescription"));
    x.set_turns_description(get_stack_optional<std::vector<Turn>>(j, "turnsDescription"));
    x.set_groups_description(get_stack_optional<std::vector<Group>>(j, "groupsDescription"));
    if (x.get_sections_description()) {
        // Serialized descriptions are in their FINAL multi-window positions.
        x.set_group_window_sides_applied(true);
    }
}

inline void from_json(const json & j, Winding& x) {
    x.set_connections(get_stack_optional<std::vector<ConnectionElement>>(j, "connections"));
    x.set_isolation_side(required_field(j, "isolationSide", "coil winding").get<IsolationSide>());
    x.set_name(required_field(j, "name", "coil winding").get<std::string>());
    x.set_number_parallels(required_field(j, "numberParallels", "coil winding").get<int64_t>());
    x.set_number_turns(required_field(j, "numberTurns", "coil winding").get<int64_t>());
    x.set_wire(required_field(j, "wire", "coil winding").get<OpenMagnetics::WireDataOrNameUnion>());
    // Multi-column placement: without this, a winding-level windingWindow set
    // through any JSON boundary (WASM, file load) was silently discarded and
    // the winder placed everything in window 0.
    x.set_winding_window(get_stack_optional<int64_t>(j, "windingWindow"));
    // N-filar grouping: same JSON-boundary bug class — woundWith set through
    // WASM/file loads was silently dropped, so the winder never grouped the
    // windings into shared sections.
    x.set_wound_with(get_stack_optional<std::vector<std::string>>(j, "woundWith"));
}

inline void to_json(json & j, const Coil & x) {
    j = json::object();
    if (x.get_per_column_bobbins()) {
        // Re-emit the honest per-column array; the merged scalar bobbin is
        // an in-memory working object and must never be serialized as the
        // design's single part.
        j["bobbin"] = x.get_per_column_bobbins().value();
    }
    else {
        j["bobbin"] = x.get_bobbin();
    }
    j["functionalDescription"] = x.get_functional_description();
    j["layersDescription"] = x.get_layers_description();
    j["sectionsDescription"] = x.get_sections_description();
    j["turnsDescription"] = x.get_turns_description();
    j["groupsDescription"] = x.get_groups_description();
}

inline void to_json(json & j, const Winding & x) {
    j = json::object();
    j["connections"] = x.get_connections();
    j["isolationSide"] = x.get_isolation_side();
    j["name"] = x.get_name();
    j["numberParallels"] = x.get_number_parallels();
    j["numberTurns"] = x.get_number_turns();
    j["wire"] = x.get_wire();
    j["windingWindow"] = x.get_winding_window();
    j["woundWith"] = x.get_wound_with();
}
} // namespace OpenMagnetics


namespace nlohmann {
inline void adl_serializer<std::variant<OpenMagnetics::Bobbin, std::string>>::from_json(const json & j, std::variant<OpenMagnetics::Bobbin, std::string> & x) {
    if (j.is_string())
        x = j.get<std::string>();
    else if (j.is_object())
        x = j.get<OpenMagnetics::Bobbin>();
    else throw std::runtime_error("Could not deserialise!");
}

inline void adl_serializer<std::variant<OpenMagnetics::Bobbin, std::string>>::to_json(json & j, const std::variant<OpenMagnetics::Bobbin, std::string> & x) {
    switch (x.index()) {
        case 0:
            j = std::get<OpenMagnetics::Bobbin>(x);
            break;
        case 1:
            j = std::get<std::string>(x);
            break;
        default: throw std::runtime_error("Input JSON does not conform to schema! [Coil.h:482 Bobbin variant]");
    }
}
inline void adl_serializer<std::variant<OpenMagnetics::Wire, std::string>>::from_json(const json & j, std::variant<OpenMagnetics::Wire, std::string> & x) {
    if (j.is_string())
        x = j.get<std::string>();
    else if (j.is_object())
        x = j.get<OpenMagnetics::Wire>();
    else throw std::runtime_error("Could not deserialise!");
}

inline void adl_serializer<std::variant<OpenMagnetics::Wire, std::string>>::to_json(json & j, const std::variant<OpenMagnetics::Wire, std::string> & x) {
    switch (x.index()) {
        case 0:
            j = std::get<OpenMagnetics::Wire>(x);
            break;
        case 1:
            j = std::get<std::string>(x);
            break;
        default: throw std::runtime_error("Input JSON does not conform to schema! [Coil.h:501 Wire variant]");
    }
}
} // namespace nlohmann
