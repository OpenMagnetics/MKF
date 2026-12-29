#include "constructive_models/RideOutline.h"
#include "support/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace OpenMagnetics {

namespace {
constexpr double pi = std::numbers::pi;
// Two tangent directions closer than this are one: the discs share the tangent and the straight runs to the farther one.
constexpr double sameDirection = 1e-12;

double support(const RideDisc& disc, double phi) {
    return disc.x * std::sin(phi) + disc.depth * std::cos(phi) + disc.radius;
}

// A seat begins where the bend that leads to it touches it, which rounding may put this much past its first azimuth.
constexpr double sameSeat = 1e-9;

bool covers(const RideDisc& disc, double phi) {
    return !disc.seat() || (phi >= disc.from - sameDirection && phi <= disc.to + sameDirection);
}

// Radii are on MKF's nanometre grid.
constexpr double sameRadius = 1e-9;

// Where a seat ends the wire goes on round a disc of radius `tight` that touches it there.
RideDisc seat_end(const RideDisc& seat, double phi, double tight) {
    return {seat.x + (seat.radius - tight) * std::sin(phi), seat.depth + (seat.radius - tight) * std::cos(phi), tight};
}

// How far a circle of radius `radius` about the column axis moves out so that, from azimuth `from` to `to`, every disc of
// `under` stays behind its tangents, and the radius of the wire's bend over the one that decides it.
struct Raised {
    double height = 0, tight = 0;
};
Raised raised_over(const std::vector<RideDisc>& under, double radius, double from, double to) {
    Raised most;
    for (const auto& disc : under) {
        const double lo = std::max(from, disc.from), hi = std::min(to, disc.to);
        if (!(lo <= hi)) {
            continue;
        }
        // (support(disc, phi) - radius) / cos(phi), greatest where the two circles would touch.
        const double smaller = radius - disc.radius;
        const double touch = smaller > sameRadius ? std::asin(std::clamp(disc.x / smaller, -1.0, 1.0)) : 0;
        const double phi = std::clamp(touch, lo, hi);
        const double height = (support(disc, phi) - radius) / std::cos(phi);
        if (height > most.height + sameDirection) {
            most.height = height;
        }
    }
    // The bend over a return, of those the circle rests on or passes: the gentlest.
    for (const auto& disc : under) {
        if (!disc.seat() && disc.radius < radius - sameRadius) {
            most.tight = std::max(most.tight, disc.radius);
        }
    }
    return most;
}

using Stretch = std::pair<double, double>;

// Stretches nearer to each other than the bend between them are one.
std::vector<Stretch> joined_stretches(std::vector<Stretch> stretches, double radius, double tight) {
    std::sort(stretches.begin(), stretches.end());
    std::vector<Stretch> joined{stretches.front()};
    for (const auto& stretch : stretches) {
        if ((stretch.first - joined.back().second) * radius < tight) {
            joined.back().second = std::max(joined.back().second, stretch.second);
        }
        else {
            joined.push_back(stretch);
        }
    }
    return joined;
}

double seat_height(const std::vector<RideDisc>& under, double radius, const std::vector<Stretch>& stretches) {
    double height = 0;
    for (const auto& [from, to] : stretches) {
        height = std::max(height, raised_over(under, radius, from, to).height);
    }
    return height;
}

// Where the wire would leave a seat of its own accord nearer to its end than `bend`, a corner's, the seat goes on to there: that is where it rests on a return, or where its tangent runs to one. Ending just short of it leaves a bend or a
// straight of next to no length.
Stretch run_on(const std::vector<RideDisc>& under, double radius, double bend, double height, Stretch stretch) {
    const double reach = bend / radius;
    const Stretch asked = stretch;
    for (const auto& disc : under) {
        if (disc.seat() || !(disc.radius < radius - sameRadius)) {
            continue;
        }
        const double dx = disc.x, dDepth = disc.depth - height, amplitude = std::hypot(dx, dDepth), level = radius - disc.radius;
        if (amplitude < level - sameRadius) {
            continue;   // behind the seat all the way
        }
        // Its tangents pass the seat's between direction -/+ half; it rests on the seat where the two are one.
        const double direction = std::atan2(dx, dDepth), half = std::acos(std::min(1.0, level / amplitude));
        for (const double at : {direction - half, direction + half}) {
            if (at < asked.first && asked.first - at < reach) {
                stretch.first = std::min(stretch.first, at);
            }
            if (at > asked.second && at - asked.second < reach) {
                stretch.second = std::max(stretch.second, at);
            }
        }
    }
    return stretch;
}

// The seats of one layer: its circle over every stretch, all at one height. `bend`: the smallest of its corners'.
std::vector<RideDisc> seats_over(const std::vector<RideDisc>& under, double radius, const std::vector<Stretch>& stretches, double bend) {
    std::vector<RideDisc> seats;
    if (stretches.empty()) {
        return seats;
    }
    const double tight = raised_over(under, radius, stretches.front().first, stretches.front().second).tight;
    auto joined = joined_stretches(stretches, radius, tight);
    double height = seat_height(under, radius, joined);
    if (!(height > 0) || !(tight > 0)) {
        throw std::logic_error("A corner off a turn that nothing lifts needs no seat");
    }
    // A seat that stops just short of resting on a return goes on to where it does, if that lifts it by nothing on MKF's grid.
    for (auto& [from, to] : joined) {
        const Stretch asked{from, to};
        for (const auto& disc : under) {
            const double smaller = radius - disc.radius;
            if (disc.seat() || !(smaller > sameRadius) || !(std::abs(disc.x) < smaller)) {
                continue;
            }
            const double touch = std::asin(disc.x / smaller);
            const double end = std::clamp(touch, asked.first, asked.second);
            const auto lift = [&](double phi) { return (support(disc, phi) - radius) / std::cos(phi); };
            if (std::abs(touch - end) * radius < bend && lift(end) > height - sameRadius && lift(touch) < height + sameRadius) {
                from = std::min(from, touch);
                to = std::max(to, touch);
            }
        }
    }
    height = seat_height(under, radius, joined);
    for (auto& stretch : joined) {
        stretch = run_on(under, radius, bend, height, stretch);
    }
    joined = joined_stretches(joined, radius, tight);
    height = std::max(height, seat_height(under, radius, joined));
    for (const auto& [from, to] : joined) {
        const RideDisc seat{0, height, radius, from, to};
        seats.push_back(seat);
        for (const double end : {from, to}) {
            const auto disc = seat_end(seat, end, tight);
            const bool there = std::any_of(under.begin(), under.end(), [&](const RideDisc& other) {
                return !other.seat() && std::abs(other.radius - disc.radius) < sameRadius && std::hypot(other.x - disc.x, other.depth - disc.depth) < sameRadius; });
            if (!there) {
                seats.push_back(disc);
            }
        }
    }
    return seats;
}

// The stretch of a layer's circle under a corner that leaves it at `x`: `room` along the wire, and never less than a bend of
// `bendRadius` takes whether it leaves towards the axis, away from it, or (`faceBend`) square to the connection face.
std::pair<double, double> stretch_at(double x, double radius, double bendRadius, int wireSide, double room, bool faceBend) {
    const double at = std::asin(x / radius);
    double beyond = std::asin(bendRadius / (radius - bendRadius));   // where a bend inside the circle touches it
    beyond = std::max(beyond, room / radius);
    if (faceBend) {
        // The bend's circle touches the turn's from outside and the plane x.
        beyond = std::max(beyond, wireSide * (std::asin(std::clamp((x + wireSide * bendRadius) / (radius + bendRadius), -1.0, 1.0)) - at));
    }
    const double slack = sameRadius / radius;
    return wireSide > 0 ? std::pair{at, at + beyond + slack} : std::pair{at - beyond - slack, at};
}

// The first azimuth past `phi` where the hull's tangent line leaves disc `from` for disc `to`.
std::optional<double> hand_over(const RideDisc& from, const RideDisc& to, double phi) {
    // support(to) - support(from) = amplitude * cos(p - direction) + (to.radius - from.radius)
    const double dx = to.x - from.x, dDepth = to.depth - from.depth;
    const double amplitude = std::hypot(dx, dDepth);
    const double level = from.radius - to.radius;
    if (!(amplitude > std::abs(level))) {
        return std::nullopt;   // one lies inside the other
    }
    // The difference grows through zero at direction - acos(level / amplitude).
    double at = std::atan2(dx, dDepth) - std::acos(level / amplitude);
    while (at < phi - sameSeat) {
        at += 2 * pi;
    }
    while (at - 2 * pi >= phi - sameSeat) {
        at -= 2 * pi;
    }
    // Just past it, by the rounding of a seat laid on a layer beneath: the wire goes over at once, not a lap later.
    constexpr double justPast = 1e-6;
    if (at - 2 * pi > phi - justPast && support(to, phi) > support(from, phi)) {
        return phi;
    }
    return std::max(at, phi);
}
}  // namespace

RideOutline::RideOutline(const std::vector<RideDisc>& discs) : _discs(discs) {
    if (discs.empty() || !(discs.front().radius > 0) || discs.front().x != 0 || discs.front().depth != 0) {
        throw std::logic_error("A ride outline starts from the column's own circle, about the column axis");
    }
    for (const auto& disc : discs) {
        if (!(disc.radius > 0)) {
            throw std::logic_error("A ride outline passes round a disc of no radius");
        }
        if (disc.seat()) {
            continue;
        }
        if (support(disc, -pi) > discs.front().radius) {
            throw std::logic_error("A return at x = " + std::to_string(disc.x * 1e3) + " mm, " + std::to_string(disc.depth * 1e3) +
                                   " mm from the column axis, reaches past the back of the column of radius " +
                                   std::to_string(discs.front().radius * 1e3) + " mm");
        }
    }
    const auto point = [&](size_t disc, double phi) {
        return std::pair<double, double>{discs[disc].x + discs[disc].radius * std::sin(phi), discs[disc].depth + discs[disc].radius * std::cos(phi)};
    };
    size_t current = 0;
    double phi = -pi;
    for (size_t step = 0;; ++step) {
        if (step > 4 * discs.size()) {
            throw std::logic_error("A ride outline does not close");
        }
        std::optional<size_t> next;
        double at = pi;
        double reach = 0;
        for (size_t other = 0; other < discs.size(); ++other) {
            if (other == current || (discs[other].seat() && discs[other].to <= phi + sameSeat)) {
                continue;   // a seat left behind is not gone back to
            }
            const auto over = hand_over(discs[current], discs[other], phi);
            if (!over || over.value() > pi || over.value() > at + sameDirection || !covers(discs[other], over.value())) {
                continue;
            }
            const double p = over.value();
            // How far along the shared tangent the next disc is touched: of discs on one tangent the farthest is taken.
            const auto a = point(current, p);
            const auto b = point(other, p);
            const double along = (b.first - a.first) * std::cos(p) - (b.second - a.second) * std::sin(p);
            if (!(along > (discs[current].seat() ? sameRadius : 0))) {
                continue;   // nor does a seat go back to the bend that led to it, which touches it where it begins
            }
            if (p < at - sameDirection || !next || along > reach) {
                next = other;
                at = std::min(at, p);
                reach = along;
            }
        }
        // A seat begins and ends where the wire already touches it: no straight between.
        const auto meets = [&](size_t other, double azimuth) {
            const auto a = point(current, azimuth), b = point(other, azimuth);
            return std::hypot(a.first - b.first, a.second - b.second) < sameRadius;
        };
        std::optional<size_t> joins;
        double joinsAt = next ? at : pi;
        for (size_t other = 0; other < discs.size(); ++other) {
            const auto& seat = discs[other];
            // Of two seats on one circle, the one that goes on farther.
            const bool behind = seat.seat() && discs[current].seat() && seat.to <= discs[current].to && std::abs(seat.depth - discs[current].depth) < sameRadius;
            if (other != current && seat.seat() && !behind && seat.from >= phi - sameSeat && seat.from <= joinsAt && meets(other, seat.from)) {
                joins = other;
                joinsAt = std::max(seat.from, phi);
            }
        }
        if (discs[current].seat() && discs[current].to < joinsAt) {
            joinsAt = discs[current].to;
            joins.reset();
            double most = -std::numeric_limits<double>::max();
            for (size_t other = 0; other < discs.size(); ++other) {
                // Of the discs that touch it there, the one the wire goes on round: the outermost just past it.
                const double past = joinsAt + 1e-6;
                if (other != current && covers(discs[other], past) && meets(other, joinsAt) && support(discs[other], past) > most) {
                    most = support(discs[other], past);
                    joins = other;
                }
            }
            if (!joins) {
                throw std::logic_error("A ride outline's seat ends on no disc");
            }
        }
        if (joins) {
            next = joins;
            at = joinsAt;
        }
        const double end = next ? at : pi;
        if (end > phi + sameDirection) {
            const auto a = point(current, phi), b = point(current, end);
            _pieces.push_back({true, discs[current], phi, end, a.first, a.second, b.first, b.second, discs[current].radius * (end - phi)});
        }
        if (!next) {
            break;
        }
        if (!joins) {
            const auto a = point(current, end), b = point(next.value(), end);
            _pieces.push_back({false, {}, end, end, a.first, a.second, b.first, b.second, reach});
        }
        current = next.value();
        phi = end;
    }
    if (current != 0) {
        throw std::logic_error("A ride outline does not come back to the column");
    }
    // Where a seat rests on a return it touches the disc at a point: a hop of no length, that does not part the seat.
    std::vector<RideOutlinePiece> whole;
    for (const auto& piece : _pieces) {
        if (piece.length < sameRadius) {
            continue;
        }
        const auto same = [&](const RideDisc& a, const RideDisc& b) {   // seats laid at different times are at one height but for rounding
            return std::hypot(a.x - b.x, a.depth - b.depth) < sameRadius && std::abs(a.radius - b.radius) < sameRadius;
        };
        if (piece.arc && !whole.empty() && whole.back().arc && same(whole.back().disc, piece.disc)) {
            auto& last = whole.back();
            last.phi1 = piece.phi1;
            last.x1 = piece.x1;
            last.depth1 = piece.depth1;
            last.length = last.disc.radius * (last.phi1 - last.phi0);
        }
        else {
            whole.push_back(piece);
        }
    }
    _pieces = std::move(whole);
    for (const auto& piece : _pieces) {
        _length += piece.length;
    }
    double farthest = 0;
    for (const auto& disc : discs) {
        if (covers(disc, 0)) {
            farthest = std::max(farthest, disc.depth + disc.radius);
        }
    }
    _peak = farthest - discs.front().radius;
    _crossing = at_x(0).along;
}

RideOutline RideOutline::with_opposite(const RideOutline& opposite) const {
    if (_opposite || opposite._opposite) {
        throw std::logic_error("A ride outline is joined with its opposite face's once");
    }
    if (std::abs(opposite.radius() - radius()) > sameRadius) {
        throw std::logic_error("The two faces' outlines of a turn are of one radius");
    }
    if (!opposite.lifted()) {
        return *this;
    }
    // Each face lifts one stretch of the lap, and the two halves meet on the column's circle between those stretches: a quarter lap
    // from both faces, or as near to it as either face's returns leave the circle free.
    const auto on_column = [](const RideOutlinePiece& p) { return p.arc && !p.disc.seat() && p.disc.x == 0 && p.disc.depth == 0; };
    struct Lifted {
        double from = std::numeric_limits<double>::max(), to = std::numeric_limits<double>::lowest();
    };
    const auto lifted_by = [&](const RideOutline& outline) {
        if (!outline.lifted()) {
            return Lifted{};
        }
        if (!on_column(outline._pieces.front()) || !on_column(outline._pieces.back())) {
            throw std::logic_error("A ride outline does not start and end on its column's circle");
        }
        return Lifted{outline._pieces.front().phi1, outline._pieces.back().phi0};
    };
    const auto here = lifted_by(*this), there = lifted_by(opposite);
    if (here.to > there.from + pi || here.from < there.to - pi) {
        throw WindingRefusedException(WindingRefusalReason::RETURN_TOO_FAR_ROUND,
                                      "The returns on the two connection faces reach so far round the column that they meet under a turn of radius " +
                                          std::to_string(radius() * 1e3) + " mm");
    }
    const double meetsAfter = std::min(std::max(pi / 2, here.to), there.from + pi);     // towards +x
    const double meetsBefore = std::max(std::min(-pi / 2, here.from), there.to - pi);   // towards -x
    // Lengths along each outline: from its back to a place on the circle before its lift, or from its end back to one after it.
    const auto before_lift = [&](double phi) { return radius() * (phi + pi); };
    const auto after_lift = [&](const RideOutline& outline, double phi) { return outline._length - radius() * (pi - phi); };
    // The pieces of `outline` from `from` to `to`; `turn`: half laps they are turned by about the column (-1, 0, 1).
    std::vector<RideOutlinePiece> pieces;
    const auto take = [&](const RideOutline& outline, double from, double to, int turn) {
        const double sign = turn == 0 ? 1 : -1;
        double start = 0;
        for (const auto& whole : outline._pieces) {
            const double a = std::max(from, start), b = std::min(to, start + whole.length);
            const double pieceStart = start;
            start += whole.length;
            if (b - a < sameRadius) {
                continue;
            }
            RideOutlinePiece piece = whole;
            piece.length = b - a;
            const auto cut = [&](double along, double& phi, double& x, double& depth) {
                const double share = (along - pieceStart) / whole.length;
                if (whole.arc) {
                    phi = whole.phi0 + (whole.phi1 - whole.phi0) * share;
                    x = whole.disc.x + whole.disc.radius * std::sin(phi);
                    depth = whole.disc.depth + whole.disc.radius * std::cos(phi);
                }
                else {
                    x = whole.x0 + (whole.x1 - whole.x0) * share;
                    depth = whole.depth0 + (whole.depth1 - whole.depth0) * share;
                }
            };
            if (a > pieceStart) {
                cut(a, piece.phi0, piece.x0, piece.depth0);
            }
            if (b < pieceStart + whole.length) {
                cut(b, piece.phi1, piece.x1, piece.depth1);
            }
            piece.phi0 += turn * pi;
            piece.phi1 += turn * pi;
            for (double* value : {&piece.x0, &piece.depth0, &piece.x1, &piece.depth1, &piece.disc.x, &piece.disc.depth}) {
                *value *= sign;
            }
            if (piece.disc.seat()) {
                piece.disc.from += turn * pi;
                piece.disc.to += turn * pi;
            }
            if (!pieces.empty() && on_column(pieces.back()) && on_column(piece)) {
                auto& last = pieces.back();
                last.phi1 = piece.phi1;
                last.x1 = piece.x1;
                last.depth1 = piece.depth1;
                last.length += piece.length;
            }
            else {
                pieces.push_back(piece);
            }
        }
    };
    RideOutline both = *this;
    take(opposite, opposite._crossing, after_lift(opposite, meetsBefore + pi), -1);
    take(*this, before_lift(meetsBefore), after_lift(*this, meetsAfter), 0);
    take(opposite, before_lift(meetsAfter - pi), opposite._crossing, 1);
    both._pieces = std::move(pieces);
    both._length = 0;
    for (const auto& piece : both._pieces) {
        both._length += piece.length;
    }
    both._crossing = both.at_x(0).along;
    both._opposite = std::make_shared<const RideOutline>(opposite);
    return both;
}

RideOutlinePlace RideOutline::at_along(double along) const {
    double start = 0;
    for (size_t index = 0; index < _pieces.size(); ++index) {
        const auto& piece = _pieces[index];
        if (along > start + piece.length && index + 1 < _pieces.size()) {
            start += piece.length;
            continue;
        }
        const double share = (along - start) / piece.length;
        if (!piece.arc) {
            return {along, piece.x0 + (piece.x1 - piece.x0) * share, piece.depth0 + (piece.depth1 - piece.depth0) * share, piece.phi0};
        }
        const double phi = piece.phi0 + (piece.phi1 - piece.phi0) * share;
        return {along, piece.disc.x + piece.disc.radius * std::sin(phi), piece.disc.depth + piece.disc.radius * std::cos(phi), phi};
    }
    throw std::logic_error("A ride outline has no pieces");
}

RideOutlinePlace RideOutline::at_length_outside(double length, double step) const {
    const auto outside = [&](const RideOutlinePiece& piece, double inside) {
        return piece.arc ? inside * (piece.disc.radius + step) / piece.disc.radius : inside;
    };
    double toCrossing = 0, start = 0;
    for (const auto& piece : _pieces) {
        toCrossing += outside(piece, std::clamp(_crossing - start, 0.0, piece.length));
        start += piece.length;
    }
    double wanted = toCrossing + length;
    start = 0;
    for (const auto& piece : _pieces) {
        const double whole = outside(piece, piece.length);
        if (wanted >= 0 && wanted <= whole) {
            return at_along(start + piece.length * wanted / whole);
        }
        wanted -= whole;
        start += piece.length;
    }
    throw std::logic_error("A return lies " + std::to_string(length * 1e3) + " mm along its row, further round than its lap");
}

RideOutlinePlace RideOutline::at_x(double x) const {
    if (!(std::abs(x) < radius())) {
        throw std::logic_error("x = " + std::to_string(x * 1e3) + " mm is not on the connection face of a turn of radius " +
                               std::to_string(radius() * 1e3) + " mm");
    }
    double start = 0;
    for (const auto& piece : _pieces) {
        // The connection face's half: the normal points towards the face, and x grows along the wire.
        if (piece.arc) {
            const double lo = std::max(piece.phi0, -pi / 2), hi = std::min(piece.phi1, pi / 2);
            if (lo <= hi && x >= piece.disc.x + piece.disc.radius * std::sin(lo) - 1e-15 && x <= piece.disc.x + piece.disc.radius * std::sin(hi) + 1e-15) {
                const double phi = std::asin(std::clamp((x - piece.disc.x) / piece.disc.radius, -1.0, 1.0));
                return {start + piece.disc.radius * (phi - piece.phi0), x, piece.disc.depth + piece.disc.radius * std::cos(phi), phi};
            }
        }
        else if (std::abs(piece.phi0) < pi / 2 && x >= piece.x0 && x <= piece.x1) {
            const double share = (x - piece.x0) / (piece.x1 - piece.x0);
            return {start + piece.length * share, x, piece.depth0 + (piece.depth1 - piece.depth0) * share, piece.phi0};
        }
        start += piece.length;
    }
    throw std::logic_error("A ride outline has no point at x = " + std::to_string(x * 1e3) + " mm on the connection face");
}

RideOutlinePlace RideOutline::square_from(double x, double depth) const {
    std::optional<RideOutlinePlace> nearest;
    double least = std::numeric_limits<double>::max();
    double start = 0;
    for (const auto& piece : _pieces) {
        std::optional<RideOutlinePlace> place;
        if (piece.arc) {
            const double phi = std::atan2(x - piece.disc.x, depth - piece.disc.depth);
            if (phi >= piece.phi0 - sameSeat && phi <= piece.phi1 + sameSeat && std::abs(phi) < pi / 2) {
                place = RideOutlinePlace{start + piece.disc.radius * (phi - piece.phi0), piece.disc.x + piece.disc.radius * std::sin(phi),
                                         piece.disc.depth + piece.disc.radius * std::cos(phi), phi};
            }
        }
        else if (std::abs(piece.phi0) < pi / 2) {
            const double along = (x - piece.x0) * std::cos(piece.phi0) - (depth - piece.depth0) * std::sin(piece.phi0);
            if (along >= -sameRadius && along <= piece.length + sameRadius) {
                place = RideOutlinePlace{start + along, piece.x0 + along * std::cos(piece.phi0), piece.depth0 - along * std::sin(piece.phi0), piece.phi0};
            }
        }
        if (place) {
            const double away = std::hypot(place->x - x, place->depth - depth);
            if (away < least) {
                least = away;
                nearest = place;
            }
        }
        start += piece.length;
    }
    if (!nearest) {
        throw std::logic_error("No wire from x = " + std::to_string(x * 1e3) + " mm, " + std::to_string(depth * 1e3) +
                               " mm from the column axis, meets the ride outline square");
    }
    return nearest.value();
}

bool RideOutline::has_room(const RideOutlinePlace& place, int wireSide, double room, bool onCircle, double rest) const {
    const double from = wireSide > 0 ? place.along : place.along - room, to = from + room;
    double start = 0;
    for (const auto& piece : _pieces) {
        const bool gentle = piece.arc ? piece.disc.radius >= radius() - sameRadius : !onCircle;
        const double shared = std::min(to, start + piece.length) - std::max(from, start);
        // Not across two pieces: a straight runs into the bend over a return, or into a circle that leaves it.
        if (shared > sameRadius && (!gentle || shared < room - 2 * sameRadius)) {
            return false;
        }
        if (shared > sameRadius && piece.arc && (wireSide > 0 ? start + piece.length - to : from - start) < rest - 2 * sameRadius) {
            return false;
        }
        start += piece.length;
    }
    return true;
}

namespace {
// The wire a corner of `bendRadius` takes off a turn that climbs by `climb`: leaving square to it or along the column, and, given
// the azimuth `phi` of its normal, square to the connection face.
double corner_room(double bendRadius, double climb, std::optional<double> phi, int wireSide) {
    const double room = bendRadius * std::tan((pi / 2 + std::atan(std::abs(climb))) / 2);
    return phi ? std::max(room, bendRadius * std::tan((pi / 2 - wireSide * phi.value()) / 2)) : room;
}
}  // namespace

RideOutline RideOutline::with_corner(double x, double bendRadius, int wireSide, double climb) const {
    const auto place = at_x(x);
    if (!lifted() || has_room(place, wireSide, corner_room(bendRadius, climb, place.phi, wireSide), true)) {
        return *this;
    }
    const double room = corner_room(bendRadius, climb, std::asin(x / radius()), wireSide);
    auto discs = _discs;
    const auto seats = seats_over(_discs, radius(), {stretch_at(x, radius(), bendRadius, wireSide, room, true)}, bendRadius);
    discs.insert(discs.end(), seats.begin(), seats.end());
    return _opposite ? RideOutline(discs).with_opposite(*_opposite) : RideOutline(discs);
}

RideOutlines::RideOutlines(std::vector<double> layerRadii, std::vector<RideReturn> returns, std::vector<RideLead> leads) {
    std::sort(layerRadii.begin(), layerRadii.end());
    for (const double radius : layerRadii) {
        if (_radii.empty() || radius - _radii.back() > sameRadius) {
            _radii.push_back(radius);
        }
    }
    const auto layer_of = [&](double radius, const char* what) {
        for (size_t layer = 0; layer < _radii.size(); ++layer) {
            if (std::abs(_radii[layer] - radius) <= sameRadius) {
                return layer;
            }
        }
        throw std::logic_error(std::string(what) + " stands at radius " + std::to_string(radius * 1e3) + " mm, where no layer is wound");
    };
    auto& landsOn = _landsOn;
    auto& leavesFrom = _leavesFrom;
    landsOn.resize(returns.size());
    leavesFrom.resize(returns.size());
    std::vector<std::optional<size_t>> liesOn(returns.size());
    for (size_t index = 0; index < returns.size(); ++index) {
        const auto& ret = returns[index];
        if (!(ret.height > 0) || !(ret.bendRadius > 0)) {
            throw std::logic_error("A return of no height or no bend radius lays no ride");
        }
        landsOn[index] = layer_of(ret.laneRadius, "A return's lane");
        // The layer beneath: the outermost one the return's wire stands clear of.
        std::optional<size_t> under;
        for (size_t layer = 0; layer < _radii.size() && _radii[layer] <= ret.laneRadius - ret.height / 2; ++layer) {
            under = layer;
        }
        liesOn[index] = under;
        leavesFrom[index] = layer_of(ret.fromRadius, "The turn a return leaves");
    }
    auto& foot = _feet;
    foot.resize(returns.size());   // of each return's wire, its normal that of the layer beneath
    // What every layer at or outside `from` passes round: a disc that grows by the step from there to the layer.
    struct Lifting {
        double from;
        RideDisc there;
        double reachesFrom;
    };
    std::vector<Lifting> lifting;
    const auto lay = [&](size_t index, const RideOutlinePlace& beneath, double step) {
        const auto& ret = returns[index];
        const double footX = beneath.x + step * std::sin(beneath.phi), footDepth = beneath.depth + step * std::cos(beneath.phi);
        foot[index] = {0, footX, footDepth, beneath.phi};
        // Level over the return, square to it, for the bend of the corner that lands there.
        for (const double side : {-ret.bendRadius, ret.bendRadius}) {
            lifting.push_back({ret.laneRadius, {footX + side * std::cos(beneath.phi), footDepth - side * std::sin(beneath.phi), ret.height},
                               ret.laneRadius - ret.height / 2});
        }
    };
    // The place on its layer where a return's wire leaves for its lane.
    const auto leaving_place = [&](size_t index, const RideOutline& outline) {
        const auto& ret = returns[index];
        return ret.fromRadius < ret.laneRadius ? outline.at_length_outside(ret.along, ret.laneRadius - ret.fromRadius)
                                               : outline.at_x(foot[index].x);
    };
    for (size_t index = 0; index < returns.size(); ++index) {
        if (!liesOn[index]) {
            const double phi = returns[index].along / returns[index].laneRadius, radius = returns[index].laneRadius;
            lay(index, {0, radius * std::sin(phi), radius * std::cos(phi), phi}, 0);
        }
    }
    for (size_t layer = 0; layer < _radii.size(); ++layer) {
        const double radius = _radii[layer];
        std::vector<RideDisc> under{{0, 0, radius}};
        for (const auto& lift : lifting) {
            if (radius >= lift.reachesFrom - sameRadius) {
                auto disc = lift.there;
                disc.radius += radius - lift.from;
                under.push_back(disc);
            }
        }
        RideOutline outline(under);
        if (outline.lifted()) {
            // A seat moves the place a return's wire leaves at, by the length of the bends it shifts: each corner's stretch grows
            // over the places its corner has stood at until it holds it. A longer seat takes no more room than the half turn.
            std::map<size_t, std::pair<double, double>> corners;   // the stretches: leads first, then landings, then leavings
            std::vector<RideDisc> seats;
            constexpr int settlingRounds = 100;
            double bend = std::numeric_limits<double>::max();
            for (int round = 0;; ++round) {
                bool moved = false;
                // `square`: the corner leaves square to the wire, not to the connection face.
                const auto stand = [&](size_t key, const RideOutlinePlace& place, double bendRadius, int wireSide, bool square, bool onCircle, double climb = 0, double coating = 0) {
                    const auto found = corners.find(key);
                    if (found == corners.end() && outline.has_room(place, wireSide, corner_room(bendRadius, climb, square ? std::nullopt : std::optional(place.phi), wireSide), onCircle, coating)) {
                        return;
                    }
                    const double room = corner_room(bendRadius, climb, square ? std::nullopt : std::optional(std::asin(place.x / radius)), wireSide);
                    // A return's step between two wires may be drawn as two bends of one radius that meet (ABT #2474), wider than its
                    // own by less than half the wire's coating, itself part of the bend's radius.
                    const double widest = onCircle ? 1.0 : 1.5;
                    const auto needed = stretch_at(place.x, radius, widest * bendRadius, wireSide, widest * room + coating, !square);
                    if (found == corners.end()) {
                        bend = std::min(bend, bendRadius);
                        corners[key] = needed;
                        moved = true;
                        return;
                    }
                    auto& [from, to] = found->second;
                    constexpr double sameAzimuth = 1e-9;   // within the slack of a stretch
                    moved = moved || needed.first < from - sameAzimuth || needed.second > to + sameAzimuth;
                    // A corner that creeps after its seat is caught up with: past the first rounds its steps are stretched,
                    // by more each round.
                    const double stride = std::max(0, round - 10);
                    from = std::min(from, needed.first - stride * std::max(0.0, from - needed.first));
                    to = std::max(to, needed.second + stride * std::max(0.0, needed.second - to));
                };
                for (size_t index = 0; index < leads.size(); ++index) {
                    if (std::abs(leads[index].radius - radius) <= sameRadius) {
                        stand(index, outline.at_x(leads[index].x), leads[index].bendRadius, leads[index].wireSide, false, true, leads[index].climb, leads[index].coating);
                    }
                }
                for (size_t index = 0; index < returns.size(); ++index) {
                    if (landsOn[index] == layer) {
                        stand(leads.size() + index, outline.square_from(foot[index].x, foot[index].depth), returns[index].bendRadius, -1, true, false, 0, returns[index].coating);
                    }
                    if (leavesFrom[index] == layer) {
                        stand(leads.size() + returns.size() + index, leaving_place(index, outline), returns[index].bendRadius, 1,
                              returns[index].fromRadius < returns[index].laneRadius, false, 0, returns[index].coating);
                    }
                }
                if (!moved) {
                    break;
                }
                if (round == settlingRounds) {
                    std::ostringstream out;
                    out << std::setprecision(12) << "The seats of the corners over the returns do not settle at radius " << radius * 1e3 << " mm:";
                    for (const auto& [key, stretch] : corners) {
                        out << " corner " << key << " from " << stretch.first << " to " << stretch.second << " rad";
                    }
                    throw std::logic_error(out.str());
                }
                std::vector<std::pair<double, double>> stretches;
                for (const auto& [key, stretch] : corners) {
                    stretches.push_back(stretch);
                }
                seats = seats_over(under, radius, stretches, bend);
                auto discs = under;
                discs.insert(discs.end(), seats.begin(), seats.end());
                outline = RideOutline(discs);
            }
            for (const auto& seat : seats) {
                lifting.push_back({radius, seat, radius + 2 * sameRadius});
            }
        }
        for (size_t index = 0; index < returns.size(); ++index) {
            if (landsOn[index] == layer) {
                _landings[index] = outline.square_from(foot[index].x, foot[index].depth);
            }
        }
        for (size_t index = 0; index < returns.size(); ++index) {
            if (leavesFrom[index] == layer) {
                _leavings[index] = leaving_place(index, outline);
            }
            if (liesOn[index] == layer) {
                lay(index, outline.at_length_outside(returns[index].along, returns[index].laneRadius - radius), returns[index].laneRadius - radius);
            }
        }
        _outlines.push_back(outline);
    }
}

RideOutlines RideOutlines::with_opposite(const RideOutlines& opposite) const {
    if (opposite._radii.size() != _radii.size()) {
        throw std::logic_error("The two faces' outlines are of the same layers");
    }
    RideOutlines both = *this;
    for (size_t layer = 0; layer < _outlines.size(); ++layer) {
        both._outlines[layer] = _outlines[layer].with_opposite(opposite._outlines[layer]);
    }
    const auto shift = [&](std::map<size_t, RideOutlinePlace>& places, const std::vector<size_t>& layers) {
        for (auto& [index, place] : places) {
            place.along += both._outlines[layers[index]].crossing() - _outlines[layers[index]].crossing();
        }
    };
    shift(both._landings, _landsOn);
    shift(both._leavings, _leavesFrom);
    return both;
}

const RideOutline& RideOutlines::at(double radius) const {
    for (size_t layer = 0; layer < _radii.size(); ++layer) {
        if (std::abs(_radii[layer] - radius) <= sameRadius) {
            return _outlines[layer];
        }
    }
    throw std::logic_error("No layer is wound at radius " + std::to_string(radius * 1e3) + " mm, so it has no ride outline");
}

}  // namespace OpenMagnetics
