#pragma once
#include "physical_models/AxisymmetricWindow.h"
#include "Constants.h"
#include "Defaults.h"
#include "Models.h"
#include "constructive_models/Magnetic.h"
#include "constructive_models/Wire.h"

#include "processors/Inputs.h"
#include "support/CoilMesher.h"
#include <MAS.hpp>
#include <cmath>
#include <numbers>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <numbers>
#include <streambuf>
#include <vector>
#include "support/Exceptions.h"

using namespace MAS; // QUAL-001 TODO: qualify types and remove

namespace OpenMagnetics {

// ABT #1645: thin-strip transmission. A foil turn is a strip of width W (its wide conducting dimension) and thickness
// t << W. In a uniform field H0 normal to its wide face it carries, to first order, the eddy sheet current
// K(x) = j omega mu0 sigma t H0 x (Faraday, curl E = -j omega mu0 H, with x across the width from the centre and no
// net current; t << delta, so the current is uniform through the thickness). Line currents K dx at +-x give the
// centre a normal field -K dx / (2 pi x) each, so the sheet adds -(dK/dx) W / (2 pi) = -j omega mu0 sigma t W / (2 pi)
// H0 = -j W t / (pi delta^2) H0 (omega mu0 sigma = 2 / delta^2), opposing H0. Solved self-consistently (the eddy current is driven by the total normal field H, not
// by H0): H = H0 - j (W t / (pi delta^2)) H, so the strip transmits the normal component with
// T = 1 / (1 + j W t / (pi delta^2)) and leaves the tangential one alone. It applies to the field of any source
// reaching a conductor (foil, round or litz) through the strip: the strips counted are the FOIL turns strictly
// between the source and the induced point whose plane the straight source-to-point line crosses within the strip's
// width. T is complex and per harmonic; it multiplies the normal component of the phasor (in-phase and quadrature).
struct ScreeningStrip {
    double centreX;
    double centreY;
    double tangentX;  // along the wide dimension
    double tangentY;
    double normalX;   // normal to the wide face
    double normalY;
    double width;     // the wide conducting dimension, W
    double thickness; // the thin conducting dimension, t
    size_t windingIndex;
    int64_t turnIndex;
};

// A unit-current field contribution (Hx, Hy) that crosses `strips` (indices into the strip list, ordered from the
// source to the induced point) on its way.
struct ScreenedFieldSum {
    size_t windingIndex;
    std::vector<uint32_t> strips;
    double fieldX;
    double fieldY;
};

// The strips strictly between the source (sourceX, sourceY) and the induced point, ordered from the source; the
// source's own strip (excludedSourceTurn, for a real turn) and the induced point's own strip (excludedInducedTurn)
// never count.
std::vector<uint32_t> strips_between(const std::vector<ScreeningStrip>& strips, double sourceX, double sourceY, double pointX, double pointY,
                                     std::optional<int64_t> excludedSourceTurn, std::optional<int64_t> excludedInducedTurn);

// A flat conductor in a round-post window (ABT #3634): the ring's curvature part (the ring minus MKF's planar line
// current), summed over the conductor's rectangle (half sides halfWidth, halfHeight, turned by angle) cut into pieces
// no longer than a tenth of its radius. Throws if the rectangle reaches the axis.
std::pair<double, double> axisymmetric_rectangle_curvature_field(double current, double ringRadius, double ringHeight, double halfWidth,
                                                                 double halfHeight, double angle, double pointX, double pointY);

class MagneticFieldStrengthModel {
    public:
        std::vector<Wire> _wirePerWinding;
        std::vector<double> _wireMaxOuterWidth;  // Precomputed for performance
        std::vector<double> _wireMaxOuterHeight; // Precomputed for performance
        // ABT #376: winding breadth b — the window dimension PARALLEL to the layers, over which
        // Dowell's one-dimensional field is assumed uniform (H = enclosed MMF / b). Only the
        // Dowell model reads it; the point-to-point models derive everything from the two points.
        double _windingWindowBreadth = 0;
        // A round-post window on the neutral path (AxisymmetricWindow::applies): every conductor is a ring about the
        // post's axis, x read as the radius and y as the height. Only BINNS_LAWRENSON reads it.
        std::optional<AxisymmetricWindow> _axisymmetricWindow;
        virtual ComplexFieldPoint get_magnetic_field_strength_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex = std::nullopt) = 0;
        // (Hx, Hy) only: the point-pair sum calls this for every inducing/induced pair, and building a
        // ComplexFieldPoint (a heap-allocated point copy) per pair dominated its cost.
        virtual std::pair<double, double> get_magnetic_field_strength_components_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex = std::nullopt) {
            auto complexFieldPoint = get_magnetic_field_strength_between_two_points(inducingFieldPoint, inducedFieldPoint, inducingWireIndex);
            return {complexFieldPoint.get_real(), complexFieldPoint.get_imaginary()};
        }
};

class MagneticFieldStrengthFringingEffectModel {
    public:
        virtual ~MagneticFieldStrengthFringingEffectModel() = default;
        virtual FieldPoint get_equivalent_inducing_point_for_gap(CoreGap gap, double magneticFieldStrengthGap) = 0;
        virtual ComplexFieldPoint get_magnetic_field_strength_between_gap_and_point(CoreGap gap, double magneticFieldStrengthGap, FieldPoint inducedFieldPoint) = 0;

        // A WINDOW-BOUNDARY model (ABT #1304) places the magnetic circuit's MMF drops on the winding-window boundary
        // instead of evaluating gaps one by one. Its sources are only consistent with a conductor field built the same
        // way -- one point per turn with the complete-cell image lattice, a turn's own images counted -- and
        // MagneticField builds it so when this returns true.
        virtual bool is_window_boundary_model() const { return false; }
        virtual void setup_window_boundary([[maybe_unused]] Magnetic magnetic, [[maybe_unused]] std::optional<OperatingPoint> operatingPoint) {
            throw ModelNotAvailableException("This fringing effect model has no window-boundary sources");
        }
        // Field at (x, y) of the boundary sources for a net winding MMF of netAmpereTurns, Binns-Lawrenson sign convention.
        virtual std::pair<double, double> get_window_boundary_field([[maybe_unused]] double pointX, [[maybe_unused]] double pointY,
                                                                    [[maybe_unused]] double netAmpereTurns) const {
            throw ModelNotAvailableException("This fringing effect model has no window-boundary sources");
        }
        // Multi-window cores (ABT #2267): the boundary sources' field at (x, y) per ampere of each winding's current, from
        // the walls of the window that contains the point (zero outside every window). Single-window cores use the net form.
        virtual bool is_multi_window() const { return false; }
        virtual std::vector<std::pair<double, double>> get_window_boundary_field_per_winding([[maybe_unused]] double pointX, [[maybe_unused]] double pointY) const {
            throw ModelNotAvailableException("This fringing effect model has no multi-window boundary sources");
        }
        // The window containing (x, y), if any, and per window and winding the current the walls return per ampere of
        // that winding (minus the sum of its unimaged sheets there): the field step scales each winding's sheets so that
        // they return what its conductors really enclose in each window.
        virtual std::optional<size_t> get_window_of_point([[maybe_unused]] double pointX, [[maybe_unused]] double pointY) const {
            throw ModelNotAvailableException("This fringing effect model has no multi-window boundary sources");
        }
        virtual std::vector<std::pair<double, double>> get_window_boundary_field_screened_per_winding([[maybe_unused]] double pointX, [[maybe_unused]] double pointY,
                                                                                                  [[maybe_unused]] const std::vector<ScreeningStrip>& strips,
                                                                                                  [[maybe_unused]] std::optional<int64_t> inducedTurn,
                                                                                                  [[maybe_unused]] std::vector<ScreenedFieldSum>& screened) const {
            throw ModelNotAvailableException("This fringing effect model has no multi-window boundary sources");
        }
        virtual const std::vector<std::vector<double>>& get_returned_current_per_window_per_winding() const {
            throw ModelNotAvailableException("This fringing effect model has no multi-window boundary sources");
        }
        // The same field per unit net MMF, split by the foil strips it crosses on its way to (x, y) (ABT #1645): returns
        // the part that crosses none and appends the screened parts to `screened`, grouped by the strips they cross.
        virtual std::pair<double, double> get_window_boundary_field_screened([[maybe_unused]] double pointX, [[maybe_unused]] double pointY,
                                                                             [[maybe_unused]] const std::vector<ScreeningStrip>& strips,
                                                                             [[maybe_unused]] std::optional<int64_t> inducedTurn,
                                                                             [[maybe_unused]] std::vector<ScreenedFieldSum>& screened) const {
            throw ModelNotAvailableException("This fringing effect model has no window-boundary sources");
        }
};

// ABT #1314: the physical current split between the parallels of each winding. The parallels of a winding are strands
// connected at both ends: every strand of a winding sees the same terminal voltage and the strand currents sum to the
// winding's current. A strand runs through all the turns of its parallel in series, so its voltage is the sum over its
// turn crossings of (R_t I + j w l_t A_t), A_t the 2D vector potential at crossing t (per unit length, averaged over the
// conductor's section) from every conductor, its core images and the window-wall sources that return the net MMF.
// Solved per harmonic as one small dense complex system; DC splits by resistance (WindingOhmicLosses) as before.
//
// Which model splits a magnetic's parallels is chosen per geometry by MagneticField::parallel_current_split_model:
//  - NEUTRAL_WINDOW_IMPEDANCE: the strand impedance system above. Its strand inductance needs the neutral window frame
//    (core image lattice + MMF_BOUNDARY window-wall sources), which exists for single-window, non-toroidal cores whose
//    turns cross the section once.
//  - RING_IMPEDANCE: the same strand impedance system on a toroid, in the ring's own frame. Each turn crosses the section
//    twice (the bore crossing and its return outside the ring, opposite currents), and each crossing is a conductor of
//    its own: its own longitudinal field over its half of the turn length, the two in series in the strand. The ferrite
//    (mu -> inf) splits the plane into the bore and the outside: a crossing acts in its own region with its Kelvin image
//    in the near wall, and a bore crossing is seen outside as a line current at the centre (CoilMesherCenterModel's
//    toroid construction, the field step's own). The flux in the ferrite, linked by every turn alike, is left out.
//  - RESISTIVE: every harmonic splits between the parallels by their DC conductance (series turn resistance plus the
//    connection resistance), exactly the DC split, with no inductive term. Chosen deliberately (Alf, 2026-10-11, ABT
//    #1759) for the geometries that have no window frame yet: multi-window cores (#1768) and turns with
//    additionalCoordinates off a toroid (#1769). It ignores the proximity-driven redistribution between parallels, so
//    it understates the AC losses of parallels that see different fields; those tickets carry the real AC split.
//  - EQUAL: every parallel carries I_w / N_parallels at every harmonic, whatever its resistance or position: the drive of
//    OMFEM's magnetostatic leakage solve, which spreads each turn's current uniformly over its parallels. Never chosen
//    by geometry; the leakage inductance asks for it (Alf, 2026-11-09), so that leakage is the field of the turns'
//    nominal currents, not of a frequency-dependent redistribution between parallels.
enum class ParallelCurrentSplitModel {
    NEUTRAL_WINDOW_IMPEDANCE,
    RING_IMPEDANCE,
    RESISTIVE,
    EQUAL
};

// A flat turn resolved across its width (the screened width-cell model): the conductor is cut into full-thickness cells
// along its wide axis, each carrying its own current, and each cell's slab reaction to the field along its faces is a
// pair of face sheets (see calculate_parallel_current_split). The end cells are exactly one thickness wide: the end
// faces carry a current that does not shrink with the cell, and its loss is booked over the cell's width.
struct FlatTurnCells {
    size_t turnIndex = 0;
    // Which crossing of the turn: 0 at its coordinates, 1 at its return crossing (a toroid's turn outside the ring).
    size_t crossing = 0;
    // The conductor's frame: its local axes are the window frame's turned by `angle` (radians). 0 in a window frame, where
    // the turn's quarter-turn rotations are folded into wideAlongX; a toroid's turn lies radially at its rotation.
    double angle = 0;
    // The wide axis of the section in the conductor's frame: its local x, or its local y.
    bool wideAlongX = true;
    // Conducting thickness (thin axis) and width (wide axis).
    double thickness = 0;
    double width = 0;
    // The radius of the conductor's edges (MAS edgeRadius of a rectangular wire; 0 for a sharp-edged conductor). The
    // end pieces follow the rounded outline: within edgeRadius of an end the conductor is thinner.
    double edgeRadius = 0;
    // Per end (start, stop of the wide axis): within gapEndFinePiecesInThicknesses of a gap mouth, so its pieces start at
    // one edge cell instead of endPieceFirstHeightInEdgeCells.
    bool startNearGap = false;
    bool stopNearGap = false;
    // The conducting area the cells hold (sum of width times height): the cells share the turn's DC resistance by it.
    double cellArea = 0;
    // The crossing's centre, in the window frame.
    double centreX = 0;
    double centreY = 0;
    // Per cell, in order along the wide axis: its centre's coordinate on that axis of the conductor's frame (the window
    // frame's point turned by -angle) and its width.
    std::vector<double> cellCentres;
    std::vector<double> cellWidths;
    // Per cell, across the thickness: its centre's offset from the conductor's centre line (along the thin axis, in the
    // conductor's frame) and its height. A full-thickness cell has offset 0 and height = thickness. The cells near the
    // conductor's ends no wider than a skin depth are cut into pieces across the thickness (endPieceHeights): there the
    // current runs down the end face and round its corners, which a full-thickness cell cannot hold (ABT #2528).
    std::vector<double> cellOffsets;
    std::vector<double> cellHeights;
    // Per cell, whether its slab reaction is the face-sheet pair (see calculate_parallel_current_split): true for a
    // full-thickness cell, false for a piece, whose current and its neighbours' already resolve the thickness.
    std::vector<bool> cellScreened;
    // Per cell, its own length over the turn's: every loss of the cell (its DC share, its slab and end terms) is booked over
    // its own length, not the turn's (WindingOhmicLosses::calculate_band_length: the cell between the offsets u0 and u1
    // outwards of the turn's centre line, away from its column, is a ring as long as 2 pi (u1 - u0) / ln((L + 2 pi u1) /
    // (L + 2 pi u0)), whatever the column's shape). Cells cut across the window's y all span the conductor's x, so each is as
    // long as the conductor. 1 on a toroid (calculate_turn_conductor_length leaves its flat conductors at the turn's length)
    // and for a turn of zero length (no loop: it books nothing).
    std::vector<double> cellLengthRatios;
    // The conductor's own length over the turn's (WindingOhmicLosses::calculate_turn_conductor_length): the length its DC
    // and skin losses are booked over. The cells' lengths combine to it as their conductances do.
    double conductorLengthRatio = 0;
    // The cuts: the end cells and every cell from the ends inwards are edgeCellWidth wide for endCellCount cells, then
    // each grows by cellGrowth up to maximumCellWidthInThicknesses thicknesses. The innermost remainder joins the last cell
    // when it is under half of it. Fixed geometry, the same at every harmonic of a band. edgeCellWidth is one thickness, or half a
    // skin depth at its band of harmonics (harmonicBandRatio) when that is less (ABT #2384, Alf 2026-11-20, "find a converging
    // kernel"): the current a field perpendicular to the conductor drives peaks within a skin depth of its ends, and the
    // cells must resolve it. On the multi-window E 42 primary (0.8 mm bars, 3.9 skin depths at 100 kHz) the loss stops
    // moving at a quarter skin depth; half a skin depth is within 3 % of that at about 2.5x the cost of one thickness.
    static constexpr size_t endCellCount = 3;
    // x2 (Alf 2026-11-06, within 3 % of the full model): against x1.4 the planar OMFEM fixtures move at most 0.63 % and the
    // planar adviser candidates 0.08 %. The end cells are the physics (one end cell, or end cells 2t wide, move Sixteen by
    // 11-43 %) and stay as they are.
    static constexpr double cellGrowth = 2.0;
    // The harmonics are cut in bands (ABT #2594): sorted by frequency, a band takes every harmonic up to this ratio above its
    // lowest, and its cells are cut for the skin depth at the geometric mean of its lowest and highest harmonic. So a
    // harmonic's cells follow its own frequency (its edge cell is within 2^(1/8), 9 %, of a quarter of its skin depth),
    // whatever the operating point's fundamental: an 18 kHz ripple on a 60 Hz line choke was priced on cells cut for 60 Hz
    // (prox 2.6x the cells cut for 18 kHz on one tone), and a lone harmonic is cut exactly as it was.
    static constexpr double harmonicBandRatio = std::numbers::sqrt2;
    // A band of harmonics whose weighed AC loss (squared current times the square root of its cut frequency) is under this
    // share of the heaviest band's is solved with the band below it, on that band's cut: a band costs one split solve on
    // its own cells, and on the WASM build (one thread) the bands' solves are most of a line choke's simulation.
    // 1e-1 (Alf 2026-12-29, ABT #4191; 1e-2 before): on nine flat-wire designs against every harmonic on its own cells the
    // winding loss is within 0.15 % and the worst turn within 0.76 % (0.22 % and 0.77 % at 1e-2), at half the work.
    static constexpr double negligibleBandLossRatio = 1e-1;
    static constexpr double maximumCellWidthInThicknesses = 10;
    // A point's coordinate along the wide axis of the conductor's frame.
    double along(double x, double y) const;
    // The window-frame position of the point at `along` on the wide axis, on the crossing's centre line.
    std::pair<double, double> position(double alongCoordinate) const;
    // Relative accuracy of the split's compressed operators and of its iterative solve. 1e-4 (Alf 2026-11-06, up to 3 %
    // allowed against the full model): on the planar adviser candidates and the planar OMFEM fixtures the total loss moves
    // under 0.03 % from 1e-10 and the solve is ~1.4x faster (sweep in .mkf-triage-runs/wlfem/speed).
    static constexpr double operatorTolerance = 1e-4;
    // A flat turn is resolved when its wide side is at least this many thicknesses: every rectangular, foil and planar
    // turn (Alf 2026-11-21). The threshold was 4, which left every catalogue rectangular wire (2-3.5:1) on the closed-form
    // MARTINEZ path. That path misreads a column of bars stacked along the field: at a few skin depths the bars expel the
    // field normal to their wide faces and its flux crosses between them along those faces, which only the cells
    // resolve. On the catalogue FEM sweep (40 random catalogue designs against 2-D OMFEM, 2026-11-21) the winding
    // R_ac/R_dc mean error fell from 13.4 % to 7.1 % and 93 % of windings now land within 20 % (rectangular wire 21.9 %
    // to 10.7 %, 0.4-0.85x low before). Its runtime, timed in-process on the same designs (200 kHz, 2026-11-22): 23x the
    // 4:1 threshold's per evaluation on the coils with rectangular wire, up to 47x (0.02 s to 1.0 s on 28 + 19 bars of an
    // ETD 49). In the adviser cases timed, 1.0x with the default settings (they evaluate no such wire) and up to 6.1x
    // restricted to rectangular wire.
    static constexpr double minimumAspectRatio = 1;
    // The face sheets' own thickness, in conductor thicknesses (a sheet is a thin uniform rectangle inside the face).
    static constexpr double faceSheetThicknessInThicknesses = 1.0 / 20;
    // The cell cuts of a conductor of this width and thickness: cell widths in order along the wide axis.
    static std::vector<double> calculate_cell_widths(double width, double thickness, double edgeCellWidth);
    // The pieces an end cell is cut into across the thickness, from one face to the other: from each face edgeCellWidth,
    // edgeCellWidth, then each cellGrowth times the last, the same grading as the cells along the width; the middle piece
    // takes the rest (joined to its neighbour when under half of it). Empty when the thickness is not over two edge cells
    // (one skin depth at the band): a full-thickness cell then holds the current across it.
    static std::vector<double> calculate_end_piece_heights(double thickness, double edgeCellWidth);
    // The cells cut into pieces: from each end inwards, every cell no wider than endPieceWidthInEdgeCells edge cells (one
    // skin depth at the band), up to the first wider one. Wider cells keep the slab's face profile across their width.
    static constexpr double endPieceWidthInEdgeCells = 4;
    // The first piece from each face, in edge cells: two (half a skin depth at the band). Against 2-D OMFEM with the
    // wires' real rounded edges (51 catalogue designs, 2026-11-25) the winding R_ac/R_dc mean error is 6.2 % with this and
    // the gap rule below, 6.2 % with first pieces of one edge cell and 6.6 % at an eighth of a skin depth. Timed in-process
    // against the earlier model at the same load: 2.97x its runtime (median) with this, 4.09x with one edge cell.
    static constexpr double endPieceFirstHeightInEdgeCells = 2;
    // An end this many thicknesses from a gap mouth keeps first pieces of one edge cell: the fringing field there needs them.
    static constexpr double gapEndFinePiecesInThicknesses = 2;
    // Cuts every end cell of `flat` (its columns already set: cellCentres, cellWidths, cellLengthRatios, all with offset 0
    // and full height) into its pieces, keeping the column order along the width and the pieces in order across it.
    static void cut_end_cells_into_pieces(FlatTurnCells& flat, double edgeCellWidth);
    // The conductor's mean half-thickness over [nearEnd, farEnd], distances from its nearest end, with rounded edges of
    // radius edgeRadius.
    static double calculate_mean_half_thickness(double thickness, double edgeRadius, double nearEnd, double farEnd);
    // A gap mouth on its column face, in the window frame: the face's x and the gap's extent y0..y1.
    struct GapMouth {
        double x = 0;
        double y0 = 0;
        double y1 = 0;
    };
    // Cuts beside a gap: the field leaving a gap mouth varies over the distance from it, so every cell is halved until it
    // is no wider than gapRefinementMinimumInThicknesses thicknesses or gapRefinementInDistances times the distance from
    // the nearest mouth to its nearest point, whichever is larger. Edge grading alone left 2 mm cells opposite a 1 mm gap
    // on 0.2 mm foil: the gap-side foil read 0.32x OMFEM, 1.12x with these cuts (E42 foil stacks, Alf 2026-11-07). Cells
    // far from every mouth are not touched.
    static constexpr double gapRefinementInDistances = 1.0;
    // The floor of those cuts. Beside a 1 mm gap the cells stop at the distance before they reach any floor, but a foil
    // 0.115 mm from a 5 um residual gap concentrates its current within that distance: on the ungapped E 42 foil stack the
    // column-side foil reads 0.71x 2D OMFEM at 500 kHz with a floor of one thickness, 0.83x at half a thickness, and
    // 0.84x at 0.25 and 0.1 (the distance limit takes over), at 1.0, 1.5 and up to 14x the cost (2026-11-14).
    static constexpr double gapRefinementMinimumInThicknesses = 0.5;
    // `cellWidths` of the conductor whose wide axis starts at `start` (x when wideAlongX, else y), with `across` its
    // coordinate on the other axis, cut further beside the gap mouths.
    static std::vector<double> refine_cell_widths_near_gaps(const std::vector<double>& cellWidths, double start, double across, bool wideAlongX,
                                                            double thickness, const std::vector<GapMouth>& mouths);
    // Harmonics of the split solved by frequency interpolation (Alf 2026-11-07): the split is linear in the winding
    // currents and smooth in log f, so with more than this many harmonics per winding it solves each winding's unit current
    // at this many log-spaced frequencies spanning the harmonics and takes every harmonic's solution from a not-a-knot cubic
    // spline in log f, scaled by that harmonic's winding currents. Total loss moves ~1e-5 on the planar benchmark, the
    // split's solves drop from 64 to 16. 0 solves every harmonic directly. Thread-local so a test can compare both.
    static inline thread_local size_t frequencyInterpolationSamples = 8;
};

struct ParallelCurrentSplit {
    // The model that produced this split (see ParallelCurrentSplitModel).
    ParallelCurrentSplitModel model = ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE;
    // ABT #3578: EQUAL was requested together with resolved flat turns. Every parallel then carries exactly its winding's
    // current divided by the number of parallels (as EQUAL), while the resolved turns' cells share their turn's current by the
    // impedance of the geometry's frame (`model`, an impedance model): the leakage solve's split, which keeps the parallels
    // equal (Alf, 2026-11-09) and still solves a foil's induced current.
    bool equalParallels = false;
    // Whether the conductors were at the operating point's ambient temperature (every loss loop's first solve). No result
    // reads it: it only decides which operators are kept for a later solve (OperatorCache).
    bool solvedAtAmbient = true;
    // The flat turns resolved across their width, cut once per band of harmonics (empty when no turn is resolved): every
    // harmonic's cells are cut for its own skin depth (FlatTurnCells::harmonicBandRatio, ABT #2594), and
    // geometryPerFrequency names the cut each solved frequency was solved on. Every cut resolves the same turns in the same
    // order, so flatTurnPerTurn and returnFlatTurnPerTurn hold for all of them.
    std::vector<std::vector<FlatTurnCells>> flatTurnsPerGeometry;
    std::vector<size_t> geometryPerFrequency;
    bool has_flat_turns() const { return !flatTurnsPerGeometry.empty(); }
    // The cut a solved frequency (an index in `frequencies`) was solved on.
    const std::vector<FlatTurnCells>& flat_turns_at(size_t frequencyIndex) const;
    // The only cut of a split solved on one; throws when its harmonics were solved on several (cut_of_geometry).
    const std::vector<FlatTurnCells>& single_flat_turns() const;
    // This split's cut `geometry` as its only cut, without what was solved on it: no frequencies, no currents. The field
    // step reads those, one per harmonic and cell, off the whole split (ABT #4403).
    ParallelCurrentSplit cut_of_geometry(size_t geometry) const;
    // Per turn its index in each cut.
    std::vector<std::optional<size_t>> flatTurnPerTurn;
    // Per turn, the index in each cut of its return crossing's cells (empty when no resolved turn has a return crossing).
    std::vector<std::optional<size_t>> returnFlatTurnPerTurn;
    // Per solved frequency, per flat turn, per cell: the cell's current in the field frame (the winding's current
    // direction applied: the current that sources the field, along +z), the field along its faces at its centre from
    // everything but its own turn's face sheets (the external field of its slab), and the slab's reaction D = -g H w, which
    // its face sheets carry: -D on the face at the +normal side and +D on the other for a section wide along x, +D and
    // -D for one wide along y (normal = the thin axis, in the conductor's frame). g = (s - tanh s) / s,
    // s = (1 + j) t / (2 delta). The minus makes the sheets screen in the field kernels' sign convention.
    std::vector<std::vector<std::vector<std::complex<double>>>> cellCurrentPerFrequency;
    std::vector<std::vector<std::vector<std::complex<double>>>> cellFieldPerFrequency;
    std::vector<std::vector<std::vector<std::complex<double>>>> cellReactionPerFrequency;
    // ABT #2384: per solved frequency, the currents the width cells and their face sheets drive on the gap slots' correction
    // sheets (one per piece of every mouth, in the field step's SlotCorrection order). Empty when the frame resolves no slot.
    std::vector<std::vector<std::complex<double>>> slotPieceCurrentFromCellsPerFrequency;
    // The harmonics solved, as frequencies k f_excitation (k >= 1, ascending), and per harmonic every frequency the
    // windings' harmonics lists give it (a list built from a waveform's own time span can differ from k f_excitation).
    std::vector<double> frequencies;
    std::vector<std::vector<double>> listedFrequenciesPerFrequency;
    // Per solved frequency, per turn: the complex peak current of the turn's strand, MAS current frame (into the dot),
    // phases referred to the gauge winding as CoilMesher::calculate_current_phase_per_winding does.
    std::vector<std::vector<std::complex<double>>> currentPerTurnPerFrequency;
    // Per solved frequency, per winding: the winding's complex peak current (amplitude x exp(j phase)).
    std::vector<std::vector<std::complex<double>>> currentPerWindingPerFrequency;
    // Per solved frequency, per winding: the winding lists this harmonic but it is zero both in its list and in its
    // waveform (WaveformProcessor::is_zero_harmonic, ABT #1880). Its current is the zero phasor, and so is every strand's.
    std::vector<std::vector<bool>> zeroHarmonicPerWindingPerFrequency;
    // The strand (winding, parallel) of every turn, numbered 0 .. numberStrands - 1, and the winding of every strand.
    std::vector<size_t> strandPerTurn;
    std::vector<size_t> windingPerStrand;
    // The index in `frequencies` of a harmonic frequency, solved or listed; throws when it was not solved.
    size_t frequency_index(double frequency) const;
    // The same, empty when the harmonic was not solved.
    std::optional<size_t> find_frequency_index(double frequency) const;
    // How many times find_frequency_index searched on this thread: a cost count for the tests (ABT #2124).
    static size_t get_frequency_searches();
};

class MagneticField {
    private:
        // ABT #2594: the band of harmonics a split is solved for, and the frequency its flat turns' cells are cut for
        // (FlatTurnCells::harmonicBandRatio): the harmonics at frequencies in (lowerBound, upperBound].
        struct FlatCellBand {
            double cutFrequency;
            double lowerBound;
            double upperBound;
        };
        static std::optional<ParallelCurrentSplit> calculate_parallel_current_split_in_band(Magnetic magnetic, OperatingPoint operatingPoint, double temperature,
                                                                                            std::optional<std::vector<int8_t>> customCurrentDirectionPerWinding,
                                                                                            std::optional<std::vector<bool>> resolveFlatTurnsPerWinding,
                                                                                            std::optional<ParallelCurrentSplitModel> requestedModel,
                                                                                            const std::optional<FlatCellBand>& band);
        // While the field step evaluates one cut of a split cut in bands (calculate_magnetic_field_strength_field): the
        // whole split and the cut. Only the harmonics solved on that cut are evaluated (those the split did not solve, on
        // the first cut).
        const ParallelCurrentSplit* _bandedSplit = nullptr;
        size_t _bandedGeometry = 0;
    protected:
        MagneticFieldStrengthModels _magneticFieldStrengthModel;
        MagneticFieldStrengthFringingEffectModels _magneticFieldStrengthFringingEffectModel;
        std::shared_ptr<MagneticFieldStrengthModel>  _model;
        std::shared_ptr<MagneticFieldStrengthFringingEffectModel>  _fringingEffectModel;
        // ABT #2267: the solid round turns' eddy reaction (their induced dipoles) in the field. On for the field at the
        // conductors (losses, the Painter); off for a magnetostatic quantity such as the leakage inductance, defined by
        // the turns' nominal currents alone.
        bool _includeRoundTurnEddyReaction = true;
        // ABT #3563: the foil turns' eddy reaction (ScreeningStrip, ABT #1645) in the field. On and off with the round
        // turns' above, for the same reasons. The strip factor is built for the field AT a conductor behind the foil: it
        // scales each source's contribution by itself, so contributions that cancel across an unscreened window no longer
        // do, and the window's stored energy cannot be integrated from it.
        bool _includeFoilEddyReaction = true;
        // ABT #2758: return the window's net ampere-turns on its walls. The conductors' image lattice (CENTER mesher,
        // complete cells) cannot hold a net current: Ampere round the window would need H inside the mu -> inf walls, and
        // the truncated lattice sums to a spurious field that depends on where the lattice is cut (it is centred on the
        // window's corner, so a winding driven alone read one self-leakage at the bottom of the window and another at the
        // top). In the real core the net MMF drops across the gaps and along the ferrite; these are the wall sources
        // CoilMesher::generate_window_wall_sheets puts there (each gap's share across its mouth, the ferrite's along the
        // walls), imaged in the conductors' own lattice, so every cell is neutral. Zero net ampere-turns add nothing.
        // Single rectangular windows only, with any fringing model but a window-boundary one (which already does this).
        bool _returnNetMmfOnWindowWalls = false;
    public:
        // The unscreened wall field per unit net ampere-turn at each field point: geometry only, so the excitations of
        // one leakage matrix share it (each would otherwise sum the thousands of imaged wall pieces at every point
        // again). It is valid for the wall sheets it was built from: a solve whose sheets differ in any bit clears it.
        // The wall field of one set of sheets, split for speed: the sheets near the window (on its walls and just
        // across them) are evaluated at each point through a multipole tree (exact sheets wherever the point is close);
        // the field of the far images (thousands of pieces) is smooth in the window, so it is evaluated once at a tensor
        // grid of Chebyshev points over the window and interpolated (degree per axis set by the nearest far source, for
        // an interpolation error below 1e-10 of a source's field). Against the exact sum of every piece the inductance
        // matrix moves by under 1e-8.
        struct WindowWallField {
            std::vector<WindowWallSheet> sheets;
            // The near sheets in a binary tree of boxes: a point far enough from a box takes the box's multipole
            // expansion, a point close to it opens the box, down to a few sheets summed exactly. nearTree[0] is the
            // root; empty when no sheet is near.
            struct NearTreeNode {
                double centreX = 0, centreY = 0, radius = 0;
                std::vector<std::complex<double>> moments;
                int low = -1, high = -1;
                std::vector<WindowWallSheet> sheets;  // leaves only
            };
            std::vector<NearTreeNode> nearTree;
            double x0 = 0, x1 = 0, y0 = 0, y1 = 0;
            std::vector<double> nodeX, nodeY;
            std::vector<double> farFieldX, farFieldY;  // [i * nodeY.size() + j] at (nodeX[i], nodeY[j])
        };
        struct WindowWallFieldCache {
            std::mutex mutex;
            std::shared_ptr<const WindowWallField> field;
            std::map<std::pair<double, double>, std::pair<double, double>> fieldPerPoint;
        };
    private:
        std::shared_ptr<WindowWallFieldCache> _windowWallFieldCache;
    public:
        void set_window_wall_field_cache(std::shared_ptr<WindowWallFieldCache> cache) { _windowWallFieldCache = std::move(cache); }
        void set_include_round_turn_eddy_reaction(bool value) { _includeRoundTurnEddyReaction = value; }
        void set_include_foil_eddy_reaction(bool value) { _includeFoilEddyReaction = value; }
        void set_return_net_mmf_on_window_walls(bool value) { _returnNetMmfOnWindowWalls = value; }
        std::vector<Wire> _wirePerWinding;
        std::vector<double> _wireMaxOuterWidth;  // Precomputed for performance
        std::vector<double> _wireMaxOuterHeight; // Precomputed for performance

        MagneticField(MagneticFieldStrengthModels magneticFieldStrengthModel = Defaults().magneticFieldStrengthModelDefault,
                      MagneticFieldStrengthFringingEffectModels magneticFieldStrengthFringingEffectModel = Defaults().magneticFieldStrengthFringingEffectModelDefault) {
            _magneticFieldStrengthModel = magneticFieldStrengthModel;
            _magneticFieldStrengthFringingEffectModel = magneticFieldStrengthFringingEffectModel;
            _model = factory(_magneticFieldStrengthModel);
            _fringingEffectModel = factory(_magneticFieldStrengthFringingEffectModel);
        }

        // frequency: the excitation's, so a magnetizing current given on a closed axis ([t0, t0 + T])
        // is told from a sampled open one when it is compressed (ABT #1467).
        static SignalDescriptor calculate_magnetic_flux(SignalDescriptor magnetizingCurrent,
                                                        double reluctance,
                                                        double numberTurns,
                                                        double frequency);
        static SignalDescriptor calculate_magnetic_flux_density(const SignalDescriptor& magneticFlux,
                                                                double area);
        static SignalDescriptor calculate_magnetic_field_strength(const SignalDescriptor& magneticFluxDensity,
                                                                    double initialPermeability);

        // Returns the in-phase field (inherited field_per_frequency, what every earlier reader
        // used) AND the quadrature field (see WindingWindowMagneticStrengthFieldPhasorOutput).
        // Default current directions follow the MAS excitation convention by isolation side
        // (CoilMesher::calculate_current_direction_per_winding); a custom vector overrides
        // them. Phases always come from the windings' current waveforms.
        WindingWindowMagneticStrengthFieldPhasorOutput calculate_magnetic_field_strength_field(OperatingPoint operatingPoint, Magnetic magnetic, const std::optional<Field>& externalInducedField = std::nullopt, const std::optional<std::vector<int8_t>>& customCurrentDirectionPerWinding = std::nullopt, std::optional<CoilMesherModels> coilMesherModel = std::nullopt, const std::optional<ParallelCurrentSplit>& givenParallelCurrentSplit = std::nullopt);

        static std::shared_ptr<MagneticFieldStrengthFringingEffectModel> factory(MagneticFieldStrengthFringingEffectModels modelName);
        static std::shared_ptr<MagneticFieldStrengthModel> factory(MagneticFieldStrengthModels modelName);
        static std::shared_ptr<MagneticFieldStrengthModel> factory();

        // The turn-field sums kept between calls (Settings::magnetic_field_turn_sums_cache_bytes):
        // how often a mesh was found, how often it was summed afresh, and what is held now.
        struct TurnSumsCacheStatistics {
            size_t hits = 0;
            size_t misses = 0;
            size_t entries = 0;
            size_t bytes = 0;
        };
        // ABT #1314: the split of every winding's harmonic currents between its parallels (see ParallelCurrentSplit), at the
        // conductors' temperature, by the model parallel_current_split_model chooses for the magnetic. Empty when no
        // winding has more than one parallel.
        // resolveFlatTurnsPerWinding: per winding, whether its flat turns (rectangular or planar, wide side at least
        // FlatTurnCells::minimumAspectRatio thicknesses; axis-aligned in a window) are resolved across their width
        // (FlatTurnCells). Only the impedance frames can (NEUTRAL_WINDOW_IMPEDANCE, RING_IMPEDANCE); the split then exists
        // even without parallels.
        // requestedModel: a model asked for instead of the geometry's (only EQUAL, which every geometry has). EQUAL with flat
        // turns to resolve keeps every parallel at its share of the winding's current and solves the cells in the geometry's
        // impedance frame (ParallelCurrentSplit::equalParallels); a geometry without one cannot resolve them and throws.
        static std::optional<ParallelCurrentSplit> calculate_parallel_current_split(Magnetic magnetic, OperatingPoint operatingPoint, double temperature,
                                                                                    std::optional<std::vector<int8_t>> customCurrentDirectionPerWinding = std::nullopt,
                                                                                    std::optional<std::vector<bool>> resolveFlatTurnsPerWinding = std::nullopt,
                                                                                    std::optional<ParallelCurrentSplitModel> requestedModel = std::nullopt);
        // ABT #1759: the parallel current split model for this magnetic's geometry: RING_IMPEDANCE for toroids, RESISTIVE
        // for multi-window cores and turns with additionalCoordinates off a toroid (no window frame),
        // NEUTRAL_WINDOW_IMPEDANCE otherwise.
        static ParallelCurrentSplitModel parallel_current_split_model(const Magnetic& magnetic);
        // ABT #3691: the split's cell operators shared across calls and threads (keyed by every input they are computed from):
        // how many builds found theirs there, and how many built them (counts since the process started).
        struct SplitOperatorsCacheStatistics {
            size_t hits = 0;
            size_t misses = 0;
        };
        static SplitOperatorsCacheStatistics get_split_operators_cache_statistics();
    // Empties the shared cache of split operators (ABT #3691), so that a test starts from no design built before it.
    static void clear_split_operators_cache();
        static TurnSumsCacheStatistics get_turn_sums_cache_statistics();
        static void clear_turn_sums_cache();
};



// Based on Effects of eddy currents in transformer windings by P. L. Dowell.
// https://sci-hub.st/10.1049/piee.1966.0236
//
// ABT #376: Dowell is a ONE-DIMENSIONAL model and does not fit the point-to-point interface the
// way Lammeraner or Binns-Lawrenson do — there is no "field of one conductor at a point" in his
// formulation. He assumes the layers span the whole winding breadth b, so the field is parallel
// to the layers, uniform along them, and set purely by the MMF enclosed between the point and
// the zero-field boundary: H = (enclosed ampere-turns) / b. Expressed per inducing conductor
// that is exactly the MMF staircase — each conductor adds its own I/b to every point on ONE
// side of it and nothing on the other — which is what this implementation returns, so summing
// over conductors reproduces Dowell's staircase exactly.
//
// The consequence is worth stating: unlike the 2-D models this one has NO distance dependence,
// so it does not resolve fringing near a gap, and its accuracy relies on the layers being long
// against the window (Dowell's own assumption). It is the right model for a classic layered
// transformer window and the wrong one for a gapped inductor.
class MagneticFieldStrengthDowellModel : public MagneticFieldStrengthModel {
    public:
        std::string methodName = "Dowell";
        ComplexFieldPoint get_magnetic_field_strength_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex = std::nullopt);
};



// Based on Analysis and Computation of Electric and Magnetic Field Problems By Kenneth John Binns and P. J. Lawrenson
// https://library.lol/main/78A1F466FA9F3EFBCB6165283FC346B6
// Equation 3.34 and 5.4
class MagneticFieldStrengthBinnsLawrensonModel : public MagneticFieldStrengthModel {
    public:
        std::string methodName = "BinnsLawrenson";
        ComplexFieldPoint get_magnetic_field_strength_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex = std::nullopt);
        std::pair<double, double> get_magnetic_field_strength_components_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex = std::nullopt) override;
};


// Based on Eddy currents by Jiří Lammeraner
// https://archive.org/details/eddycurrents0000lamm
class MagneticFieldStrengthLammeranerModel : public MagneticFieldStrengthModel {
    public:
        std::string methodName = "Lammeraner";
        ComplexFieldPoint get_magnetic_field_strength_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex = std::nullopt);
        std::pair<double, double> get_magnetic_field_strength_components_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex = std::nullopt) override;
};


// Based on Fringing Field Formulas and Winding Loss Due to an Air Gap by Waseem A. Roshen
// https://sci-hub.st/10.1109/tmag.2007.898908
// https://sci-hub.st/10.1109/tmag.2008.2002302
class MagneticFieldStrengthRoshenModel : public MagneticFieldStrengthFringingEffectModel {
    public:
        std::string methodName = "Roshen";
        ComplexFieldPoint get_magnetic_field_strength_between_gap_and_point(CoreGap gap, double magneticFieldStrengthGap, FieldPoint inducedFieldPoint);
        FieldPoint get_equivalent_inducing_point_for_gap([[maybe_unused]]CoreGap gap, [[maybe_unused]]double magneticFieldStrengthGap) {
            throw std::runtime_error("Fringing field not implemented for this model");
        }
};


// Based on Induktivitäten in der Leistungselektronik: Spulen, Trafos und ihre parasitären Eigenschaften by Manfred Albach
// https://libgen.rocks/get.php?md5=94b7f2906f53602f19892d7f1dabd929&key=YMKCEJOWB653PYLL
// https://sci-hub.st/10.1109/tpel.2011.2143729
class MagneticFieldStrengthAlbachModel : public MagneticFieldStrengthFringingEffectModel {
    public:
        std::string methodName = "Albach";
        ComplexFieldPoint get_magnetic_field_strength_between_gap_and_point([[maybe_unused]]CoreGap gap, [[maybe_unused]]double magneticFieldStrengthGap, [[maybe_unused]]FieldPoint inducedFieldPoint) {
            throw std::runtime_error("Fringing field not implemented for this model");
        }
        FieldPoint get_equivalent_inducing_point_for_gap(CoreGap gap, double magneticFieldStrengthGap);
        // Albach's fitted polynomials are only valid for small xi = gapLength / columnDiameter
        // (the fitted denominator crosses zero at xi ~ 0.2755). Gaps outside this range are
        // routed through the Roshen conformal model by the field calculation instead of throwing.
        static bool is_gap_within_validity_range(CoreGap gap);
};

// ============================================================================
// SULLIVAN Fringing Field Model (2D Image Method / Biot-Savart)
// ============================================================================
/**
 * @brief Fringing field model based on the method of images (Biot-Savart approach)
 *
 * Based on the "shapeopt" MATLAB tool by C.R. Sullivan et al. at Dartmouth College.
 * Reference: http://thayer.dartmouth.edu/inductor
 *
 * Key publications:
 * - J. Hu, C.R. Sullivan, "Optimization of shapes for round-wire high-frequency
 *   gapped-inductor windings", IEEE IAS Annual Meeting, 1998
 * - C.R. Sullivan, "Optimal Choice for Number of Strands in a Litz-Wire
 *   Transformer Winding", IEEE Trans. Power Electron., 14(2), March 1999
 *
 * This model uses the 2D method of images to compute fringing magnetic field
 * strength (H) from an air gap. The gap MMF is modeled as distributed current
 * filaments across the gap width. Each filament is placed at the gap position
 * along with its image (reflected about the centerpost face), and these pairs
 * are replicated across image units of the winding window to enforce boundary
 * conditions imposed by the high-permeability core walls.
 *
 * The field is computed via 2D Biot-Savart superposition:
 *   B = (mu_0 * I) / (2*pi) * sum_images( (R - R_source) / |R - R_source|^2 )
 * converted to H = B / mu_0
 *
 * Unlike Roshen (closed-form) or Albach (equivalent current loop), this model
 * captures the effect of multiple reflections from all core walls, making it
 * more accurate for narrow winding windows or points close to core walls.
 */
class MagneticFieldStrengthSullivanModel : public MagneticFieldStrengthFringingEffectModel {
 public:
    std::string methodName = "Sullivan";

    /**
     * @brief Compute fringing H-field at an arbitrary point due to one gap
     *
     * Uses 2D Biot-Savart with method of images. The gap is subdivided into
     * _gapDivisions filaments, each replicated across (2*_imageUnitsX+1) x
     * (2*_imageUnitsY+1) image cells.
     *
     * @param gap                      CoreGap with coordinates, length, section_dimensions
     * @param magneticFieldStrengthGap Peak H in the gap (A/m), i.e. B_gap / mu_0
     * @param inducedFieldPoint        Point where the field is evaluated
     * @return ComplexFieldPoint with real = Hx (radial), imaginary = Hy (axial)
     */
    ComplexFieldPoint get_magnetic_field_strength_between_gap_and_point(
        CoreGap gap, double magneticFieldStrengthGap, FieldPoint inducedFieldPoint);

    /**
     * @brief Not used - Sullivan computes field directly, not via equivalent point
     */
    FieldPoint get_equivalent_inducing_point_for_gap(
        [[maybe_unused]] CoreGap gap, [[maybe_unused]] double magneticFieldStrengthGap) {
        throw std::runtime_error("Sullivan fringing model computes field directly, not via equivalent point");
    }

 private:
    /// Number of subdivisions of the gap length (higher = more accurate, slower)
    int _gapDivisions = 10;
    /// Number of image unit repetitions in the X direction (perpendicular to gap)
    int _imageUnitsX = 2;
    /// Number of image unit repetitions in the Y direction (parallel to gap)
    int _imageUnitsY = 2;
};

// MMF_BOUNDARY (ABT #1304): the winding-window field as a charge-neutral image problem.
//
// The image lattice of a single rectangular window mirrors every conductor in the four core walls, taken as mu -> inf.
// A winding with net ampere-turns NI then sits in a closed box that cannot hold net current (Ampere round the box would
// need H inside the walls), and a truncated lattice carries a spurious, nearly uniform field. In the real core the NI
// drops across the gaps and along the ferrite. This model puts exactly those drops on the window boundary as uniform
// current sheets returning -NI: each gap's share of the MMF (its reluctance over the core's total, MKF's own reluctance
// composition) across its slot mouth, and the ferrite's share along the four walls in proportion to length x H with
// H = B / mu. Sheets and conductors are imaged by the same complete-cell lattice, so every cell is neutral and the sum
// converges; the tangential field just inside each wall equals that wall's MMF density, as the wall boundary condition
// requires. No fitted constant: geometry and the reluctance model only.
//
// It generalises SULLIVAN (gap MMF as imaged filaments) to every MMF drop in the circuit, made consistent with the
// conductors' own lattice. Single rectangular windows with the pure 2-D BINNS_LAWRENSON kernel only: it throws for
// toroids, multi-window cores, LAMMERANER (its finite-length factor breaks the lattice's neutrality), DOWELL (1-D, no
// images), WANG (its own two-point mesh) and ALBACH. WindingLosses picks BINNS_LAWRENSON for it when the field model is
// chosen automatically.
class MagneticFieldStrengthMmfBoundaryModel : public MagneticFieldStrengthFringingEffectModel {
  private:
    std::vector<WindowWallSheet> _sheets;
    // ABT #1645: per sheet, its centre and the normalised moments <zeta^k> (k = 0, 2, ..., 12) of a uniform line source,
    // for the multipole form of calculate_sheet_field far from the sheet (see get_window_boundary_field).
    struct SheetMultipole {
        double centreX;
        double centreY;
        double farRadiusSquared;
        double momentRe[7];
        double momentIm[7];
    };
    std::vector<SheetMultipole> _sheetMultipoles;
    bool _isSetUp = false;
    // Multi-window cores (ABT #2267): the sheets carry their window and winding; the regions say which window a point is in.
    bool _multiWindow = false;
    std::vector<WindowRegion> _regions;
    size_t _numberWindings = 0;
    std::vector<std::vector<double>> _returnedCurrentPerWindowPerWinding;
    // One sheet's field at (x, y) for a current `scale` times its own (multipole form far from it).
    std::pair<double, double> sheet_field(size_t sheetIndex, double scale, double pointX, double pointY) const;
    // A round-post window (AxisymmetricWindow::applies): the MMF the gaps and the ferrite drop on the post face and
    // the outer wall is the boundary data of the window's correction field; the plates' share is rings on the plates.
    std::optional<AxisymmetricWindow> _axisymmetricWindow;
    AxisymmetricWindow::WallSources _axisymmetricWallSources;
  public:
    // One sheet with foil strips in the way of (x, y): taken out whole from `field` and put back piece by piece, each piece
    // unscreened into `field` or screened into `screened` under `windingIndex` (ABT #1645). Also used for the gap slots'
    // correction sheets (ABT #2384).
    static void screen_sheet(const WindowWallSheet& sheet, double pointX, double pointY, const std::vector<ScreeningStrip>& strips, std::optional<int64_t> inducedTurn,
                             size_t windingIndex, double& fieldX, double& fieldY, std::vector<ScreenedFieldSum>& screened);
    std::string methodName = "MmfBoundary";
    ComplexFieldPoint get_magnetic_field_strength_between_gap_and_point([[maybe_unused]] CoreGap gap, [[maybe_unused]] double magneticFieldStrengthGap,
                                                                        [[maybe_unused]] FieldPoint inducedFieldPoint) {
        throw ModelNotAvailableException("MMF_BOUNDARY is not a per-gap model: the ferrite carries part of the MMF; use get_window_boundary_field");
    }
    FieldPoint get_equivalent_inducing_point_for_gap([[maybe_unused]] CoreGap gap, [[maybe_unused]] double magneticFieldStrengthGap) {
        throw ModelNotAvailableException("MMF_BOUNDARY is not a per-gap model: the ferrite carries part of the MMF; use get_window_boundary_field");
    }
    bool is_window_boundary_model() const override { return true; }
    void setup_window_boundary(Magnetic magnetic, std::optional<OperatingPoint> operatingPoint) override;
    std::pair<double, double> get_window_boundary_field(double pointX, double pointY, double netAmpereTurns) const override;
    bool is_multi_window() const override { return _multiWindow; }
    std::vector<std::pair<double, double>> get_window_boundary_field_per_winding(double pointX, double pointY) const override;
    std::optional<size_t> get_window_of_point(double pointX, double pointY) const override;
    std::vector<std::pair<double, double>> get_window_boundary_field_screened_per_winding(double pointX, double pointY, const std::vector<ScreeningStrip>& strips,
                                                                                          std::optional<int64_t> inducedTurn, std::vector<ScreenedFieldSum>& screened) const override;
    const std::vector<std::vector<double>>& get_returned_current_per_window_per_winding() const override { return _returnedCurrentPerWindowPerWinding; }
    std::pair<double, double> get_window_boundary_field_screened(double pointX, double pointY, const std::vector<ScreeningStrip>& strips,
                                                                 std::optional<int64_t> inducedTurn, std::vector<ScreenedFieldSum>& screened) const override;
    // Closed-form field of one uniform sheet (see the definition), Binns-Lawrenson sign convention.
    static std::pair<double, double> calculate_sheet_field(const WindowWallSheet& sheet, double current, double pointX, double pointY);
};



// ============================================================================
// ALBACH H-Field Model (Air Coil / Biot-Savart approach)
// ============================================================================

/**
 * @brief Structure representing a turn's position for the ALBACH H-field model
 * 
 * For round wires: width and height should be 0 (point filament approximation)
 * For rectangular wires: width = radial extent, height = axial extent
 *   The current is assumed uniformly distributed across the cross-section
 *   and is modeled using filamentary subdivision (multiple circular filaments)
 */
struct AlbachTurnPosition {
    double r;           ///< Radial position of conductor center (m)
    double z;           ///< Axial position of conductor center (m)
    double current;     ///< Current amplitude (A)
    size_t turnIndex;   ///< Index in the coil's turn list
    
    // For rectangular wire support (set to 0 for round wires)
    double width = 0;   ///< Radial extent of conductor cross-section (m)
    double height = 0;  ///< Axial extent of conductor cross-section (m)
    
    // For frequency-dependent current distribution
    double skinDepth = 1e9;  ///< Skin depth at current frequency (m), large default = uniform distribution

    /// @brief Check if this turn represents a rectangular conductor
    bool isRectangular() const { return width > 1e-10 && height > 1e-10; }
};

/**
 * @brief Magnetic field strength model using air coil (Biot-Savart) approach
 * 
 * Based on M. Albach, "Two-dimensional calculation of winding losses in transformers",
 * PESC 2000.
 * 
 * This model computes the H-field contribution from TURNS only using the
 * analytical Biot-Savart formula with elliptic integrals for circular current
 * filaments. Gap fringing effects are handled separately by the fringing
 * effect models (ROSHEN or ALBACH fringing).
 */
class MagneticFieldStrengthAlbach2DModel : public MagneticFieldStrengthModel {
public:
    std::string methodName = "Albach";
    
    /**
     * @brief Calculate H field between inducing and induced points
     * 
     * This model calculates field from all turns at once via calculateTotalFieldAtPoint().
     * This per-turn-pair method should not be called and will throw an error.
     */
    ComplexFieldPoint get_magnetic_field_strength_between_two_points(
        const FieldPoint& inducingFieldPoint,
        const FieldPoint& inducedFieldPoint, 
        std::optional<size_t> inducingWireIndex = std::nullopt
    ) override;
    
    /**
     * @brief Set the turn positions for field calculation
     */
    void setTurns(const std::vector<AlbachTurnPosition>& turns) {
        _turns = turns;
    }
    
    /**
     * @brief Update turn currents for a specific harmonic
     * This allows reusing the setup with different current values
     */
    void updateTurnCurrents(const std::vector<double>& currents) {
        for (size_t i = 0; i < _turns.size() && i < currents.size(); ++i) {
            _turns[i].current = currents[i];
        }
    }

    /**
     * @brief Update skin depths for all turns based on frequency
     * 
     * At high frequency, current concentrates at conductor edges due to skin effect.
     * 
     * @param skinDepth Skin depth at current frequency (m)
     */
    void updateSkinDepths(double skinDepth) {
        for (auto& turn : _turns) {
            turn.skinDepth = skinDepth;
        }
    }
    
    /**
     * @brief Calculate total field at an induced point from all turns
     * This is more efficient than the per-turn-pair interface
     */
    ComplexFieldPoint calculateTotalFieldAtPoint(FieldPoint inducedFieldPoint);
    
    /**
     * @brief Setup the model from a Magnetic component
     * 
     * Extracts turn positions from the coil and sets up for field calculation.
     * 
     * @param magnetic The magnetic component (core + coil)
     * @param wirePerWinding Wire definitions for each winding
     */
    void setupFromMagnetic(Magnetic magnetic, const std::vector<Wire>& wirePerWinding);
    
private:
    std::vector<AlbachTurnPosition> _turns;
    
    /**
     * @brief Calculate H field at point (r, z) from all turns using Biot-Savart
     * 
     * @param r Radial coordinate of field point (m)
     * @param z Axial coordinate of field point (m)
     * @return pair<H_r, H_z> Magnetic field components in A/m
     */
    std::pair<double, double> calculateMagneticField(double r, double z) const;
};

// ============================================================================
// IMAGED_MMF_SHEETS: turns and gap MMF sheets imaged together (ABT #1409)
// ============================================================================
/**
 * @brief Window field of the turns and of every functional gap, imaged as one system.
 *
 * A gap in an otherwise high-permeability core is equivalent to a current sheet on the
 * leg face next to the window, carrying the MMF the gap absorbs and OPPOSING the winding
 * (Ampere around the window). Turns and gap sheets are placed in the same method-of-images
 * lattice the CoilMesher uses for the core walls, so the window carries ~no net current and
 * the lattice sum is the ideal-core window field. Away from the gap plane the two core
 * halves are equipotential and the field there collapses; it concentrates at the gap plane.
 * Free-space fringing kernels (Roshen) superposed on a separately computed turn field
 * cannot reproduce that, which is what read R_ac/R_dc 887 against 2D FEM's 268 on a stack
 * of flat turns beside 3.9 mm spacer gaps.
 *
 * Everything is closed form: a flat conductor (rectangular, foil, planar) is a uniform-
 * current rectangle, a round/litz turn a line current, a gap sheet a uniform line segment.
 * Gap MMF per unit magnetizing current: flux N/R_total (the reluctance model's total),
 * shared between lateral columns in proportion to their gap conductances, times the gap's
 * own reluctance. Only functional (subtractive/additive) gaps carry a sheet (ABT #832).
 *
 * The own turn is excluded at its own points (its field there is skin effect); its images
 * are kept, being the core's response. Scope: single-window, non-toroidal cores. Anything
 * else throws.
 */
class MagneticFieldStrengthImagedMmfSheetsModel : public MagneticFieldStrengthModel {
  public:
    std::string methodName = "ImagedMmfSheets";

    struct Source {
        double x1, x2, y1, y2;             // extent; x1 == x2 for a sheet, both extents collapse for a filament
        double weight;                     // image multiplier (times turn divider and direction for turns)
        std::optional<size_t> turnIndex;   // set on turn sources
        bool isImage;                      // false only for the real (m = n = 0) copy
        size_t windingIndex;
    };

    ComplexFieldPoint get_magnetic_field_strength_between_two_points(
        const FieldPoint& inducingFieldPoint,
        const FieldPoint& inducedFieldPoint,
        std::optional<size_t> inducingWireIndex = std::nullopt) override;

    void setup(Magnetic magnetic, const std::vector<Wire>& wirePerWinding,
               const std::vector<double>& currentDividerPerTurn,
               const std::vector<int8_t>& currentDirectionPerWinding,
               double frequency);

    // Field of all turns (per winding current amplitudes, signed), own real turn excluded.
    std::pair<double, double> turns_field(double x, double y, const std::vector<double>& currentPerWinding,
                                          std::optional<size_t> excludedTurn, const std::vector<double>* multiplierPerTurn = nullptr) const;
    // Field of all gap sheets per ampere of magnetizing current.
    std::pair<double, double> gaps_field(double x, double y) const;

    static std::pair<double, double> rectangle_field(double x, double y, double x1, double x2, double y1, double y2, double current);
    static std::pair<double, double> vertical_sheet_field(double x, double y, double xs, double y1, double y2, double current);
    static std::pair<double, double> filament_field(double x, double y, double xs, double ys, double current);

    const std::vector<Source>& get_turn_sources() const { return _turnSources; }
    const std::vector<Source>& get_gap_sources() const { return _gapSources; }

  private:
    std::vector<Source> _turnSources;
    std::vector<Source> _gapSources;
    static std::pair<double, double> source_field(const Source& source, double x, double y, double current);
};

} // namespace OpenMagnetics
