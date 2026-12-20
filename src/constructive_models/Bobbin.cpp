#include <magic_enum.hpp>
#include "support/Utils.h"
#include "constructive_models/Bobbin.h"
#include "constructive_models/BobbinFamilyGeometry.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
#include <numbers>
#include <streambuf>
#include <vector>
#include <tuple>
#include "spline.h"
#include "support/Exceptions.h"
#include <cmrc/cmrc.hpp>
#include <sstream>

CMRC_DECLARE(dfmData);

// tk::spline bobbinFillingFactorInterpWidth;
// tk::spline bobbinFillingFactorInterpHeight;
// tk::spline bobbinWindingWindowProportionInterpWidth;
// tk::spline bobbinWindingWindowProportionInterpHeight;
// double minBobbinWidth;
// double maxBobbinWidth;
// double minBobbinHeight;
// double maxBobbinHeight;
// double minWindingWindowWidth;
// double maxWindingWindowWidth;
// double minWindingWindowHeight;
// double maxWindingWindowHeight;

namespace OpenMagnetics {

// ABT #1210: every family processor fills a BobbinFamilyGeometry and this one assembles it, so no
// processor can return a description with a member left to its (indeterminate) default.
class FamilyBobbinDataProcessor : public BobbinDataProcessor {
    public:
        CoreBobbinProcessedDescription process_data(OpenMagnetics::Bobbin bobbin) final {
            BobbinLabelledDimensions dimensions(bobbin);
            return assemble_bobbin_processed_description(describe(dimensions), dimensions.family_name(), dimensions.bobbin_name());
        }

    protected:
        virtual BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) = 0;
};

// Rectangular winding window whose centre sits windowWidth/2 beyond the column surface.
// ABT #107: coordinates[0] is the winding-window CENTER (consumers do left = coords[0] - width/2).
static WindingWindowElement rectangular_bobbin_window(double innerEdge, double windowWidth, double windowHeight) {
    WindingWindowElement windingWindowElement;
    windingWindowElement.set_coordinates(std::vector<double>({innerEdge + windowWidth / 2, 0}));
    windingWindowElement.set_height(windowHeight);
    windingWindowElement.set_width(windowWidth);
    windingWindowElement.set_area(windowHeight * windowWidth);
    return windingWindowElement;
}

// ABT #685 (Alf, 2026-08-16): columnWidth is the column surface half-extent including the bobbin
// wall, the same convention create_quick_bobbin uses (core half-width + columnThickness).

class BobbinEDataProcessor : public FamilyBobbinDataProcessor{
    public:
        // The E label set (IEC 62317-8 coil formers) is also read for ER, EL, P and U records. The
        // labels do not say what the central column looks like, so the processor is told: it is the
        // shape of the central column of the core family the former is for, as CorePiece models it
        // (the rule create_quick_bobbin applies to a former built from the core).
        explicit BobbinEDataProcessor(ColumnShape columnShape) : _columnShape(columnShape) {}

    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            const double s1 = dimensions("s1");
            geometry.columnShape = _columnShape;
            geometry.columnThickness = s1;
            geometry.wallThickness = dimensions("s2");
            // The window starts at the column surface (inner edge = f/2 + column thickness s1).
            double windowWidth = (dimensions("e") - dimensions("f") - 2 * s1) / 2;
            double innerEdge = dimensions("f") / 2 + s1;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("l2") - 2 * dimensions("s2"));
            geometry.columnWidth = innerEdge;

            // ABT #1210: f is the inner opening of the former along the core's width (x), c the inner
            // opening along the core's depth (z). In the catalogue, E 8.3/4 (core F = 1.8 mm, C = 3.6 mm)
            // carries f = 2.15 mm, c = 3.95 mm; every square-column E record carries c == f. The column
            // depth half-extent mirrors the width: c/2 plus the same column wall s1.
            const double c = dimensions("c");
            const double f = dimensions("f");
            // Both labels are transcribed from the same drawing; 1 nm is far below any drawing's
            // resolution and only absorbs the double parse of the same decimal.
            const double drawingResolution = 1e-9;
            switch (_columnShape) {
                case ColumnShape::RECTANGULAR:
                    break;
                case ColumnShape::ROUND:
                    // A round column is one tube radius in every direction, so its opening must
                    // read the same along both axes; a record that says otherwise is not round.
                    if (std::abs(c - f) > drawingResolution) {
                        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                            "Bobbin '" + dimensions.bobbin_name() + "' (family '" + dimensions.family_name() +
                            "') is for a round central column, but its openings differ: f = " + std::to_string(f) +
                            " m, c = " + std::to_string(c) + " m.");
                    }
                    break;
                case ColumnShape::OBLONG:
                    // A stadium's depth is its long axis (CorePieceEl: width F, depth F2 > F).
                    if (c < f) {
                        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                            "Bobbin '" + dimensions.bobbin_name() + "' (family '" + dimensions.family_name() +
                            "') is for an oblong central column, whose depth c must not be shorter than its width f; "
                            "f = " + std::to_string(f) + " m, c = " + std::to_string(c) + " m.");
                    }
                    break;
                default:
                    throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                        "The E bobbin processor has no rule for a central column of shape " + to_string(_columnShape));
            }
            geometry.columnDepth = c / 2 + s1;
            return geometry;
        }

    private:
        ColumnShape _columnShape;
};

class BobbinRmDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            geometry.columnShape = ColumnShape::ROUND;
            geometry.columnThickness = (dimensions("D2") - dimensions("D3")) / 2;
            geometry.wallThickness = dimensions("H5");
            // Inner edge is the column surface radius D2/2; window spans windowWidth outward.
            double windowWidth = (dimensions("D1") - dimensions("D2")) / 2;
            double innerEdge = dimensions("D2") / 2;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("H2") - dimensions("H4") - dimensions("H5"));
            geometry.columnWidth = innerEdge;
            // Round column: the depth equals the width (both are the tube radius).
            geometry.columnDepth = innerEdge;
            return geometry;
        }
};

class BobbinEpDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            geometry.columnShape = ColumnShape::ROUND;
            geometry.columnThickness = (dimensions("d2") - dimensions("d3")) / 2;
            geometry.wallThickness = dimensions("s");
            double windowWidth = (dimensions("d1") - dimensions("d2")) / 2;
            double innerEdge = dimensions("d2") / 2;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("h") - 2 * dimensions("s"));
            geometry.columnWidth = innerEdge;
            // Round column: the depth equals the width (both are the tube radius).
            geometry.columnDepth = innerEdge;
            return geometry;
        }
};

class BobbinEtdDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            geometry.columnShape = ColumnShape::ROUND;
            geometry.columnThickness = (dimensions("d2") - dimensions("d3")) / 2;
            geometry.wallThickness = (dimensions("h1") - dimensions("h2")) / 2;
            // ABT #107: this branch once stored the FULL diameter d2 as the window position.
            double windowWidth = (dimensions("d1") - dimensions("d2")) / 2;
            double innerEdge = dimensions("d2") / 2;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("h2"));
            geometry.columnWidth = innerEdge;
            // Round column: the depth equals the width (both are the tube radius).
            geometry.columnDepth = innerEdge;
            return geometry;
        }
};

class BobbinPmDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            geometry.columnShape = ColumnShape::ROUND;
            geometry.columnThickness = (dimensions("d2") - dimensions("d3")) / 2;
            geometry.wallThickness = dimensions("s1");
            double windowWidth = (dimensions("d1") - dimensions("d2")) / 2;
            double innerEdge = dimensions("d2") / 2;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("h") - dimensions("s1") - dimensions("s2"));
            geometry.columnWidth = innerEdge;
            // Round column: the depth equals the width (both are the tube radius).
            geometry.columnDepth = innerEdge;
            return geometry;
        }
};

class BobbinPqDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            geometry.columnShape = ColumnShape::ROUND;
            geometry.columnThickness = (dimensions("D2") - dimensions("D3")) / 2;
            geometry.wallThickness = (dimensions("H1") - dimensions("H2")) / 2;
            double windowWidth = (dimensions("D1") - dimensions("D2")) / 2;
            double innerEdge = dimensions("D2") / 2;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("H2"));
            geometry.columnWidth = innerEdge;
            // Round column: the depth equals the width (both are the tube radius).
            geometry.columnDepth = innerEdge;
            return geometry;
        }
};

class BobbinEcDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            geometry.columnShape = ColumnShape::ROUND;
            geometry.columnThickness = (dimensions("D2") - dimensions("D3")) / 2;
            geometry.wallThickness = (dimensions("H1") - dimensions("H2")) / 2;
            double windowWidth = (dimensions("D1") - dimensions("D2")) / 2;
            double innerEdge = dimensions("D2") / 2;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("H2"));
            geometry.columnWidth = innerEdge;
            // Round column: the depth equals the width (both are the tube radius).
            geometry.columnDepth = innerEdge;
            return geometry;
        }
};

class BobbinEfdDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            BobbinFamilyGeometry geometry;
            const double s1 = dimensions("S1");
            geometry.columnShape = ColumnShape::RECTANGULAR;
            geometry.columnThickness = s1;
            geometry.wallThickness = dimensions("S2");
            // Inner edge f1/2 + S1, window spans windowWidth outward.
            double windowWidth = (dimensions("e") - dimensions("f1") - 2 * s1) / 2;
            double innerEdge = dimensions("f1") / 2 + s1;
            geometry.windingWindow = rectangular_bobbin_window(innerEdge, windowWidth, dimensions("d") - 2 * dimensions("S2"));
            geometry.columnWidth = innerEdge;
            // ABT #1210: the EFD column is a flat rectangle, so width and depth differ. f1 is the
            // former's inner opening along the core's column width F, f3 along its depth F2
            // (EFD 20/10/7: F = 8.9 mm, F2 = 3.6 mm; f1 = 9.2 mm, f3 = 3.8 mm). The depth half-extent
            // mirrors the width: f3/2 plus the same column wall S1.
            geometry.columnDepth = dimensions("f3") / 2 + s1;
            return geometry;
        }
};

class BobbinTDataProcessor : public FamilyBobbinDataProcessor{
    protected:
        BobbinFamilyGeometry describe(const BobbinLabelledDimensions& dimensions) override {
            // Toroidal "virtual" bobbin: the winding is held directly on the core
            // ring with no physical former. Column and wall thicknesses are 0.
            // ABT #1173 (WP4): a toroid base (functionalDescription.base) changes none of this - the
            // base holds the wound ring from outside, so the window stays the ring's. Its pins are
            // placed by process_data (get_toroid_base_pin_rail_distance) and the base itself is read
            // with Bobbin::get_base().
            // Dimensions A (outer diameter), B (inner diameter), C (height) match
            // the ring-core shape dimensions (see CorePieceT::process_winding_window).
            BobbinFamilyGeometry geometry;
            double columnWidth = (dimensions("A") - dimensions("B")) / 2;
            geometry.columnShape = ColumnShape::RECTANGULAR;
            geometry.columnThickness = 0;
            geometry.wallThickness = 0;
            geometry.columnDepth = dimensions("C") / 2;
            geometry.columnWidth = columnWidth / 2;
            WindingWindowElement windingWindowElement;
            windingWindowElement.set_shape(WindingWindowShape::ROUND);
            windingWindowElement.set_radial_height(dimensions("B") / 2);
            windingWindowElement.set_angle(360);
            windingWindowElement.set_area(std::numbers::pi * pow(dimensions("B") / 2, 2));
            windingWindowElement.set_coordinates(std::vector<double>({dimensions("B") / 2, 0, 0}));
            geometry.windingWindow = windingWindowElement;
            return geometry;
        }
};

std::shared_ptr<BobbinDataProcessor> BobbinDataProcessor::factory(Bobbin bobbin) {

    // ABT #763: same undefined behaviour ABT #631 removed from get_winding_window_shape,
    // still live here. get_functional_description() returns the optional BY VALUE; when it
    // is disengaged, `->get_family()` reads the optional's *uninitialised* storage as a
    // BobbinFamily. That is not an exception, it is UB: the byte that comes back is
    // whatever the stack happened to hold, so the same input decides its own fate at
    // runtime. Observed on PyOpenMagnetics 1.7.0 with a bobbin json that carries no
    // functionalDescription (e.g. a caller passing json.dumps(row) — a json *string* —
    // instead of the object): most runs land on a value matching no enumerator and report
    // the misleading "Unknown bobbin family"; some land on E/ER and go on to read the
    // equally uninitialised dimensions map, yielding either a SEGFAULT or a silent
    // 0.0 x 0.0 winding window. Ask the question before dereferencing.
    if (!bobbin.get_functional_description()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin has no functionalDescription, so its family is unknown and it cannot be "
            "processed. A bobbin to be processed must be a json OBJECT carrying "
            "functionalDescription.family and functionalDescription.dimensions.");
    }

    auto family = bobbin.get_functional_description()->get_family();
    if (family == BobbinFamily::E) {
        return std::make_shared<BobbinEDataProcessor>(ColumnShape::RECTANGULAR);
    }
    else if (family == BobbinFamily::RM) {
        return std::make_shared<BobbinRmDataProcessor>();
    }
    else if (family == BobbinFamily::EP) {
        return std::make_shared<BobbinEpDataProcessor>();
    }
    else if (family == BobbinFamily::ETD) {
        return std::make_shared<BobbinEtdDataProcessor>();
    }
    else if (family == BobbinFamily::PM) {
        return std::make_shared<BobbinPmDataProcessor>();
    }
    else if (family == BobbinFamily::PQ) {
        return std::make_shared<BobbinPqDataProcessor>();
    }
    else if (family == BobbinFamily::EC) {
        return std::make_shared<BobbinEcDataProcessor>();
    }
    else if (family == BobbinFamily::EFD) {
        return std::make_shared<BobbinEfdDataProcessor>();
    }
    else if (family == BobbinFamily::T) {
        return std::make_shared<BobbinTDataProcessor>();
    }
    // ER, EL, P and U formers are described with the E label set (rectangular winding window
    // around the central column). ABT #1210: their central column, however, is not the E core's
    // rectangle -- it is the one CorePiece models for their core family (CorePieceEr/CorePieceP:
    // ROUND, CorePieceEl: OBLONG, CorePieceU: RECTANGULAR), which is also the shape
    // create_quick_bobbin gives a former built from those cores.
    else if (family == BobbinFamily::ER || family == BobbinFamily::P) {
        return std::make_shared<BobbinEDataProcessor>(ColumnShape::ROUND);
    }
    else if (family == BobbinFamily::EL) {
        return std::make_shared<BobbinEDataProcessor>(ColumnShape::OBLONG);
    }
    else if (family == BobbinFamily::U) {
        return std::make_shared<BobbinEDataProcessor>(ColumnShape::RECTANGULAR);
    }
    // EI: formers of the ET 20 / ET 35 cores, which MAS classes as core family 'ei' (an E piece
    // closed by a flat plate). CorePieceEi inherits CorePieceE's central column, a RECTANGLE, and
    // so does a former built from it (create_quick_bobbin), so the record reads with the E labels
    // and that column, like U.
    else if (family == BobbinFamily::EI) {
        return std::make_shared<BobbinEDataProcessor>(ColumnShape::RECTANGULAR);
    }
    else {
        // Listed from the enum itself, in the spelling MAS files use, so a family added to the
        // schema shows up here without anyone editing this message.
        std::string options;
        for (auto value : magic_enum::enum_values<BobbinFamily>()) {
            json spelled;
            to_json(spelled, value);
            options += (options.empty() ? "" : ", ") + spelled.get<std::string>();
        }
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Unknown bobbin family (enumerator value " + std::to_string(static_cast<int>(family)) +
            "), available options are: {" + options + "}");
    }
}

// The catalogue generation the interpolators and the own-former table above were built from (per thread, like
// them). A LibraryContext scope swaps the bobbin and core-shape catalogues these are fitted over, and a Replace scope
// empties the bobbins, so the fits are rebuilt inside it from that scope's shapes only; without this stamp that
// narrow fit outlived the scope and served every later call on the full catalogue (a 5-shape PQ context left the
// filling factor of an E 19/8/10 window at -0.04 and dropped ETD 29/16/10's own former).
static thread_local std::optional<uint64_t> bobbinInterpolatorsCatalogueGeneration;

void load_interpolators() {
    if (bobbinDatabase.empty() ||
        !bobbinInterpolatorsCatalogueGeneration ||
        bobbinInterpolatorsCatalogueGeneration.value() != catalogueGeneration.load(std::memory_order_relaxed) ||
        bobbinFillingFactorInterpWidth.get_x().size() == 0 || 
        bobbinFillingFactorInterpHeight.get_x().size() == 0 || 
        bobbinWindingWindowProportionInterpWidth.get_x().size() == 0 || 
        bobbinWindingWindowProportionInterpHeight.get_x().size() == 0 ||
        !bobbinColumnCornerSamplesLoaded) {
        // ABT #113: only load when the catalog is actually missing. This used
        // to call load_bobbins() unconditionally whenever an interpolator was
        // cold, RELOADING the shared bobbin catalog — a mutation, which throws
        // while databases are frozen (each thread's interpolators are
        // thread_local and start cold; the shared catalog stays loaded).
        if (bobbinDatabase.empty()) {
            load_bobbins();
        }

        struct AuxFillingFactorWidth
        {
            double windingWindowWidth, fillingFactor;
            std::string formerName;
        };
        struct AuxFillingFactorHeight
        {
            double windingWindowHeight, fillingFactor;
            std::string formerName;
        };
        std::vector<AuxFillingFactorWidth> auxFillingFactorWidth;
        std::vector<AuxFillingFactorHeight> auxFillingFactorHeight;

        struct AuxWindingWindowWidth
        {
            double windingWindowWidth, windingWindowProportion;
            std::string formerName;
        };
        struct AuxWindingWindowHeight
        {
            double windingWindowHeight, windingWindowProportion;
            std::string formerName;
        };
        std::vector<AuxWindingWindowWidth> auxWindingWindowWidth;
        std::vector<AuxWindingWindowHeight> auxWindingWindowHeight;


        minBobbinWallThickness = std::numeric_limits<double>::infinity();
        minBobbinColumnThickness = std::numeric_limits<double>::infinity();
        bobbinFormersPerCoreShape.clear();

        // Column-corner samples (see BobbinColumnCornerSamples): (columnWidth, inside corner) per
        // shape of the core column the catalogue former's bore follows.
        std::map<ColumnShape, std::vector<std::pair<double, double>>> columnCornerSamples;
        std::map<ColumnShape, std::map<std::string, size_t>> columnCornerSamplesPerFamily;

        // ABT #631: rows this scan cannot use, reported once at the end instead of
        // vanishing into a bare `continue` — 34 of MAS's 504 bobbins point at core
        // shapes MAS does not ship (10 "EI …", 24 "M …"), and nobody knew because the
        // skip was silent.
        std::vector<std::string> unusableBobbins;

        for (auto& datum : bobbinDatabase) {
            // ABT #631: these skips must NOT be spelled as throw-and-catch. Wherever the
            // engine is compiled with exception catching disabled — the Emscripten
            // default, and how MVB++'s WASM module builds MKF (not one of its 92 objects
            // carries a __cxa_begin_catch) — the catch below is deleted and the first
            // unresolvable row escapes this loop, taking down every design whose bobbin
            // or shape is given by NAME in the browser. Ask whether the row is usable.
            if (!datum.second.get_functional_description()) {
                unusableBobbins.push_back(datum.first + " (no functionalDescription)");
                continue;
            }
            if (Bobbin::is_toroid_base_record(datum.second.get_functional_description().value())) {
                // ABT #1173: a toroid base is not a former around a core window; it says nothing about
                // how much of a window a former leaves for winding.
                continue;
            }
            auto coreShapeName = datum.second.get_functional_description()->get_shape();
            auto coreShapeOrNone = try_find_core_shape_by_name(coreShapeName);
            if (!coreShapeOrNone) {
                unusableBobbins.push_back(datum.first + " -> core shape '" + coreShapeName + "' is not in the shape database");
                continue;
            }
            // ABT #1175: a chambered former contributes its ENVELOPE (the family processor's single
            // window, before the chamber split), exactly as every catalogue row did before chambers
            // were modelled. The interpolators estimate how much of a core window a former leaves for
            // winding; they are unchanged by whether the former's walls have been transcribed, and a
            // chamber record without walls (kept unprocessed, see load_bobbins) still counts.
            std::optional<CoreBobbinProcessedDescription> scannedDescription = datum.second.get_processed_description();
            auto scannedFunctionalDescription = datum.second.get_functional_description().value();
            if (scannedFunctionalDescription.get_number_chambers() && scannedFunctionalDescription.get_number_chambers().value() > 1) {
                scannedDescription = BobbinDataProcessor::factory(datum.second)->process_data(datum.second);
            }
            if (!scannedDescription || scannedDescription->get_winding_windows().empty()) {
                unusableBobbins.push_back(datum.first + " (no processed winding window)");
                continue;
            }
            auto bobbinWindingWindow = scannedDescription->get_winding_windows()[0];
            // ABT #986: MAS makes a rectangular window's `area` OPTIONAL (width + height are what
            // define it), so a catalogue former that declares width and height but no area is a
            // legal record, not an unusable one. Its area is DERIVED, exactly as
            // Bobbin::get_winding_window_area does (width * height). Only a window without width
            // or height -- which this fit cannot place on either axis -- is skipped and reported.
            if (!bobbinWindingWindow.get_width() || !bobbinWindingWindow.get_height()) {
                unusableBobbins.push_back(datum.first + " (winding window has no width/height)");
                continue;
            }
            try {
                auto coreShape = coreShapeOrNone.value();
                auto corePiece = CorePiece::factory(coreShape);
                auto coreWindingWindow = corePiece->get_winding_window();
                if (!coreWindingWindow.get_area() || !coreWindingWindow.get_width() || !coreWindingWindow.get_height()) {
                    // Same reason as the checks above: a bad_optional_access here would be a
                    // throw where a skip is meant, and would escape in an exceptionless build.
                    unusableBobbins.push_back(datum.first + " -> core shape '" + coreShapeName + "' has no processed winding window");
                    continue;
                }

                // The former sits in the ASSEMBLED core's window. A two-piece set mirrors the piece, so its
                // window is twice the piece's; a piece closed by a plate (EI, the M laminations, UI, PQI, UT)
                // already holds the whole window in its one shaped piece. Doubling those made the Norwe M
                // formers read as 76 mm windows filled to 36-44 %, and every M core with its own former throw.
                const auto coreType = core_type_for_shape_family(coreShape.get_family());
                if (coreType != CoreType::TWO_PIECE_SET && coreType != CoreType::PIECE_AND_PLATE) {
                    unusableBobbins.push_back(datum.first + " -> core shape '" + coreShapeName + "' is neither a two-piece set nor a piece and plate");
                    continue;
                }
                const double piecesInWindow = coreType == CoreType::TWO_PIECE_SET ? 2 : 1;
                double bobbinWindingWindowArea = bobbinWindingWindow.get_area() ?
                    bobbinWindingWindow.get_area().value() :
                    bobbinWindingWindow.get_width().value() * bobbinWindingWindow.get_height().value();
                auto coreShapeWindingWindowArea = corePiece->get_winding_window().get_area().value() * piecesInWindow;
                double bobbinFillingFactor = bobbinWindingWindowArea / coreShapeWindingWindowArea;
                double bobbinWindingWindowWidth = bobbinWindingWindow.get_width().value();
                double bobbinWindingWindowHeight = bobbinWindingWindow.get_height().value();
                double coreWindingWindowWidth = corePiece->get_winding_window().get_width().value();
                double coreWindingWindowHeight = corePiece->get_winding_window().get_height().value() * piecesInWindow;
                double bobbinWindingWindowWidthProportion = bobbinWindingWindowWidth / coreWindingWindowWidth;
                double bobbinWindingWindowHeightProportion = bobbinWindingWindowHeight / coreWindingWindowHeight;

                // Track minimum real-world wall/column thicknesses. Prefer the bobbin's
                // own processedDescription values (already populated by the family-specific
                // BobbinDataProcessor); fall back to (core - bobbin) leftover otherwise.
                auto bobbinPd = scannedDescription;
                double sampleWallThickness = bobbinPd->get_wall_thickness();
                if (!(sampleWallThickness > 0)) {
                    sampleWallThickness = (coreWindingWindowHeight - bobbinWindingWindowHeight) / 2;
                }
                double sampleColumnThickness = bobbinPd->get_column_thickness();
                if (!(sampleColumnThickness > 0)) {
                    sampleColumnThickness = coreWindingWindowWidth - bobbinWindingWindowWidth;
                }
                if (sampleWallThickness > 0) {
                    minBobbinWallThickness = std::min(minBobbinWallThickness, sampleWallThickness);
                }
                if (sampleColumnThickness > 0) {
                    minBobbinColumnThickness = std::min(minBobbinColumnThickness, sampleColumnThickness);
                }
                AuxFillingFactorWidth bobbinAuxFillingFactorWidth = { bobbinWindingWindowWidth, bobbinFillingFactor, datum.first };
                AuxFillingFactorHeight bobbinAuxFillingFactorHeight = { bobbinWindingWindowHeight, bobbinFillingFactor, datum.first };
                auxFillingFactorWidth.push_back(bobbinAuxFillingFactorWidth);
                auxFillingFactorHeight.push_back(bobbinAuxFillingFactorHeight);
                AuxWindingWindowWidth coreAuxWindingWindowWidth = { coreWindingWindowWidth, bobbinWindingWindowWidthProportion, datum.first };
                AuxWindingWindowHeight coreAuxWindingWindowHeight = { coreWindingWindowHeight, bobbinWindingWindowHeightProportion, datum.first };
                auxWindingWindowWidth.push_back(coreAuxWindingWindowWidth);
                auxWindingWindowHeight.push_back(coreAuxWindingWindowHeight);
                // ABT #1582: the former's own window, for the core shape it names (keyed by the shape's database
                // name, which is what Core::get_shape_name returns for a core of that shape).
                if (!coreShape.get_name()) {
                    unusableBobbins.push_back(datum.first + " -> core shape '" + coreShapeName + "' has no name (own-former table)");
                }
                else {
                    bobbinFormersPerCoreShape[coreShape.get_name().value()].push_back(
                        {datum.first, bobbinWindingWindowWidth, bobbinWindingWindowHeight,
                         coreWindingWindowWidth, coreWindingWindowHeight, bobbinFillingFactor});
                }

                // The corner this former's bore follows, derived from the core shape it names
                // (Alf, 2026-10-26). Taken after the samples above, so a former whose corner
                // cannot be derived still counts for the window interpolators, exactly as before.
                // Checked rather than thrown: see the ABT #631 note at the top of this loop.
                const auto coreColumns = corePiece->get_columns();
                if (!coreColumns.empty() && bobbinPd->get_column_width()) {
                    const auto& coreColumn = coreColumns[0];
                    const auto coreColumnShape = coreColumn.get_shape();
                    if (coreColumnShape == ColumnShape::RECTANGULAR || coreColumnShape == ColumnShape::IRREGULAR) {
                        const bool isEfd = coreShape.get_family() == CoreShapeFamily::EFD;
                        const auto& shapeDimensions = coreShape.get_dimensions();
                        const bool efdHasChamfer = shapeDimensions && shapeDimensions->find("q") != shapeDimensions->end();
                        if (!coreColumn.get_corner_radius() && isEfd && !efdHasChamfer) {
                            unusableBobbins.push_back(datum.first + " -> EFD core shape '" + coreShapeName +
                                                      "' has no 'q', so its column corner is unknown (corner interpolator)");
                        }
                        else if (!coreColumn.get_corner_radius() && !isEfd && coreColumnShape == ColumnShape::IRREGULAR) {
                            unusableBobbins.push_back(datum.first + " -> core shape '" + coreShapeName +
                                                      "' has an irregular central column with no corner (corner interpolator)");
                        }
                        else {
                            const double insideCornerRadius = Bobbin::get_core_column_corner_radius(
                                coreColumn, std::optional<CoreShape>(coreShape), true);
                            columnCornerSamples[coreColumnShape].push_back({bobbinPd->get_column_width().value(), insideCornerRadius});
                            json familyName;
                            to_json(familyName, scannedFunctionalDescription.get_family());
                            columnCornerSamplesPerFamily[coreColumnShape][familyName.get<std::string>()]++;
                        }
                    }
                }
            }
            catch (const std::exception &e)
            {
                // Backstop for the one step left that can still only report failure by
                // throwing (CorePiece::factory, for a family it does not implement).
                unusableBobbins.push_back(datum.first + " (" + std::string(e.what()) + ")");
                continue;
            }
        }

        if (!unusableBobbins.empty()) {
            std::string entry = std::to_string(unusableBobbins.size()) + " of " +
                                std::to_string(bobbinDatabase.size()) +
                                " catalogue bobbins could not be used to fit the bobbin interpolators:";
            for (const auto& unusableBobbin : unusableBobbins) {
                entry += "\n  - " + unusableBobbin;
            }
            logEntry(entry, "Bobbin", 2);
        }

        // ABT #1582: each fit's knots come from Bobbin::select_tied_samples. When several catalogue formers tie on
        // the fit's x, the knot takes the ONE former with the lexicographically smallest catalogue name (no
        // averaging). These fits used to std::sort (not stable) and keep the FIRST of each run of equal x, so the
        // knot at a tie (e.g. the EER 42L horizontal and vertical formers, 27.5 mm high, filling factor 0.734 vs
        // 0.489) depended on where unrelated catalogue rows fell in the sort.
        auto fitKnots = [](const auto& auxSamples, auto getX, auto getY) {
            std::vector<Bobbin::FitSample> samples;
            for (const auto& sample : auxSamples) {
                samples.push_back({getX(sample), sample.formerName, getY(sample)});
            }
            return Bobbin::select_tied_samples(std::move(samples));
        };
        {
            auto [x, y] = fitKnots(auxFillingFactorWidth, [](const auto& s) { return s.windingWindowWidth; },
                                   [](const auto& s) { return s.fillingFactor; });
            minBobbinWidth = x.front();
            maxBobbinWidth = x.back();
            bobbinFillingFactorInterpWidth = tk::spline(x, y, tk::spline::cspline_hermite, true);
        }
        {
            auto [x, y] = fitKnots(auxFillingFactorHeight, [](const auto& s) { return s.windingWindowHeight; },
                                   [](const auto& s) { return s.fillingFactor; });
            minBobbinHeight = x.front();
            maxBobbinHeight = x.back();
            bobbinFillingFactorInterpHeight = tk::spline(x, y, tk::spline::cspline_hermite, true);
        }
        {
            auto [x, y] = fitKnots(auxWindingWindowWidth, [](const auto& s) { return s.windingWindowWidth; },
                                   [](const auto& s) { return s.windingWindowProportion; });
            minWindingWindowWidth = x.front();
            maxWindingWindowWidth = x.back();
            bobbinWindingWindowProportionInterpWidth = tk::spline(x, y, tk::spline::linear, false);
        }
        {
            auto [x, y] = fitKnots(auxWindingWindowHeight, [](const auto& s) { return s.windingWindowHeight; },
                                   [](const auto& s) { return s.windingWindowProportion; });
            minWindingWindowHeight = x.front();
            maxWindingWindowHeight = x.back();
            bobbinWindingWindowProportionInterpHeight = tk::spline(x, y, tk::spline::linear, false);
        }

        bobbinColumnCornerSamples.clear();
        for (auto& [columnShape, samples] : columnCornerSamples) {
            std::sort(samples.begin(), samples.end());
            BobbinColumnCornerSamples table;
            size_t first = 0;
            while (first < samples.size()) {
                // Formers of the same column width (several makers' formers for one core) are one
                // point: the mean of their corners.
                size_t last = first;
                double sum = 0;
                while (last < samples.size() && fabs(samples[last].first - samples[first].first) <= 1e-9) {
                    sum += samples[last].second;
                    ++last;
                }
                table.columnWidths.push_back(samples[first].first);
                table.insideCornerRadii.push_back(sum / static_cast<double>(last - first));
                first = last;
            }
            table.samplesPerFamily = columnCornerSamplesPerFamily[columnShape];
            bobbinColumnCornerSamples[columnShape] = table;
        }
        bobbinColumnCornerSamplesLoaded = true;
        // Stamped last: load_bobbins and the shape lookups above may load a catalogue (and bump the generation).
        bobbinInterpolatorsCatalogueGeneration = catalogueGeneration.load(std::memory_order_relaxed);
    }
}

std::pair<std::vector<double>, std::vector<double>> Bobbin::select_tied_samples(std::vector<FitSample> samples) {
    if (samples.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA, "Bobbin: no catalogue samples to fit the bobbin interpolators through");
    }
    // Tiebreak rule (ABT #1582, Alf 2026-11-01: fixed tiebreak, no averaging): of the formers whose x lies within
    // 1e-9 of the run's first x, the knot is the one with the lexicographically smallest catalogue name (then the
    // smallest y, should two samples share a name). The full (x, name, y) sort makes the result independent of
    // the order the samples came in.
    std::sort(samples.begin(), samples.end(), [](const FitSample& a, const FitSample& b) {
        return std::tie(a.x, a.formerName, a.y) < std::tie(b.x, b.formerName, b.y);
    });
    std::vector<double> x, y;
    size_t first = 0;
    while (first < samples.size()) {
        size_t chosen = first;
        size_t last = first + 1;
        while (last < samples.size() && fabs(samples[last].x - samples[first].x) <= 1e-9) {
            if (std::tie(samples[last].formerName, samples[last].y) < std::tie(samples[chosen].formerName, samples[chosen].y)) {
                chosen = last;
            }
            ++last;
        }
        x.push_back(samples[chosen].x);
        y.push_back(samples[chosen].y);
        first = last;
    }
    return {x, y};
}

const std::map<ColumnShape, BobbinColumnCornerSamples>& Bobbin::get_column_corner_samples() {
    load_interpolators();
    return bobbinColumnCornerSamples;
}

double Bobbin::get_interpolated_column_inside_corner_radius(ColumnShape columnShape, double columnWidth) {
    load_interpolators();
    json spelledShape;
    to_json(spelledShape, columnShape);
    const std::string shapeName = spelledShape.get<std::string>();
    if (!std::isfinite(columnWidth) || columnWidth <= 0) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                    "Bobbin: cannot interpolate the corner of a " + shapeName +
                                    " column from a non-physical column width of " + std::to_string(columnWidth) + " m");
    }
    auto table = bobbinColumnCornerSamples.find(columnShape);
    if (table == bobbinColumnCornerSamples.end() || table->second.columnWidths.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                    "Bobbin: no catalogue bobbin is built around a " + shapeName +
                                    " core column, so the corner of a former with a " + shapeName +
                                    " column that states none and has no core cannot be interpolated");
    }
    const auto& widths = table->second.columnWidths;
    const auto& radii = table->second.insideCornerRadii;
    constexpr double tolerance = 1e-9;
    if (columnWidth < widths.front() - tolerance || columnWidth > widths.back() + tolerance) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                    "Bobbin: a column width of " + std::to_string(columnWidth * 1000) +
                                    " mm is outside the " + std::to_string(widths.front() * 1000) + " to " +
                                    std::to_string(widths.back() * 1000) + " mm that the catalogue bobbins around a " +
                                    shapeName + " core column span, so the corner of a former that states none "
                                    "and has no core cannot be interpolated");
    }
    if (columnWidth <= widths.front()) {
        return radii.front();
    }
    if (columnWidth >= widths.back()) {
        return radii.back();
    }
    auto upper = std::upper_bound(widths.begin(), widths.end(), columnWidth);
    const size_t upperIndex = static_cast<size_t>(upper - widths.begin());
    const size_t lowerIndex = upperIndex - 1;
    const double fraction = (columnWidth - widths[lowerIndex]) / (widths[upperIndex] - widths[lowerIndex]);
    return radii[lowerIndex] + fraction * (radii[upperIndex] - radii[lowerIndex]);
}
double Bobbin::get_filling_factor(double windingWindowWidth, double windingWindowHeight){
    load_interpolators();

    windingWindowWidth = std::max(windingWindowWidth, minBobbinWidth);
    windingWindowWidth = std::min(windingWindowWidth, maxBobbinWidth);

    double fillingFactorWidth = bobbinFillingFactorInterpWidth(windingWindowWidth);

    windingWindowHeight = std::max(windingWindowHeight, minBobbinHeight);
    windingWindowHeight = std::min(windingWindowHeight, maxBobbinHeight);

    double fillingFactorHeight = bobbinFillingFactorInterpHeight(windingWindowHeight);

    return (fillingFactorWidth + fillingFactorHeight) / 2;
}

std::optional<CatalogueFormerWindow> Bobbin::get_own_catalogue_former(const std::string& coreShapeName) {
    load_interpolators();
    auto it = bobbinFormersPerCoreShape.find(coreShapeName);
    if (it == bobbinFormersPerCoreShape.end() || it->second.empty()) {
        return std::nullopt;
    }
    // Rule (Alf, 2026-11-01): when the catalogue formers of a shape disagree on the window, the core's own former is
    // the one with the smallest winding area; a tie on the area goes to the smallest catalogue name. It never throws
    // and never goes to the fit: 23 of the 120 shapes with formers have such a disagreement (ETD 29/16/10: 4.8 or
    // 4.9 mm wide). The fits serve only cores whose shape has no former at all.
    return *std::min_element(it->second.begin(), it->second.end(), [](const CatalogueFormerWindow& a, const CatalogueFormerWindow& b) {
        const double areaA = a.bobbinWindowWidth * a.bobbinWindowHeight;
        const double areaB = b.bobbinWindowWidth * b.bobbinWindowHeight;
        return std::tie(areaA, a.formerName) < std::tie(areaB, b.formerName);
    });
}

// The own former was measured against the two-piece set of its shape; a core of that shape whose first winding
// window is a different one (another set-up of the shape) is not the core that former fits.
static const CatalogueFormerWindow& check_own_former_fits_core(const CatalogueFormerWindow& former, const Core& core,
                                                               double coreWindowWidth, double coreWindowHeight) {
    auto agrees = [](double a, double b) { return fabs(a - b) <= 1e-6 * std::max(fabs(a), fabs(b)); };
    if (!agrees(former.coreWindowWidth, coreWindowWidth) || !agrees(former.coreWindowHeight, coreWindowHeight)) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Core '" + core.get_name().value_or("<unnamed>") + "' has a winding window of " +
            std::to_string(coreWindowWidth * 1000) + " mm x " + std::to_string(coreWindowHeight * 1000) +
            " mm, but its shape's catalogue former " + former.formerName + " was made for a window of " +
            std::to_string(former.coreWindowWidth * 1000) + " mm x " + std::to_string(former.coreWindowHeight * 1000) + " mm");
    }
    return former;
}

static std::pair<double, double> first_core_winding_window(const Core& core) {
    auto windingWindows = core.get_winding_windows();
    if (windingWindows.empty() || !windingWindows[0].get_width() || !windingWindows[0].get_height()) {
        throw CoreNotProcessedException("Bobbin: core " + core.get_name().value_or("<unnamed>") +
                                        " has no rectangular first winding window (width and height)");
    }
    return {windingWindows[0].get_width().value(), windingWindows[0].get_height().value()};
}

double Bobbin::get_filling_factor(const Core& core) {
    auto [coreWindowWidth, coreWindowHeight] = first_core_winding_window(core);
    if (auto former = get_own_catalogue_former(core.get_shape_name())) {
        return check_own_former_fits_core(former.value(), core, coreWindowWidth, coreWindowHeight).fillingFactor;
    }
    return get_filling_factor(coreWindowWidth, coreWindowHeight);
}

std::vector<double> Bobbin::get_winding_window_dimensions(const Core& core) {
    auto [coreWindowWidth, coreWindowHeight] = first_core_winding_window(core);
    if (auto former = get_own_catalogue_former(core.get_shape_name())) {
        const auto& fitted = check_own_former_fits_core(former.value(), core, coreWindowWidth, coreWindowHeight);
        return {fitted.bobbinWindowWidth, fitted.bobbinWindowHeight};
    }
    return get_winding_window_dimensions(coreWindowWidth, coreWindowHeight);
}

std::vector<double> Bobbin::get_winding_window_dimensions(double coreWindingWindowWidth, double coreWindingWindowHeight){

    load_interpolators();

    double coreWindingWindowWidthForInterpolator = coreWindingWindowWidth;
    coreWindingWindowWidthForInterpolator = std::max(coreWindingWindowWidthForInterpolator, minWindingWindowWidth);
    coreWindingWindowWidthForInterpolator = std::min(coreWindingWindowWidthForInterpolator, maxWindingWindowWidth);
    double bobbinWindingWindowWidthProportion = bobbinWindingWindowProportionInterpWidth(coreWindingWindowWidthForInterpolator);
    // The proportion is bobbinWindow/coreWindow, which is physically ≤ 1.
    // Spline extrapolation outside the sample range can produce values > 1
    // (or < 0); clamp to keep the result physical.
    bobbinWindingWindowWidthProportion = std::clamp(bobbinWindingWindowWidthProportion, 0.0, 0.999);
    double bobbinWindingWindowWidth = bobbinWindingWindowWidthProportion * coreWindingWindowWidth;

    double coreWindingWindowHeightForInterpolator = coreWindingWindowHeight;
    coreWindingWindowHeightForInterpolator = std::max(coreWindingWindowHeightForInterpolator, minWindingWindowHeight);
    coreWindingWindowHeightForInterpolator = std::min(coreWindingWindowHeightForInterpolator, maxWindingWindowHeight);
    double bobbinWindingWindowHeighProportion = bobbinWindingWindowProportionInterpHeight(coreWindingWindowHeightForInterpolator);
    bobbinWindingWindowHeighProportion = std::clamp(bobbinWindingWindowHeighProportion, 0.0, 0.999);
    double bobbinWindingWindowHeight = bobbinWindingWindowHeighProportion * coreWindingWindowHeight;

    auto minimumThickness = std::min(coreWindingWindowWidth - bobbinWindingWindowWidth, (coreWindingWindowHeight - bobbinWindingWindowHeight) / 2);
    double maximumDisproportion = 1.2;  // hardcoded

    if ((coreWindingWindowWidth - bobbinWindingWindowWidth) > minimumThickness * maximumDisproportion) {
        bobbinWindingWindowWidth = coreWindingWindowWidth - minimumThickness * maximumDisproportion;
    }

    if ((coreWindingWindowHeight - bobbinWindingWindowHeight) / 2 > minimumThickness * maximumDisproportion) {
        bobbinWindingWindowHeight = coreWindingWindowHeight - minimumThickness * maximumDisproportion * 2;
    }

    return {bobbinWindingWindowWidth, bobbinWindingWindowHeight};
}

Bobbin Bobbin::create_quick_bobbin(double windingWindowHeight, double windingWindowWidth, ColumnShape shape) {
    CoreBobbinProcessedDescription coreBobbinProcessedDescription;
    WindingWindowElement windingWindowElement;

    windingWindowElement.set_height(windingWindowHeight);
    windingWindowElement.set_width(windingWindowWidth);
    windingWindowElement.set_area(windingWindowHeight * windingWindowWidth);

    windingWindowElement.set_coordinates(std::vector<double>({windingWindowWidth, 0, 0}));
    coreBobbinProcessedDescription.set_winding_windows(std::vector<WindingWindowElement>({windingWindowElement}));
    coreBobbinProcessedDescription.set_wall_thickness(0.001);
    coreBobbinProcessedDescription.set_column_thickness(0.001);
    coreBobbinProcessedDescription.set_column_shape(shape);
    coreBobbinProcessedDescription.set_column_depth(windingWindowWidth / 2);
    coreBobbinProcessedDescription.set_column_width(windingWindowWidth / 2);

    Bobbin bobbin;
    bobbin.set_processed_description(coreBobbinProcessedDescription);
    return bobbin;
}

// ABT #761: the core families that never take a bobbin. Every drum family: the drum's flanges
// ARE the former (the wire is wound directly on the core). And MOLDED (Alf, 2026-10-03): a molded
// core is pressed around a coil that was wound before pressing, so it never has a former either.
// Their quick bobbin is the core's own winding window with zero wall and column thickness, at
// every size.
static bool is_bobbinless_core_family(CoreShapeFamily family) {
    return family == CoreShapeFamily::DRUM || family == CoreShapeFamily::DRUM_RING ||
           family == CoreShapeFamily::DRUM_SEMISHIELDED || family == CoreShapeFamily::DRUM_PLATE ||
           family == CoreShapeFamily::MOLDED;
}

// ABT #761 (Alf, 2026-10-03): standard UI/EI shapes that are specific Wurth Elektronik products
// built without a bobbin. Nothing in the MAS shape data (family/type/magneticCircuit) tells them
// apart from bobbin-wound UI/EI shapes, so they are named here exactly as in core_shapes.ndjson.
// - The UI shapes are the WE-FLAT / FeFlat / FeSplit flat-cable ferrites (e.g. 7427807 =
//   UI 56/5/12): the flat cable is clamped between the U and the I, no former.
// - EI 3.02/1.95/1.35/4.87/1/2.5/2.3 is the WE-HCM 4035 (74434035010), wound directly on the core.
// These are the 20 non-drum standard shapes whose catalogue-floored former left no winding window.
static bool is_bobbinless_core_shape(const std::string& shapeName) {
    static const std::set<std::string> bobbinlessShapes = {
        "UI 13.5/2/4", "UI 13.5/2/6", "UI 13.5/2/10",
        "UI 15.5/2/4", "UI 15.5/2/6", "UI 15.5/2/10",
        "UI 16/5/8", "UI 16/5/12", "UI 16/5/19", "UI 16/5/20",
        "UI 24/5/20", "UI 24.5/5/12", "UI 31/5/12", "UI 46/5/12", "UI 56/5/12",
        "UI 20/3.3/12", "UI 33.5/3.3/12", "UI 40/3.3/12", "UI 45/3.3/12",
        "EI 3.02/1.95/1.35/4.87/1/2.5/2.3",
    };
    return bobbinlessShapes.contains(shapeName);
}

Bobbin Bobbin::create_quick_bobbin(Core core, bool nullDimensions, std::optional<MAS::OrientationEnum> pinsOrientation) {
    if (!core.get_processed_description()) {
        core.process_data();
    }
    // ABT #761: drums (their flanges are the former), molded cores (wound before pressing) and
    // the named bobbinless WE UI/EI products never take a bobbin. The quick bobbin is the
    // bobbinless one (the same representation as nullDimensions: the core's own window, zero
    // wall and column), whatever the core's size.
    if (is_bobbinless_core_family(core.get_shape_family()) || is_bobbinless_core_shape(core.get_shape_name())) {
        nullDimensions = true;
    }

    // Multi-window cores supported. Use the centre/main window (index 0)
    // to derive default wall/column thicknesses; create_quick_bobbin
    // (Core, double, double) below will iterate over all windows.
    auto coreWindingWindow = core.get_processed_description()->get_winding_windows()[0];

    WindingWindowShape bobbinWindingWindowShape;
    if (core.get_shape_family() == CoreShapeFamily::T) {
        bobbinWindingWindowShape = WindingWindowShape::ROUND;
    }
    else {
        bobbinWindingWindowShape = WindingWindowShape::RECTANGULAR;
    }

    CoreBobbinProcessedDescription coreBobbinProcessedDescription;
    WindingWindowElement windingWindowElement;

    double bobbinColumnThickness = 0;
    double bobbinWallThickness = 0;

    if (!nullDimensions && bobbinWindingWindowShape == WindingWindowShape::RECTANGULAR) {

        // ABT #1582: a core whose shape has a catalogue former takes that former's real window; the fit (and the
        // thickness floor below, which only guards the fit's extrapolation) serves the cores with none.
        const bool hasOwnFormer = get_own_catalogue_former(core.get_shape_name()).has_value();
        std::vector<double> bobbinWindingWindowDimensions = get_winding_window_dimensions(core);
        bobbinColumnThickness = coreWindingWindow.get_width().value() - bobbinWindingWindowDimensions[0];
        bobbinWallThickness = (coreWindingWindow.get_height().value() - bobbinWindingWindowDimensions[1]) / 2;
        // Floor the thicknesses at the smallest real bobbin in the database. The
        // proportion interpolator clamps at 0.999 when the core's window is outside
        // its training range, which produces ~µm walls that are physically impossible
        // (real injection-molded bobbins are at least ~0.3 mm). Use the database min
        // instead, then re-derive the bobbin window dimensions to stay consistent.
        if (!hasOwnFormer && std::isfinite(minBobbinWallThickness) && bobbinWallThickness < minBobbinWallThickness) {
            bobbinWallThickness = minBobbinWallThickness;
        }
        if (!hasOwnFormer && std::isfinite(minBobbinColumnThickness) && bobbinColumnThickness < minBobbinColumnThickness) {
            bobbinColumnThickness = minBobbinColumnThickness;
        }
        if (bobbinWallThickness <= 0) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA, "bobbinWallThickness cannot be negative or 0: " + std::to_string(bobbinWallThickness));
        }
    }
    return create_quick_bobbin(core, bobbinWallThickness, bobbinColumnThickness, pinsOrientation);
}

Bobbin Bobbin::create_quick_bobbin(Core core, double thickness, std::optional<MAS::OrientationEnum> pinsOrientation) {
    return create_quick_bobbin(core, thickness, thickness, pinsOrientation);
}

Bobbin Bobbin::create_quick_bobbin(Core core, double wallThickness, double columnThickness, std::optional<MAS::OrientationEnum> pinsOrientation) {
    if (!core.get_processed_description()) {
        throw CoreNotProcessedException();
    }

    auto coreWindingWindows = core.get_processed_description()->get_winding_windows();

    WindingWindowShape bobbinWindingWindowShape;
    if (core.get_shape_family() == CoreShapeFamily::T) {
        bobbinWindingWindowShape = WindingWindowShape::ROUND;
    }
    else {
        bobbinWindingWindowShape = WindingWindowShape::RECTANGULAR;
    }

    // A catalogue coating lines the toroid on ALL sides. Core::process_data already shrinks the
    // winding-window radial height (the bore) by the coating; the OUTER wrap, however, is derived
    // from the bobbin column, so fold the coating into the toroid column thickness here. It flows
    // into column_width (= coreColumn.width/2 + columnThickness) below, so the outer passes wrap
    // the coated OD for EVERY wind path — autocomplete and the coil-only wind alike, since the
    // latter reuses this resolved bobbin. get_air_cored_reluctance uses (column_width -
    // column_thickness), so the coating cancels there and the magnetic path stays bare ferrite;
    // the residual effect is on winding geometry (turn-to-core distance, mean turn length), which
    // is physically correct. Only an explicit coating on a toroid; a no-op otherwise.
    if (bobbinWindingWindowShape == WindingWindowShape::ROUND && core.get_functional_description().get_coating()) {
        columnThickness += core.get_coating_thickness();
    }

    auto coreCentralColumn = core.get_processed_description()->get_columns()[0];
    CoreBobbinProcessedDescription coreBobbinProcessedDescription;
    std::vector<WindingWindowElement> bobbinWindingWindows;
    bool anyFallback = false;

    for (size_t windowIndex = 0; windowIndex < coreWindingWindows.size(); ++windowIndex) {
        auto& coreWindingWindow = coreWindingWindows[windowIndex];
        WindingWindowElement windingWindowElement;
        std::vector<double> bobbinWindingWindowDimensions;

        if (bobbinWindingWindowShape == WindingWindowShape::RECTANGULAR) {
            // ABT #761: never clamp the leftover to zero. A column or walls as thick as (or thicker
            // than) the core window leave NO room to wind, and a window of width or height 0 is not
            // a bobbin -- MAS rejects it, and every winder downstream divides by it. This bit the
            // smallest molded parts (a 1610 cavity is 0.16 mm wide), where the quick bobbin's
            // catalogue-floored thicknesses exceed the cavity. Say so instead.
            double bobbinWindowWidth = coreWindingWindow.get_width().value() - columnThickness;
            double bobbinWindowHeight = coreWindingWindow.get_height().value() - wallThickness * 2;
            if (!(bobbinWindowWidth > 0) || !(bobbinWindowHeight > 0)) {
                throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                    "A bobbin with column thickness " + std::to_string(columnThickness) + " m and wall thickness " +
                    std::to_string(wallThickness) + " m leaves no winding window in core '" +
                    core.get_name().value_or("<unnamed>") + "' window " + std::to_string(windowIndex) + " (" +
                    std::to_string(coreWindingWindow.get_width().value()) + " m wide x " +
                    std::to_string(coreWindingWindow.get_height().value()) + " m high): bobbin window would be " +
                    std::to_string(bobbinWindowWidth) + " m x " + std::to_string(bobbinWindowHeight) + " m");
            }
            bobbinWindingWindowDimensions = {bobbinWindowWidth, bobbinWindowHeight};
        }
        else {
            bobbinWindingWindowDimensions = {coreWindingWindow.get_radial_height().value(), coreWindingWindow.get_angle().value()};
        }

        if (bobbinWindingWindowShape == WindingWindowShape::RECTANGULAR) {
            if ((bobbinWindingWindowDimensions[0] < 0) || (bobbinWindingWindowDimensions[0] > 1) || (bobbinWindingWindowDimensions[1] < 0) || (bobbinWindingWindowDimensions[1] > 1)) {
                windingWindowElement.set_width(coreWindingWindow.get_width().value());
                windingWindowElement.set_height(coreWindingWindow.get_height().value());
                if (windowIndex == 0) {
                    windingWindowElement.set_coordinates(std::vector<double>({coreCentralColumn.get_width() / 2, 0, 0}));
                }
                else {
                    // Multi-window: mirror from the core's window coordinates so each
                    // additional window is placed symmetrically. The sign of the core
                    // window's x-coordinate determines the side.
                    auto coreCoords = coreWindingWindow.get_coordinates().value();
                    double sign = (coreCoords[0] < 0) ? -1.0 : 1.0;
                    windingWindowElement.set_coordinates(std::vector<double>({sign * coreCentralColumn.get_width() / 2, 0, 0}));
                }
                anyFallback = true;
            }
            else {
                windingWindowElement.set_width(bobbinWindingWindowDimensions[0]);
                windingWindowElement.set_height(bobbinWindingWindowDimensions[1]);
                windingWindowElement.set_area(bobbinWindingWindowDimensions[0] * bobbinWindingWindowDimensions[1]);
                if (windowIndex == 0) {
                    windingWindowElement.set_coordinates(std::vector<double>({coreCentralColumn.get_width() / 2 + columnThickness + bobbinWindingWindowDimensions[0] / 2, 0, 0}));
                }
                else {
                    // Mirror across the centre column for additional windows.
                    auto coreCoords = coreWindingWindow.get_coordinates().value();
                    double sign = (coreCoords[0] < 0) ? -1.0 : 1.0;
                    windingWindowElement.set_coordinates(std::vector<double>({sign * (coreCentralColumn.get_width() / 2 + columnThickness + bobbinWindingWindowDimensions[0] / 2), 0, 0}));
                }
            }
        }
        else {
            windingWindowElement.set_radial_height(bobbinWindingWindowDimensions[0]);
            windingWindowElement.set_angle(bobbinWindingWindowDimensions[1]);
            windingWindowElement.set_area(std::numbers::pi * pow(bobbinWindingWindowDimensions[0], 2) * bobbinWindingWindowDimensions[1] / 360);
            windingWindowElement.set_coordinates(std::vector<double>({bobbinWindingWindowDimensions[0], 0, 0}));
        }
        windingWindowElement.set_shape(bobbinWindingWindowShape);
        // Multi-column winding support: carry the window->column edge from the core
        // window so coil placement can resolve which column this bobbin window wraps.
        if (coreWindingWindow.get_column()) {
            windingWindowElement.set_column(coreWindingWindow.get_column());
        }
        // Carry a windingOrder set on the core's window (U serpentine vs Z dragback) so
        // Coil::get_winding_order finds it on the autocompleted bobbin (ABT #352).
        if (coreWindingWindow.get_winding_order()) {
            windingWindowElement.set_winding_order(coreWindingWindow.get_winding_order());
        }

        if (bobbinWindingWindowShape == WindingWindowShape::RECTANGULAR) {
            if ((windingWindowElement.get_width().value() < 0) || (windingWindowElement.get_width().value() > 1)) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened in section bobbin first : " + std::to_string(bobbinWindingWindowDimensions[0]));
            }
            if ((windingWindowElement.get_height().value() < 0) || (windingWindowElement.get_height().value() > 1)) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened in section bobbin second : " + std::to_string(bobbinWindingWindowDimensions[1]));
            }
        }
        else {
            if ((windingWindowElement.get_radial_height().value() < 0) || (windingWindowElement.get_radial_height().value() > 1)) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened in section bobbin first : " + std::to_string(bobbinWindingWindowDimensions[0]));
            }
            if ((windingWindowElement.get_angle().value() < 0) || (windingWindowElement.get_angle().value() > 360)) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something wrong happened in section bobbin second : " + std::to_string(bobbinWindingWindowDimensions[1]));
            }
        }
        bobbinWindingWindows.push_back(windingWindowElement);
    }

    if (bobbinWindingWindowShape == WindingWindowShape::RECTANGULAR) {
        if (anyFallback) {
            coreBobbinProcessedDescription.set_wall_thickness(0);
            coreBobbinProcessedDescription.set_column_thickness(0);
        }
        else {
            coreBobbinProcessedDescription.set_wall_thickness(wallThickness);
            coreBobbinProcessedDescription.set_column_thickness(columnThickness);
        }
    }
    else {
        coreBobbinProcessedDescription.set_wall_thickness(0);
        // Toroid: no bobbin plastic, but carry the coating folded into columnThickness above so
        // the coated-OD outer wrap is preserved (and cancels out of get_air_cored_reluctance).
        coreBobbinProcessedDescription.set_column_thickness(columnThickness);

        // THE EDGE THE WIRE IS PULLED OVER. A turn on a toroid is a closed loop around the ring
        // cross-section, so it bends at that section's edges and nowhere else -- there is no
        // moulded former corner here, and the bore-follows-the-column rule of create_quick_bobbin
        // (column corner + wall thickness) is the wrong rule for a part that has no wall. MAS names this case directly: cornerRadius is "the radius of the core
        // cross-section edges (or of its coating, when coated), which is what the wire is pulled
        // over".
        //
        // What that radius is, from the sources: NOTHING publishes the bare ferrite edge as a
        // number. IEC 62317-12 dimensions a ring core as A/B/C and admits the chamfer only
        // through the effective height; the MMPA/IMA "Standard Specification for Ferrite Toroid
        // Cores" says only that "the toroid corners shall not be sharp or rough" (4.2.4-4.2.5);
        // Fair-Rite states its toroids are "supplied burnished to break sharp edges"; TDK gives
        // the treatment by size tier (small = edges rounded by tumbling, medium/large = chamfer)
        // and no dimension. The one quantity that IS dimensioned on the winding surface is the
        // COATING: Ferroxcube draws PA11 at ~0.3 mm on its TN ring cores, TDK specifies epoxy
        // < 0.4 mm and parylene at 12.7 or 25 um, and Magnetics' coated-vs-uncoated limits imply
        // ~0.3-0.4 mm of epoxy buildup per surface.
        //
        // So the jacket is what we can source, and it is also what the wire actually touches: a
        // conformal coating cannot reproduce an edge sharper than itself, and the tumbled or
        // chamfered ferrite underneath only adds to it. Core::get_toroid_edge_radius() carries
        // that resolution -- the drawn ring-core value, floored at this part's own coating and
        // clamped to what the ring section can geometrically carry.
        //
        // It is deliberately NOT get_coating_thickness(). That datum is the dielectric path
        // normal to the flat faces, which is what StrayCapacitance integrates over and what the
        // outer-wrap fold above uses; this one is the curvature at the corner. Reusing a single
        // number for both would tie the windability verdict to a capacitance constant, and moving
        // either would silently move the other.
        //
        // Unlike that OUTER-WRAP fold -- which takes only an EXPLICIT coating, because inflating
        // the wound OD from a jacket the catalogue never claimed would move mean turn length and
        // reluctance -- the edge radius resolves for every toroid, defaults and all: a toroid
        // ships jacketed even when the catalogue omits it, and a bare-ferrite toroid wound with
        // bare wire is not a real part.
        coreBobbinProcessedDescription.set_column_corner_radius(core.get_toroid_edge_radius());
    }

    // NOTE: column_depth/column_shape/column_width describe the centre/main
    // column only. Multi-window cores store per-window geometry in
    // winding_windows[]; per-column physical dimensions are not represented
    // (v2 work).
    coreBobbinProcessedDescription.set_winding_windows(bobbinWindingWindows);
    coreBobbinProcessedDescription.set_column_shape(coreCentralColumn.get_shape());
    if (bobbinWindingWindowShape == WindingWindowShape::RECTANGULAR &&
        (coreCentralColumn.get_shape() == ColumnShape::RECTANGULAR ||
         coreCentralColumn.get_shape() == ColumnShape::IRREGULAR)) {
        // The bore fits the column with no clearance (column_width below is the core half-width
        // plus the wall, nothing more), so the bore's inside corner IS the column's corner
        // (get_core_column_corner_radius: a corner radius, EFD's chamfer, or 0 for a column MAS
        // draws square), and the moulded wall carries it outwards by its thickness -- the same
        // derivation the lateral-leg frame in Coil::get_wound_column_frame_for_section uses.
        coreBobbinProcessedDescription.set_column_corner_radius(get_moulded_outside_corner_radius(
            get_core_column_corner_radius(coreCentralColumn, core, true),
            coreBobbinProcessedDescription.get_column_thickness()));
    }
    coreBobbinProcessedDescription.set_column_depth(coreCentralColumn.get_depth() / 2 + columnThickness);
    coreBobbinProcessedDescription.set_column_width(coreCentralColumn.get_width() / 2 + columnThickness);
    coreBobbinProcessedDescription.set_coordinates(std::vector<double>({0, 0, 0}));

    // ABT #1220: pins only when asked for; absent leaves the bobbin exactly as it always was.
    if (pinsOrientation) {
        auto synthesised = synthesise_quick_bobbin_pinout(core, pinsOrientation.value());
        coreBobbinProcessedDescription.set_pins(
            expand_pinout(synthesised.pinout, pinsOrientation.value(), synthesised.pinRailDistance));
    }

    Bobbin bobbin;
    bobbin.set_processed_description(coreBobbinProcessedDescription);
    auto windingWindowCoordinates = bobbin.get_winding_window_coordinates(0);
    return bobbin;
}

namespace {

// ABT #1220: the quick-bobbin pin rules, generated by scripts/derive_quick_bobbin_pins.py.
const json& quick_bobbin_pin_rules() {
    static const json rules = [] {
        auto fs = cmrc::dfmData::get_filesystem();
        auto data = fs.open("src/data/quick_bobbin_pins.json");
        return json::parse(std::string(data.begin(), data.end()));
    }();
    return rules;
}

// By value: GCC's -Wdangling-reference (an error on MKF) flags a reference returned from a call
// with temporary string arguments, and the blocks are small.
json quick_bobbin_rule(const json& block, const std::string& key, const std::string& where) {
    if (!block.contains(key) || block.at(key).is_null()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "src/data/quick_bobbin_pins.json has no '" + key + "' in " + where + ".");
    }
    return block.at(key);
}

// Every summary in the table is {footprints, minimum, median, maximum}; MKF uses the median.
double quick_bobbin_median(const json& block, const std::string& key, const std::string& where) {
    return quick_bobbin_rule(quick_bobbin_rule(block, key, where), "median", where + "." + key).get<double>();
}

std::string format_mm(double metres) {
    std::ostringstream stream;
    stream.setf(std::ios::fixed);
    stream.precision(3);
    stream << metres * 1000.0 << " mm";
    return stream.str();
}

}  // namespace

Bobbin::SynthesisedPinout Bobbin::synthesise_quick_bobbin_pinout(const Core& core, MAS::OrientationEnum orientation) {
    if (!core.get_processed_description()) {
        throw CoreNotProcessedException("needed to size the quick bobbin's pins");
    }
    const auto& rules = quick_bobbin_pin_rules();
    const std::string family = to_string(core.get_shape_family());
    const std::string shapeName = core.get_shape_name();

    // The construction class of the core's family.
    std::string rulesClass;
    std::string knownFamilies;
    const json classes = quick_bobbin_rule(rules, "classes", "the table");
    for (const auto& [className, classRules] : classes.items()) {
        const json classFamilies = quick_bobbin_rule(classRules, "coreShapeFamilies", className);
        for (const auto& classFamily : classFamilies) {
            knownFamilies += (knownFamilies.empty() ? "" : ", ") + classFamily.get<std::string>();
            if (classFamily.get<std::string>() == family) {
                rulesClass = className;
            }
        }
    }
    if (rulesClass.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Cannot synthesise quick-bobbin pins for core '" + shapeName + "': no catalogue former of core family '" +
            family + "' states its pin geometry, so there is nothing to size a pinout from. Families with evidence "
            "(src/data/quick_bobbin_pins.json): " + knownFamilies + ".");
    }
    const json classRules = rules.at("classes").at(rulesClass);
    const std::string orientationName = orientation == MAS::OrientationEnum::VERTICAL ? "vertical" : "horizontal";
    const std::string clearanceKey = orientationName + "RowClearance";
    if (!classRules.contains(clearanceKey) || classRules.at(clearanceKey).is_null()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Cannot synthesise " + orientationName + " quick-bobbin pins for core '" + shapeName + "': the catalogue "
            "has no " + orientationName + " former of class " + rulesClass + " (families of core '" + family +
            "') with pin geometry, so its row distance cannot be sized.");
    }

    const double grid = quick_bobbin_rule(rules, "grid", "the table").get<double>();
    const int64_t minimumPinsPerRow = quick_bobbin_rule(rules, "minimumPinsPerRow", "the table").get<int64_t>();
    const double width = core.get_width();

    // Pitch: the band holding the core width.
    std::optional<double> pitch;
    const json pitchBands = quick_bobbin_rule(classRules, "pitchBands", rulesClass);
    for (const auto& band : pitchBands) {
        const double lower = band.at("minimumCoreWidth").get<double>();
        const bool open = band.at("maximumCoreWidth").is_null();
        if (width >= lower && (open || width < band.at("maximumCoreWidth").get<double>())) {
            pitch = band.at("pitch").get<double>();
            break;
        }
    }
    if (!pitch) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "src/data/quick_bobbin_pins.json class " + rulesClass + " has no pitch band holding a core width of " +
            format_mm(width) + ".");
    }

    // Pins per row: as many as fit along the core width, one edge margin in from each end.
    const double edgeMargin = quick_bobbin_median(classRules, "edgeMargin", rulesClass);
    const double usableLength = width - 2 * edgeMargin;
    const int64_t pinsPerRow = usableLength < 0
        ? 0
        : static_cast<int64_t>(std::floor(usableLength / pitch.value() + 1e-9)) + 1;
    if (pinsPerRow < minimumPinsPerRow) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Cannot synthesise quick-bobbin pins for core '" + shapeName + "': its width of " + format_mm(width) +
            " less an edge margin of " + format_mm(edgeMargin) + " per end leaves " + format_mm(usableLength) +
            ", which holds " + std::to_string(pinsPerRow) + " pin(s) at the " + format_mm(pitch.value()) +
            " pitch of class " + rulesClass + "; a row needs at least " + std::to_string(minimumPinsPerRow) + ".");
    }

    // Row distance: the smallest grid multiple that puts each row the clearance beyond the core.
    const double pinDiameter = quick_bobbin_median(rules, "pinDiameter", "the table");
    const double pinLength = quick_bobbin_median(rules, "pinLength", "the table");
    const double clearance = quick_bobbin_median(classRules, clearanceKey, rulesClass);
    double coreSpanAcrossRows;
    if (orientation == MAS::OrientationEnum::VERTICAL) {
        coreSpanAcrossRows = core.get_depth();
    }
    else {
        const auto windingWindows = core.get_processed_description()->get_winding_windows();
        if (windingWindows.empty() || !windingWindows[0].get_height()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Cannot synthesise horizontal quick-bobbin pins for core '" + shapeName + "': its main winding window "
                "has no height, and a horizontal former's rows sit on the end flanges either side of it.");
        }
        coreSpanAcrossRows = windingWindows[0].get_height().value();
    }
    const double rowDistance = std::ceil((coreSpanAcrossRows + 2 * clearance) / grid - 1e-9) * grid;
    if (orientation == MAS::OrientationEnum::VERTICAL && !(rowDistance / 2 - pinDiameter / 2 > core.get_depth() / 2)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Cannot synthesise vertical quick-bobbin pins for core '" + shapeName + "': rows " + format_mm(rowDistance) +
            " apart with " + format_mm(pinDiameter) + " pins do not clear its depth of " + format_mm(core.get_depth()) + ".");
    }

    // Rail: the core's outer face along the pin direction, plus the catalogue standoff.
    const double railStandoff = quick_bobbin_median(rules, "railStandoff", "the table");
    const double outerFace = orientation == MAS::OrientationEnum::VERTICAL ? core.get_height() / 2 : core.get_depth() / 2;

    MAS::Pin pinDescription;
    pinDescription.set_shape(MAS::PinShape::ROUND);
    pinDescription.set_type(MAS::PinDescriptionType::THT);
    pinDescription.set_dimensions(std::vector<double>({pinDiameter, pinDiameter, pinLength}));

    MAS::Pinout pinout;
    pinout.set_number_pins(2 * pinsPerRow);
    pinout.set_number_rows(2);
    pinout.set_number_pins_per_row(std::vector<int64_t>({pinsPerRow, pinsPerRow}));
    pinout.set_pitch(pitch.value());
    pinout.set_row_distance(rowDistance);
    pinout.set_pin_description(pinDescription);

    return {pinout, outerFace + railStandoff, rulesClass};
}

std::vector<double> Bobbin::get_winding_window_dimensions(size_t windingWindowIndex) {
    if (get_winding_window_shape(windingWindowIndex) == WindingWindowShape::RECTANGULAR) {
        double width = get_processed_description()->get_winding_windows()[windingWindowIndex].get_width().value();
        double height = get_processed_description()->get_winding_windows()[windingWindowIndex].get_height().value();
        return {width, height};
    }
    else {
        double radialHeight = get_processed_description()->get_winding_windows()[windingWindowIndex].get_radial_height().value();
        double angle = get_processed_description()->get_winding_windows()[windingWindowIndex].get_angle().value();
        return {radialHeight, angle};
    }
}


double Bobbin::get_winding_window_area(size_t windingWindowIndex) {
    if (windingWindowIndex >= get_processed_description()->get_winding_windows().size()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA, "Winding window does not exist");
    }
    auto windingWindow = get_processed_description()->get_winding_windows()[windingWindowIndex];
    if (get_processed_description()->get_winding_windows()[windingWindowIndex].get_area()) {
        return windingWindow.get_area().value();
    }
    else {
        if (get_winding_window_shape(windingWindowIndex) == WindingWindowShape::RECTANGULAR) {
            double width = windingWindow.get_width().value();
            double height = windingWindow.get_height().value();
            return width * height;
        }
        else {
            double radialHeight = windingWindow.get_radial_height().value();
            double angle = windingWindow.get_angle().value();
            return std::numbers::pi * pow(radialHeight, 2) * angle / 360;
        }
    }
}

std::vector<double> Bobbin::get_winding_window_coordinates(size_t windingWindowIndex) {
    return get_processed_description()->get_winding_windows()[windingWindowIndex].get_coordinates().value();
}

std::pair<double, double> Bobbin::get_column_and_wall_thickness(size_t windingWindowIndex) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    auto bobbinProcessedDescription = get_processed_description().value();
    auto windingWindows = bobbinProcessedDescription.get_winding_windows();
    if (windingWindowIndex >= windingWindows.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Invalid windingWindowIndex: " + std::to_string(windingWindowIndex) +
                                    ", bobbin only has " + std::to_string(windingWindows.size()) + " winding windows.");
    }

    double columnThickness = bobbinProcessedDescription.get_column_thickness();
    double wallThickness = bobbinProcessedDescription.get_wall_thickness();
    // ABT #1175: a chamber is bounded along the column axis by a flange or by a divider. The
    // divider(s) touching this window are the ones whose faces coincide with the window's top or
    // bottom edge; the thinner bounding wall is the one that limits the barrier.
    auto dividers = bobbinProcessedDescription.get_dividers();
    if (dividers && !dividers->empty()) {
        const auto& window = windingWindows[windingWindowIndex];
        if (!window.get_coordinates() || !window.get_height()) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Winding window " + std::to_string(windingWindowIndex) + " of a chambered bobbin has no coordinates or height.");
        }
        double top = window.get_coordinates().value()[1] + window.get_height().value() / 2;
        double bottom = window.get_coordinates().value()[1] - window.get_height().value() / 2;
        const double touchTolerance = 1e-9;
        for (const auto& divider : dividers.value()) {
            double dividerTop = divider.get_coordinates()[1] + divider.get_thickness() / 2;
            double dividerBottom = divider.get_coordinates()[1] - divider.get_thickness() / 2;
            if (std::abs(dividerBottom - top) < touchTolerance || std::abs(dividerTop - bottom) < touchTolerance) {
                wallThickness = std::min(wallThickness, divider.get_thickness());
            }
        }
    }
    return {columnThickness, wallThickness};
}

bool Bobbin::has_chamber_geometry(const BobbinFunctionalDescription& functionalDescription) {
    auto numberChambers = functionalDescription.get_number_chambers();
    if (!numberChambers || numberChambers.value() <= 1) {
        return true;
    }
    auto dimensions = functionalDescription.get_dimensions();
    for (int64_t chamberIndex = 1; chamberIndex <= numberChambers.value(); ++chamberIndex) {
        if (!dimensions.contains("c" + std::to_string(chamberIndex))) {
            return false;
        }
        if (chamberIndex < numberChambers.value() && !dimensions.contains("w" + std::to_string(chamberIndex))) {
            return false;
        }
    }
    return true;
}

WindingWindowElement Bobbin::split_winding_window_into_chambers(CoreBobbinProcessedDescription& processedDescription,
                                                                const BobbinFunctionalDescription& functionalDescription,
                                                                const std::string& bobbinName) {
    if (!functionalDescription.get_number_chambers()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "' has no numberChambers, so there are no chambers to split its window into.");
    }
    const int64_t numberChambers = functionalDescription.get_number_chambers().value();
    if (numberChambers < 2) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "' declares numberChambers " + std::to_string(numberChambers) +
            "; only a former with two or more chambers has a window to split.");
    }
    auto windingWindows = processedDescription.get_winding_windows();
    if (windingWindows.size() != 1) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "': its family processor produced " + std::to_string(windingWindows.size()) +
            " winding windows; a chamber split starts from exactly one envelope window.");
    }
    const WindingWindowElement envelope = windingWindows[0];
    if (!envelope.get_width() || !envelope.get_height() || !envelope.get_coordinates() ||
        (envelope.get_shape() && envelope.get_shape().value() != WindingWindowShape::RECTANGULAR)) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "' declares " + std::to_string(numberChambers) +
            " chambers but its winding window is not a rectangular window with width, height and coordinates; "
            "chambers stack along a column axis, which a toroidal window does not have.");
    }

    // Every label, positive, and nothing beyond the declared count: a record that names a c3 on a
    // two-chamber former contradicts itself, and picking one reading would be a guess.
    auto dimensions = flatten_dimensions(functionalDescription.get_dimensions());
    auto readLabel = [&](const std::string& label) {
        auto found = dimensions.find(label);
        if (found == dimensions.end()) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "' declares numberChambers " + std::to_string(numberChambers) +
                " but its dimensions carry no '" + label + "'. A chambered window is split only from the "
                "drawing's chamber widths c1..cN and wall thicknesses w1..w(N-1) (MAS docs/magnetic/coil.md); "
                "without them the walls are unknown and the window is not split by invention.");
        }
        if (!(found->second > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': chamber label '" + label + "' is " + std::to_string(found->second) +
                " m; chamber widths and wall thicknesses must be positive.");
        }
        return found->second;
    };
    std::vector<double> chamberWidths;
    std::vector<double> wallThicknesses;
    for (int64_t chamberIndex = 1; chamberIndex <= numberChambers; ++chamberIndex) {
        chamberWidths.push_back(readLabel("c" + std::to_string(chamberIndex)));
        if (chamberIndex < numberChambers) {
            wallThicknesses.push_back(readLabel("w" + std::to_string(chamberIndex)));
        }
    }
    for (const auto& label : {std::string("c") + std::to_string(numberChambers + 1), std::string("w") + std::to_string(numberChambers)}) {
        if (dimensions.contains(label)) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "' declares numberChambers " + std::to_string(numberChambers) +
                " but also carries '" + label + "', which belongs to a former with more chambers.");
        }
    }

    double stack = 0;
    for (auto width : chamberWidths) {
        stack += width;
    }
    for (auto thickness : wallThicknesses) {
        stack += thickness;
    }
    // The stack is the drawing's winding length between the flange faces, so it has to fit
    // between the OUTER faces of the flanges the family dimensions describe.
    double outerLength = envelope.get_height().value() + 2 * processedDescription.get_wall_thickness();
    const double fitTolerance = 1e-9;
    if (stack > outerLength + fitTolerance) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "': its chambers and walls stack to " + std::to_string(stack) +
            " m along the column, longer than the " + std::to_string(outerLength) +
            " m between the outer faces of its flanges. The chamber labels and the family dimensions contradict each other.");
    }

    double centerX = envelope.get_coordinates().value()[0];
    double centerY = envelope.get_coordinates().value()[1];
    double width = envelope.get_width().value();
    std::vector<WindingWindowElement> chambers;
    std::vector<BobbinDivider> dividers;
    double cursor = centerY + stack / 2;
    for (size_t chamberIndex = 0; chamberIndex < chamberWidths.size(); ++chamberIndex) {
        WindingWindowElement chamber = envelope;
        double chamberWidth = chamberWidths[chamberIndex];
        chamber.set_height(chamberWidth);
        chamber.set_coordinates(std::vector<double>{centerX, cursor - chamberWidth / 2});
        chamber.set_area(width * chamberWidth);
        chambers.push_back(chamber);
        cursor -= chamberWidth;
        if (chamberIndex < wallThicknesses.size()) {
            BobbinDivider divider;
            divider.set_thickness(wallThicknesses[chamberIndex]);
            divider.set_coordinates(std::vector<double>{0, cursor - wallThicknesses[chamberIndex] / 2, 0});
            dividers.push_back(divider);
            cursor -= wallThicknesses[chamberIndex];
        }
    }
    processedDescription.set_winding_windows(chambers);
    processedDescription.set_dividers(dividers);

    WindingWindowElement stackEnvelope = envelope;
    stackEnvelope.set_height(stack);
    stackEnvelope.set_area(width * stack);
    return stackEnvelope;
}

size_t Bobbin::get_number_chambers() {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    auto dividers = get_processed_description()->get_dividers();
    return dividers ? dividers->size() + 1 : 1;
}

std::vector<BobbinDivider> Bobbin::get_dividers() {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    auto dividers = get_processed_description()->get_dividers();
    return dividers ? dividers.value() : std::vector<BobbinDivider>{};
}

bool Bobbin::are_windows_chambers_of_same_column(size_t firstWindingWindowIndex, size_t secondWindingWindowIndex) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    auto windingWindows = get_processed_description()->get_winding_windows();
    if (firstWindingWindowIndex >= windingWindows.size() || secondWindingWindowIndex >= windingWindows.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Invalid winding window index " +
            std::to_string(std::max(firstWindingWindowIndex, secondWindingWindowIndex)) + ", bobbin only has " +
            std::to_string(windingWindows.size()) + " winding windows.");
    }
    if (get_dividers().empty()) {
        return false;
    }
    // Schema default: an absent column is the main column, the same for every window.
    auto firstColumn = windingWindows[firstWindingWindowIndex].get_column();
    auto secondColumn = windingWindows[secondWindingWindowIndex].get_column();
    return bool(firstColumn) == bool(secondColumn) && (!firstColumn || firstColumn.value() == secondColumn.value());
}

std::vector<size_t> Bobbin::get_dividers_between_windows(size_t firstWindingWindowIndex, size_t secondWindingWindowIndex) {
    std::vector<size_t> between;
    if (firstWindingWindowIndex == secondWindingWindowIndex ||
        !are_windows_chambers_of_same_column(firstWindingWindowIndex, secondWindingWindowIndex)) {
        return between;
    }
    auto windingWindows = get_processed_description()->get_winding_windows();
    double firstY = windingWindows[firstWindingWindowIndex].get_coordinates().value()[1];
    double secondY = windingWindows[secondWindingWindowIndex].get_coordinates().value()[1];
    double low = std::min(firstY, secondY);
    double high = std::max(firstY, secondY);
    auto dividers = get_dividers();
    for (size_t dividerIndex = 0; dividerIndex < dividers.size(); ++dividerIndex) {
        double dividerY = dividers[dividerIndex].get_coordinates()[1];
        if (dividerY > low && dividerY < high) {
            between.push_back(dividerIndex);
        }
    }
    return between;
}

WindingOrientation Bobbin::get_winding_window_sections_orientation(size_t windingWindowIndex) {
    if (windingWindowIndex >= get_processed_description()->get_winding_windows().size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Invalid windingWindowIndex: " + std::to_string(windingWindowIndex) + ", bobbin only has" + std::to_string(get_processed_description()->get_winding_windows().size()) + " winding windows.");
    }
    if (!get_processed_description()->get_winding_windows()[windingWindowIndex].get_sections_orientation()) {
        if (get_winding_window_shape() == WindingWindowShape::ROUND) {
            return defaults.defaultRoundWindowSectionsOrientation;
        }
        else {
            return defaults.defaultRectangularWindowSectionsOrientation;
        }
    }
    return get_processed_description()->get_winding_windows()[windingWindowIndex].get_sections_orientation().value();
}

CoilAlignment Bobbin::get_winding_window_sections_alignment(size_t windingWindowIndex) {
    if (windingWindowIndex >= get_processed_description()->get_winding_windows().size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Invalid windingWindowIndex: " + std::to_string(windingWindowIndex) + ", bobbin only has" + std::to_string(get_processed_description()->get_winding_windows().size()) + " winding windows.");
    }
    if (!get_processed_description()->get_winding_windows()[windingWindowIndex].get_sections_alignment()) {
        if (get_winding_window_shape() == WindingWindowShape::ROUND) {
            return defaults.defaultRoundWindowSectionsAlignment;
        }
        else {
            return defaults.defaultRectangularWindowSectionsAlignment;
        }
    }
    return get_processed_description()->get_winding_windows()[windingWindowIndex].get_sections_alignment().value();
}

WindingWindowShape Bobbin::get_winding_window_shape(size_t windingWindowIndex) {
    if (get_processed_description() && windingWindowIndex >= get_processed_description()->get_winding_windows().size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Invalid windingWindowIndex: " + std::to_string(windingWindowIndex) + ", bobbin only has" + std::to_string(get_processed_description()->get_winding_windows().size()) + " winding windows.");
    }
    if (!get_processed_description()) {
        // ABT #631: find_bobbin_by_name returns a bobbin with NEITHER description for the
        // documented placeholder names ("basic"/"Basic"/"Dummy"/"None"), and Coil::resolve_bobbin
        // hands that straight to callers. Dereferencing the disengaged optional here is undefined
        // behaviour, not an exception: it reads whatever the returned-by-value optional's storage
        // happens to contain as a std::string. Say what is actually wrong instead.
        if (!get_functional_description()) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin has neither a processedDescription nor a functionalDescription: it is an "
                "unresolved placeholder ('basic'/'Dummy'/'None') and must be resolved against the "
                "core (magnetic_autocomplete, or Bobbin::create_quick_bobbin) before its winding "
                "window can be queried.");
        }
        auto coreShapeName = get_functional_description()->get_shape();
        auto coreShape = find_core_shape_by_name(coreShapeName);
        if (coreShape.get_family() == CoreShapeFamily::T) {
            return WindingWindowShape::ROUND;
        }
        else {
            return WindingWindowShape::RECTANGULAR;
        }
    }
    if (!get_processed_description()->get_winding_windows()[windingWindowIndex].get_shape()) {
        return WindingWindowShape::RECTANGULAR;
    }
    return get_processed_description()->get_winding_windows()[windingWindowIndex].get_shape().value();
}


// ABT #1171 / WP2: a pinout is a footprint recipe; these two turn it into pins.
// The frame, the numbering and every throw are documented on the declaration in Bobbin.h.
namespace {

// The pin offsets along a row's own axis, ascending, centred on the column.
std::vector<double> row_positions(int64_t numberPinsInRow,
                                  double pitch,
                                  std::optional<double> centralPitch,
                                  size_t rowIndex) {
    if (numberPinsInRow <= 0) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout row " + std::to_string(rowIndex) + " has " + std::to_string(numberPinsInRow) +
            " pins; a row of a footprint holds at least one pin.");
    }
    if (!(pitch > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout row " + std::to_string(rowIndex) + " has a pitch of " + std::to_string(pitch) +
            " m. A pitch is the distance between two adjacent pins and cannot be zero or negative.");
    }
    std::vector<double> positions;
    if (centralPitch) {
        // The middle PAIR straddles the centre at -+ centralPitch / 2, everything outwards from
        // there steps by the row pitch. With an odd count there is no middle pair to straddle,
        // and guessing which pin owns the centre would invent the footprint.
        if (numberPinsInRow % 2 != 0) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Pinout row " + std::to_string(rowIndex) + " has " + std::to_string(numberPinsInRow) +
                " pins, an odd number, but the pinout states a centralPitch. centralPitch is the "
                "distance between the two MIDDLE pins, which an odd row does not have.");
        }
        for (int64_t i = numberPinsInRow / 2; i > 0; --i) {
            positions.push_back(-(centralPitch.value() / 2 + (i - 1) * pitch));
        }
        for (int64_t i = 0; i < numberPinsInRow / 2; ++i) {
            positions.push_back(centralPitch.value() / 2 + i * pitch);
        }
    }
    else {
        for (int64_t i = 0; i < numberPinsInRow; ++i) {
            positions.push_back((i - (numberPinsInRow - 1) / 2.0) * pitch);
        }
    }
    return positions;
}

}  // namespace

namespace {

// ABT #1207: the pin rail datum, or the reason the record does not give one. Kept apart from
// get_pin_rail_distance so process_data can tell "no rail datum" from a malformed one without
// a try/catch, and get_pin can repeat the reason to whoever asks the bobbin for a pin.
struct PinRailDatum {
    std::optional<double> distance;
    std::string missing;
};

PinRailDatum find_pin_rail_distance(const MAS::BobbinFunctionalDescription& functionalDescription) {
    PinRailDatum datum;
    if (!functionalDescription.get_orientation()) {
        datum.missing = "the record states no orientation, so it is unknown which way the pins "
                        "leave and which face of the former is the pin rail";
        return datum;
    }
    const auto orientation = functionalDescription.get_orientation().value();
    const auto family = functionalDescription.get_family();
    const auto dimensions = flatten_dimensions(functionalDescription.get_dimensions());

    // ABT #3614 / #3622: pinout.railDistance states the standoff directly, for any family and
    // orientation. A vertical PQ that also carries H1 and H3 states it twice; if the two disagree
    // the record is broken, and picking either would hide it.
    const auto statedPinout = functionalDescription.get_pinout();
    if (statedPinout && statedPinout->get_rail_distance()) {
        const double railDistance = statedPinout->get_rail_distance().value();
        if (family == MAS::BobbinFamily::PQ && orientation == MAS::OrientationEnum::VERTICAL &&
            dimensions.count("H1") && dimensions.count("H3")) {
            const double fromLabels = dimensions.at("H1") / 2 + dimensions.at("H3");
            if (std::abs(fromLabels - railDistance) > 1e-6) {
                throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                    "The pinout's railDistance (" + format_mm(railDistance) + ") and the rail labels H1/2 + H3 (" +
                    format_mm(fromLabels) + ") of this vertical PQ former put the pin standoff in two places.");
            }
        }
        datum.distance = railDistance;
        return datum;
    }

    if (family == MAS::BobbinFamily::PQ && orientation == MAS::OrientationEnum::VERTICAL) {
        // Miles-Platts PQ0010..PQ0080 drawings (ABT #1249): H1 = flange outer face to flange outer
        // face, H3 = bottom flange outer face -> pin standoff (the rail underside). The former is
        // centred on the column, so the standoff is H1/2 + H3 below the column centre. (ABT #1207
        // used c - H1/2, but c ends on the top of the core-retaining tabs, H4 above the top flange:
        // c = H4 + H1 + H3, and c - H1/2 put every pin H4 = 3-5 mm below its rail.)
        std::string absent;
        for (const auto* label : {"H1", "H3"}) {
            if (dimensions.find(label) == dimensions.end()) {
                absent += absent.empty() ? std::string("'") + label + "'" : std::string(" and '") + label + "'";
            }
        }
        if (!absent.empty()) {
            datum.missing = "a vertical PQ bobbin's pin rail is located by 'H1' (flange outer face to "
                            "flange outer face) and 'H3' (bottom flange outer face to the pin standoff), "
                            "and the record has no " + absent;
            return datum;
        }
        const double H1 = dimensions.at("H1");
        const double H3 = dimensions.at("H3");
        if (!(H1 > 0) || !(H3 > 0)) {
            datum.missing = "a vertical PQ bobbin's 'H1' (" + std::to_string(H1) + " m) and rail height 'H3' (" +
                            std::to_string(H3) + " m) must both be positive for the pin standoff to lie "
                            "beyond the bottom flange";
            return datum;
        }
        datum.distance = H1 / 2 + H3;
        return datum;
    }

    if (orientation == MAS::OrientationEnum::HORIZONTAL && dimensions.find("r1") != dimensions.end()) {
        // A horizontal former lies with its column axis parallel to the board, and its pins leave
        // downwards from a rail outboard of each end flange. 'r1' runs from the column axis to the
        // rail underside, where the pins leave (MAS docs/magnetic/coil.md, "Pin rail labels for a
        // horizontal former"; measured on the Ferroxcube CPH-ETD29-1S-13P drawing).
        const double r1 = dimensions.at("r1");
        if (!(r1 > 0)) {
            datum.missing = "a horizontal former's 'r1' (column axis to the pin standoff) is " + std::to_string(r1) +
                            " m; it must be positive for the pins to leave below the column";
            return datum;
        }
        datum.distance = r1;
        return datum;
    }

    datum.missing = "no dimension in the record locates the pin rail of a " +
                    std::string(orientation == MAS::OrientationEnum::VERTICAL ? "vertical" : "horizontal") +
                    " '" + to_string(family) + "' bobbin: a " +
                    (orientation == MAS::OrientationEnum::VERTICAL
                        ? "vertical former needs its flange-to-flange height together with the rail "
                          "height from the bottom flange's outer face to the pin standoff"
                        : "horizontal former needs the distance from the column axis to the pin "
                          "standoff ('r1', the underside of its end-flange rails)") +
                    ", and MKF reads that only from labels checked against a vendor drawing (so far: "
                    "'H1' and 'H3' on vertical PQ, 'r1' on a horizontal former). The record declares {";
    std::string declared;
    for (const auto& [key, _] : dimensions) {
        declared += (declared.empty() ? "" : ", ") + key;
    }
    datum.missing += declared + "}";
    return datum;
}

}  // namespace

namespace {

// ABT #3622: a record that states its standoff only through pinout.railDistance places pins only
// when it also draws the rail that holds them (pinout.railBlocks). Pins hung in the air, or a rail
// invented around them, are worse than no pins. Vertical PQ formers with the H1/H3 labels keep
// their own rule (ABT #1249): get_pin_rails reads their rail from the labels. So does a horizontal
// former with 'r1': get_pin_rails reads its rail from 'r1' and 'r3'. Without that exemption such a
// record kept no pins and raised nothing, and its drawing lost the rails.
std::string pin_rail_shape_missing(const MAS::BobbinFunctionalDescription& functionalDescription) {
    const auto pinout = functionalDescription.get_pinout();
    if (pinout && pinout->get_rail_blocks()) {
        return "";
    }
    if (functionalDescription.get_orientation() &&
        functionalDescription.get_orientation().value() == MAS::OrientationEnum::HORIZONTAL &&
        flatten_dimensions(functionalDescription.get_dimensions()).count("r1")) {
        return "";
    }
    if (functionalDescription.get_family() == MAS::BobbinFamily::PQ && functionalDescription.get_orientation() &&
        functionalDescription.get_orientation().value() == MAS::OrientationEnum::VERTICAL) {
        const auto dimensions = flatten_dimensions(functionalDescription.get_dimensions());
        if (dimensions.count("H1") && dimensions.count("H3")) {
            return "";
        }
    }
    return "the record locates the pin standoff (railDistance) but does not describe the pin rail that holds "
           "the pins (pinout.railBlocks), and pins hanging in the air, or a rail invented around them, are "
           "worse than no pins";
}

// ABT #3622: pinout.railBlocks expanded into boxes in the bobbin frame (as expand_pinout: column
// axis Y, rows along X; rows at -+ z on a vertical former, at -+ y on a horizontal one). Each type
// repeats as MAS defines its placement; the coordinates are those of the repetition on the
// positive side of every axis the placement mirrors. perPin follows the pins expand_pinout placed,
// so it holds whatever the footprint is.
struct RailBox {
    size_t type;
    MAS::PinRailBlockPlacement placement;
    std::array<double, 3> low;
    std::array<double, 3> high;
};

std::vector<RailBox> expand_rail_blocks(const std::vector<MAS::PinRailBlock>& railBlocks,
                                        MAS::OrientationEnum orientation,
                                        const std::vector<MAS::Pin>& pins,
                                        const std::string& bobbinName) {
    const size_t across = orientation == MAS::OrientationEnum::VERTICAL ? 2 : 1;
    std::vector<double> rowSides;
    for (const auto& pin : pins) {
        const double side = pin.get_coordinates().value()[across];
        if (side == 0) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': pin '" + pin.get_name().value_or("<unnamed>") + "' sits on the column's "
                "mid-plane, in neither of the two rows that pinout.railBlocks mirrors its blocks between.");
        }
        const double sign = side < 0 ? -1.0 : 1.0;
        if (std::find(rowSides.begin(), rowSides.end(), sign) == rowSides.end()) {
            rowSides.push_back(sign);
        }
    }
    std::sort(rowSides.begin(), rowSides.end());
    std::vector<RailBox> boxes;
    for (size_t type = 0; type < railBlocks.size(); ++type) {
        const auto& block = railBlocks[type];
        const auto& size = block.get_dimensions();
        const auto& centre = block.get_coordinates();
        if (size.size() != 3 || centre.size() != 3 || !(size[0] > 0 && size[1] > 0 && size[2] > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': pin rail block " + std::to_string(type) + " needs three positive "
                "dimensions and three coordinates.");
        }
        auto add = [&](double x, double acrossSign) {
            RailBox box{type, block.get_placement(), {}, {}};
            std::array<double, 3> c = {x, centre[1], centre[2]};
            c[across] *= acrossSign;
            for (size_t axis = 0; axis < 3; ++axis) {
                box.low[axis] = c[axis] - size[axis] / 2;
                box.high[axis] = c[axis] + size[axis] / 2;
            }
            boxes.push_back(box);
        };
        switch (block.get_placement()) {
            case MAS::PinRailBlockPlacement::PER_PIN:
                for (const auto& pin : pins) {
                    const auto p = pin.get_coordinates().value();
                    add(p[0] + centre[0], p[across] < 0 ? -1.0 : 1.0);
                }
                break;
            case MAS::PinRailBlockPlacement::PER_ROW:
                for (double sign : rowSides) {
                    add(centre[0], sign);
                }
                break;
            case MAS::PinRailBlockPlacement::PER_END:
                add(centre[0], 1.0);
                add(-centre[0], 1.0);
                break;
            case MAS::PinRailBlockPlacement::PER_CORNER:
                for (double sign : rowSides) {
                    add(centre[0], sign);
                    add(-centre[0], sign);
                }
                break;
            case MAS::PinRailBlockPlacement::SINGLE:
                add(centre[0], 1.0);
                break;
        }
    }
    return boxes;
}

// ABT #3622 (Alf, 2026-12-14: "pin from the tower"): a pin starts where it leaves its rail block,
// not at the standoff. Where the drawing has the towers above the standoff, the visible piece
// between them is where the wire is wrapped. The tip stays where the catalogue puts it (standoff
// + stated length), so only the top end moves. The block a pin leaves is the outermost one,
// along the pin, whose footprint holds the pin's axis.
void start_pins_at_their_rail(std::vector<MAS::Pin>& pins, const std::vector<RailBox>& boxes,
                              MAS::OrientationEnum orientation, const std::string& bobbinName) {
    const size_t along = orientation == MAS::OrientationEnum::VERTICAL ? 1 : 2;
    const size_t across = orientation == MAS::OrientationEnum::VERTICAL ? 2 : 1;
    for (auto& pin : pins) {
        auto coordinates = pin.get_coordinates().value();
        auto dimensions = pin.get_dimensions();
        const double tip = coordinates[along] - dimensions[2] / 2;
        std::optional<double> face;
        for (const auto& box : boxes) {
            if (coordinates[0] >= box.low[0] && coordinates[0] <= box.high[0] &&
                coordinates[across] >= box.low[across] && coordinates[across] <= box.high[across]) {
                face = face ? std::min(face.value(), box.low[along]) : box.low[along];
            }
        }
        if (!face) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': no block of pinout.railBlocks holds pin '" + pin.get_name().value_or("<unnamed>") +
                "' at x = " + format_mm(coordinates[0]) + ", " + (across == 2 ? "z" : "y") + " = " +
                format_mm(coordinates[across]) + ": the rail and the footprint disagree.");
        }
        if (!(face.value() > tip)) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': pin '" + pin.get_name().value_or("<unnamed>") + "' would leave its rail block at " +
                format_mm(-face.value()) + " from the column centre, beyond its own tip at " + format_mm(-tip) + ".");
        }
        coordinates[along] = (face.value() + tip) / 2;
        dimensions[2] = face.value() - tip;
        pin.set_coordinates(coordinates);
        pin.set_dimensions(dimensions);
    }
}

}  // namespace

double Bobbin::get_pin_rail_distance(const MAS::BobbinFunctionalDescription& functionalDescription) {
    auto datum = find_pin_rail_distance(functionalDescription);
    if (!datum.distance) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Cannot place pins: " + datum.missing + ". A pin hung from a flange face instead runs "
            "through the core's back plate, and an invented standoff is worse than no pin.");
    }
    return datum.distance.value();
}

bool Bobbin::has_base() const {
    return get_functional_description() && get_functional_description()->get_base().has_value();
}

MAS::BobbinBase Bobbin::get_base() const {
    if (!has_base()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + get_name().value_or("<unnamed>") + "' has no toroid base (functionalDescription.base).");
    }
    return get_functional_description()->get_base().value();
}

bool Bobbin::is_toroid_base_record(const BobbinFunctionalDescription& functionalDescription) {
    if (functionalDescription.get_family() != BobbinFamily::T || !functionalDescription.get_base()) {
        return false;
    }
    const auto& dimensions = functionalDescription.get_dimensions();
    return !dimensions.count("A") && !dimensions.count("B") && !dimensions.count("C");
}

MAS::OrientationEnum Bobbin::get_toroid_base_pin_orientation(const MAS::BobbinBase& base) {
    // Ring flat (horizontal mounting): pins along -Y, which is expand_pinout's VERTICAL placement.
    // Ring on edge (vertical mounting): pins along -Z, expand_pinout's HORIZONTAL placement.
    return base.get_mounting() == MAS::OrientationEnum::HORIZONTAL ? MAS::OrientationEnum::VERTICAL
                                                                   : MAS::OrientationEnum::HORIZONTAL;
}

double Bobbin::get_toroid_base_pin_rail_distance(const MAS::BobbinFunctionalDescription& functionalDescription) {
    if (functionalDescription.get_family() != BobbinFamily::T) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "A toroid base's pin rail is asked of a family '" + to_string(functionalDescription.get_family()) +
            "' bobbin; only family t carries a toroid base.");
    }
    if (!functionalDescription.get_base()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "The family t bobbin has no base (functionalDescription.base), so nothing holds the ring above the board "
            "and there is no seating plane to start pins from.");
    }
    const auto base = functionalDescription.get_base().value();
    const auto dimensions = flatten_dimensions(functionalDescription.get_dimensions());
    const bool flat = base.get_mounting() == MAS::OrientationEnum::HORIZONTAL;
    const std::string label = flat ? "C" : "A";
    if (!functionalDescription.get_dimensions().count(label) || !(dimensions.at(label) > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            std::string("The toroid base is mounted ") + (flat ? "horizontally" : "vertically") +
            ", so its seating plane lies " + (flat ? "half the ring's HEIGHT" : "half the ring's OUTER DIAMETER") +
            " plus the standoff below the ring's centre, but the bobbin states no ring dimension '" + label +
            "'. Seat a core in the base (Bobbin::create_toroid_bobbin_on_base) before placing its pins.");
    }
    const double standoff = resolve_dimensional_values(base.get_standoff());
    if (standoff < 0) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "The toroid base states a negative standoff (" + std::to_string(standoff) + " m).");
    }
    return dimensions.at(label) / 2 + standoff;
}

Bobbin Bobbin::create_toroid_bobbin_on_base(Core core, const Bobbin& base) {
    if (core.get_shape_family() != CoreShapeFamily::T) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Only a toroidal core sits on a toroid base; core '" + core.get_shape_name() + "' is not toroidal.");
    }
    if (!base.get_functional_description() || !is_toroid_base_record(base.get_functional_description().value())) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + base.get_name().value_or("<unnamed>") + "' is not a catalogue toroid base (family t with a "
            "base and no ring dimensions A, B, C).");
    }
    if (!core.get_processed_description()) {
        core.process_data();
    }
    auto shape = flatten_dimensions(core.resolve_shape());
    const auto shapeDimensions = flatten_dimensions(shape.get_dimensions().value());
    for (const auto* label : {"A", "B", "C"}) {
        if (!shapeDimensions.count(label) || !(shapeDimensions.at(label) > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Toroidal shape '" + core.get_shape_name() + "' has no dimension '" + label + "'.");
        }
    }
    // ABT #1253 (Alf: "only a declared coating"). Only a declared coating shrinks the seated
    // winding window, as in create_quick_bobbin; a core that declares none is bare
    // (Core::get_coating_thickness() is 0), so the same core winds the same on either base.
    const double coating =
        core.get_functional_description().get_coating() ? core.get_coating_thickness() : 0.0;
    const double stacks = static_cast<double>(core.get_number_stacks());

    auto functionalDescription = base.get_functional_description().value();
    functionalDescription.set_shape(core.get_shape_name());
    std::map<std::string, Dimension> ring;
    ring["A"] = shapeDimensions.at("A") + 2 * coating;
    ring["B"] = shapeDimensions.at("B") - 2 * coating;
    ring["C"] = shapeDimensions.at("C") * stacks + 2 * coating;
    functionalDescription.set_dimensions(ring);

    Bobbin bobbin;
    bobbin.set_name(base.get_name());
    bobbin.set_manufacturer_info(base.get_manufacturer_info());
    bobbin.set_distributors_info(base.get_distributors_info());
    bobbin.set_functional_description(functionalDescription);
    bobbin.process_data();
    return bobbin;
}

std::vector<MAS::Pin> Bobbin::expand_pinout(const MAS::Pinout& pinout,
                                            MAS::OrientationEnum orientation,
                                            double pinRailDistance) {
    const int64_t numberPins = pinout.get_number_pins();
    if (numberPins <= 0) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout declares " + std::to_string(numberPins) + " pins.");
    }
    if (!pinout.get_pitch() || !pinout.get_row_distance()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout declares " + std::to_string(numberPins) + " pins but " +
            std::string(pinout.get_pitch() ? "no rowDistance" : "no pitch") +
            ", so it describes a pin COUNT and no geometry. There is no default pitch to fall "
            "back on: the record has to state pitch and rowDistance (in metres) before its pins "
            "can be placed.");
    }
    if (!pinout.get_pin_description()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout declares " + std::to_string(numberPins) + " pins with pitch and rowDistance "
            "but no pinDescription, so the pin diameter and length are unknown. bobbin.json makes "
            "pin.dimensions required, and a pin with invented dimensions is worse than no pin.");
    }
    // BY VALUE: get_pin_description() returns the optional by value, so a reference here
    // would bind into a temporary that dies at the end of this statement (-Wdangling-reference).
    const MAS::Pin pinDescription = pinout.get_pin_description().value();
    if (pinDescription.get_dimensions().size() < 3) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout's pinDescription carries " + std::to_string(pinDescription.get_dimensions().size()) +
            " dimensions; a pin needs three ([width/diameter, depth, length]) - the third is the "
            "length it protrudes, which places its centre.");
    }
    const double pinLength = pinDescription.get_dimensions()[2];
    if (!(pinLength > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout's pinDescription has a length of " + std::to_string(pinLength) + " m.");
    }

    // How many pins on each row. An explicit numberPinsPerRow always wins; otherwise the pins
    // split evenly over numberRows, and a count that does not divide evenly is a data error
    // rather than a licence to choose a split.
    std::vector<int64_t> pinsPerRow;
    if (pinout.get_number_pins_per_row()) {
        pinsPerRow = pinout.get_number_pins_per_row().value();
        int64_t total = 0;
        for (auto pins : pinsPerRow) {
            total += pins;
        }
        if (total != numberPins) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Pinout's numberPinsPerRow adds up to " + std::to_string(total) +
                " but numberPins is " + std::to_string(numberPins) + ".");
        }
        if (pinout.get_number_rows() && pinout.get_number_rows().value() != static_cast<int64_t>(pinsPerRow.size())) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Pinout declares " + std::to_string(pinout.get_number_rows().value()) +
                " rows but numberPinsPerRow lists " + std::to_string(pinsPerRow.size()) + ".");
        }
    }
    else {
        // bobbin.json documents numberRows' default as 2; reading that default is not the same
        // as inventing one.
        const int64_t numberRows = pinout.get_number_rows() ? pinout.get_number_rows().value() : 2;
        if (numberRows <= 0) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Pinout declares " + std::to_string(numberRows) + " rows.");
        }
        if (numberPins % numberRows != 0) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Pinout declares " + std::to_string(numberPins) + " pins over " +
                std::to_string(numberRows) + " rows and no numberPinsPerRow, so the split between "
                "the rows is unknown. State numberPinsPerRow.");
        }
        pinsPerRow.assign(numberRows, numberPins / numberRows);
    }

    // One pitch per row. A scalar pitch is the same on every row; an array is by row order.
    std::vector<double> pitchPerRow;
    if (std::holds_alternative<std::vector<double>>(pinout.get_pitch().value())) {
        pitchPerRow = std::get<std::vector<double>>(pinout.get_pitch().value());
        if (pitchPerRow.size() != pinsPerRow.size()) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Pinout lists " + std::to_string(pitchPerRow.size()) + " pitches for " +
                std::to_string(pinsPerRow.size()) + " rows.");
        }
    }
    else {
        pitchPerRow.assign(pinsPerRow.size(), std::get<double>(pinout.get_pitch().value()));
    }

    if (pinsPerRow.size() > 2) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout has " + std::to_string(pinsPerRow.size()) + " rows. rowDistance is a single "
            "row-to-row distance and says nothing about how three or more rows are spaced; "
            "spreading them evenly would invent the footprint.");
    }
    const double rowDistance = pinout.get_row_distance().value();
    if (!(rowDistance > 0) && pinsPerRow.size() > 1) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pinout has " + std::to_string(pinsPerRow.size()) + " rows but a rowDistance of " +
            std::to_string(rowDistance) + " m, which would stack them on top of each other.");
    }
    if (!(pinRailDistance > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Pin rail distance is " + std::to_string(pinRailDistance) + " m; the pins start at the "
            "rail's outer face, which lies outside the column, so it must be positive.");
    }

    // ABT #1207: a pin starts at the pin rail's outer face (the standoff) and its CENTRE is
    // half a pin further out. Vertical pins leave along -Y, horizontal ones along -Z; the same
    // rail distance places both, measured along the direction the pin leaves.
    const double pinCentreY = -(pinRailDistance + pinLength / 2);
    const double pinCentreZ = -(pinRailDistance + pinLength / 2);

    // centralPitch is one number for the whole pinout, the distance between the central pins. On
    // a pinout whose rows differ, such as 7 + 6 where the 6-pin row skips its centre (Ferroxcube
    // CPH-ETD29-1S-13P), it describes the rows with a middle pair; a row with a middle pin steps
    // by its pitch from that pin. When no row has a middle pair, the field describes nothing, and
    // row_positions refuses it.
    bool hasMiddlePair = false;
    for (auto pinsInRow : pinsPerRow) {
        hasMiddlePair = hasMiddlePair || pinsInRow % 2 == 0;
    }

    std::vector<MAS::Pin> pins;
    int64_t pinNumber = 1;
    for (size_t rowIndex = 0; rowIndex < pinsPerRow.size(); ++rowIndex) {
        const bool usesCentralPitch = pinsPerRow[rowIndex] % 2 == 0 || !hasMiddlePair;
        auto positions = row_positions(pinsPerRow[rowIndex], pitchPerRow[rowIndex],
                                       usesCentralPitch ? pinout.get_central_pitch() : std::nullopt, rowIndex);
        // Counter-clockwise as a ring: out along +X on row 0, back along -X on row 1.
        if (rowIndex % 2 == 1) {
            std::reverse(positions.begin(), positions.end());
        }
        // Two rows straddle the centre at -+ rowDistance / 2; a single row sits on it.
        const double rowOffset = (pinsPerRow.size() == 1)
            ? 0.0
            : (rowIndex == 0 ? -rowDistance / 2 : rowDistance / 2);
        for (auto position : positions) {
            MAS::Pin pin = pinDescription;
            pin.set_name(std::to_string(pinNumber));
            if (orientation == MAS::OrientationEnum::VERTICAL) {
                pin.set_coordinates(std::vector<double>({position, pinCentreY, rowOffset}));
            }
            else {
                // Lying on its side, the pin points along -Z; +90 degrees about X takes the
                // default vertical pin (-Y) there.
                pin.set_coordinates(std::vector<double>({position, rowOffset, pinCentreZ}));
                pin.set_rotation(std::vector<double>({90, 0, 0}));
            }
            pins.push_back(pin);
            ++pinNumber;
        }
    }
    return pins;
}

MAS::Pin Bobbin::get_pin(const std::string& name) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin has not been processed yet, so it has no pins");
    }
    auto pins = get_processed_description()->get_pins();
    if (!pins || pins->empty()) {
        std::string reason = "its pinout states no pitch, row distance or pin dimensions";
        if (get_functional_description()) {
            const auto functionalDescription = get_functional_description().value();
            const auto pinout = functionalDescription.get_pinout();
            const auto railDatum = find_pin_rail_distance(functionalDescription);
            if (pinout && pinout->get_pitch() && pinout->get_row_distance() && pinout->get_pin_description()) {
                // The footprint is complete; the rail is what is missing (ABT #1207, #3622).
                if (!railDatum.distance) {
                    reason = railDatum.missing;
                }
                else if (const auto shapeMissing = pin_rail_shape_missing(functionalDescription); !shapeMissing.empty()) {
                    reason = shapeMissing;
                }
            }
        }
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + (get_name() ? get_name().value() : std::string("<unnamed>")) +
            "' has no pins; " + reason + ".");
    }
    for (const auto& pin : pins.value()) {
        if (pin.get_name() && pin.get_name().value() == name) {
            return pin;
        }
    }
    std::string known;
    for (const auto& pin : pins.value()) {
        if (!known.empty()) {
            known += ", ";
        }
        known += pin.get_name() ? pin.get_name().value() : std::string("<unnamed>");
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT,
        "Bobbin '" + (get_name() ? get_name().value() : std::string("<unnamed>")) +
        "' has no pin named '" + name + "'. It has: " + known + ".");
}

std::vector<Bobbin::PinRailBlock> Bobbin::get_pin_rails() const {
    const std::string bobbinName = get_name() ? get_name().value() : std::string("<unnamed>");
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin '" + bobbinName + "' has not been processed yet, so it has no pin rails");
    }
    const auto processed = get_processed_description().value();
    const auto pinsOptional = processed.get_pins();
    if (!pinsOptional || pinsOptional->empty()) {
        return {};
    }
    if (get_functional_description() && get_functional_description()->get_base()) {
        // ABT #1173: a toroid base's pins stand in the base body, which is not a rail.
        return {};
    }
    const auto& pins = pinsOptional.value();

    // ABT #3622: a record that draws its rail (pinout.railBlocks) gets exactly those blocks, on
    // vertical and horizontal formers alike. A block's row is the side of the column it lies on
    // across the rows (0: negative, 1: positive); a block centred on the mid-plane counts as row 0.
    if (get_functional_description() && get_functional_description()->get_pinout() &&
        get_functional_description()->get_pinout()->get_rail_blocks()) {
        const auto functionalDescription = get_functional_description().value();
        if (!functionalDescription.get_orientation()) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "' draws its pin rail but states no orientation, so the rail's axes are unknown.");
        }
        const auto orientation = functionalDescription.get_orientation().value();
        const size_t across = orientation == MAS::OrientationEnum::VERTICAL ? 2 : 1;
        const auto boxes = expand_rail_blocks(functionalDescription.get_pinout()->get_rail_blocks().value(),
                                              orientation, pins, bobbinName);
        std::vector<PinRailBlock> drawn;
        for (size_t index = 0; index < boxes.size(); ++index) {
            const auto& box = boxes[index];
            PinRailBlock block;
            block.row = (box.low[across] + box.high[across]) / 2 > 0 ? 1 : 0;
            block.name = "rail " + std::to_string(block.row) + " block " + std::to_string(index);
            block.centre = {(box.low[0] + box.high[0]) / 2, (box.low[1] + box.high[1]) / 2, (box.low[2] + box.high[2]) / 2};
            block.halfExtents = {(box.high[0] - box.low[0]) / 2, (box.high[1] - box.low[1]) / 2, (box.high[2] - box.low[2]) / 2};
            drawn.push_back(block);
        }
        return drawn;
    }

    // A catalogue former stated horizontal carries only horizontal pins (expand_pinout rotates them
    // to leave along -Z); every other bobbin carries only vertical ones (no rotation, along -Y). A
    // horizontal quick bobbin has no rail rule: only a record's 'r1' and 'r3' describe one.
    const bool isHorizontalFormer = get_functional_description() &&
                                    get_functional_description()->get_orientation() == MAS::OrientationEnum::HORIZONTAL;
    for (const auto& pin : pins) {
        if (pin.get_rotation() && !isHorizontalFormer) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "' carries horizontal pins (pin '" + pin.get_name().value_or("<unnamed>") +
                "' is rotated) but is no catalogue horizontal former. Only a record's 'r1' and 'r3' describe the rail of a "
                "horizontal former, so this pin rail is not modelled.");
        }
        if (!pin.get_rotation() && isHorizontalFormer) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "' is a horizontal former but pin '" + pin.get_name().value_or("<unnamed>") +
                "' is not rotated, so it does not leave along -Z from the rail underside.");
        }
        if (!pin.get_coordinates() || pin.get_coordinates()->size() != 3 || pin.get_dimensions().size() < 3) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': pin '" + pin.get_name().value_or("<unnamed>") +
                "' has no 3D coordinates or no {diameter, diameter, length} dimensions, so no rail can hold it.");
        }
    }

    // Rows: expand_pinout puts row 0 on the negative side and row 1 on the positive side, at
    // -+ rowDistance/2: along Z for vertical pins, along the column axis Y for horizontal ones.
    struct Row {
        std::vector<const MAS::Pin*> pins;
    };
    Row rows[2];
    const size_t rowAxis = isHorizontalFormer ? 1 : 2;
    for (const auto& pin : pins) {
        const double rowPosition = pin.get_coordinates().value()[rowAxis];
        if (rowPosition == 0) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': pin '" + pin.get_name().value_or("<unnamed>") +
                "' sits on the column's mid-plane (" + (isHorizontalFormer ? "y" : "z") +
                " = 0), in neither pin row, so no rail can hold it.");
        }
        rows[rowPosition < 0 ? 0 : 1].pins.push_back(&pin);
    }

    // The bottom flange's outer face lies a wall thickness past the lowest edge of all the winding
    // windows. A chambered former splits its window along the column axis, so window 0 is one
    // chamber: on the two-chamber Ferroxcube CSH-EP13-2S-10P it put the face at 2.3 mm, inside
    // the former, where the flange is at 4.4 mm, and MVBpp refused the rail it hung from there.
    std::optional<double> lowestEdge;
    for (const auto& window : processed.get_winding_windows()) {
        if (!window.get_height()) {
            lowestEdge.reset();
            break;
        }
        const auto coordinates = window.get_coordinates();
        const double centre = coordinates && coordinates->size() > 1 ? (*coordinates)[1] : 0;
        const double edge = centre - window.get_height().value() / 2;
        lowestEdge = lowestEdge ? std::min(*lowestEdge, edge) : edge;
    }
    if (!lowestEdge) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "' has no winding window, or one without a height, so the bottom flange's outer "
            "face, where the pin rails hang from, is unknown.");
    }
    const double flangeFace = *lowestEdge - processed.get_wall_thickness();

    auto pinTop = [](const MAS::Pin& pin) { return pin.get_coordinates().value()[1] + pin.get_dimensions()[2] / 2; };
    auto pinName = [](const MAS::Pin& pin) { return pin.get_name().value_or("<unnamed>"); };
    auto boxFromBounds = [](const std::string& name, size_t row, double x0, double x1, double y0, double y1, double z0, double z1) {
        PinRailBlock block;
        block.name = name;
        block.row = row;
        block.centre = {(x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2};
        block.halfExtents = {(x1 - x0) / 2, (y1 - y0) / 2, (z1 - z0) / 2};
        return block;
    };

    std::vector<PinRailBlock> blocks;
    if (!get_functional_description()) {
        // Quick bobbin with synthesised pins (ABT #1220): the table's rail walls around each row.
        const auto& rules = quick_bobbin_pin_rules();
        const double outerWall = quick_bobbin_median(rules, "railOuterWall", "the table");
        const double innerWall = quick_bobbin_median(rules, "railInnerWall", "the table");
        const double endWall = quick_bobbin_median(rules, "railEndWall", "the table");
        for (size_t rowIndex = 0; rowIndex < 2; ++rowIndex) {
            const auto& rowPins = rows[rowIndex].pins;
            if (rowPins.empty()) {
                continue;
            }
            const auto& first = *rowPins.front();
            const double diameter = first.get_dimensions()[0];
            const double z = first.get_coordinates().value()[2];
            const double railFace = pinTop(first);
            double minX = std::numeric_limits<double>::max();
            double maxX = std::numeric_limits<double>::lowest();
            for (const auto* pin : rowPins) {
                const auto coordinates = pin->get_coordinates().value();
                if (std::abs(coordinates[2] - z) > 1e-9 || std::abs(pinTop(*pin) - railFace) > 1e-9 ||
                    std::abs(pin->get_dimensions()[0] - diameter) > 1e-12) {
                    throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                        "Quick bobbin '" + bobbinName + "': pin '" + pinName(*pin) + "' is not in line with pin '" + pinName(first) +
                        "' (same row position, top end and diameter); a synthesised row is one straight line of equal pins.");
                }
                minX = std::min(minX, coordinates[0]);
                maxX = std::max(maxX, coordinates[0]);
            }
            if (!(railFace < flangeFace)) {
                throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                    "Quick bobbin '" + bobbinName + "': the pins of row " + std::to_string(rowIndex) + " start at y = " + format_mm(railFace) +
                    ", not below the bottom flange's outer face at y = " + format_mm(flangeFace) + ", so there is no rail height to hang.");
            }
            const double halfDiameter = diameter / 2;
            const double outward = z < 0 ? -1.0 : 1.0;
            const double innerEdge = z - outward * (halfDiameter + innerWall);
            const double outerEdge = z + outward * (halfDiameter + outerWall);
            blocks.push_back(boxFromBounds("rail " + std::to_string(rowIndex) + " block 0", rowIndex,
                                           minX - halfDiameter - endWall, maxX + halfDiameter + endWall,
                                           railFace, flangeFace,
                                           std::min(innerEdge, outerEdge), std::max(innerEdge, outerEdge)));
        }
        return blocks;
    }

    const auto functionalDescription = get_functional_description().value();
    if (isHorizontalFormer) {
        // A horizontal former (MAS docs/magnetic/coil.md, "Pin rail labels for a horizontal former"):
        // one block per row, outboard of that row's end flange. Across the column axis it is 'a' long.
        // Along the axis it runs from the flange's outer face out to b/2. Below the column it stands
        // from its top, 'r3' below the axis, down to the pin standoff 'r1', where the pins leave.
        // The block starts at the processed flange face, not at b/2 - b1: 'b1' is measured to the
        // drawn flange, and the processed flange sits at the middle of h1's tolerance (0.06 mm
        // inside it on the CPH-ETD29-1S-13P), so a block from b/2 - b1 would stand apart from the
        // flange it is moulded to.
        const auto dimensions = flatten_dimensions(functionalDescription.get_dimensions());
        std::string absent;
        for (const auto* label : {"a", "b", "r1", "r3"}) {
            if (dimensions.find(label) == dimensions.end()) {
                absent += (absent.empty() ? "'" : ", '") + std::string(label) + "'";
            }
        }
        if (!absent.empty()) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "' carries pins but its pin rails cannot be built: a horizontal former's rail "
                "blocks are bounded by 'a' (rail length across the column axis), 'b' (outer rail face to outer rail face, "
                "along the axis), 'r1' (column axis to the pin standoff) and 'r3' (column axis to the rail top), and the "
                "record has no " + absent + " (MAS docs/magnetic/coil.md, \"Pin rail labels for a horizontal former\").");
        }
        const double a = dimensions.at("a");
        const double b = dimensions.at("b");
        const double r1 = dimensions.at("r1");
        const double r3 = dimensions.at("r3");
        const double flangeOuterFace = -flangeFace;
        if (!(a > 0 && b / 2 > flangeOuterFace && r1 > r3 && r3 > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                "Bobbin '" + bobbinName + "': rail labels a = " + format_mm(a) + ", b = " + format_mm(b) + ", r1 = " +
                format_mm(r1) + ", r3 = " + format_mm(r3) + " do not bound a rail block (need a > 0, b/2 beyond the end "
                "flange's outer face at " + format_mm(flangeOuterFace) + ", r1 > r3 > 0).");
        }
        for (size_t rowIndex = 0; rowIndex < 2; ++rowIndex) {
            if (rows[rowIndex].pins.empty()) {
                continue;
            }
            const double side = rowIndex == 0 ? -1.0 : 1.0;
            const double y0 = std::min(side * flangeOuterFace, side * b / 2);
            const double y1 = std::max(side * flangeOuterFace, side * b / 2);
            const PinRailBlock block = boxFromBounds("rail " + std::to_string(rowIndex) + " block 0", rowIndex,
                                                     -a / 2, a / 2, y0, y1, -r1, -r3);
            // Every pin of the row passes through the block and leaves from its underside, as on a
            // vertical former; otherwise the labels contradict the pinout.
            for (const auto* pin : rows[rowIndex].pins) {
                const auto coordinates = pin->get_coordinates().value();
                const double radius = pin->get_dimensions()[0] / 2;
                const double x = coordinates[0];
                const double y = coordinates[1];
                const double pinStart = coordinates[2] + pin->get_dimensions()[2] / 2;
                if (!(x - radius >= -a / 2 && x + radius <= a / 2 && y - radius >= y0 && y + radius <= y1) ||
                    std::abs(pinStart + r1) > 1e-9) {
                    throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                        "Bobbin '" + bobbinName + "': pin '" + pinName(*pin) + "' at x = " + format_mm(x) + ", y = " + format_mm(y) +
                        " (top end z = " + format_mm(pinStart) + ") does not lie inside its rail block (x within -+" +
                        format_mm(a / 2) + ", y within [" + format_mm(y0) + ", " + format_mm(y1) + "], starting at the "
                        "underside z = " + format_mm(-r1) + "): the rail labels contradict the pinout.");
                }
            }
            blocks.push_back(block);
        }
        return blocks;
    }
    if (functionalDescription.get_family() != MAS::BobbinFamily::PQ ||
        functionalDescription.get_orientation() != MAS::OrientationEnum::VERTICAL) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "' carries pins, but MKF has a pin-rail rule only for vertical PQ formers "
            "(labels a, b, b1, a1, H1, H3 read from the Miles-Platts drawings); this record's family is '" +
            to_string(functionalDescription.get_family()) + "'.");
    }
    const auto dimensions = flatten_dimensions(functionalDescription.get_dimensions());
    std::string absent;
    for (const auto* label : {"a", "b", "a1", "b1", "H1", "H3"}) {
        if (dimensions.find(label) == dimensions.end()) {
            absent += (absent.empty() ? "'" : ", '") + std::string(label) + "'";
        }
    }
    if (!absent.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "' carries pins but its pin rails cannot be built: a vertical PQ former's rail blocks "
            "are bounded by 'a' (rail length along the rows), 'b' (outer rail edge to outer rail edge), 'b1' (rail width), "
            "'a1' (centre gap), 'H1' and 'H3' (bottom flange outer face to pin standoff), and the record has no " + absent +
            " (MAS docs/magnetic/coil.md, \"Pin rail labels\").");
    }
    const double a = dimensions.at("a");
    const double b = dimensions.at("b");
    const double a1 = dimensions.at("a1");
    const double b1 = dimensions.at("b1");
    const double H1 = dimensions.at("H1");
    const double H3 = dimensions.at("H3");
    if (!(a > a1 && a1 > 0 && b1 > 0 && b / 2 > b1 && H3 > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "': rail labels a = " + format_mm(a) + ", a1 = " + format_mm(a1) + ", b = " + format_mm(b) +
            ", b1 = " + format_mm(b1) + ", H3 = " + format_mm(H3) + " do not bound a rail block (need a > a1 > 0, b/2 > b1 > 0, H3 > 0).");
    }
    if (std::abs(-H1 / 2 - flangeFace) > 1e-9) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + bobbinName + "': the processed bottom flange face (y = " + format_mm(flangeFace) +
            ") is not at -H1/2 (" + format_mm(-H1 / 2) + "), so the rail labels and the processed former disagree.");
    }
    const double railTop = -H1 / 2;
    const double railBottom = -(H1 / 2 + H3);
    for (size_t rowIndex = 0; rowIndex < 2; ++rowIndex) {
        if (rows[rowIndex].pins.empty()) {
            continue;
        }
        const double side = rowIndex == 0 ? -1.0 : 1.0;
        const double zInner = side * (b / 2 - b1);
        const double zOuter = side * (b / 2);
        const double z0 = std::min(zInner, zOuter);
        const double z1 = std::max(zInner, zOuter);
        const PinRailBlock left = boxFromBounds("rail " + std::to_string(rowIndex) + " block 0", rowIndex,
                                                -a / 2, -a1 / 2, railBottom, railTop, z0, z1);
        const PinRailBlock right = boxFromBounds("rail " + std::to_string(rowIndex) + " block 1", rowIndex,
                                                 a1 / 2, a / 2, railBottom, railTop, z0, z1);
        // Every pin of the row passes through one block: its circle lies inside the block's
        // footprint and its top end is on the block's underside. Otherwise the labels contradict
        // the pinout, and drawing either would be a guess.
        for (const auto* pin : rows[rowIndex].pins) {
            const auto coordinates = pin->get_coordinates().value();
            const double radius = pin->get_dimensions()[0] / 2;
            const double x = coordinates[0];
            const double z = coordinates[2];
            const bool insideX = (x - radius >= -a / 2 && x + radius <= -a1 / 2) || (x - radius >= a1 / 2 && x + radius <= a / 2);
            const bool insideZ = z - radius >= z0 && z + radius <= z1;
            if (!insideX || !insideZ || std::abs(pinTop(*pin) - railBottom) > 1e-9) {
                throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                    "Bobbin '" + bobbinName + "': pin '" + pinName(*pin) + "' at x = " + format_mm(x) + ", z = " + format_mm(z) +
                    " (top end y = " + format_mm(pinTop(*pin)) + ") does not lie inside its rail block (x within -+[" +
                    format_mm(a1 / 2) + ", " + format_mm(a / 2) + "], z within [" + format_mm(z0) + ", " + format_mm(z1) +
                    "], starting at the underside y = " + format_mm(railBottom) + "): the rail labels contradict the pinout.");
            }
        }
        blocks.push_back(left);
        blocks.push_back(right);
    }
    return blocks;
}

void Bobbin::process_data() {
    // ABT #763: guard before the factory too. factory() takes its Bobbin BY VALUE, so a
    // guard there protects its own copy only if it is reached; this is the public entry
    // point every binding calls, and it must not be able to hand a description-less bobbin
    // any further down.
    if (!get_functional_description()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin has no functionalDescription, so there is nothing to process. "
            "process_data expects a bobbin json OBJECT with functionalDescription.family and "
            "functionalDescription.dimensions; a json string, an array, a number or an empty "
            "object all arrive here as an empty bobbin.");
    }

    if (is_toroid_base_record(get_functional_description().value())) {
        // ABT #1173: a catalogue toroid base holds no ring yet, so there is no winding window to take.
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Bobbin '" + get_name().value_or("<unnamed>") + "' is a toroid base with no ring seated in it (no "
            "dimensions A, B, C). Seat a toroidal core in it with Bobbin::create_toroid_bobbin_on_base.");
    }
    auto processor = BobbinDataProcessor::factory(*this);
    auto processedDescription = (*processor).process_data(*this);

    // ABT #763 / ABT #634: a processed bobbin whose winding window has no area, or an area
    // of zero, is never a valid answer — it is the signature of a family whose processor
    // read dimension keys the bobbin does not declare (flatten_dimensions returns 0 for a
    // missing key without complaining; that is exactly how the 10 "Bobbin EI …" rows
    // declaring family "etd" while carrying the E dimension set processed to zero area,
    // silently, for as long as they did). Refuse to return a plausible zero.
    if (processedDescription.get_winding_windows().empty()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Processing bobbin '" + (get_name() ? get_name().value() : std::string("<unnamed>")) +
            "' produced no winding window at all.");
    }
    auto windingWindow = processedDescription.get_winding_windows()[0];
    if (!windingWindow.get_area() || !(windingWindow.get_area().value() > 0)) {
        // get_functional_description() returns the optional BY VALUE; holding the
        // description in a named local is what keeps the dimensions map alive while it is
        // iterated (binding the range-for to `...->get_dimensions()` directly walks a map
        // owned by a temporary that is already gone — gcc's -Wdangling-pointer catches it).
        auto functionalDescription = get_functional_description().value();
        std::string declaredDimensions;
        for (const auto& [key, _] : functionalDescription.get_dimensions()) {
            if (!declaredDimensions.empty()) {
                declaredDimensions += ", ";
            }
            declaredDimensions += key;
        }
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
            "Processing bobbin '" + (get_name() ? get_name().value() : std::string("<unnamed>")) +
            "' as family '" + to_string(functionalDescription.get_family()) +
            "' produced a winding window of zero area. The family's processor did not find the "
            "dimensions it reads; the bobbin declares {" + declaredDimensions + "}. Either the "
            "declared family does not match the declared dimension set, or a dimension is missing.");
    }

    // ABT #1171 / WP2: every family processor gets its pins here, once, rather than nine copies
    // of the same placement. They are pushed only when the record actually describes a footprint
    // - pitch, row distance, pin dimensions AND the mounting orientation that decides which way
    // the pins leave. A record that states a pin count and nothing else keeps no pins, which is
    // what it describes; expand_pinout is the strict door and throws if called on it directly.
    // ABT #1175: a multi-chamber former is split into its chambers here, once, for every family
    // (the family processors describe the envelope). The pins start at the pin rail (ABT #1207),
    // which the split does not move.
    auto functionalDescriptionForPins = get_functional_description().value();
    if (functionalDescriptionForPins.get_number_chambers() && functionalDescriptionForPins.get_number_chambers().value() > 1) {
        split_winding_window_into_chambers(processedDescription, functionalDescriptionForPins,
                                           get_name() ? get_name().value() : std::string("<unnamed>"));
    }
    if (functionalDescriptionForPins.get_pinout()) {
        // BY VALUE, same reason as pinDescription above.
        const MAS::Pinout pinout = functionalDescriptionForPins.get_pinout().value();
        auto orientation = functionalDescriptionForPins.get_orientation();
        // ABT #1207: and the record must also locate its pin RAIL. Without it the only faces
        // left to hang a pin from are inside the core window. Such a record keeps no pins, like
        // one without a pinDescription; get_pin repeats exactly which label is missing.
        if (functionalDescriptionForPins.get_family() == BobbinFamily::T && functionalDescriptionForPins.get_base()) {
            // ABT #1173 / WP4: a toroid base owns the pins. Its mounting, not `orientation` (the former's
            // meaning), says which way they leave, and the seating plane is the rail. An incomplete
            // footprint keeps no pins, as on a former; a base whose ring dimension is missing throws in
            // get_toroid_base_pin_rail_distance, because the footprint is complete and only the ring is not.
            if (pinout.get_pitch() && pinout.get_row_distance() && pinout.get_pin_description()) {
                const auto base = functionalDescriptionForPins.get_base().value();
                processedDescription.set_pins(expand_pinout(pinout, get_toroid_base_pin_orientation(base),
                                                            get_toroid_base_pin_rail_distance(functionalDescriptionForPins)));
            }
        }
        else {
            const auto railDatum = find_pin_rail_distance(functionalDescriptionForPins);
            if (pinout.get_pitch() && pinout.get_row_distance() && pinout.get_pin_description() && orientation &&
                railDatum.distance && pin_rail_shape_missing(functionalDescriptionForPins).empty()) {
                auto pins = expand_pinout(pinout, orientation.value(), railDatum.distance.value());
                if (pinout.get_rail_blocks()) {
                    const std::string bobbinName = get_name() ? get_name().value() : std::string("<unnamed>");
                    start_pins_at_their_rail(pins, expand_rail_blocks(pinout.get_rail_blocks().value(), orientation.value(),
                                                                      pins, bobbinName),
                                             orientation.value(), bobbinName);
                }
                processedDescription.set_pins(pins);
            }
        }
    }

    set_processed_description(processedDescription);
}

bool Bobbin::check_if_fits(double dimension, bool isHorizontalOrRadial, size_t windingWindowIndex) {
    if (get_winding_window_shape(windingWindowIndex) == WindingWindowShape::RECTANGULAR) {
        auto windingWindowDimensions = get_winding_window_dimensions(windingWindowIndex);
        if (isHorizontalOrRadial) {
            return dimension < windingWindowDimensions[0];
        }
        else {
            return dimension < windingWindowDimensions[1];
        }
    }
    else if (get_winding_window_shape(windingWindowIndex) == WindingWindowShape::ROUND) {
        auto windingWindowDimensions = get_winding_window_dimensions(windingWindowIndex);
        if (isHorizontalOrRadial) {
            return dimension < windingWindowDimensions[0];
        }
        else {
            auto halfPerimeter = std::numbers::pi * windingWindowDimensions[0];
            return dimension < halfPerimeter;
        }
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Unsupported winding window shape: " + to_string(get_winding_window_shape(windingWindowIndex)));
    }
}



void Bobbin::set_winding_orientation(WindingOrientation windingOrientation, size_t windingWindowIndex) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin has not been processed yet");
    }

    auto bobbinProcessedDescription = get_processed_description().value();
    auto windingWindows = bobbinProcessedDescription.get_winding_windows();
    if (windingWindowIndex >= windingWindows.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "windingWindowIndex out of range: " + std::to_string(windingWindowIndex));
    }
    windingWindows[windingWindowIndex].set_sections_orientation(windingOrientation);
    bobbinProcessedDescription.set_winding_windows(windingWindows);
    set_processed_description(bobbinProcessedDescription);
}


std::optional<WindingOrientation> Bobbin::get_winding_orientation(size_t windingWindowIndex) {
    if (!get_processed_description()) {
        return std::nullopt;
    }

    auto bobbinProcessedDescription = get_processed_description().value();
    auto windingWindows = bobbinProcessedDescription.get_winding_windows();
    if (windingWindowIndex >= windingWindows.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "windingWindowIndex out of range: " + std::to_string(windingWindowIndex));
    }
    if (windingWindows[windingWindowIndex].get_sections_orientation()) {
        return windingWindows[windingWindowIndex].get_sections_orientation().value();
    }

    return std::nullopt;
}

std::vector<double> Bobbin::get_maximum_dimensions() {
    if (!get_processed_description()) {
        process_data();
    }

    auto bobbinProcessedDescription = get_processed_description().value();
    auto windingWindows = bobbinProcessedDescription.get_winding_windows();

    double width = 0;
    double height = 0;
    double depth = 0;

    auto windingWindowDimensions = get_winding_window_dimensions();
    if (get_winding_window_shape(0) == WindingWindowShape::RECTANGULAR) {
        width = 2 * (bobbinProcessedDescription.get_column_width().value() + windingWindowDimensions[0]);
        height = 2 * bobbinProcessedDescription.get_wall_thickness() + windingWindowDimensions[1];
        depth = 2 * (bobbinProcessedDescription.get_column_depth() + windingWindowDimensions[0]);
    }
    else {
    }

    return {width, height, depth};
}

// ============================================================================
// Thermal Surface Area Calculations
// ============================================================================

double Bobbin::get_column_right_face_area(double coreDepth, size_t windingWindowIndex) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    
    auto shape = get_processed_description()->get_column_shape();
    double windingWindowHeight = get_winding_window_height(windingWindowIndex);
    
    if (shape == ColumnShape::RECTANGULAR) {
        // For rectangular: height * depth
        return windingWindowHeight * coreDepth;
    }
    else {
        // For round: curved surface area = 2 * pi * r * h (for half cylinder facing winding)
        double columnRadius = get_column_width();  // column_width is radius for round columns
        return std::numbers::pi * columnRadius * windingWindowHeight;
    }
}

double Bobbin::get_column_top_face_area(double coreDepth, size_t windingWindowIndex) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    
    auto shape = get_processed_description()->get_column_shape();
    double wallThickness = get_processed_description()->get_wall_thickness();
    
    if (shape == ColumnShape::RECTANGULAR) {
        // For rectangular: thickness * depth
        return wallThickness * coreDepth;
    }
    else {
        // For round: circular segment area = pi * r² (for top surface)
        double columnRadius = get_column_width();
        return std::numbers::pi * columnRadius * columnRadius;
    }
}

double Bobbin::get_column_bottom_face_area(double coreDepth, size_t windingWindowIndex) {
    // Same as top face for symmetrical bobbins
    return get_column_top_face_area(coreDepth, windingWindowIndex);
}

double Bobbin::get_yoke_interior_face_area(double coreDepth, bool isTopYoke, size_t windingWindowIndex) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    
    auto shape = get_processed_description()->get_column_shape();
    double windingWindowWidth = get_winding_window_width(windingWindowIndex);
    double columnWidth = get_column_width();
    
    if (shape == ColumnShape::RECTANGULAR) {
        // For rectangular: width from column edge to outer edge * depth
        // This is the face facing the winding window (bottom of top yoke / top of bottom yoke)
        return windingWindowWidth * coreDepth;
    }
    else {
        // For round: annular sector area
        // Inner radius = column_radius, outer radius = column_radius + winding_window_radial_height
        double innerRadius = columnWidth;
        double outerRadius = columnWidth + windingWindowWidth;  // windingWindowWidth is radial height for round
        // Full annulus area = pi * (R² - r²), but we use half (one side of bobbin)
        return 0.5 * std::numbers::pi * (outerRadius * outerRadius - innerRadius * innerRadius);
    }
}

double Bobbin::get_yoke_exterior_face_area(double coreDepth, bool isTopYoke, size_t windingWindowIndex) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    
    auto shape = get_processed_description()->get_column_shape();
    double windingWindowWidth = get_winding_window_width(windingWindowIndex);
    double columnWidth = get_column_width();
    double wallThickness = get_processed_description()->get_wall_thickness();
    
    if (shape == ColumnShape::RECTANGULAR) {
        // For rectangular: exterior face is (winding_window_width + wall_thickness) * depth
        // This accounts for the yoke extending beyond the winding window
        return (windingWindowWidth + wallThickness) * coreDepth;
    }
    else {
        // For round: similar to interior but including the wall thickness extension
        double innerRadius = columnWidth;
        double outerRadius = columnWidth + windingWindowWidth + wallThickness;
        return 0.5 * std::numbers::pi * (outerRadius * outerRadius - innerRadius * innerRadius);
    }
}

double Bobbin::get_yoke_right_face_area(double wallThickness, double coreDepth, size_t windingWindowIndex) {
    // The right face of the yoke is always: wallThickness * coreDepth / 2
    // (half depth because we model one side of the bobbin)
    return wallThickness * coreDepth / 2.0;
}

double Bobbin::get_winding_window_height(size_t windingWindowIndex) {
    if (get_winding_window_shape(windingWindowIndex) == WindingWindowShape::RECTANGULAR) {
        return get_processed_description()->get_winding_windows()[windingWindowIndex].get_height().value();
    }
    else {
        // For round, we need to calculate the arc length or use the radial height
        // For thermal purposes, we use the winding window radial height
        return get_processed_description()->get_winding_windows()[windingWindowIndex].get_radial_height().value();
    }
}

double Bobbin::get_winding_window_width(size_t windingWindowIndex) {
    if (get_winding_window_shape(windingWindowIndex) == WindingWindowShape::RECTANGULAR) {
        return get_processed_description()->get_winding_windows()[windingWindowIndex].get_width().value();
    }
    else {
        // For round, width is the radial height
        return get_processed_description()->get_winding_windows()[windingWindowIndex].get_radial_height().value();
    }
}

double Bobbin::get_column_width() {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    return get_processed_description()->get_column_width().value();
}

double Bobbin::get_column_depth() {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    return get_processed_description()->get_column_depth();
}

double Bobbin::get_moulded_outside_corner_radius(double insideCornerRadius, double wallThickness) {
    if (!std::isfinite(insideCornerRadius) || insideCornerRadius < 0 ||
        !std::isfinite(wallThickness) || wallThickness < 0) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                    "Bobbin: a moulded corner needs a finite, non-negative inside "
                                    "radius and wall thickness, got " +
                                    std::to_string(insideCornerRadius) + " m and " +
                                    std::to_string(wallThickness) + " m");
    }
    // Bayer, "Part and Mold Design", p. 21, Fig. 2-4: "Internal and external corner radii
    // should originate from the same point", R2 = R1 + t -- the outside radius is one wall
    // thickness larger than the inside one, which is what keeps the wall uniform round the bend.
    return insideCornerRadius + wallThickness;
}

double Bobbin::get_core_column_corner_radius(const ColumnElement& column, const Core& core, bool isMainColumn) {
    return get_core_column_corner_radius(column, std::optional<CoreShape>(core.resolve_shape()), isMainColumn);
}

double Bobbin::get_core_column_corner_radius(const ColumnElement& column, const std::optional<CoreShape>& coreShape,
                                             bool isMainColumn) {
    const std::string shapeName = (coreShape && coreShape->get_name()) ? coreShape->get_name().value()
                                                                        : std::string("<unnamed shape>");
    const auto shape = column.get_shape();
    if (shape != ColumnShape::RECTANGULAR && shape != ColumnShape::IRREGULAR) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                    "Bobbin: only a rectangular or irregular column has a corner to follow; the "
                                    "column of " + shapeName + " is round or oblong");
    }
    if (column.get_corner_radius()) {
        return column.get_corner_radius().value();
    }
    if (isMainColumn) {
        // Only the central column of a family can carry a corner its CorePiece does not write
        // (EFD's chamfer), so it needs the shape to be known.
        if (!coreShape) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                        "Bobbin: the corner of a central column cannot be resolved without its "
                                        "core shape");
        }
        if (coreShape->get_family() == CoreShapeFamily::EFD) {
            // EFD: the central column is F x F2 with a 45-degree chamfer of leg q at each corner
            // (CorePieceEfd's column area F * F2 - 2 q^2). The bore follows the chamfered column
            // and the moulded wall carries it outwards; the turn wraps that outside profile. MKF's
            // turn is a racetrack of quarter arcs, so the chamfer maps to the arc tangent to both
            // faces at the chamfer's own ends: radius q, whose chord IS the chamfer. It is the
            // largest radius whose arc stays outside the chamfered column (a larger arc dips into
            // it beside its tangent points), at the cost of (2 pi - 4 sqrt 2) q = 0.626 q of extra
            // length per turn against a turn pulled straight across the four chamfers.
            // Two flags the user accepted with this mapping (Alf, 2026-10-26): every EFD turn
            // carries that 0.626 q of extra length (and its R_dc with it), and the windability
            // judgement is OPTIMISTIC here -- it judges a bend of radius q, while the real wire
            // bends twice by 45 degrees round the chamfer's sharp ends.
            const auto& dimensions = coreShape->get_dimensions();
            if (!dimensions || dimensions->find("q") == dimensions->end()) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                            "Bobbin: EFD shape " + shapeName +
                                            " has no 'q' (central-column chamfer) dimension, so the corner of the "
                                            "bore that follows its column is unknown");
            }
            const double chamfer = resolve_dimensional_values(dimensions->at("q"));
            if (!std::isfinite(chamfer) || chamfer < 0) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                            "Bobbin: EFD shape " + shapeName +
                                            " has a non-physical 'q' (central-column chamfer) of " +
                                            std::to_string(chamfer) + " m");
            }
            return chamfer;
        }
    }
    if (shape == ColumnShape::RECTANGULAR) {
        // The shape dimensions no corner for this column (E, planar E, EI, U, UI, UT, C and the
        // rectangular legs): MAS describes it as a sharp rectangle.
        return 0;
    }
    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                "Bobbin: the " + std::string(isMainColumn ? "central" : "lateral") +
                                " column of " + shapeName +
                                " is irregular and neither the column nor the shape dimensions its corner, so "
                                "the corner of a bore that follows it is unknown");
}

void Bobbin::set_column_corner_radius_from_core(const Core& core) {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    auto processedDescription = get_processed_description().value();
    const auto shape = processedDescription.get_column_shape();
    if (shape != ColumnShape::RECTANGULAR && shape != ColumnShape::IRREGULAR) {
        return;
    }
    if (processedDescription.get_column_corner_radius()) {
        return;
    }
    if (!core.get_processed_description()) {
        throw CoreNotProcessedException();
    }
    // By value: get_processed_description() returns the optional by value; a reference into it dangles (ABT #2097).
    const auto columns = core.get_processed_description()->get_columns();
    if (columns.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                    "Bobbin: core " + core.get_shape_name() + " has no columns to follow");
    }
    processedDescription.set_column_corner_radius(get_moulded_outside_corner_radius(
        get_core_column_corner_radius(columns[0], core, true), processedDescription.get_column_thickness()));
    set_processed_description(processedDescription);
}

double Bobbin::get_column_corner_radius() {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    auto processedDescription = get_processed_description().value();

    switch (processedDescription.get_column_shape()) {
        case ColumnShape::ROUND:
            // column_width IS the radius for a round column (see get_column_right_face_area),
            // and a cylinder is nothing but corner, so that radius is the bend radius.
            if (!processedDescription.get_column_width()) {
                throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                            "Bobbin: a round column has no column width, so its "
                                            "radius -- which is what a turn bends around -- is "
                                            "not defined");
            }
            return processedDescription.get_column_width().value();
        case ColumnShape::OBLONG:
            // A stadium's ends are semicircles of half the depth, and column_depth is already
            // the half-dimension. This has always been derivable and was simply never used.
            return processedDescription.get_column_depth();
        case ColumnShape::RECTANGULAR:
        case ColumnShape::IRREGULAR:
            if (processedDescription.get_column_corner_radius()) {
                return processedDescription.get_column_corner_radius().value();
            }
            // No datum and no default (Alf, 2026-10-25: the 0.15 x wall moulding-guide corner is
            // gone). The corner comes from the core column the bore follows: written when the
            // bobbin is built or resolved against its core, or -- for a catalogue former, which
            // names the core shape it is for -- read off that shape's own central column.
            if (get_functional_description() && !get_functional_description()->get_shape().empty()) {
                auto coreShape = find_core_shape_by_name(get_functional_description()->get_shape());
                auto corePiece = CorePiece::factory(coreShape);
                const auto columns = corePiece->get_columns();
                if (columns.empty()) {
                    throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                                "Bobbin: core shape " + get_functional_description()->get_shape() +
                                                " has no columns for the former's bore to follow");
                }
                return get_moulded_outside_corner_radius(
                    get_core_column_corner_radius(columns[0], std::optional<CoreShape>(coreShape), true),
                    processedDescription.get_column_thickness());
            }
            // Neither stated nor resolvable against a core (Alf, 2026-10-26): the bore's inside
            // corner is interpolated from the catalogue formers around a core column of the same
            // shape, and the wall carries it out as for every other former. Throws when the
            // catalogue has nothing to interpolate from.
            if (!processedDescription.get_column_width()) {
                throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                            "Bobbin: the former has a " +
                                            std::string(processedDescription.get_column_shape() == ColumnShape::RECTANGULAR ? "rectangular" : "irregular") +
                                            " column with no columnCornerRadius, no core shape and no columnWidth, so "
                                            "its corner can neither be resolved nor interpolated");
            }
            return get_moulded_outside_corner_radius(
                get_interpolated_column_inside_corner_radius(processedDescription.get_column_shape(),
                                                             processedDescription.get_column_width().value()),
                processedDescription.get_column_thickness());
    }
    throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                "Bobbin: unknown column shape, cannot resolve its corner radius");
}

double Bobbin::get_column_corner_half_angle() {
    if (!get_processed_description()) {
        throw CoilNotProcessedException("Bobbin not processed");
    }
    switch (get_processed_description()->get_column_shape()) {
        case ColumnShape::RECTANGULAR:
        case ColumnShape::IRREGULAR:
            // Two perpendicular faces meet at each corner of the racetrack.
            return 0.25 * std::numbers::pi;
        case ColumnShape::ROUND:
        case ColumnShape::OBLONG:
            // Nothing meets at an angle: the wire never leaves the curve, so there is no
            // lift-off term to apply.
            return 0.5 * std::numbers::pi;
    }
    throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                "Bobbin: unknown column shape, cannot resolve its corner angle");
}


} // namespace OpenMagnetics
