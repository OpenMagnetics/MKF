#include "constructive_models/Core.h"
#include "support/SplineFit.h"
#include "support/MasAccess.h"
#include "constructive_models/MasMigration.h"
#include "constructive_models/Wire.h"
#include "physical_models/Resistivity.h"
#include "physical_models/Reluctance.h"
#include "physical_models/InitialPermeability.h"
#include "spline.h"

#include "json.hpp"
#include "support/Utils.h"
#include "support/NumberFormat.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numbers>
#include <streambuf>
#include <vector>
#include "support/Exceptions.h"
#include "support/Logger.h"
#include "support/LogOnceScope.h"
#include <map>
#include <numeric>

using json = nlohmann::json;

namespace OpenMagnetics {


Core::Core(json j, bool includeMaterialData, bool includeProcessedDescription, bool includeGeometricalDescription) {
        OpenMagnetics::compat::migrate_pre_1_0(j);
    _includeMaterialData = includeMaterialData;
    from_json(j, *this);
    
    if (includeProcessedDescription) {
        process_data();
        // process_gap() reports "this gapping does not fit its columns" by returning false, and
        // that bool is load-bearing for the CoreAdviser, which synthesises candidate cores by
        // sweeping gap lengths, necessarily generates some that do not fit (a 4.4 mm gap on an
        // E 5) and skips them — CoreAdviserDataset checks it. But the adviser calls
        // process_gap() ITSELF, on a core it built from a shape; nobody sweeps gap lengths
        // through this constructor. Here we are handed one specific core and asked to publish
        // it, so a false is a defect in the input, not an answer.
        //
        // ABT #1189: dropping it published the gapping anyway — every derived gap field null —
        // and then went on to build a geometricalDescription on top. MVB++ machined that
        // geometry and ground the entire centre post of a DR 3.5x1.0 away, because a 1 mm gap
        // had been accepted into a 0.8 mm column. No silent fallbacks: throw where the mismatch
        // is known, naming the gap and the column it does not fit.
        process_gap_or_throw();
    }

    if (!get_geometrical_description() && includeGeometricalDescription) {
        auto geometricalDescription = create_geometrical_description();

        set_geometrical_description(geometricalDescription);
    }
}

Core::Core(const MagneticCore core) {
    set_functional_description(core.get_functional_description());

    if (core.get_geometrical_description()) {
        set_geometrical_description(core.get_geometrical_description());
    }
    if (core.get_processed_description()) {
        set_processed_description(core.get_processed_description());
    }
    if (core.get_distributors_info()) {
        set_distributors_info(core.get_distributors_info());
    }
    if (core.get_manufacturer_info()) {
        set_manufacturer_info(core.get_manufacturer_info());
    }
    if (core.get_name()) {
        set_name(core.get_name());
    }
}

Core::Core(const CoreShape declaredShape, std::optional<CoreMaterial> material) {
    // An alias family (H -> DRUM, ABT #277) must be resolved BEFORE the type cascade below,
    // or an H core would fall through to TWO_PIECE_SET and be mirrored.
    const CoreShape shape = canonicalize_core_shape_family(declaredShape);
    get_mutable_functional_description().set_gapping(std::vector<CoreGap>({}));
    get_mutable_functional_description().set_number_stacks(1);
    get_mutable_functional_description().set_shape(shape);
    if (material) {
        get_mutable_functional_description().set_material(material.value());
    }
    else {
        get_mutable_functional_description().set_material("Dummy");
    }
    // The type follows the family through the one rule (ABT #2372).
    get_mutable_functional_description().set_type(core_type_for_shape_family(shape.get_family()));

    if (material) {
        set_name(shape.get_name().value() + " " + material.value().get_name());
    }
    else {
        set_name(shape.get_name().value());
    }
}

double Core::get_depth() const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    return get_processed_description()->get_depth();
}

double Core::get_height() const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    return get_processed_description()->get_height();
}

double Core::get_width() const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    return get_processed_description()->get_width();
}

double Core::get_mass() {
    // FIX H-1: Replaced entire method. Previous version doubled effective volume for E/PQ/EP families.
    // Ae * le = Ve already, and process_data() already accounts for TWO_PIECE_SET doubling.
    // Now uses get_effective_volume() directly for all non-toroidal shapes.
    if (!get_processed_description()) {
        process_data();
    }
    double density = get_density();
    if (std::isnan(density)) {
        // A NaN mass let every caller that forgot to check compute NaN costs, masses and heat
        // capacities (ABT #1565): no density, no mass.
        throw InvalidInputException(ErrorCode::INVALID_CORE_MATERIAL_DATA,
                                    "core material " + get_material_name() + " has no density: its mass is unknown");
    }

    auto shapeFamily = get_shape_family();
    if (shapeFamily == CoreShapeFamily::T) {
        // Toroidal: use exact analytic formula since effective parameters may not capture physical volume accurately
        auto dimensions = flatten_dimensions(resolve_shape().get_dimensions().value());
        double volume = std::numbers::pi * (pow(dimensions["A"] / 2, 2) - pow(dimensions["B"] / 2, 2)) * dimensions["C"];
        volume *= get_number_stacks();
        return volume * density;
    }
    // For all non-toroidal shapes, effective volume already accounts for TWO_PIECE_SET doubling
    return get_effective_volume() * density;
}

double Core::get_effective_length() const {
    const auto processedDescription = get_processed_description();  // one copy: the MAS getter returns it by value
    if (!processedDescription) {
        throw CoreNotProcessedException();
    }
    return processedDescription->get_effective_parameters().get_effective_length();
}

double Core::get_effective_area() const {
    const auto processedDescription = get_processed_description();  // one copy: the MAS getter returns it by value
    if (!processedDescription) {
        throw CoreNotProcessedException();
    }
    return processedDescription->get_effective_parameters().get_effective_area();
}

double Core::get_minimum_area() const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    return get_processed_description()->get_effective_parameters().get_minimum_area();
}

double Core::get_effective_volume() const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    return get_processed_description()->get_effective_parameters().get_effective_volume();
}

std::string Core::get_reference() const {
    if (get_manufacturer_info()) {
        if (get_manufacturer_info()->get_reference()) {
            return get_manufacturer_info()->get_reference().value();
        }
    }
    return "";
}

double interp(std::vector<std::pair<double, double>> data, double temperature) {
    double result;

    if (data.size() == 0) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Data cannot be empty");
    }
    else if (data.size() == 1) {
        result = data[0].second;
    }
    else if (data.size() == 2) {
        // FIX L-1: Sort data for consistency with >2 branch
        std::sort(data.begin(), data.end(), [](const std::pair<double, double>& b1, const std::pair<double, double>& b2) {
                return b1.first < b2.first;
        });
        // ABT #1951: two points at one temperature made the slope 0/0 and the result NaN. Saturation
        // data no longer gets here with that (saturation_points_at_highest_field keeps one point per
        // temperature). The same value twice is that value; two different values at one temperature
        // (e.g. a remanence tabulated twice at 100 C) contradict each other: nothing to interpolate.
        if (data[0].first == data[1].first) {
            if (data[0].second != data[1].second) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_MATERIAL_DATA,
                    "Two data points at the same temperature " + std::to_string(data[0].first) + " C with different values " +
                    std::to_string(data[0].second) + " and " + std::to_string(data[1].second) + ": nothing to interpolate in temperature");
            }
            return data[0].second;
        }
        result = data[0].second -
        (data[0].first - temperature) *
            (data[0].second - data[1].second) /
            (data[0].first - data[1].first);
    }
    else {
        std::sort(data.begin(), data.end(), [](const std::pair<double, double>& b1, const std::pair<double, double>& b2) {
                return b1.first < b2.first;
        });
        size_t n = data.size();
        std::vector<double> x, y;

        for (size_t i = 0; i < n; i++) {
            if (x.size() == 0 || data[i].first != x.back()) {
                x.push_back(data[i].first);
                y.push_back(data[i].second);
            }
        }
        // Duplicate temperatures in catalog data can shrink the deduped set
        // below tk::spline's 3-point minimum (assert/UB in NDEBUG builds)
        if (x.size() == 1) {
            result = y[0];
        }
        else if (x.size() == 2) {
            result = y[0] + (temperature - x[0]) * (y[1] - y[0]) / (x[1] - x[0]);
        }
        else {
            tk::spline interp = fit_spline(x, y, tk::spline::cspline_hermite, true);
            result = interp(temperature);
        }
    }
    return result;
}

std::optional<std::vector<CoreGeometricalDescriptionElement>> Core::create_geometrical_description() {
    std::vector<CoreGeometricalDescriptionElement> geometricalDescription;
    // numberStacks is optional; a missing value means a single (un-stacked) core, so
    // default to 1 via get_number_stacks(). Dereferencing the optional directly here is
    // a silent trap: an absent value yields 0, which then multiplies the effective area,
    // volume and column depth down to 0 (scale_to_stacks / process_columns) and makes
    // the magnetizing inductance collapse to a tiny fallback value with no error.
    auto numberStacks = get_number_stacks();
    auto gapping = get_functional_description().get_gapping();

    auto corePiece = CorePiece::factory(std::get<CoreShape>(get_functional_description().get_shape()));
    auto corePieceHeight = corePiece->get_height();
    auto corePieceDepth = corePiece->get_depth();

    CoreGeometricalDescriptionElement spacer;
    std::vector<Machining> machining;
    CoreGeometricalDescriptionElement piece;
    double currentDepth = roundFloat((-corePieceDepth * (numberStacks - 1)) / 2);
    double spacerThickness = 0;

    for (auto& gap : gapping) {
        if (gap.get_type() == GapType::ADDITIVE) {
            spacerThickness = gap.get_length();
        }
        else if (gap.get_type() == GapType::SUBTRACTIVE) {
            Machining aux;
            aux.set_length(gap.get_length());
            if (!gap.get_coordinates()) {
                aux.set_coordinates({0, 0, 0});
            }
            else {
                aux.set_coordinates(gap.get_coordinates().value());
            }
            // else {  // Gap coordinates are centered in the gap, while machining coordinates start at the base of the
            // central column surface, therefore, we must correct them
            //     aux["coordinates"][1] = aux["coordinates"].at(1).get<double>() - gap.get_length() / 2;
            // }
            machining.push_back(aux);
        }
    }

    // A record already in the core is read in place: resolve_material() would only drop the multi-grade memo and
    // return a copy of it (ABT #1897).
    if (std::holds_alternative<CoreMaterial>(get_functional_description().get_material())) {
        _cachedResolvedMaterial.reset();
        piece.set_material(std::get<CoreMaterial>(get_functional_description().get_material()).get_name());
    }
    else {
        piece.set_material(resolve_material().get_name());
    }
    piece.set_shape(std::get<CoreShape>(get_functional_description().get_shape()));
    auto topPiece = piece;
    auto bottomPiece = piece;
    switch (get_functional_description().get_type()) {
        case CoreType::TOROIDAL:
            piece.set_type(CoreGeometricalDescriptionElementType::TOROIDAL);
            for (auto i = 0; i < numberStacks; ++i) {
                std::vector<double> coordinates = {0, 0, currentDepth};
                piece.set_coordinates(coordinates);
                piece.set_rotation(std::vector<double>({std::numbers::pi / 2, std::numbers::pi / 2, 0}));

                geometricalDescription.push_back(CoreGeometricalDescriptionElement(piece));

                currentDepth = roundFloat(currentDepth + corePieceDepth);
            }
            break;
        case CoreType::CLOSED_SHAPE:
            piece.set_type(CoreGeometricalDescriptionElementType::CLOSED);
            for (auto i = 0; i < numberStacks; ++i) {
                // y = 0, like TOROIDAL and OPEN_SHAPE above: a single closed piece is centred
                // on the winding window, which is also at y = 0. This branch used to place it
                // at y = corePieceHeight — a full body-height above the coil — so a moulded
                // inductor rendered as a block floating over its own winding, with the coil
                // outside the moulding it is embedded in.
                //
                // Only the two-piece types offset a piece vertically, because there the halves
                // must sit either side of the parting plane. One piece has no other half to
                // make room for.
                std::vector<double> coordinates = {0, 0, currentDepth};
                piece.set_coordinates(coordinates);
                piece.set_rotation(std::vector<double>({0, 0, 0}));
                piece.set_machining(std::nullopt);
                geometricalDescription.push_back(CoreGeometricalDescriptionElement(piece));
                currentDepth = roundFloat(currentDepth + corePieceDepth);
            }
            break;
        case CoreType::TWO_PIECE_SET:
            topPiece.set_type(CoreGeometricalDescriptionElementType::HALF_SET);
            bottomPiece.set_type(CoreGeometricalDescriptionElementType::HALF_SET);
            for (auto i = 0; i < numberStacks; ++i) {
                double currentHeight = roundFloat(spacerThickness / 2);
                std::vector<Machining> topHalfMachining;
                std::vector<double> coordinates = {0, currentHeight, currentDepth};
                topPiece.set_coordinates(coordinates);
                topPiece.set_rotation(std::vector<double>({std::numbers::pi, std::numbers::pi, 0}));
                for (auto& operating : machining) {
                    if (operating.get_coordinates()[1] >= 0 &&
                        operating.get_coordinates()[1] < operating.get_length() / 2) {
                        Machining brokenDownOperation;
                        brokenDownOperation.set_coordinates(operating.get_coordinates());
                        brokenDownOperation.set_length(operating.get_length() / 2 + operating.get_coordinates()[1]);
                        brokenDownOperation.get_mutable_coordinates()[1] = brokenDownOperation.get_length() / 2;
                        topHalfMachining.push_back(brokenDownOperation);
                    }
                    else if (operating.get_coordinates()[1] < 0 &&
                             roundFloat(operating.get_coordinates()[1] + operating.get_length() / 2, 9) > 0) {
                        Machining brokenDownOperation;
                        brokenDownOperation.set_coordinates(operating.get_coordinates());
                        brokenDownOperation.set_length(operating.get_length() / 2 + operating.get_coordinates()[1]);
                        brokenDownOperation.get_mutable_coordinates()[1] = brokenDownOperation.get_length() / 2;
                        topHalfMachining.push_back(brokenDownOperation);
                    }
                    else if (operating.get_coordinates()[1] > 0) {
                        topHalfMachining.push_back(operating);
                    }
                }

                if (topHalfMachining.size() > 0) {
                    topPiece.set_machining(topHalfMachining);
                }
                geometricalDescription.push_back(topPiece);

                std::vector<Machining> bottomHalfMachining;

                for (auto& operating : machining) {
                    if (operating.get_coordinates()[1] <= 0 &&
                        (-operating.get_coordinates()[1] < operating.get_length() / 2)) {
                        Machining brokenDownOperation;
                        brokenDownOperation.set_coordinates(operating.get_coordinates());
                        brokenDownOperation.set_length(operating.get_length() / 2 - operating.get_coordinates()[1]);
                        brokenDownOperation.get_mutable_coordinates()[1] = -brokenDownOperation.get_length() / 2;
                        bottomHalfMachining.push_back(brokenDownOperation);
                    }
                    else if (operating.get_coordinates()[1] > 0 &&
                             roundFloat(operating.get_coordinates()[1] - operating.get_length() / 2, 9) < 0) {
                        Machining brokenDownOperation;
                        brokenDownOperation.set_coordinates(operating.get_coordinates());
                        brokenDownOperation.set_length(operating.get_length() / 2 - operating.get_coordinates()[1]);
                        brokenDownOperation.get_mutable_coordinates()[1] = -brokenDownOperation.get_length() / 2;
                        bottomHalfMachining.push_back(brokenDownOperation);
                    }
                    else if (operating.get_coordinates()[1] < 0) {
                        bottomHalfMachining.push_back(operating);
                    }
                }

                if (std::get<CoreShape>(get_functional_description().get_shape()).get_family() ==
                        CoreShapeFamily::UR ||
                    std::get<CoreShape>(get_functional_description().get_shape()).get_family() ==
                        CoreShapeFamily::U ||
                    std::get<CoreShape>(get_functional_description().get_shape()).get_family() ==
                        CoreShapeFamily::C) {
                    bottomPiece.set_rotation(std::vector<double>({0, std::numbers::pi, 0}));
                }
                else {
                    bottomPiece.set_rotation(std::vector<double>({0, 0, 0}));
                }

                if (bottomHalfMachining.size() > 0) {
                    bottomPiece.set_machining(bottomHalfMachining);
                }
                currentHeight = -currentHeight;
                coordinates = {0, currentHeight, currentDepth};
                bottomPiece.set_coordinates(coordinates);
                geometricalDescription.push_back(bottomPiece);

                currentDepth = roundFloat(currentDepth + corePieceDepth);
            }

            if (spacerThickness > 0) {
                // ABT #1170: a shim between the two halves separates EVERY column, not only the
                // lateral ones. create_spacer_gapping makes one ADDITIVE gap per column, so a
                // sheet (or a set of per-leg shims) of the same thickness has to sit under each
                // of them; emitting only the laterals left the centre leg's ADDITIVE gap with no
                // solid for the CAD/FEM consumers to draw.
                auto shape_data = std::get<CoreShape>(get_functional_description().get_shape());
                auto dimensions = flatten_dimensions(shape_data.get_dimensions().value());
                for (auto& column : corePiece->get_columns()) {
                    // The element is reused around the loop; start from a clean one so a spacer
                    // carries ONLY the fields core/spacer.json allows.
                    spacer = CoreGeometricalDescriptionElement();
                    spacer.set_type(CoreGeometricalDescriptionElementType::SPACER);
                    // core/spacer.json calls this field `insulationMaterial`. `material` is the
                    // piece field: setting it made the element validate against neither branch
                    // of the geometricalDescription oneOf. Same for `rotation`, which spacer.json
                    // does not define at all (the box is axis-aligned by construction).
                    // WHICH dielectric is Alf's ruling (2026-09-13, ABT #1200): PET, through its own
                    // Defaults constant. It was "plastic", which is not a name in
                    // data/insulation_materials.ndjson, so nothing downstream could resolve it and the
                    // gap capacitance (ABT #1166) threw on every spacer MKF generated. At eps_r 3.0 PET
                    // is the lowest of the catalogue bobbin plastics, so a synthesised spacer
                    // UNDER-states the gap capacitance relative to a Kapton or FR4 sheet -- the same
                    // caveat accepted for bobbins. Record the real spacer material to do better.
                    spacer.set_insulation_material(Defaults().defaultSpacerMaterial);

                    double minimum_column_width;
                    double minimum_column_depth;
                    if (column.get_type() == ColumnType::CENTRAL) {
                        // The centre leg's own footprint is exactly what the processed column
                        // carries; none of the letter arithmetic below describes it.
                        minimum_column_width = column.get_width();
                        minimum_column_depth = column.get_depth() * numberStacks;
                    }
                    else {
                        // We cannot use directly column.get_width()
                        double windingWindowWidth;
                        if (dimensions.find("E") == dimensions.end() ||
                            (roundFloat(dimensions["E"]) == 0)) {
                            if (dimensions.find("F") == dimensions.end() ||
                                (roundFloat(dimensions["F"]) == 0)) {
                                windingWindowWidth = dimensions["A"] -
                                                     dimensions["C"] -
                                                     dimensions["H"];
                            }
                            else {
                                windingWindowWidth = dimensions["A"] -
                                                     dimensions["F"] -
                                                     dimensions["H"];
                            }
                        }
                        else {
                            windingWindowWidth = dimensions["E"];
                        }
                        if ((shape_data.get_family() == CoreShapeFamily::EP ||
                             shape_data.get_family() == CoreShapeFamily::EPX) &&
                            corePiece->get_columns().size() == 2) {
                            minimum_column_width = dimensions["A"];
                        }
                        else if (shape_data.get_family() == CoreShapeFamily::U ||
                                 shape_data.get_family() == CoreShapeFamily::UR ||
                                 shape_data.get_family() == CoreShapeFamily::C) {
                            if (dimensions.find("H") == dimensions.end() ||
                                (roundFloat(dimensions["H"]) == 0)) {
                                minimum_column_width = (dimensions["A"] - windingWindowWidth) / 2;
                            }
                            else {
                                minimum_column_width = dimensions["H"];
                            }
                        }
                        else {
                            minimum_column_width = (dimensions["A"] - windingWindowWidth) / 2;
                        }

                        if ((shape_data.get_family() == CoreShapeFamily::EP ||
                             shape_data.get_family() == CoreShapeFamily::EPX) &&
                            corePiece->get_columns().size() == 2) {
                            minimum_column_depth = column.get_depth();
                        }
                        else if (shape_data.get_family() == CoreShapeFamily::P ||
                                 shape_data.get_family() == CoreShapeFamily::PM) {
                            minimum_column_depth = dimensions["F"];
                        }
                        else if (shape_data.get_family() == CoreShapeFamily::RM) {
                            if (dimensions.find("J") != dimensions.end() &&
                                (roundFloat(dimensions["J"]) != 0)) {
                                minimum_column_depth =
                                    sqrt(2) * dimensions["J"] - dimensions["A"];
                            }
                            else if (dimensions.find("H") != dimensions.end() &&
                                     (roundFloat(dimensions["H"]) != 0)) {
                                minimum_column_depth = dimensions["H"];
                            }
                            else {
                                minimum_column_depth = dimensions["F"];
                            }
                        }
                        else {
                            minimum_column_depth =
                                std::min(dimensions["C"], column.get_depth()) * numberStacks;
                        }
                    }

                    minimum_column_width *= (1 + constants.spacerProtudingPercentage);
                    minimum_column_depth *= (1 + constants.spacerProtudingPercentage);
                    double protruding_width = minimum_column_width * constants.spacerProtudingPercentage;
                    double protruding_depth = minimum_column_depth * constants.spacerProtudingPercentage;
                    spacer.set_dimensions(std::vector<double>({minimum_column_width, spacerThickness, minimum_column_depth}));
                    if (column.get_type() == ColumnType::CENTRAL) {
                        // Centred on the leg it separates, in all three axes.
                        spacer.set_coordinates(std::vector<double>({column.get_coordinates()[0],
                                                                    column.get_coordinates()[1],
                                                                    column.get_coordinates()[2]}));
                    }
                    else if (column.get_coordinates()[0] == 0) {
                        spacer.set_coordinates({0, column.get_coordinates()[1],
                                                     -dimensions["C"] / 2 +
                                                         minimum_column_depth / 2 - protruding_depth});
                    }
                    else if (column.get_coordinates()[0] < 0) {
                        if (shape_data.get_family() == CoreShapeFamily::U ||
                            shape_data.get_family() == CoreShapeFamily::UR ||
                            shape_data.get_family() == CoreShapeFamily::C) {
                            spacer.set_coordinates(std::vector<double>({column.get_coordinates()[0] - column.get_width() / 2 +
                                                             minimum_column_width / 2 - protruding_width,
                                                         column.get_coordinates()[1], column.get_coordinates()[2]}));
                        }
                        else {
                            spacer.set_coordinates(std::vector<double>({-dimensions["A"] / 2 +
                                                             minimum_column_width / 2 - protruding_width,
                                                         column.get_coordinates()[1], column.get_coordinates()[2]}));
                        }
                    }
                    else {
                        if (shape_data.get_family() == CoreShapeFamily::U ||
                            shape_data.get_family() == CoreShapeFamily::UR ||
                            shape_data.get_family() == CoreShapeFamily::C) {
                            spacer.set_coordinates(std::vector<double>({column.get_coordinates()[0] + column.get_width() / 2 -
                                                             minimum_column_width / 2 + protruding_width,
                                                         column.get_coordinates()[1], column.get_coordinates()[2]}));
                        }
                        else {
                            spacer.set_coordinates(std::vector<double>({dimensions["A"] / 2 -
                                                             minimum_column_width / 2 + protruding_width,
                                                         column.get_coordinates()[1], column.get_coordinates()[2]}));
                        }
                    }
                    geometricalDescription.push_back(spacer);
                }
            }
            break;
        case CoreType::OPEN_SHAPE:
            // Single solid piece (drum): same emission as CLOSED_SHAPE — openness is a property
            // of the magnetic circuit, not of the solid.
            piece.set_type(CoreGeometricalDescriptionElementType::CLOSED);
            for (auto i = 0; i < numberStacks; ++i) {
                std::vector<double> coordinates = {0, 0, currentDepth};
                piece.set_coordinates(coordinates);
                piece.set_rotation(std::vector<double>({0, 0, 0}));
                piece.set_machining(std::nullopt);
                geometricalDescription.push_back(CoreGeometricalDescriptionElement(piece));
                currentDepth = roundFloat(currentDepth + corePieceDepth);
            }
            break;

        case CoreType::PIECE_AND_PLATE: {
            // A shaped piece (U, PQ...) closed by a flat plate. MAS has a PLATE element type for
            // exactly this, so the shaped half stays a HALF_SET and the closing plate is emitted as
            // PLATE rather than as a second mirrored half.
            //
            // Unlike TWO_PIECE_SET there is nothing to SPLIT: a ground gap is machined into the
            // shaped piece's columns, and the plate is flat and unmachined. So all machining goes
            // to the piece, and the plate carries none.
            //
            // This replaces an empty `break` that emitted NO geometrical description at all, which
            // left CAD/3D consumers with nothing to draw for a piece-and-plate core (ABT #264).
            if (resolve_shape().get_family() == CoreShapeFamily::DRUM_RING ||
                resolve_shape().get_family() == CoreShapeFamily::DRUM_SEMISHIELDED) {
                // Shielded drum (ABT #366) / semi-shielded drum (ABT #362): the drum body is a
                // complete single solid (CLOSED, same emission as the bare drum) and the
                // closer — shield ring or cast glue shell — is the PLATE, both concentric at
                // the origin: no spacer, no machining. The 3D consumer derives the drum from
                // letters A..H and the closer from J/K/L on the shared shape record.
                auto ringPiece = piece;
                piece.set_type(CoreGeometricalDescriptionElementType::CLOSED);
                ringPiece.set_type(CoreGeometricalDescriptionElementType::PLATE);
                for (auto i = 0; i < numberStacks; ++i) {
                    std::vector<double> coordinates = {0, 0, currentDepth};
                    piece.set_coordinates(coordinates);
                    piece.set_rotation(std::vector<double>({0, 0, 0}));
                    piece.set_machining(std::nullopt);
                    geometricalDescription.push_back(CoreGeometricalDescriptionElement(piece));

                    ringPiece.set_coordinates(coordinates);
                    ringPiece.set_rotation(std::vector<double>({0, 0, 0}));
                    ringPiece.set_machining(std::nullopt);
                    geometricalDescription.push_back(CoreGeometricalDescriptionElement(ringPiece));

                    currentDepth = roundFloat(currentDepth + corePieceDepth);
                }
                break;
            }
            auto platePiece = piece;
            bottomPiece.set_type(CoreGeometricalDescriptionElementType::HALF_SET);
            platePiece.set_type(CoreGeometricalDescriptionElementType::PLATE);
            // THE FRAME (ABT #2372). The processed description centres the piece's columns and its
            // winding window on y = 0 (column height D, from -D/2 to +D/2), and the coil is wound in
            // that frame. The piece itself is drawn with its leg tips at its own y = 0 and its back at
            // -B, and the plate from its face at its own y = 0 up to B2. So both are placed at the leg
            // tip, +D/2, with the plate on the +y side, and the machining, which is cut into the
            // piece before it is placed, is moved into the piece's own frame: a ground gap at the leg
            // tip, centred at D/2 - L/2 in the processed frame, is cut from -L to 0 of the piece.
            // This is the E/U/PQ piece + I bar construction (EI, UI, PQI); UT and the drum plate are
            // built as other solids by their consumers and keep their placement at the origin.
            double legTip = 0;
            auto pieceFamily = resolve_shape().get_family();
            if (pieceFamily == CoreShapeFamily::EI || pieceFamily == CoreShapeFamily::UI ||
                pieceFamily == CoreShapeFamily::PQI) {
                if (!get_processed_description()) {
                    // The columns are derived from the core's own shape, as process_gap() does.
                    process_data();
                }
                auto processedColumns = get_processed_description().value().get_columns();
                auto centralColumns = find_columns_by_type(ColumnType::CENTRAL);
                auto windingColumn = centralColumns.size() > 0 ? centralColumns[0] : processedColumns[0];
                legTip = roundFloat(windingColumn.get_coordinates()[1] + windingColumn.get_height() / 2);
            }
            auto pieceMachining = machining;
            for (auto& operation : pieceMachining) {
                operation.get_mutable_coordinates()[1] = roundFloat(operation.get_coordinates()[1] - legTip);
            }
            // ABT #2601: a U piece is not symmetric about its wound leg. In the frame a piece is drawn in, its
            // return leg is at -x; the rotation by pi about y that a two-piece U set gives its bottom half
            // brings it to +x, where CorePieceU::process_columns puts the lateral column (A - H) and the
            // winding window. The UI piece takes that same rotation, and so does its plate, which has the
            // piece's footprint. E and PQ pieces are symmetric, so EI and PQI keep (0, 0, 0).
            const std::vector<double> pieceAndPlateRotation = pieceFamily == CoreShapeFamily::UI
                ? std::vector<double>({0, std::numbers::pi, 0})
                : std::vector<double>({0, 0, 0});
            for (auto i = 0; i < numberStacks; ++i) {
                bottomPiece.set_coordinates(std::vector<double>({0, roundFloat(legTip - spacerThickness / 2), currentDepth}));
                bottomPiece.set_rotation(pieceAndPlateRotation);
                if (pieceMachining.size() > 0) {
                    bottomPiece.set_machining(pieceMachining);
                }
                geometricalDescription.push_back(bottomPiece);

                platePiece.set_coordinates(std::vector<double>({0, roundFloat(legTip + spacerThickness / 2), currentDepth}));
                platePiece.set_rotation(pieceAndPlateRotation);
                platePiece.set_machining(std::nullopt);
                geometricalDescription.push_back(platePiece);

                currentDepth = roundFloat(currentDepth + corePieceDepth);
            }
            break;
        }
        default:
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Unknown type of core, options are {TOROIDAL, TWO_PIECE_SET, PIECE_AND_PLATE, CLOSED_SHAPE}");
    }

    return geometricalDescription;
}

std::vector<CoreGeometricalDescriptionElement> Core::get_spacers() {
    // ABT #1170: one place that knows a spacer is a SPACER-typed geometricalDescription
    // element. Consumers (MVB++ SpacerBuilder, OMFEM region tagging, the painters) used to
    // re-filter the list themselves.
    if (!get_geometrical_description()) {
        throw std::runtime_error("Core has no geometrical description, cannot list its spacers");
    }
    // get_geometrical_description() returns the optional BY VALUE: bind the vector to a named
    // local, never iterate over a temporary's member.
    auto elements = get_geometrical_description().value();
    std::vector<CoreGeometricalDescriptionElement> spacers;
    for (auto& element : elements) {
        if (element.get_type() == CoreGeometricalDescriptionElementType::SPACER) {
            spacers.push_back(element);
        }
    }
    return spacers;
}


std::vector<ColumnElement> Core::find_columns_by_type(ColumnType columnType) {
    std::vector<ColumnElement> foundColumns;
    auto processedDescription = get_processed_description().value();
    for (auto& column : processedDescription.get_columns()) {
        if (column.get_type() == columnType) {
            foundColumns.push_back(column);
        }
    }
    return foundColumns;
}

int Core::find_closest_column_index_by_coordinates(const std::vector<double>& coordinates) const {
    return find_closest_column_index_by_coordinates(mas_access::processed_description_ref(*this).value().get_columns(), coordinates);
}

int Core::find_closest_column_index_by_coordinates(const std::vector<ColumnElement>& columns,
                                                   const std::vector<double>& coordinates) {
    double closestDistance = std::numeric_limits<double>::infinity();
    int closestColumnIndex = -1;
    for (size_t index = 0; index < columns.size(); ++index) {
        double distance = 0;
        const auto& columnCoordinates = columns[index].get_coordinates();
        for (size_t i = 0; i < columnCoordinates.size(); ++i) {
            if (i != 1) { // We don't care about how high in the column the gap is, just about its projection, with are
                          // axis X and Z
                distance += fabs(columnCoordinates[i] - coordinates[i]);
            }
        }
        if (distance < closestDistance) {
            closestColumnIndex = index;
            closestDistance = distance;
        }
    }
    return closestColumnIndex;
}

int Core::find_exact_column_index_by_coordinates(std::vector<double> coordinates) {
    auto processedDescription = get_processed_description().value();
    auto columns = processedDescription.get_columns();
    for (size_t index = 0; index < columns.size(); ++index) {
        double distance = 0;
        auto columnCoordinates = columns[index].get_coordinates();

        double maxCoordinate = 1e-6; // To avoid dividing by 0;
        for (size_t i = 0; i < columnCoordinates.size(); ++i) {
            if (i != 1) { // We don't care about how high in the column the gap is, just about its projection, with are
                          // axis X and Z
                maxCoordinate = std::max(fabs(columnCoordinates[i]), maxCoordinate);
                distance += fabs(columnCoordinates[i] - coordinates[i]);
            }
        }
        double error = distance / maxCoordinate;
        if (error < 0.01) {
            return index;
        }
    }
    return -1;
}

ColumnElement Core::find_closest_column_by_coordinates(std::vector<double> coordinates) {
    double closestDistance = std::numeric_limits<double>::infinity();
    ColumnElement closestColumn;
    auto processedDescription = get_processed_description().value();
    auto columns = processedDescription.get_columns();
    for (auto& column : columns) {
        double distance = 0;
        auto columnCoordinates = column.get_coordinates();
        for (size_t i = 0; i < columnCoordinates.size(); ++i) {
            if (i != 1) { // FIX M-3: Skip Y-axis to match find_closest_column_index_by_coordinates
                    distance += fabs(columnCoordinates[i] - coordinates[i]);
                }
        }
        if (distance < closestDistance) {
            closestColumn = column;
            closestDistance = distance;
        }
    }
    return closestColumn;
}

std::vector<CoreGap> Core::find_gaps_by_type(GapType gappingType) {
    std::vector<CoreGap> foundGaps;
    for (auto& gap : get_functional_description().get_gapping()) {
        if (gap.get_type() == gappingType) {
            foundGaps.push_back(gap);
        }
    }
    return foundGaps;
}

std::vector<CoreGap> Core::find_gaps_by_column(ColumnElement column) {
    std::vector<CoreGap> foundGaps;
    double columnLeftLimit = column.get_coordinates()[0] - column.get_width() / 2;
    double columnRightLimit = column.get_coordinates()[0] + column.get_width() / 2;
    double columnFrontLimit = column.get_coordinates()[2] + column.get_depth() / 2;
    double columnBackLimit = column.get_coordinates()[2] - column.get_depth() / 2;

    bool gapIsComplete = true;
    for (auto& gap : get_functional_description().get_gapping()) {
        if (!gap.get_coordinates()) {
            gapIsComplete = false;
        }
    }

    if (!gapIsComplete) {
        process_gap();
    }

    for (auto& gap : get_functional_description().get_gapping()) {
        if (gap.get_coordinates().value()[0] >= columnLeftLimit &&
            gap.get_coordinates().value()[0] <= columnRightLimit &&
            gap.get_coordinates().value()[2] <= columnFrontLimit &&
            gap.get_coordinates().value()[2] >= columnBackLimit) {
            foundGaps.push_back(gap);
        }
    }
    return foundGaps;
}

void Core::scale_to_stacks(int64_t numberStacks) {
    auto processedDescription = get_processed_description().value();
    processedDescription.get_mutable_effective_parameters().set_effective_area(
        processedDescription.get_effective_parameters().get_effective_area() * numberStacks);
    processedDescription.get_mutable_effective_parameters().set_minimum_area(
        processedDescription.get_effective_parameters().get_minimum_area() * numberStacks);
    processedDescription.get_mutable_effective_parameters().set_effective_volume(
        processedDescription.get_effective_parameters().get_effective_volume() * numberStacks);
    processedDescription.set_depth(processedDescription.get_depth() * numberStacks);
    for (auto& column : processedDescription.get_mutable_columns()) {
        column.set_area(column.get_area() * numberStacks);
        column.set_depth(column.get_depth() * numberStacks);
    }
    set_processed_description(processedDescription);

    // ABT #1897: only the gapping changes, so only the gapping is written: copying the functional description out
    // and back copied the material record twice for every core processed.
    auto gapping = get_functional_description().get_gapping();
    std::vector<CoreGap> scaledGapping;
    for (auto& gapInfo : gapping) {
        if (gapInfo.get_section_dimensions()) {
            auto gapSectionDimensions = *(gapInfo.get_section_dimensions());
            gapSectionDimensions[1] *= numberStacks;
            gapInfo.set_section_dimensions(gapSectionDimensions);
        }
        if (gapInfo.get_area()) {
            gapInfo.set_area(gapInfo.get_area().value() * numberStacks);
        }
        scaledGapping.push_back(gapInfo);
    }
    get_mutable_functional_description().set_gapping(scaledGapping);
}

void Core::set_gap_length(double gapLength) {
    for (size_t i = 0; i < get_functional_description().get_gapping().size(); ++i) {
        if (get_functional_description().get_gapping()[i].get_type() != GapType::RESIDUAL) {
            get_mutable_functional_description().get_mutable_gapping()[i].set_length(gapLength);
        }
    }
    distribute_and_process_gap();
}

bool Core::fail_gap_processing(const std::string& message) {
    _lastGapProcessingFailure = message;
    return false;
}

bool Core::distribute_and_process_gap() {
    auto constants = Constants();
    std::vector<CoreGap> newGapping;
    auto gapping = get_functional_description().get_gapping();
    double centralColumnGapsHeightOffset;
    double coreChunkSizePlusGap = 0;
    auto nonResidualGaps = find_gaps_by_type(GapType::SUBTRACTIVE);
    auto additiveGaps = find_gaps_by_type(GapType::ADDITIVE);
    // SUBTRACTIVE and ADDITIVE are both "non residual" but they mean opposite things about WHERE
    // the gap lives, so the two counts are kept apart as well as summed. SUBTRACTIVE is material
    // ground off the CENTRAL column -- several of them are one distributed gap down that column,
    // never one gap per leg -- while ADDITIVE is a spacer shimmed between the halves, which by
    // construction separates EVERY column equally. The factory helpers below spell out the same
    // vocabulary: create_ground_gapping is 1 subtractive + residuals, create_distributed_gapping
    // is N subtractive + residuals, create_spacer_gapping is one additive PER COLUMN.
    int numberSubtractiveGaps = nonResidualGaps.size();
    int numberAdditiveGaps = additiveGaps.size();
    nonResidualGaps.insert(nonResidualGaps.end(), additiveGaps.begin(), additiveGaps.end());
    auto residualGaps = find_gaps_by_type(GapType::RESIDUAL);
    int numberNonResidualGaps = nonResidualGaps.size();
    int numberResidualGaps = residualGaps.size();
    int numberGaps = numberNonResidualGaps + numberResidualGaps;
    auto processedDescription = get_processed_description().value();
    auto columns = processedDescription.get_columns();
    int numberColumns = columns.size();

    // Check if current information is valid
    // if (numberNonResidualGaps + numberResidualGaps < numberColumns && (numberNonResidualGaps + numberResidualGaps) >
    // 0) {
    //     numberNonResidualGaps = 0;
    //     numberResidualGaps = 0;
    //     // if (!(get_functional_description().get_type() == CoreType::TOROIDAL && numberColumns == 1))
    //     {
    //     //     throw std::runtime_error("A TWO_PIECE_SET core cannot have less gaps than columns");
    //     // }
    // }

    if (numberNonResidualGaps == 0 && numberResidualGaps > numberColumns) {
        gapping = std::vector<CoreGap>(gapping.begin(), gapping.end() - (numberResidualGaps - numberColumns));
        get_mutable_functional_description().set_gapping(gapping);
        residualGaps = find_gaps_by_type(GapType::RESIDUAL);
        numberResidualGaps = residualGaps.size();
        numberGaps = numberNonResidualGaps + numberResidualGaps;
    }

    if (numberNonResidualGaps + numberResidualGaps == 0) {
        // The data states no gap: every column gets the normally-ground residual gap
        // (Constants::residualGap, EPCOS processing notes p.2, see Constants.h). A core whose
        // ungapped A_L is published states its own residual gapping and never reaches here.
        for (size_t i = 0; i < columns.size(); ++i) {
            CoreGap gap;
            gap.set_type(GapType::RESIDUAL);
            gap.set_length(constants.residualGap);
            gap.set_coordinates(columns[i].get_coordinates());
            gap.set_shape(columns[i].get_shape());
            if (columns[i].get_height() / 2 - constants.residualGap / 2 < 0) {
                return fail_gap_processing(
                    "the default residual gap (" + std::to_string(constants.residualGap) +
                    " m) does not fit column of index " + std::to_string(i) +
                    " (column height " + std::to_string(columns[i].get_height()) + " m)");
                // throw std::runtime_error("distance_closest_normal_surface cannot be negative in shape: " + std::get<CoreShape>(get_functional_description().get_shape()).get_name().value() + ", column of index: " + std::to_string(i));

            }
            gap.set_distance_closest_normal_surface(columns[i].get_height() / 2 - constants.residualGap / 2);
            gap.set_distance_closest_parallel_surface(processedDescription.get_winding_windows()[0].get_width());
            gap.set_area(columns[i].get_area());
            gap.set_section_dimensions(std::vector<double>({columns[i].get_width(), columns[i].get_depth()}));
            newGapping.push_back(gap);
        }
    }
    else if (numberNonResidualGaps + numberResidualGaps < numberColumns && numberSubtractiveGaps == 0) {
        // FEWER GAPS THAN COLUMNS, AND NONE OF THEM SUBTRACTIVE. Only spacers and residual gaps
        // reach here, and for those replicating the last entry across the remaining columns is the
        // right thing: an ADDITIVE gap is a shim between the core halves, so it separates every
        // column by the same amount, and a short residual list just means "the rest mate too".
        //
        // ABT #644: the `numberSubtractiveGaps == 0` guard is the fix. Without it a single
        // {subtractive, L} on a three-column core was replicated into all three legs, so the
        // lateral gaps sat in parallel with the central one and the core came back 1.7-1.8x less
        // inductive than the caller asked for (PQ 26/25, E 42/21/20, ETD 29/16/10, RM 10) --
        // silently, since the gapping produced is a well-formed MAS object. Subtractive gaps now
        // fall through to the distributed branch below, which puts them where they belong: down
        // the central column, with residual gaps generated for the return columns. That is exactly
        // what create_ground_gapping() and create_distributed_gapping() build by hand.
        for (size_t i = 0; i < columns.size(); ++i) {
            size_t gapIndex = i;
            if (i >= gapping.size()) {
                gapIndex = gapping.size() - 1;
            }
            CoreGap gap;
            gap.set_type(gapping[gapIndex].get_type());
            gap.set_length(gapping[gapIndex].get_length());
            gap.set_coordinates(columns[i].get_coordinates());
            gap.set_shape(columns[i].get_shape());
            if (columns[i].get_height() / 2 - gapping[gapIndex].get_length() / 2 < 0) {
                return fail_gap_processing(
                    "gap of length " + std::to_string(gapping[gapIndex].get_length()) +
                    " m does not fit column of index " + std::to_string(i) +
                    " (column height " + std::to_string(columns[i].get_height()) + " m)");
                // throw std::runtime_error("distance_closest_normal_surface cannot be negative in shape: " + std::get<CoreShape>(get_functional_description().get_shape()).get_name().value() + ", column of index: " + std::to_string(i));

            }
            gap.set_distance_closest_normal_surface(columns[i].get_height() / 2 - gapping[gapIndex].get_length() / 2);
            gap.set_distance_closest_parallel_surface(processedDescription.get_winding_windows()[0].get_width());
            gap.set_area(columns[i].get_area());
            gap.set_section_dimensions(std::vector<double>({columns[i].get_width(), columns[i].get_depth()}));
            newGapping.push_back(gap);
        }
    }
    // ONE GAP PER COLUMN, laid out positionally. Legitimate for an all-residual core (an ungapped
    // two-piece set) and for a SPACER, where one additive gap per column is precisely what
    // create_spacer_gapping() emits.
    //
    // ABT #644: this used to test numberNonResidualGaps, which lumps SUBTRACTIVE in with ADDITIVE,
    // so [subtractive, subtractive, subtractive] was laid out as one ground gap per leg. Three
    // subtractive gaps mean a DISTRIBUTED gap -- three gaps spaced down the central column, with
    // residual gaps on the laterals, i.e. what create_distributed_gapping() builds. Testing the
    // additive count instead sends the subtractive case to the distributed branch below.
    else if ((numberResidualGaps == numberColumns || numberAdditiveGaps == numberColumns) &&
             (numberGaps == numberColumns)) {
        for (size_t i = 0; i < columns.size(); ++i) {
            CoreGap gap;
            gap.set_type(gapping[i].get_type());
            gap.set_length(gapping[i].get_length());
            gap.set_coordinates(columns[i].get_coordinates());
            gap.set_shape(columns[i].get_shape());
            if (columns[i].get_height() / 2 - gapping[i].get_length() / 2 < 0) {
                return fail_gap_processing(
                    "gap of length " + std::to_string(gapping[i].get_length()) +
                    " m does not fit column of index " + std::to_string(i) +
                    " (column height " + std::to_string(columns[i].get_height()) + " m)");
                // throw std::runtime_error("distance_closest_normal_surface cannot be negative in shape: " + std::get<CoreShape>(get_functional_description().get_shape()).get_name().value() + ", column of index: " + std::to_string(i));

            }
            gap.set_distance_closest_normal_surface(columns[i].get_height() / 2 - gapping[i].get_length() / 2);
            gap.set_distance_closest_parallel_surface(processedDescription.get_winding_windows()[0].get_width());
            gap.set_area(columns[i].get_area());
            gap.set_section_dimensions(std::vector<double>({columns[i].get_width(), columns[i].get_depth()}));
            newGapping.push_back(gap);
        }
    }
    else {
        auto lateralColumns = find_columns_by_type(ColumnType::LATERAL);
        auto centralColumns = find_columns_by_type(ColumnType::CENTRAL);

        ColumnElement windingColumn;
        std::vector<ColumnElement> returnColumns;
        if (centralColumns.size() == 0) {
            windingColumn = lateralColumns[0];
            returnColumns = std::vector<ColumnElement>(lateralColumns.begin() + 1, lateralColumns.end());
        }
        else {
            windingColumn = centralColumns[0];
            returnColumns = lateralColumns;
        }

        // ONE non-residual gap is a ground gap: the centre leg of one half is machined back, so the
        // gap opens off the mating plane and its centre sits half a gap above it. MORE than one is
        // a distributed gap and the gaps are spread evenly down the column instead.
        //
        // ABT #644: `numberGaps == numberColumns` alone is only a proxy for "one gap", and it
        // stopped being one once three subtractive gaps started arriving here. On a three-column
        // core [subtractive x3] took the single-ground-gap placement and came out at
        // y = 0.25/4.275/8.3 mm instead of the distributed -4.025/0/+4.025 mm. Requiring exactly
        // one non-residual gap as well keeps every previously-correct case on its existing path
        // and sends only the genuinely distributed one to the branch below.

        // ONE CENTRE OFFSET AND ONE CLEARANCE PER GAP (ABT #1190). These used to be single
        // scalars: the clearance was derived from nonResidualGaps[0]'s length and then walked up
        // and down the column in whole chunks, so every gap after the first was described with
        // the FIRST gap's length -- and that was also the only length the fit check ever looked
        // at. For the uniform-length gappings MKF emits today both forms agree exactly (the
        // walk reproduces columnHeight/2 - |offset| - length/2 chunk by chunk), so no fitting
        // gapping moves; unequal lengths now get their own numbers instead of the first gap's.
        std::vector<double> gapCenterOffsets;
        std::vector<double> gapDistancesClosestNormalSurface;
        double windingColumnHeight = windingColumn.get_height();

        if (nonResidualGaps.size() == 1) {
            // A SINGLE GROUND GAP LIVES ENTIRELY IN ONE HALF, never straddling the mating plane:
            // it is cheaper to grind one piece by the whole gap than two pieces by half of it
            // each. So the gap spans 0..length and its centre sits at +length/2.
            //
            // ABT #644: the condition used to be `numberGaps == numberColumns`, which meant this
            // placement only applied when the caller had spelled out one residual gap per
            // remaining column. A bare [subtractive] fell through to the distributed branch below
            // and came out CENTRED on the mating plane instead -- the same core placed two
            // different ways depending only on how its gapping was written. The rule is about the
            // gap, not about how many entries came with it, so it keys off the non-residual count.
            if (windingColumnHeight > nonResidualGaps[0].get_length()) {
                centralColumnGapsHeightOffset = roundFloat(nonResidualGaps[0].get_length() / 2);
            }
            else {
                centralColumnGapsHeightOffset = 0;
            }
            gapCenterOffsets.push_back(centralColumnGapsHeightOffset);
            // Left as height/2 - length/2, MEASURED AGAINST REFERENCE DATA rather than derived.
            // Reluctance.cpp documents this quantity as "the core left between this gap and the
            // nearest normal surface", which for a gap ground into one half (spanning 0..length)
            // reads as height/2 - length. That was tried and the validation data rejects it:
            // Test_Reluctance_PQ_28_20_Grinded goes from its expected 6.98e6 to 8.93e6 (28% high)
            // and Test_Gapping_U_Shape_Ferrite_Ground's solved gap moves from 6.6mm to 5.8mm. The
            // half-length form is what reproduces measured reluctance on ground cores, so it
            // stands; the prose in Reluctance.cpp is the thing that does not quite describe it.
            gapDistancesClosestNormalSurface.push_back(
                roundFloat(windingColumnHeight / 2 - nonResidualGaps[0].get_length() / 2));
        }
        else {
            // A DISTRIBUTED GAP: numberGaps gaps with numberGaps + 1 chunks of core between and
            // around them, so the centres are spaced columnHeight/(numberGaps + 1) apart and
            // centred on the column. numberDistributedGaps is a double so this is a floating
            // division however many gaps there are.
            double numberDistributedGaps = static_cast<double>(nonResidualGaps.size());
            coreChunkSizePlusGap = roundFloat(windingColumnHeight / (numberDistributedGaps + 1.));
            centralColumnGapsHeightOffset =
                roundFloat(-coreChunkSizePlusGap * (numberDistributedGaps - 1.) / 2.);
            for (size_t i = 0; i < nonResidualGaps.size(); ++i) {
                gapCenterOffsets.push_back(centralColumnGapsHeightOffset);
                gapDistancesClosestNormalSurface.push_back(
                    roundFloat(windingColumnHeight / 2 - fabs(centralColumnGapsHeightOffset) -
                               nonResidualGaps[i].get_length() / 2));
                centralColumnGapsHeightOffset += coreChunkSizePlusGap;
            }

            // THE GAPS TOGETHER MUST FIT THE COLUMN. Checking nonResidualGaps[0] alone let an
            // EL 11/2.0 take 1 + 0.5 + 2 mm of gap in a 2 mm column and report nothing at all:
            // 3.5 mm of air machined out of 2 mm of ferrite.
            double totalGapLength = 0;
            for (auto& nonResidualGap : nonResidualGaps) {
                totalGapLength += nonResidualGap.get_length();
            }
            if (roundFloat(totalGapLength - windingColumnHeight) > 0) {
                return fail_gap_processing(
                    "the " + std::to_string(nonResidualGaps.size()) + " distributed gaps total " +
                    std::to_string(totalGapLength) +
                    " m of gap, which does not fit the winding column (column height " +
                    std::to_string(windingColumnHeight) + " m)");
            }

            // AND THEY MUST NOT OVERLAP EACH OTHER. The layout spaces their CENTRES, which says
            // nothing about their lengths, so a long gap can swallow its neighbour whole: on the
            // 3.8 mm column of an RM 5/8, gaps of 1 / 0.5 / 2 mm land at -0.95 / 0 / +0.95 mm and
            // the 2 mm one reaches down to -0.05 mm, straight through the 0.5 mm one at 0.
            // Merging them silently would change the magnetic circuit the caller asked for, and
            // emitting them lets whoever machines the geometry cut the column to pieces, so the
            // gapping is refused and the pair named.
            for (size_t i = 0; i + 1 < nonResidualGaps.size(); ++i) {
                double topOfGap = gapCenterOffsets[i] + nonResidualGaps[i].get_length() / 2;
                double bottomOfNextGap =
                    gapCenterOffsets[i + 1] - nonResidualGaps[i + 1].get_length() / 2;
                double overlap = roundFloat(topOfGap - bottomOfNextGap);
                if (overlap > 0) {
                    return fail_gap_processing(
                        "distributed gap of index " + std::to_string(i) + " (length " +
                        std::to_string(nonResidualGaps[i].get_length()) + " m, centred at " +
                        std::to_string(gapCenterOffsets[i]) + " m) and gap of index " +
                        std::to_string(i + 1) + " (length " +
                        std::to_string(nonResidualGaps[i + 1].get_length()) + " m, centred at " +
                        std::to_string(gapCenterOffsets[i + 1]) + " m) overlap by " +
                        std::to_string(overlap) + " m in the winding column (column height " +
                        std::to_string(windingColumnHeight) + " m)");
                }
            }
        }

        for (size_t i = 0; i < nonResidualGaps.size(); ++i) {
            CoreGap gap;
            gap.set_type(nonResidualGaps[i].get_type());
            gap.set_length(nonResidualGaps[i].get_length());
            gap.set_coordinates(std::vector<double>({windingColumn.get_coordinates()[0],
                                      windingColumn.get_coordinates()[1] + gapCenterOffsets[i],
                                      windingColumn.get_coordinates()[2]}));
            gap.set_shape(windingColumn.get_shape());
            // Every gap is checked against ITS OWN length and ITS OWN position now, not just the
            // first one's (ABT #1190): a gap whose slab reaches past the end of the column, at
            // any index, refuses the whole gapping.
            if (gapDistancesClosestNormalSurface[i] < 0) {
                return fail_gap_processing(
                    "gap of length " + std::to_string(nonResidualGaps[i].get_length()) +
                    (nonResidualGaps.size() > 1 ? " m at index " + std::to_string(i) : std::string(" m")) +
                    " does not fit the winding column (column height " +
                    std::to_string(windingColumnHeight) + " m)");
            }
            gap.set_distance_closest_normal_surface(gapDistancesClosestNormalSurface[i]);
            gap.set_distance_closest_parallel_surface(processedDescription.get_winding_windows()[0].get_width());
            gap.set_area(windingColumn.get_area());
            gap.set_section_dimensions(std::vector<double>({windingColumn.get_width(), windingColumn.get_depth()}));
            newGapping.push_back(gap);
        }
        if (residualGaps.size() < returnColumns.size()) {
            // Return columns the data gives no residual gap for: the normally-ground value per
            // column (Constants::residualGap, EPCOS processing notes p.2, see Constants.h).
            for (size_t i = 0; i < returnColumns.size(); ++i) {
                CoreGap gap;
                gap.set_type(GapType::RESIDUAL);
                gap.set_length(constants.residualGap);
                gap.set_coordinates(returnColumns[i].get_coordinates());
                gap.set_shape(returnColumns[i].get_shape());
                if (returnColumns[i].get_height() / 2 - constants.residualGap / 2 < 0) {
                    return fail_gap_processing(
                        "the default residual gap (" + std::to_string(constants.residualGap) +
                        " m) does not fit return column of index " + std::to_string(i) +
                        " (column height " + std::to_string(returnColumns[i].get_height()) + " m)");
                    // throw std::runtime_error("distance_closest_normal_surface cannot be negative in shape: " + std::get<CoreShape>(get_functional_description().get_shape()).get_name().value() + ", return column of index: " + std::to_string(i));

                }
                gap.set_distance_closest_normal_surface(returnColumns[i].get_height() / 2 - constants.residualGap / 2);
                gap.set_distance_closest_parallel_surface(processedDescription.get_winding_windows()[0].get_width());
                gap.set_area(returnColumns[i].get_area());
                gap.set_section_dimensions(std::vector<double>({returnColumns[i].get_width(), returnColumns[i].get_depth()}));
                newGapping.push_back(gap);
            }
        }
        else {
            for (size_t i = 0; i < returnColumns.size(); ++i) {
                CoreGap gap;
                gap.set_type(residualGaps[i].get_type());
                gap.set_length(residualGaps[i].get_length());
                gap.set_coordinates(returnColumns[i].get_coordinates());
                gap.set_shape(returnColumns[i].get_shape());
                // ABT #644: this used to be height/2, ignoring the residual gap's OWN length, while
                // the sibling branch just above (which generates the residual gaps rather than
                // taking them from the caller) correctly used height/2 - length/2. The same core
                // therefore reported two different distance_closest_normal_surface values depending
                // on whether its residual gaps were spelled out or inferred -- 0.0080500 vs
                // 0.0080475 on PQ 26/25, half a residual gap apart. The distance from the gap to
                // the closest normal surface is (columnHeight - gapLength)/2 by definition, so the
                // subtracting form is the correct one and both branches now use it.
                if (returnColumns[i].get_height() / 2 - residualGaps[i].get_length() / 2 < 0) {
                    return fail_gap_processing(
                        "residual gap of length " + std::to_string(residualGaps[i].get_length()) +
                        " m does not fit return column of index " + std::to_string(i) +
                        " (column height " + std::to_string(returnColumns[i].get_height()) + " m)");
                    // throw std::runtime_error("distance_closest_normal_surface cannot be negative in shape: " + std::get<CoreShape>(get_functional_description().get_shape()).get_name().value() + ", return column of index: " + std::to_string(i));

                }
                gap.set_distance_closest_normal_surface(returnColumns[i].get_height() / 2 - residualGaps[i].get_length() / 2);
                gap.set_distance_closest_parallel_surface(processedDescription.get_winding_windows()[0].get_width());
                gap.set_area(returnColumns[i].get_area());
                gap.set_section_dimensions(std::vector<double>({returnColumns[i].get_width(), returnColumns[i].get_depth()}));
                newGapping.push_back(gap);
            }
        }
    }

    // A PIECE AND PLATE (EI, UI, PQI) has no mating plane between two halves: the shaped piece's legs
    // end on a flat plate (ABT #2372). So a single ground gap is ground off the tip of the centre leg,
    // against the plate, and a residual gap is the joint between a leg tip and the plate: both sit at
    // the plate end of their column (the +y end, the plate's side, see create_geometrical_description)
    // with no core between them and the plate, so their distance to the closest normal surface is 0.
    // The layout above is the two-piece set's (y = 0 is the mating plane there), and the fit checks it
    // made (length <= column height) are exactly the leg-tip ones, so only the position moves here.
    // Distributed gaps stay spread down the leg, and a spacer (additive) is left as it is.
    if (get_functional_description().get_type() == CoreType::PIECE_AND_PLATE) {
        bool singleGroundGap = numberSubtractiveGaps == 1 && numberAdditiveGaps == 0;
        for (auto& gap : newGapping) {
            if (gap.get_type() == GapType::RESIDUAL || (gap.get_type() == GapType::SUBTRACTIVE && singleGroundGap)) {
                auto coordinates = gap.get_coordinates().value();
                auto column = columns[find_closest_column_index_by_coordinates(columns, coordinates)];
                coordinates[1] = roundFloat(column.get_coordinates()[1] + column.get_height() / 2 - gap.get_length() / 2);
                gap.set_coordinates(coordinates);
                gap.set_distance_closest_normal_surface(0);
            }
        }
    }

    get_mutable_functional_description().set_gapping(newGapping);
    return true;
}


std::vector<CoreGap> Core::create_ground_gapping(double gapLength) {
    size_t numberColumns = get_columns().size();
    return create_ground_gapping(gapLength, numberColumns);
}

std::vector<CoreGap> Core::create_ground_gapping(double gapLength, size_t numberColumns) {
    std::vector<CoreGap> gapping;
    {
        CoreGap gap;
        gap.set_coordinates({});
        gap.set_type(GapType::SUBTRACTIVE);
        gap.set_length(gapLength);
        gapping.push_back(gap);
    }
    for (size_t i = 0; i < numberColumns - 1; ++i) {
        CoreGap gap;
        gap.set_coordinates({});
        gap.set_type(GapType::RESIDUAL);
        gap.set_length(constants.residualGap);
        gapping.push_back(gap);
    }
    return gapping;
}

void Core::set_ground_gapping(double gapLength) {
    get_mutable_functional_description().set_gapping(create_ground_gapping(gapLength));
}

std::vector<CoreGap> Core::create_distributed_gapping(double gapLength, size_t numberGaps) {
    size_t numberColumns = get_columns().size();
    return create_distributed_gapping(gapLength, numberGaps, numberColumns);
}

std::vector<CoreGap> Core::create_distributed_gapping(double gapLength, size_t numberGaps, size_t numberColumns) {
    std::vector<CoreGap> gapping;
    for (size_t i = 0; i < numberGaps; ++i) {
        CoreGap gap{};
        gap.set_type(GapType::SUBTRACTIVE);
        gap.set_length(gapLength);
        gapping.push_back(gap);
    }
    for (size_t i = 0; i < numberColumns - 1; ++i) {
        CoreGap gap{};
        gap.set_type(GapType::RESIDUAL);
        gap.set_length(constants.residualGap);
        gapping.push_back(gap);
    }
    return gapping;
}

void Core::set_distributed_gapping(double gapLength, size_t numberGaps) {
    get_mutable_functional_description().set_gapping(create_distributed_gapping(gapLength, numberGaps));
}

std::vector<CoreGap> Core::create_spacer_gapping(double gapLength) {
    size_t numberColumns = get_columns().size();
    return create_spacer_gapping(gapLength, numberColumns);
}

std::vector<CoreGap> Core::create_spacer_gapping(double gapLength, size_t numberColumns) {
    std::vector<CoreGap> gapping;
    for (size_t i = 0; i < numberColumns; ++i) {
        CoreGap gap;
        gap.set_coordinates({});
        gap.set_type(GapType::ADDITIVE);
        gap.set_length(gapLength);
        gapping.push_back(gap);
    }
    return gapping;
}

void Core::set_spacer_gapping(double gapLength) {
    get_mutable_functional_description().set_gapping(create_spacer_gapping(gapLength));
}

std::vector<CoreGap> Core::create_residual_gapping() {
    size_t numberColumns = get_columns().size();
    return create_residual_gapping(numberColumns);
}

std::vector<CoreGap> Core::create_residual_gapping(size_t numberColumns) {
    std::vector<CoreGap> gapping;
    for (size_t i = 0; i < numberColumns; ++i) {
        CoreGap gap;
        gap.set_coordinates({});
        gap.set_type(GapType::RESIDUAL);
        gap.set_length(constants.residualGap);
        gapping.push_back(gap);
    }
    return gapping;
}

void Core::set_residual_gapping() {
    get_mutable_functional_description().set_gapping(create_residual_gapping());
}


bool Core::is_gapping_misaligned() {
    auto gapping = get_functional_description().get_gapping();
    for (size_t i = 0; i < gapping.size(); ++i) {
        if (!gapping[i].get_coordinates()) {
            return true;
        }

        auto columnIndex = find_exact_column_index_by_coordinates(*gapping[i].get_coordinates());
        if (columnIndex == -1) {
            return true;
        }
    }
    return false;
}

bool Core::is_gap_processed() {
    for (auto& gap : get_gapping()) {
        if (!gap.get_coordinates()) {
            return false;
        }
    }
    return true;
}

bool Core::process_gap() {
    std::vector<CoreGap> newGapping;
    auto gapping = get_functional_description().get_gapping();
    // resolve_shape(), not std::get<CoreShape>: a core loaded from MAS json may carry the shape as
    // its NAME string (the 1.0 examples do), which made this std::get throw "wrong index for
    // variant" for every concentric core reaching process_gap() without a prior process_data().
    // resolve_shape() handles both alternatives and memoizes the resolved object back into the
    // functional description, so downstream std::get<CoreShape> readers see the object too.
    auto family = resolve_shape().get_family();
    if (!get_processed_description()) {
        // A functionally-complete core that was never processed (e.g. deserialized from a slim MAS
        // file and fed straight into a reluctance/inductance model): derive the processed
        // description now, exactly as the json constructor does before calling process_gap(). This
        // is deterministic derivation from the core's own data, not a fallback; previously this
        // line crashed with bad_optional_access.
        process_data();
    }
    auto processedDescription = get_processed_description().value();
    auto columns = processedDescription.get_columns();

    // A subtractive gap of length 0 (Alf, 2026-10-28): in a two-piece set it is the set ungapped, its halves
    // mating on ground faces, so it IS the residual gap every ground mating plane has (Constants::residualGap,
    // as for a set whose data states no gap), with a warning; every model then sees a residual gap. Catalogue
    // exports write ungapped parts this way. In any other core a zero-length ground gap describes nothing and is
    // refused.
    for (size_t gapIndex = 0; gapIndex < gapping.size(); ++gapIndex) {
        auto& gap = gapping[gapIndex];
        if (gap.get_type() != GapType::SUBTRACTIVE || gap.get_length() != 0) {
            continue;
        }
        const std::string coreName = get_name() ? "'" + get_name().value() + "'" : "with shape " + resolve_shape().get_name().value_or("(unnamed)");
        if (get_functional_description().get_type() != CoreType::TWO_PIECE_SET) {
            throw GapException(ErrorCode::GAP_INVALID_DIMENSIONS, "Core " + coreName + ": gap " + std::to_string(gapIndex + 1) +
                               " is a subtractive gap of length zero, which only a two-piece set can carry (as its ungapped "
                               "halves mating); give the gap its ground length, or remove it");
        }
        const double residualGap = Constants().residualGap;
        Logger::getInstance().warning("Core " + coreName + ": gap " + std::to_string(gapIndex + 1) + " is a subtractive gap of length zero; "
                                      "the two-piece set is taken as ungapped, with the residual gap of its mating halves (" +
                                      format_quantity(residualGap, "m") + ") there", "Core");
        gap.set_type(GapType::RESIDUAL);
        gap.set_length(residualGap);
        get_mutable_functional_description().set_gapping(gapping);
    }

    if (family == CoreShapeFamily::T && gapping.size() > 0 ) {
        throw GapException("Toroids cannot be gapped: " + std::to_string(gapping[0].get_length()));
    }

    if (family == CoreShapeFamily::MOLDED) {
        // Molded composite body (ABT #357): the gap is DISTRIBUTED in the material — a single
        // pressed solid has no mating surfaces, so neither user gaps nor synthesized residual
        // gaps exist. (Falling through would let distribute_and_process_gap add a fake
        // residual column gap.)
        if (gapping.size() > 0) {
            throw GapException("Molded cores cannot be gapped: the distributed gap lives in "
                               "the composite material, not in the geometry");
        }
        get_mutable_functional_description().set_gapping(std::vector<CoreGap>{});
        return true;
    }

    if (family == CoreShapeFamily::DRUM_SEMISHIELDED) {
        // Semi-shielded drum (ABT #362): the magnetic-epoxy shell is CAST in contact with the
        // flange rims — no mating surfaces, no clearance. The low-permeability return is a
        // MATERIAL section handled by the mixed-material reluctance path, not a gap.
        // User gapping is rejected. RESIDUAL entries are not the user's: they are the mating-plane
        // residuals a processed core carries (a previous pass, or the previous core of an edited
        // design), so they are dropped and re-derived, exactly as drumRing does; a cast shell has no
        // mating plane, so the re-derived set is empty (ABT #2410).
        for (auto& gap : gapping) {
            if (gap.get_type() != GapType::RESIDUAL) {
                throw GapException("Semi-shielded drums cannot be gapped: the glue shell is cast "
                                   "in contact; its low permeability is a material section, not a gap");
            }
        }
        get_mutable_functional_description().set_gapping(std::vector<CoreGap>{});
        return true;
    }

    if (family == CoreShapeFamily::DRUM_RING) {
        // Shielded drum (ABT #366): the only gaps are the two STRUCTURAL annular radial
        // clearances between flange rim and ring bore. They are derived from the geometry —
        // nothing can be ground on an assembled drum+ring — so user gapping is rejected, and
        // RESIDUAL entries (ours, from a previous pass) are simply re-derived, which keeps
        // process_gap idempotent.
        for (auto& gap : gapping) {
            if (gap.get_type() != GapType::RESIDUAL) {
                throw GapException("drumRing cores cannot carry user gapping: their two annular "
                                   "clearance gaps are structural, derived from A/K/D/F");
            }
        }
        auto dimensions = flatten_dimensions(resolve_shape().get_dimensions().value());
        if (dimensions.find("A2") != dimensions.end() && dimensions["A2"] > 0 &&
            roundFloat(dimensions["A2"]) != roundFloat(dimensions["A"])) {
            throw NotImplementedException("drumRing with asymmetric flanges (A2 != A) is not "
                                          "supported yet: the per-side clearance would differ");
        }
        double flangeOuterDiameter = dimensions["A"];
        double ringInnerDiameter = dimensions["K"];
        double gapLength = (ringInnerDiameter - flangeOuterDiameter) / 2;
        double meanRadius = (flangeOuterDiameter + ringInnerDiameter) / 4;
        double windingWindowWidth = processedDescription.get_winding_windows()[0].get_width().value();
        std::vector<CoreGap> annularGaps;
        if (drum_ring_has_seat_plate(dimensions)) {
            // Ring SEATED on the square base plate (M present). The top flange still
            // faces the ring bore across the radial clearance (K - A)/2 over its thickness D; the
            // bottom of the circuit is no longer a clearance around the F flange but the SEAT --
            // the ring's foot standing on the plate's top face: an AXIAL joint across the ring
            // annulus. Its length is the mating-surface residual MKF uses for every ground joint
            // (Constants::residualGap), since nothing is ground into it.
            drum_ring_seat_plate(dimensions);
            {
                CoreGap gap;
                gap.set_type(GapType::RESIDUAL);
                gap.set_length(roundFloat(gapLength));
                gap.set_coordinates(std::vector<double>({roundFloat(meanRadius), roundFloat((dimensions["B"] - dimensions["D"]) / 2), 0}));
                gap.set_shape(ColumnShape::RECTANGULAR);
                gap.set_distance_closest_normal_surface(roundFloat(dimensions["D"] / 2));
                gap.set_distance_closest_parallel_surface(windingWindowWidth);
                gap.set_area(roundFloat(2 * std::numbers::pi * meanRadius * dimensions["D"]));
                gap.set_section_dimensions(std::vector<double>({roundFloat(2 * std::numbers::pi * meanRadius), roundFloat(dimensions["D"])}));
                annularGaps.push_back(gap);
            }
            {
                double ringOuterRadius = dimensions["J"] / 2;
                double ringInnerRadius = dimensions["K"] / 2;
                double ringMeanRadius = (ringOuterRadius + ringInnerRadius) / 2;
                double ringWall = ringOuterRadius - ringInnerRadius;
                CoreGap seat;
                seat.set_type(GapType::RESIDUAL);
                seat.set_length(Constants().residualGap);
                // At the plate's top face, F above the drum's bottom face (-B/2).
                seat.set_coordinates(std::vector<double>({roundFloat(ringMeanRadius), roundFloat(-dimensions["B"] / 2 + dimensions["F"]), 0}));
                seat.set_shape(ColumnShape::RECTANGULAR);
                // The joint's own faces end at the ring's inner and outer walls, half a wall away.
                seat.set_distance_closest_normal_surface(roundFloat(ringWall / 2));
                seat.set_distance_closest_parallel_surface(windingWindowWidth);
                seat.set_area(roundFloat(std::numbers::pi * (pow(ringOuterRadius, 2) - pow(ringInnerRadius, 2))));
                seat.set_section_dimensions(std::vector<double>({roundFloat(2 * std::numbers::pi * ringMeanRadius), roundFloat(ringWall)}));
                annularGaps.push_back(seat);
            }
            get_mutable_functional_description().set_gapping(annularGaps);
            return true;
        }
        // {flange thickness, gap centre height}: top flange (D) and bottom flange (F). The
        // flux crosses the clearance radially over each flange's axial extent, so the gap is
        // the annulus UNROLLED to a rectangular section {mean circumference, flange thickness}
        // — the long thin gap the reluctance/fringing models expect.
        for (auto& [flangeThickness, gapCenterHeight] :
             std::vector<std::pair<double, double>>{
                 {dimensions["D"], (dimensions["B"] - dimensions["D"]) / 2},
                 {dimensions["F"], -(dimensions["B"] - dimensions["F"]) / 2}}) {
            CoreGap gap;
            gap.set_type(GapType::RESIDUAL);
            gap.set_length(roundFloat(gapLength));
            gap.set_coordinates(std::vector<double>({roundFloat(meanRadius), roundFloat(gapCenterHeight), 0}));
            gap.set_shape(ColumnShape::RECTANGULAR);
            gap.set_distance_closest_normal_surface(roundFloat(flangeThickness / 2));
            gap.set_distance_closest_parallel_surface(windingWindowWidth);
            gap.set_area(roundFloat(2 * std::numbers::pi * meanRadius * flangeThickness));
            gap.set_section_dimensions(std::vector<double>({roundFloat(2 * std::numbers::pi * meanRadius), roundFloat(flangeThickness)}));
            annularGaps.push_back(gap);
        }
        get_mutable_functional_description().set_gapping(annularGaps);
        return true;
    }

    if (family != CoreShapeFamily::T) {
        // WHICH GAPS KEEP THEIR COORDINATES (ABT #2759). A gap that comes with coordinates stays where it was
        // given, in the column nearest to them; a gap without coordinates is placed by
        // distribute_and_process_gap(). Before, one gap without coordinates (or one whose x/z missed its column
        // centre by over 1 %) sent EVERY gap to the distributor, which moved a ground gap given centred on the
        // mating plane to y = +length/2: the Neusser ETD 49 prototypes (4 mm gap, centred) then came out with
        // their self-inductances up to 20 % off the measurement instead of 12 %.
        size_t numberGapsWithCoordinates = 0;
        for (auto& gap : gapping) {
            if (gap.get_coordinates()) {
                ++numberGapsWithCoordinates;
            }
        }
        if (numberGapsWithCoordinates == 0) {
            return distribute_and_process_gap();
        }

        // Processes a gap given with coordinates into column `columnIndex`: x and z are the column's (the
        // coordinates only name the column), y is the one given.
        auto processGivenGap = [&](const CoreGap& givenGap, int columnIndex, CoreGap& gap) {
            auto coordinates = columns[columnIndex].get_coordinates();
            coordinates[1] = (*givenGap.get_coordinates())[1];
            gap.set_type(givenGap.get_type());
            gap.set_length(givenGap.get_length());
            gap.set_coordinates(coordinates);
            gap.set_shape(columns[columnIndex].get_shape());
            if (roundFloat(columns[columnIndex].get_height() / 2 - fabs(coordinates[1]) - givenGap.get_length() / 2) < 0) {
                return fail_gap_processing(
                    "gap of length " + std::to_string(givenGap.get_length()) +
                    " m at its supplied coordinates does not fit column of index " +
                    std::to_string(columnIndex) + " (column height " +
                    std::to_string(columns[columnIndex].get_height()) + " m)");
            }
            // A gap that touches the mating plane (|y| <= length/2: ground into one half, as distribute_and_process_gap
            // places a single ground gap at y = +length/2, or straddling the joint) keeps the clearance that placement
            // gives it, columnHeight/2 - length/2, the form validated on measured ground cores (see the single-gap branch
            // of distribute_and_process_gap). Measuring it from its centre instead made processing not idempotent: a
            // processed gapping read back from its own JSON lost length/2 of clearance (a 45 mm gap in an E 100/60/21:
            // 24.2 mm -> 1.6 mm), and the inductance of a gap MKF had just solved for came out 2x off (ABT #1527).
            const double offset = fabs(coordinates[1]);
            const bool touchesMatingPlane = roundFloat(offset - givenGap.get_length() / 2) <= 0;
            gap.set_distance_closest_normal_surface(roundFloat(columns[columnIndex].get_height() / 2 - (touchesMatingPlane ? 0 : offset) -
                                                               givenGap.get_length() / 2));
            gap.set_distance_closest_parallel_surface(processedDescription.get_winding_windows()[0].get_width());
            gap.set_area(columns[columnIndex].get_area());
            gap.set_section_dimensions(std::vector<double>({columns[columnIndex].get_width(), columns[columnIndex].get_depth()}));
            return true;
        };

        if (numberGapsWithCoordinates < gapping.size()) {
            // Some gaps given, some not: the distributor lays out the whole gapping, then each given gap takes the
            // place of a distributed gap of its own type and length in its own column.
            const auto givenGapping = gapping;
            if (!distribute_and_process_gap()) {
                return false;
            }
            auto distributedGapping = get_functional_description().get_gapping();
            std::vector<bool> taken(distributedGapping.size(), false);
            for (size_t i = 0; i < givenGapping.size(); ++i) {
                if (!givenGapping[i].get_coordinates()) {
                    continue;
                }
                auto columnIndex = find_closest_column_index_by_coordinates(columns, *givenGapping[i].get_coordinates());
                std::optional<size_t> match;
                for (size_t j = 0; j < distributedGapping.size() && !match; ++j) {
                    if (!taken[j] && distributedGapping[j].get_type() == givenGapping[i].get_type() &&
                        distributedGapping[j].get_length() == givenGapping[i].get_length() &&
                        find_closest_column_index_by_coordinates(columns, *distributedGapping[j].get_coordinates()) == columnIndex) {
                        match = j;
                    }
                }
                if (!match) {
                    throw GapException("gap " + std::to_string(i + 1) + " (" + json(givenGapping[i].get_type()).get<std::string>() +
                                       ", " + std::to_string(givenGapping[i].get_length()) + " m) is given in column " +
                                       std::to_string(columnIndex) + ", but laying out the gaps without coordinates puts no gap "
                                       "of that type and length there; give every gap its coordinates, or none");
                }
                taken[*match] = true;
                if (!processGivenGap(givenGapping[i], columnIndex, distributedGapping[*match])) {
                    return false;
                }
            }
            // A given gap must not overlap another gap of its column.
            for (size_t a = 0; a < distributedGapping.size(); ++a) {
                for (size_t b = a + 1; b < distributedGapping.size(); ++b) {
                    auto& first = distributedGapping[a];
                    auto& second = distributedGapping[b];
                    if (find_closest_column_index_by_coordinates(columns, *first.get_coordinates()) !=
                        find_closest_column_index_by_coordinates(columns, *second.get_coordinates())) {
                        continue;
                    }
                    if (roundFloat(fabs((*first.get_coordinates())[1] - (*second.get_coordinates())[1]) -
                                   (first.get_length() + second.get_length()) / 2) < 0) {
                        throw GapException("gaps " + std::to_string(a + 1) + " and " + std::to_string(b + 1) +
                                           " overlap in their column once the gaps given with coordinates are kept there; "
                                           "give every gap its coordinates, or none");
                    }
                }
            }
            get_mutable_functional_description().set_gapping(distributedGapping);
            return true;
        }

        // Every gap given. Two gaps given at different x/z that land in the same column (the web sends an EP/UR's
        // residuals E-style, at +x and -x, while MKF models one lateral column), or two gaps that overlap once
        // kept, are not a placement of this core's columns: the gapping is laid out again by the distributor, as
        // before ABT #2759. Gaps given at one position (a distributed gap's pieces in its column) stay.
        std::vector<int> givenColumnIndexes;
        for (auto& givenGap : gapping) {
            givenColumnIndexes.push_back(find_closest_column_index_by_coordinates(columns, *givenGap.get_coordinates()));
        }
        for (size_t a = 0; a < gapping.size(); ++a) {
            for (size_t b = a + 1; b < gapping.size(); ++b) {
                if (givenColumnIndexes[a] != givenColumnIndexes[b]) {
                    continue;
                }
                // By value: get_coordinates() returns a copy, and a reference into it would dangle (ABT #1098).
                const std::vector<double> first = gapping[a].get_coordinates().value();
                const std::vector<double> second = gapping[b].get_coordinates().value();
                // Same position: x/z (y is the height in the column) within 1 % of the column's width, the tolerance
                // find_exact_column_index_by_coordinates allows a gap against its column.
                double planeDistance = fabs(first[0] - second[0]);
                if (first.size() > 2 && second.size() > 2) {
                    planeDistance += fabs(first[2] - second[2]);
                }
                const bool givenAtDifferentPositions = planeDistance > 0.01 * columns[givenColumnIndexes[a]].get_width();
                const bool overlap = roundFloat(fabs(first[1] - second[1]) - (gapping[a].get_length() + gapping[b].get_length()) / 2) < 0;
                if (givenAtDifferentPositions || overlap) {
                    return distribute_and_process_gap();
                }
            }
        }

        for (size_t i = 0; i < gapping.size(); ++i) {
            CoreGap gap;
            if (!processGivenGap(gapping[i], givenColumnIndexes[i], gap)) {
                return false;
            }
            newGapping.push_back(gap);
        }
    }

    get_mutable_functional_description().set_gapping(newGapping);
    return true;
}

std::optional<std::string> Core::get_lead_exit_refusal() {
    if (get_shape_family() != CoreShapeFamily::DRUM_RING) {
        return std::nullopt;
    }
    auto dimensions = flatten_dimensions(resolve_shape().get_dimensions().value());
    if (drum_ring_has_seat_plate(dimensions)) {
        return std::nullopt;
    }
    return "drumRing '" + resolve_shape().get_name().value_or("?") + "' states no base plate (letter M): the catalogue "
           "ring-around-both-flanges construction has no lead exit -- the ring closes every azimuth around the "
           "winding. A drum + ring whose leads can leave is the ring-SEATED-on-plate construction: "
           "state the square base plate side M (and its chamfer leg N).";
}

std::optional<CoreLeadExitGeometry> Core::get_lead_exit_geometry() {
    auto family = get_shape_family();
    if (family != CoreShapeFamily::DRUM_RING && family != CoreShapeFamily::MOLDED) {
        return std::nullopt;
    }
    auto dimensions = flatten_dimensions(resolve_shape().get_dimensions().value());
    auto windows = get_winding_windows();
    if (windows.empty() || !windows[0].get_height() || !windows[0].get_coordinates()) {
        throw CoreNotProcessedException("the lead exit of a closed core needs its processed winding window");
    }
    // The window floor in the coil's frame: Coil lays turns in this window, centred where it is.
    const double windowFloor = windows[0].get_coordinates().value()[1] - windows[0].get_height().value() / 2;
    CoreLeadExitGeometry geometry;
    if (family == CoreShapeFamily::DRUM_RING) {
        if (auto refusal = get_lead_exit_refusal()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, refusal.value());
        }
        auto [plateSide, chamferLeg] = drum_ring_seat_plate(dimensions);
        geometry.kind = CoreLeadExitGeometry::Kind::RING_NOTCH;
        // The plate is the bottom flange, F thick; its top face is the window floor.
        geometry.ringNotch = CoreLeadExitGeometry::RingNotch{plateSide, chamferLeg, dimensions["F"], windowFloor,
                                                              dimensions["J"], dimensions["K"]};
        return geometry;
    }
    // Molded: the base pressing is the body below the cavity, (B - D)/2 thick; the cavity floor is
    // the window floor.
    geometry.kind = CoreLeadExitGeometry::Kind::LEAD_FRAME;
    geometry.leadFrame = CoreLeadExitGeometry::LeadFrame{dimensions["A"], dimensions["C"], dimensions["E"], windowFloor,
                                                          (dimensions["B"] - dimensions["D"]) / 2};
    return geometry;
}

std::optional<CoreLeadSlot> Core::get_lead_slot() {
    if (get_shape_family() == CoreShapeFamily::RS) {
        // The slab is the half MKF places on top (create_geometrical_description; Temperature.cpp books the flat-cut
        // plate on the top yoke), the closed pot round the one below: the leads' opening is the upper half of the window.
        auto dimensions = flatten_dimensions(resolve_shape().get_dimensions().value());
        for (const char* needed : {"C", "E"}) {
            if (dimensions.find(needed) == dimensions.end() || !(dimensions[needed] > 0)) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                    std::string("An RS core does not state its dimension ") + needed + ", so where its slab half opens the winding window is unknown.");
            }
        }
        const double flat = dimensions["C"] / 2;
        const double window = dimensions["E"] / 2;
        if (!(flat < window)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "An RS core's flats (C) do not cut into its winding window (E), so its slab half has no opening for the terminal leads.");
        }
        // Across the opening at the flat: the chord of the window's circle there.
        double width = 2 * std::sqrt(window * window - flat * flat);
        if (const auto stated = dimensions.find("G"); stated != dimensions.end() && stated->second > 0) {
            width = std::min(width, stated->second);   // two statements of one opening: the leads must pass both
        }
        auto windows = get_winding_windows();
        if (windows.empty() || !windows[0].get_height() || !windows[0].get_coordinates()) {
            throw CoreNotProcessedException("the lead opening of an RS core needs its processed winding window");
        }
        const double centre = windows[0].get_coordinates().value()[1];
        return CoreLeadSlot{width, flat, flat, centre, centre + windows[0].get_height().value() / 2};
    }
    if (get_shape_family() != CoreShapeFamily::P) {
        return std::nullopt;
    }
    // Only a pot core of subtype 1 or 2 has a slot G wide through its wall. Subtype 3 states G for the holes through
    // its back plate (P 150/30) and subtype 4 for an opening that is not a wall slot either (P 70/14.5): their wall is
    // whole, so they state no slot for the lanes to be planned into.
    const auto shape = resolve_shape();
    if (!shape.get_family_subtype() || (shape.get_family_subtype().value() != "1" && shape.get_family_subtype().value() != "2")) {
        return std::nullopt;
    }
    auto dimensions = flatten_dimensions(shape.get_dimensions().value());
    const auto slot = dimensions.find("G");
    if (slot == dimensions.end() || !(slot->second > 0)) {
        return std::nullopt;
    }
    for (const char* needed : {"A", "E"}) {
        if (dimensions.find(needed) == dimensions.end() || !(dimensions[needed] > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                std::string("A pot core states its wall slot (G) but not its dimension ") + needed + ", so where the slot crosses the wall is unknown.");
        }
    }
    if (!(dimensions["A"] > dimensions["E"])) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "A pot core's wall has its outer diameter A at or below its inner diameter E.");
    }
    return CoreLeadSlot{slot->second, dimensions["E"] / 2, dimensions["A"] / 2};
}

void Core::process_gap_or_throw() {
    _lastGapProcessingFailure.reset();
    if (!process_gap()) {
        throw GapException(_lastGapProcessingFailure.value_or(
            "core gapping does not fit its columns"));
    }
}

// The write-back below memoizes the resolved record into the functional description. For a
// MULTI-GRADE assembly that would overwrite the whole list with just the primary piece and
// silently destroy every closing material (ABT #576) — so a list is cached but never written
// back. The list form is already fully resolvable on demand through resolve_materials().
//
// Only the multi-grade case is cached in _cachedResolvedMaterial. Every other case is memoized
// by the write-back itself, and caching it as well kept a SECOND full copy of the material
// record in every core: the catalogue's 18,943 cores then took ~2.2 GB, every copy of an
// adviser candidate pool as much again, and the browser engine ran out of memory
// (std::bad_alloc) the moment a design fell back to the manufacturer catalogue.
const CoreMaterial& Core::resolve_material_in_place() {
    // The same steps as resolve_material() below, returning where the record is stored instead of a copy of it.
    if (std::holds_alternative<CoreMaterial>(get_functional_description().get_material())) {
        _cachedResolvedMaterial.reset();
        return std::get<CoreMaterial>(get_functional_description().get_material());
    }
    auto material = resolve_material(get_functional_description().get_material());
    if (!std::holds_alternative<std::vector<MaterialElement>>(get_functional_description().get_material())) {
        get_mutable_functional_description().set_material(std::move(material));
        _cachedResolvedMaterial.reset();
        return std::get<CoreMaterial>(get_functional_description().get_material());
    }
    _cachedResolvedMaterial = std::move(material);
    return *_cachedResolvedMaterial;
}

CoreMaterial Core::resolve_material() {
    if (std::holds_alternative<CoreMaterial>(get_functional_description().get_material())) {
        // Already resolved and written back: return it as the path below would (one copy, not the
        // three of copying the union in, the record out and storing the same record again).
        _cachedResolvedMaterial.reset();
        return std::get<CoreMaterial>(get_functional_description().get_material());
    }
    auto material = resolve_material(get_functional_description().get_material());
    if (!std::holds_alternative<std::vector<MaterialElement>>(get_functional_description().get_material())) {
        // Assigned in place: set_material copies the record into a temporary union first (ABT #1897).
        get_mutable_functional_description().get_mutable_material() = material;
        _cachedResolvedMaterial.reset();
    }
    else {
        _cachedResolvedMaterial = material;
    }
    return material;
}

// Const overload: caches into `_cachedResolvedMaterial` AND also
// preserves the legacy memoization side-effect — writes the resolved
// CoreMaterial back into the functional description so subsequent
// reads of `get_functional_description().get_material()` (anywhere in
// the codebase) see the resolved object, not the original name string.
// The const_cast on `this` is contained and documented: this is a
// pure memoization operation — same input always yields the same
// observable output — but the caching is observable through the
// std::variant alternative held by FunctionalDescription, so we honour
// what the rest of MKF was already relying on.
CoreMaterial Core::resolve_material() const {
    // A resolved record already written back IS the memo (see the non-const overload).
    if (std::holds_alternative<CoreMaterial>(get_functional_description().get_material())) {
        return std::get<CoreMaterial>(get_functional_description().get_material());
    }
    if (_cachedResolvedMaterial) return *_cachedResolvedMaterial;
    auto material = resolve_material(get_functional_description().get_material());
    // Same guard as the non-const overload: never collapse a multi-grade list to its primary.
    if (!std::holds_alternative<std::vector<MaterialElement>>(get_functional_description().get_material())) {
        const_cast<Core*>(this)->get_mutable_functional_description().get_mutable_material() = material;
    }
    else {
        _cachedResolvedMaterial = material;
    }
    return material;
}

const CoreMaterial& Core::resolve_material_unstored(std::optional<CoreMaterial>& storage) const {
    const auto& material = get_functional_description().get_material();
    if (std::holds_alternative<CoreMaterial>(material)) {
        return std::get<CoreMaterial>(material);
    }
    storage = resolve_material(material);
    return *storage;
}

CoreMaterial Core::resolve_material(CoreMaterialDataOrNameUnion coreMaterial) {
    // If the material is a string, we have to load its data from the database
    if (std::holds_alternative<std::string>(coreMaterial)) {
        if (std::get<std::string>(coreMaterial) == "dummy" || std::get<std::string>(coreMaterial) == "Dummy") {
            CoreMaterial coreMaterial;
            coreMaterial.set_name("Dummy");
            coreMaterial.set_material(MAS::MaterialType::FERRITE);
            // `type` is a required enum that quicktype leaves uninitialised, and this record is
            // written back into the core and serialised: left unset it held whatever was on the
            // stack, and to_json threw "Unexpected value in enumeration" for every core built on
            // the placeholder (the web's shapes table came back empty). The placeholder is not a
            // catalogue material, so it is CUSTOM.
            coreMaterial.set_type(MAS::CoreMaterialType::CUSTOM);
            // The Dummy placeholder must survive saturation checks during
            // adviser exploration before a real material is assigned, so give
            // it the documented default-ferrite saturation (it is synthetic by
            // contract; this is not a fallback for real catalog data)
            MAS::BhCycleElement saturationPoint25;
            saturationPoint25.set_magnetic_flux_density(Defaults().magneticFluxDensitySaturation);
            saturationPoint25.set_magnetic_field(1200);  // typical MnZn ferrite saturation field strength [A/m]
            saturationPoint25.set_temperature(25);
            MAS::BhCycleElement saturationPoint100 = saturationPoint25;
            saturationPoint100.set_temperature(100);
            coreMaterial.set_saturation({saturationPoint25, saturationPoint100});
            return coreMaterial;
        }
        return find_core_material_by_name(std::get<std::string>(coreMaterial));
    }
    // ABT #576: a multi-grade assembly lists its pieces, primary first. Everything that asks for
    // "the" material of the core means the primary (wound) piece — the drum of a drum+ring, the
    // piece the turns sit on — so resolve that and hand it back. Callers that need the closing
    // pieces ask resolve_materials() instead.
    else if (std::holds_alternative<std::vector<MaterialElement>>(coreMaterial)) {
        auto materials = std::get<std::vector<MaterialElement>>(coreMaterial);
        if (materials.empty()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "core material list is empty — it must name at least the primary piece");
        }
        // ABT #1002: a moulded body whose post is a plastic bobbin lists "air" first. The
        // primary GRADE is then the first entry that is a material -- the cover the flux
        // returns through -- never the placeholder.
        for (auto& materialElement : materials) {
            if (!is_non_magnetic_region(materialElement)) {
                return resolve_material(material_element_to_union(materialElement));
            }
        }
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "core material list names no magnetic grade: every entry is the reserved non-magnetic "
            "region \"air\"");
    }
    else {
        return std::get<CoreMaterial>(coreMaterial);
    }
}

// The array items are their own two-way union; widen one to the outer union so the single
// resolution path above handles names and inline records identically.
CoreMaterialDataOrNameUnion Core::material_element_to_union(const MaterialElement& materialElement) {
    if (std::holds_alternative<std::string>(materialElement)) {
        return std::get<std::string>(materialElement);
    }
    return std::get<CoreMaterial>(materialElement);
}

// Every piece of the assembly, in the order the magnetic circuit crosses them: primary (wound)
// piece first, then the closing pieces. A single-material core yields a one-element vector, so
// callers never need to branch on how the core was written.
std::vector<CoreMaterial> Core::resolve_materials() {
    auto materialField = get_functional_description().get_material();
    if (!std::holds_alternative<std::vector<MaterialElement>>(materialField)) {
        return {resolve_material()};
    }
    auto materials = std::get<std::vector<MaterialElement>>(materialField);
    if (materials.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "core material list is empty — it must name at least the primary piece");
    }
    std::vector<CoreMaterial> resolved;
    resolved.reserve(materials.size());
    for (const auto& materialElement : materials) {
        if (is_non_magnetic_region(materialElement)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "the reserved non-magnetic region name \"air\" belongs to a moulded body's material "
                "list (resolve_region_materials); every piece of this assembly is magnetic");
        }
        resolved.push_back(resolve_material(material_element_to_union(materialElement)));
    }
    return resolved;
}

// ABT #2410/#2413 (Alf: "option B, but the second material is a magneticEpoxy"). The shell of a
// semi-shielded drum is a MAGNETIC material: it closes the drum's flux path. It is declared as the
// second entry of the material list, exactly like the ring of a two-grade drumRing (#576), and the
// coating slot goes back to meaning an insulating jacket. Designs written before that carry the
// shell as a coating {type: magneticEpoxy, material: <core material name>}; they are still read,
// but a core that states the shell both ways with different materials is contradictory, and
// picking one would silently discard the other, so it is refused.
CoreMaterial Core::resolve_semishielded_shell_material() const {
    if (get_shape_family() != CoreShapeFamily::DRUM_SEMISHIELDED) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "only a drumSemishielded core has a magnetic-epoxy shell; core '" + get_shape_name() + "' is not one");
    }

    std::optional<CoreMaterial> shellFromList;
    const auto& materialField = get_functional_description().get_material();
    if (std::holds_alternative<std::vector<MaterialElement>>(materialField)) {
        const auto& materials = std::get<std::vector<MaterialElement>>(materialField);
        if (materials.size() > 2) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "drumSemishielded names " + std::to_string(materials.size()) + " materials; it has exactly "
                "two pieces (drum, then its magnetic-epoxy shell), so the list must hold one or two entries");
        }
        if (materials.size() == 2) {
            if (is_non_magnetic_region(materials[1])) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                    "drumSemishielded shell (material[1]) is the reserved non-magnetic region \"air\"; the "
                    "shell is the magnetic-epoxy return path and must name a magneticEpoxy core material");
            }
            auto shell = resolve_material(material_element_to_union(materials[1]));
            if (shell.get_material() != MaterialType::MAGNETIC_EPOXY) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                    "drumSemishielded shell (material[1]) '" + shell.get_name() + "' is not a magneticEpoxy "
                    "material; the second entry of a semi-shielded drum's material list is its magnetic-epoxy shell");
            }
            shellFromList = shell;
        }
    }

    // Deprecated form: the shell carried as a magneticEpoxy coating.
    std::optional<std::string> shellNameFromCoating;
    const auto& coatingUnion = get_functional_description().get_coating();
    if (coatingUnion) {
        if (std::holds_alternative<CoreCoating>(coatingUnion.value())) {
            const auto& coating = std::get<CoreCoating>(coatingUnion.value());
            if (coating.get_type() && coating.get_type().value() == CoatingType::MAGNETIC_EPOXY) {
                if (!coating.get_material() || !std::holds_alternative<std::string>(coating.get_material().value())) {
                    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                        "Semi-shielded drum magneticEpoxy coating must reference the shell CORE material by name");
                }
                shellNameFromCoating = std::get<std::string>(coating.get_material().value());
            }
        }
        else if (std::get<std::string>(coatingUnion.value()) == "magneticEpoxy") {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Semi-shielded drum coating 'magneticEpoxy' given by name carries no shell material; declare the "
                "shell as the second entry of functionalDescription.material");
        }
    }

    if (shellFromList && shellNameFromCoating) {
        if (shellFromList->get_name() != shellNameFromCoating.value()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Semi-shielded drum states its shell twice and the two disagree: material[1] is '" +
                shellFromList->get_name() + "' but the deprecated magneticEpoxy coating names '" +
                shellNameFromCoating.value() + "'");
        }
        return shellFromList.value();
    }
    if (shellFromList) {
        return shellFromList.value();
    }
    if (shellNameFromCoating) {
        return find_core_material_by_name(shellNameFromCoating.value());
    }
    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
        "Semi-shielded drum has no shell material: declare it as the second entry of "
        "functionalDescription.material (a magneticEpoxy core material). None is present.");
}

bool Core::is_non_magnetic_region(const MaterialElement& materialElement) {
    if (!std::holds_alternative<std::string>(materialElement)) {
        return false;
    }
    auto name = std::get<std::string>(materialElement);
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return std::tolower(c); });
    return name == "air";
}

std::vector<std::optional<CoreMaterial>> Core::resolve_region_materials() {
    auto materialField = get_functional_description().get_material();
    if (!std::holds_alternative<std::vector<MaterialElement>>(materialField)) {
        return {resolve_material()};
    }
    auto materials = std::get<std::vector<MaterialElement>>(materialField);
    if (materials.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "core material list is empty — it must name at least the primary piece");
    }
    auto resolveRegion = [](const MaterialElement& materialElement) -> std::optional<CoreMaterial> {
        if (is_non_magnetic_region(materialElement)) {
            return std::nullopt;
        }
        return resolve_material(material_element_to_union(materialElement));
    };
    if (get_shape_family() != CoreShapeFamily::MOLDED) {
        std::vector<std::optional<CoreMaterial>> resolved;
        for (const auto& materialElement : materials) {
            resolved.push_back(resolveRegion(materialElement));
        }
        return resolved;
    }
    if (materials.size() > 3) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "molded names " + std::to_string(materials.size()) + " grades; the body has three regions "
            "(post, cover, base), so the list must hold one, two ([inner, outer]) or three entries");
    }
    if (materials.size() == 1) {
        if (is_non_magnetic_region(materials[0])) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "a moulded body pressed from nothing but \"air\" is not a core");
        }
        return {resolveRegion(materials[0])};
    }
    auto post = resolveRegion(materials[0]);
    auto cover = resolveRegion(materials[1]);
    auto base = materials.size() == 3 ? resolveRegion(materials[2]) : cover;
    if (!cover || !base) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "a moulded body's cover and base are pressed from powder; only the post may be the "
            "non-magnetic region \"air\" (a coil on a plastic bobbin)");
    }
    return {post, cover, base};
}

void Core::set_type(CoreType coreType) {
    get_mutable_functional_description().set_type(coreType);
}

void Core::set_number_stacks(int64_t numberStacks) {
    get_mutable_functional_description().set_number_stacks(numberStacks);
}

void Core::set_gapping(std::vector<CoreGap> coreGapping) {
    get_mutable_functional_description().set_gapping(coreGapping);
}

void Core::set_shape(CoreShape coreShape) {
    get_mutable_functional_description().set_shape(coreShape);
    _cachedResolvedShape.reset();
}

void Core::set_material(CoreMaterial coreMaterial) {
    get_mutable_functional_description().set_material(coreMaterial);
    _cachedResolvedMaterial.reset();
}

void Core::set_material_initial_permeability(double value) {
    auto coreMaterial = resolve_material();
    PermeabilityPoint permeabilityPoint;
    permeabilityPoint.set_value(value);
    coreMaterial.get_mutable_permeability().set_initial(permeabilityPoint);
    get_mutable_functional_description().set_material(coreMaterial); // FIX M-1: persist the change
}


CoreShape Core::resolve_shape() {
    auto shape = resolve_shape(get_functional_description().get_shape());
    get_mutable_functional_description().set_shape(shape);
    _cachedResolvedShape = shape;
    return shape;
}

// Const overload: caches into `_cachedResolvedShape` AND preserves
// the legacy memoization side-effect on FunctionalDescription.
// See resolve_material() const for the const_cast rationale.
CoreShape Core::resolve_shape() const {
    if (_cachedResolvedShape) return *_cachedResolvedShape;
    auto shape = resolve_shape(get_functional_description().get_shape());
    _cachedResolvedShape = shape;
    const_cast<Core*>(this)->get_mutable_functional_description().set_shape(shape);
    return shape;
}

CoreShape Core::resolve_shape(CoreShapeDataOrNameUnion coreShape) {
    // If the shape is a string, we have to load its data from the database
    if (std::holds_alternative<std::string>(coreShape)) {
        auto coreShapeData = find_core_shape_by_name(std::get<std::string>(coreShape));
        coreShape = coreShapeData;
        return canonicalize_core_shape_family(coreShapeData);
    }
    else {
        // An inline shape may name an alias family (H -> DRUM, ABT #277); everything downstream
        // (core type, open-core inductance, painter) branches on the canonical one.
        return canonicalize_core_shape_family(std::get<CoreShape>(coreShape));
    }
}

bool Core::is_ferrite_core() const {
    // Which jacket a toroid carries, and how thick, is a property of the ceramic it is pressed
    // from: a ferrite ring core and a powder toroid are coated by different vendors to different
    // specifications. Anything we cannot read a material for is treated as not-ferrite, which
    // keeps the powder/legacy values these cores already used.
    try {
        // A record already in the core is read in place (resolve_material() const would return a copy of it).
        if (std::holds_alternative<CoreMaterial>(get_functional_description().get_material())) {
            return std::get<CoreMaterial>(get_functional_description().get_material()).get_material() == MaterialType::FERRITE;
        }
        return resolve_material().get_material() == MaterialType::FERRITE;
    }
    catch (const std::exception&) {
        return false;
    }
}

bool Core::get_default_toroid_coating_is_parylene() const {
    // Pick the default coating type for an uncoated toroid by its outer diameter (the "A"
    // dimension): small toroids are parylene-coated, larger ones epoxy. The crossover size is
    // family-specific -- TDK puts a ferrite ring core's at R 9.53 and Magnetics' ferrite
    // catalogue agrees, while Micrometals/Fair-Rite put a powder toroid's at 0.20" -- and
    // picking the wrong one hands a 6 mm ferrite toroid an epoxy thickness ~24x the parylene
    // film it really carries. Only meaningful for toroidal shapes; callers guard on the family.
    double outerDiameter = flatten_dimensions(resolve_shape().get_dimensions().value())["A"];
    auto defaults = Defaults();
    return outerDiameter <= (is_ferrite_core()
                                 ? defaults.defaultFerriteToroidParyleneMaximumOuterDiameter
                                 : defaults.defaultToroidParyleneMaximumOuterDiameter);
}

double Core::get_default_epoxy_coating_thickness() const {
    // Epoxy on a ferrite ring core is ~3x the film on a powder toroid; see Defaults for the
    // tolerance-free derivations (TDK's coated-vs-uncoated LIMITS, Ferroxcube's drawn jacket).
    auto defaults = Defaults();
    return is_ferrite_core() ? defaults.defaultFerriteEpoxyCoreCoatingThickness
                             : defaults.defaultEpoxyCoreCoatingThickness;
}

double Core::get_toroid_edge_radius() const {
    if (get_shape_family() != CoreShapeFamily::T) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Only a toroid has a ring cross-section edge for a turn to be pulled over; a "
            "bobbin-wound core's turns bend around the bobbin's column corner instead");
    }
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    // get_processed_description() hands the optional back BY VALUE and get_columns() returns a
    // reference INTO it, so the description has to be a named local: binding the column vector
    // straight off the call leaves a reference into a temporary that is already gone. Reading it
    // is undefined behaviour, and it does not fail loudly -- under a different build it read back
    // EMPTY and threw "no processed column" for every catalogue toroid, which is how this reached
    // asgard's WASM and broke the whole CMC catalogue and El Choker's graph panel.
    const auto processedDescription = get_processed_description().value();
    const auto& columns = processedDescription.get_columns();
    if (columns.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Toroid has no processed column, so its ring cross-section is not known");
    }
    // CorePieceT::process_columns sets the ring section: width is the radial wall (A - B) / 2,
    // depth is the height C.
    const double ringWall = columns[0].get_width();
    const double ringHeight = columns[0].get_depth();
    if (!(ringWall > 0) || !(ringHeight > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Toroid ring cross-section must have a positive wall and height, got wall " +
            std::to_string(ringWall) + " m and height " + std::to_string(ringHeight) + " m");
    }

    // Which edge this core actually has depends on its size tier, because the two are made
    // differently: TDK chamfers medium and large ring cores but only tumbles the small ones, and
    // a tumbled edge is far tighter than a drawn chamfer. The tier boundary is the same size the
    // coating crosses over at (parylene below, epoxy above), which is not a coincidence -- both
    // are "is this a small core?" -- so it is read from the same place.
    auto defaults = Defaults();
    const double tierRadius = get_default_toroid_coating_is_parylene()
                                  ? defaults.defaultTumbledToroidEdgeRadius
                                  : defaults.defaultToroidRingEdgeRadius;

    // The jacket is always there, so the edge is at least as round as the jacket is thick; the
    // tier value is the number to use when it is larger than that (see Defaults for the sourcing
    // of both, and for the caveat on the tumbled one).
    const double sourced = std::max(tierRadius, get_coating_thickness());

    // A corner radius cannot exceed half the smaller dimension of the section it is a corner of:
    // past that the two edges on the same face have eaten the face between them and the section
    // is no longer that shape. This is a geometric limit, not a tuned cap, and it is what keeps a
    // 0,3 mm edge off a T 2.5/1.5/1 whose radial wall is only 0,5 mm.
    const double geometricLimit = 0.5 * std::min(ringWall, ringHeight);
    return std::min(sourced, geometricLimit);
}

// The deprecated magneticEpoxy coating is the MAGNETIC shell of a semi-shielded drum (its material
// is a core material, see resolve_semishielded_shell_material), not an insulating jacket on the
// ferrite. Asking it for a jacket thickness or a dielectric permittivity would feed a magnetic
// material into the insulation models (it used to surface as "Insulation material not found:
// Kool Mu 26"), so the insulation readers refuse it. Callers that may meet one skip it first, as
// StrayCapacitance does.
static void throw_if_magnetic_shell_coating(const CoreCoatingDataOrNameUnion& coating, const std::string& question) {
    bool magneticShell = std::holds_alternative<CoreCoating>(coating)
        ? (std::get<CoreCoating>(coating).get_type() &&
           std::get<CoreCoating>(coating).get_type().value() == CoatingType::MAGNETIC_EPOXY)
        : std::get<std::string>(coating) == "magneticEpoxy";
    if (magneticShell) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Core coating of type magneticEpoxy is the magnetic shell of a semi-shielded drum, not an insulating "
            "coating; it has no " + question);
    }
}

double Core::get_coating_thickness(DimensionalValues preferredValue) const {
    if (!get_functional_description().get_coating()) {
        // A core that declares no coating is bare: 0. The coating is a property of the part,
        // and it varies from 0 (bare MnZn rings) to 0.6 mm (epoxy-jacketed rings) across real
        // catalogues, so no single default stands for an unknown one. The catalogue states the
        // coating of every part that has one; a toroid without that statement is taken as
        // wound on bare ferrite, which is also how the core processing, the bobbin and the
        // winder seat its turns, so the dielectric path and the winding geometry agree.
        return 0;
    }
    auto coating = get_functional_description().get_coating().value();
    throw_if_magnetic_shell_coating(coating, "an insulating coating thickness");
    // Explicit coating data (CoreCoating object). Its thickness is a dimensionWithTolerance:
    // sources bound the coating rather than state a nominal (ACME epoxy "0.6 mm max", the
    // Easy Magnet LoPs' per-ring minima), so collapse it with the shared resolver -- it throws
    // when no bound is present. An explicit 0 is a bare core and stays 0: it never reaches the
    // undeclared-toroid default above.
    if (std::holds_alternative<CoreCoating>(coating)) {
        const double thickness = resolve_dimensional_values(std::get<CoreCoating>(coating).get_thickness(), preferredValue);
        if (thickness < 0) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Core coating thickness resolves to a negative value (" +
                std::to_string(thickness) + " m); a coating thickness is >= 0, with 0 meaning a bare core");
        }
        return thickness;
    }
    // Name-only coating (legacy string form): resolve the datasheet default
    // thickness for the coating type. Throw for an unknown type rather than
    // inventing a thickness — only the types we have datasheet values for resolve.
    auto name = std::get<std::string>(coating);
    auto defaults = Defaults();
    if (name == "parylene") {
        return defaults.defaultParyleneCoreCoatingThickness;
    }
    if (name == "epoxy") {
        return get_default_epoxy_coating_thickness();
    }
    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
        "Core coating type '" + name + "' has no known default thickness; provide an explicit coating thickness");
}

InsulationMaterial Core::get_coating_material() const {
    if (!get_functional_description().get_coating()) {
        // Mirror get_coating_thickness(): a core that declares no coating is bare, so it has
        // no coating dielectric to ask about (its thickness is 0 and callers stop there).
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Core has no coating; cannot resolve its material");
    }
    auto coating = get_functional_description().get_coating().value();
    throw_if_magnetic_shell_coating(coating, "an insulating coating material");
    auto defaults = Defaults();

    // The coating type as a lowercase name, used to pick the default insulation
    // material when no explicit material is given.
    std::string typeName;
    if (std::holds_alternative<CoreCoating>(coating)) {
        auto coreCoating = std::get<CoreCoating>(coating);
        // An explicit material overrides the per-type default.
        if (coreCoating.get_material()) {
            auto materialUnion = coreCoating.get_material().value();
            return std::holds_alternative<MAS::InsulationMaterial>(materialUnion)
                ? InsulationMaterial(std::get<MAS::InsulationMaterial>(materialUnion))
                : find_insulation_material_by_name(std::get<std::string>(materialUnion));
        }
        if (!coreCoating.get_type()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Core coating has neither material nor type; cannot resolve its material");
        }
        switch (coreCoating.get_type().value()) {
            case CoatingType::EPOXY:    typeName = "epoxy"; break;
            case CoatingType::PARYLENE: typeName = "parylene"; break;
            case CoatingType::NYLON:    typeName = "nylon"; break;
            case CoatingType::GLASS:    typeName = "glass"; break;
        }
    }
    else {
        typeName = std::get<std::string>(coating);
    }

    // Map the coating type to its default insulation material.
    std::string materialName;
    if (typeName == "epoxy") {
        materialName = defaults.defaultEpoxyCoreCoatingMaterial;
    }
    else if (typeName == "parylene") {
        materialName = defaults.defaultParyleneCoreCoatingMaterial;
    }
    else if (typeName == "nylon") {
        materialName = defaults.defaultNylonCoreCoatingMaterial;
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Core coating type '" + typeName + "' has no default insulation material; provide an explicit coating material");
    }
    return find_insulation_material_by_name(materialName);
}

double Core::get_coating_relative_permittivity() const {
    const auto material = get_coating_material();
    if (!material.get_relative_permittivity()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Core coating material '" + material.get_name() + "' has no relative permittivity");
    }
    return material.get_relative_permittivity().value();
}

// Multi-column winding support: with the per-column-winding-windows setting on, the
// processed description carries one winding-window entry per wound-column candidate
// instead of only the historical main-column window. Window 0 keeps its historical
// geometry and is stamped with the explicit window->column edge; every other
// x-displaced column gets an entry with the geometry of the window region on its side
// of the main column and its own column index (for shapes like U whose single window
// region is shared by both legs, the extra entry duplicates the region with a
// different column). Columns displaced only in z (the EP family's back leg) have no
// representable window region in the 2D cross-section and are skipped.
static void appendPerColumnWindingWindows(CoreProcessedDescription& processedDescription) {
    auto& windingWindows = processedDescription.get_mutable_winding_windows();
    auto columns = processedDescription.get_columns();
    if (columns.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Core has no columns");
    }
    size_t mainColumnIndex = 0;
    for (size_t columnIndex = 0; columnIndex < columns.size(); ++columnIndex) {
        if (columns[columnIndex].get_type() == ColumnType::CENTRAL) {
            mainColumnIndex = columnIndex;
            break;
        }
    }
    auto mainWindow = windingWindows[0];
    windingWindows[0].set_column(static_cast<int64_t>(mainColumnIndex));
    if (!mainWindow.get_coordinates()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                    "Main winding window has no coordinates, cannot place per-column winding windows");
    }
    auto mainWindowCoordinates = mainWindow.get_coordinates().value();
    for (size_t columnIndex = 0; columnIndex < columns.size(); ++columnIndex) {
        if (columnIndex == mainColumnIndex) {
            continue;
        }
        double columnX = columns[columnIndex].get_coordinates()[0];
        if (columnX == 0) {
            continue;
        }
        WindingWindowElement additionalWindow = mainWindow;
        auto additionalWindowCoordinates = mainWindowCoordinates;
        additionalWindowCoordinates[0] = (columnX < 0? -1.0 : 1.0) * std::abs(mainWindowCoordinates[0]);
        additionalWindow.set_coordinates(additionalWindowCoordinates);
        additionalWindow.set_column(static_cast<int64_t>(columnIndex));
        windingWindows.push_back(additionalWindow);
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// Fill factor of tape-wound cores (ABT #2234)
//
// A tape-wound core is a spiral of ribbon with insulation, oxide and air between the layers, so its iron cross-section
// is a fraction (the fill, stacking or lamination factor) of the gross cross-section the shape dimensions give. The
// factor is looked up from the material's MAS laminationThickness, which for a nanocrystalline or amorphous material is
// the ribbon thickness (MAS core/material.json description). Priority:
//   (a) the maker's own published value for that material or alloy. A ">x" or ">=x" bound is used as x, a range uses
//       its midpoint;
//   (b) otherwise VAC's guide table by ribbon thickness: Table 10.4 for toroidal cores, Table 10.17 for cut cores;
//   (c) a nanocrystalline or amorphous material with no laminationThickness: estimated from the other manufacturers'
//       published values for the same alloy class, with a warning naming the material and the estimate.
// Sources (retrieved 2026-11-02):
//   [Metglas-SA1]  Metglas Inc., "2605SA1 / 2605HB1M Magnetic Alloy" datasheet, PDF page 1, section 3 "Ribbon
//                  Dimensions and Lamination Factor": "2605SA1 / 2605HB1M 25 +/- 4 [um] ... Lamination Factor (%) >=84".
//                  https://metglas.com/wp-content/uploads/2021/06/2605SA1-Magnetic-Alloy-Updated.pdf
//   [Metglas-S3A]  Metglas Inc., "2605S3A Magnetic Alloy" datasheet, PDF page 1, "Physical Properties":
//                  "Lamination Factor (%) ... >75". https://metglas.com/wp-content/uploads/2016/12/2605S3A-Magnetic-Alloy.pdf
//   [Metglas-2714A] Metglas Inc., "2714A Magnetic Alloy" datasheet, PDF page 1, "Physical Properties":
//                  "Lamination Factor (%) ... >75". https://metglas.com/wp-content/uploads/2016/12/2714A-Magnetic-Alloy.pdf
//   [Metglas-web]  Metglas Inc., magnetic materials page, 2705M and 2826MB blocks: "Lamination Factor (%) >75".
//                  https://metglas.com/magnetic-materials/
//   [ATM]          AT&M (Antai), nanocrystalline ribbon page, "Technical Specifications" table: 1K107B "14-17 | 75-82",
//                  "17-20 | 75-82", "20-23 | 78-84", "23-26 | 78-84"; 1K107W "14-26 | 75-84" (thickness um | stacking
//                  factor %). https://www.antai-emarketing.com/nanocrystalline-ribbon/
//   [King]         King Magnetics catalogue, PDF page 9, table "Nanocrystalline cores vs Ferrite cores":
//                  "Stacking factor > 0.75". http://www.kingmagnetics.com/wp-content/uploads/kingmagnetics-catalog.pdf
//   [Pourleroi-N]  Pourleroi, "Nanocrystalline data and relative curves.xlsx", sheet "material data", rows 1 and 15:
//                  "Ribbon thickness | um | 20 ... Stacking Factor (k) | - | >0.76" (maker workbook, no public URL).
//   [Pourleroi-A]  Pourleroi, "Amorphous data and relative curves.xlsx", sheet "material data", rows 1 and 11:
//                  "Ribbon thickness | um | 25 ... Stacking Factor (k) | - | >0.80" (maker workbook, no public URL).
//   [Magnetics-TWC] Magnetics, 2016 Tape Wound Cores Catalog, PDF pages 16-20, "Tape Wound Core Sizes": Effective Core
//                  Area per tape thickness column (0.0005", 0.001", 0.002", 0.004"). The catalogue prints no stacking
//                  factor; the factors are the ratios its tabulated Ae embody, Ae / ((OD - ID) / 2 x HT) over the 44
//                  cores of those pages, median (min-max): 1/2 mil 0.496 (0.494-0.512), 1 mil 0.751 (0.748-0.754),
//                  2 mil 0.851 (0.848-0.866), 4 mil 0.900 (0.893-0.905). Alf (2026-11-02): use 0.50 / 0.75 / 0.85 / 0.90.
//                  https://www.mag-inc.com/Media/Magnetics/File-Library/Product%20Literature/Strip%20Wound%20Core%20Literature/2016-Magnetics-Tape-Wound-Cores-Catalog.pdf
//   [VAC]          Vacuumschmelze GmbH reference textbook on soft magnetic materials, Tabelle 10.4 "Fuellfaktoren fuer
//                  Bandkerne (Richtwerte)" and Tabelle 10.17 "Werkstoffe, Banddicken und Fuellfaktoren fuer
//                  Schnittbandkerne", as photographed and supplied to Alf by email on 2026-11-02 (edition and page not
//                  stated in the photographs). Guide values ("Richtwerte").
// ---------------------------------------------------------------------------------------------------------------------
namespace {

enum class TapeWoundAlloyClass { NANOCRYSTALLINE, AMORPHOUS, CRYSTALLINE };

std::string to_string(TapeWoundAlloyClass alloyClass) {
    switch (alloyClass) {
        case TapeWoundAlloyClass::NANOCRYSTALLINE: return "nanocrystalline";
        case TapeWoundAlloyClass::AMORPHOUS: return "amorphous";
        case TapeWoundAlloyClass::CRYSTALLINE: return "crystalline";
    }
    throw std::invalid_argument("Unknown tape-wound alloy class");
}

struct PublishedFillFactor {
    std::string materialName;  // MAS material name this value is for; empty when MAS has no record of the grade
    std::string maker;         // as MAS's manufacturerInfo.name spells it
    TapeWoundAlloyClass alloyClass;
    double value;
    std::string source;
};

// Priority (a): values the makers print for a material or alloy (bounds used as their value, ranges as their midpoint).
const std::vector<PublishedFillFactor>& published_fill_factors() {
    static const std::vector<PublishedFillFactor> table = {
        {"Metglas 2605SA1", "Metglas", TapeWoundAlloyClass::AMORPHOUS, 0.84, "Metglas 2605SA1 datasheet p.1: lamination factor >=84 %"},
        {"Metglas 2605HB1M", "Metglas", TapeWoundAlloyClass::AMORPHOUS, 0.84, "Metglas 2605SA1/2605HB1M datasheet p.1: lamination factor >=84 %"},
        {"Metglas 2605S3A", "Metglas", TapeWoundAlloyClass::AMORPHOUS, 0.75, "Metglas 2605S3A datasheet p.1: lamination factor >75 %"},
        {"Metglas 2714A", "Metglas", TapeWoundAlloyClass::AMORPHOUS, 0.75, "Metglas 2714A datasheet p.1: lamination factor >75 %"},
        {"", "Metglas", TapeWoundAlloyClass::AMORPHOUS, 0.75, "Metglas magnetic materials page, 2705M and 2826MB: lamination factor >75 %"},
        {"1K101", "Pourleroi", TapeWoundAlloyClass::AMORPHOUS, 0.80, "Pourleroi amorphous workbook, material data row 11: stacking factor >0.80"},
        // The MAS record "1K107" spans 14-26 um and picks no thickness variant. AT&M's 1K107B rows over that span print
        // 75-82 % and 78-84 %, i.e. 75-84 % overall, the same as its 1K107W row (14-26 um, 75-84 %): midpoint 0.795.
        {"1K107", "AT&M", TapeWoundAlloyClass::NANOCRYSTALLINE, 0.795, "AT&M nanocrystalline ribbon specifications: 1K107 14-26 um, stacking factor 75-84 %"},
        {"KM Nanocrystalline 20000", "King Magnetics", TapeWoundAlloyClass::NANOCRYSTALLINE, 0.75, "King Magnetics catalogue p.9: stacking factor > 0.75"},
        {"Pourleroi Nanocrystalline 85000", "Pourleroi", TapeWoundAlloyClass::NANOCRYSTALLINE, 0.76, "Pourleroi nanocrystalline workbook, material data row 15: stacking factor >0.76"},
    };
    return table;
}

// Priority (a) for Magnetics' crystalline tape alloys (Permalloy 80, Supermalloy, ...), toroids: [Magnetics-TWC] by
// tape gauge, {thickness in m, factor}.
const std::vector<std::pair<double, double>> magneticsTapeWoundFillFactors = {
    {0.5 * 25.4e-6, 0.50},
    {1.0 * 25.4e-6, 0.75},
    {2.0 * 25.4e-6, 0.85},
    {4.0 * 25.4e-6, 0.90},
};

// [VAC] Tabelle 10.4, toroidal tape-wound cores, {ribbon thickness in mm, fill factor} per column (blank cells left out).
const std::vector<std::pair<double, double>> vacToroidTrafopermN2 = {
    {0.025, 0.82}, {0.05, 0.88}, {0.1, 0.92}, {0.30, 0.95}};
const std::vector<std::pair<double, double>> vacToroidOtherCrystalline = {
    {0.003, 0.35}, {0.006, 0.50}, {0.01, 0.62}, {0.015, 0.70}, {0.025, 0.80}, {0.03, 0.80},
    {0.05, 0.85}, {0.1, 0.90}, {0.15, 0.92}, {0.20, 0.93}, {0.30, 0.95}};
// VITROVAC (amorphous) column. 0.015 mm is printed in parentheses, "(0.70)", taken as printed. The 0.80 at 0.025 mm
// carries footnote 1, "Spezialausfuehrung mit Folienisolierung fuer Lagenspannungen bis 100 V mit geringem
// Fuellfaktor" (special foil-insulated version for layer voltages up to 100 V, with a low fill factor). Which value the
// footnote marks is an open question put to Alf (2026-11-02); until he answers, 0.80 is used as the plain value.
const std::vector<std::pair<double, double>> vacToroidAmorphous = {
    {0.015, 0.70}, {0.025, 0.80}};

// [VAC] Tabelle 10.17, cut cores, rows per VAC alloy, {ribbon thickness in mm, fill factor}. Footnote 1: 0.3 mm only
// for round (toroidal) cores, so it is left out of these cut-core rows. Footnote 2 (VACOPERM 100): cores in a metal
// trough, the fill factor of the tape core without the trough. VITROVAC: "data on request" (no value printed).
const std::vector<std::pair<std::string, std::vector<std::pair<double, double>>>> vacCutCoreRows = {
    {"MUMETALL", {{0.05, 0.85}, {0.1, 0.90}, {0.2, 0.93}}},
    {"VACOPERM 100", {{0.025, 0.87}, {0.05, 0.90}}},
    {"PERMENORM 5000 H2", {{0.1, 0.90}, {0.2, 0.93}}},
    {"PERMENORM 3601 K2", {{0.025, 0.80}, {0.05, 0.85}, {0.1, 0.90}, {0.2, 0.93}}},
    {"TRAFOPERM N2", {{0.025, 0.82}, {0.05, 0.88}, {0.1, 0.92}, {0.3, 0.95}}},
    {"VACOFLUX 48", {{0.1, 0.90}, {0.2, 0.93}}},
};

std::string uppercase(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) { return std::toupper(c); });
    return text;
}

// The VAC tables are given at discrete ribbon thicknesses; between two printed rows the factor is interpolated
// linearly in ribbon thickness. Outside the printed rows there is no guide value: that throws, it is not extrapolated.
double interpolate_vac_column(const std::vector<std::pair<double, double>>& column, double thicknessInMm,
                              const std::string& materialName, const std::string& tableName) {
    if (thicknessInMm < column.front().first || thicknessInMm > column.back().first) {
        throw CoreException(ErrorCode::INVALID_CORE_MATERIAL_DATA,
                            "Tape-wound fill factor of " + materialName + ": ribbon thickness " +
                                std::to_string(thicknessInMm) + " mm is outside " + tableName + " (" +
                                std::to_string(column.front().first) + " - " + std::to_string(column.back().first) +
                                " mm), which gives no guide value there");
    }
    for (size_t index = 1; index < column.size(); ++index) {
        if (thicknessInMm <= column[index].first) {
            auto [thickness0, factor0] = column[index - 1];
            auto [thickness1, factor1] = column[index];
            return factor0 + (factor1 - factor0) * (thicknessInMm - thickness0) / (thickness1 - thickness0);
        }
    }
    return column.back().second;  // thicknessInMm == the last printed row
}

}  // namespace

std::optional<TapeWoundFillFactor> Core::get_tape_wound_fill_factor_with_source(const CoreMaterial& coreMaterial, CoreShapeFamily shapeFamily) {
    TapeWoundAlloyClass alloyClass;
    switch (coreMaterial.get_material()) {
        case MAS::MaterialType::NANOCRYSTALLINE: alloyClass = TapeWoundAlloyClass::NANOCRYSTALLINE; break;
        case MAS::MaterialType::AMORPHOUS: alloyClass = TapeWoundAlloyClass::AMORPHOUS; break;
        case MAS::MaterialType::ELECTRICAL_STEEL:
            // Electrical steel is tape-wound only as a toroid or a C cut core; E, U, I and other shapes of it are
            // stacks of punched laminations, which this factor does not describe and which keep their gross section.
            if (shapeFamily != CoreShapeFamily::T && shapeFamily != CoreShapeFamily::C) {
                return std::nullopt;
            }
            alloyClass = TapeWoundAlloyClass::CRYSTALLINE;
            break;
        default:
            return std::nullopt;
    }
    // Nanocrystalline and amorphous alloys exist only as ribbon, so every core of them is tape-wound: a toroid is wound,
    // any other shape is a cut core.
    bool isToroid = shapeFamily == CoreShapeFamily::T;
    const std::string& materialName = coreMaterial.get_name();
    std::string maker = coreMaterial.get_manufacturer_info().get_name();

    // (a) The maker's own value for this material.
    for (const auto& entry : published_fill_factors()) {
        if (!entry.materialName.empty() && entry.materialName == materialName) {
            return TapeWoundFillFactor{entry.value, entry.source};
        }
    }

    if (!coreMaterial.get_lamination_thickness()) {
        if (alloyClass == TapeWoundAlloyClass::CRYSTALLINE) {
            // A crystalline tape's fill factor runs from 0.35 to 0.95 with its gauge ([VAC] Tabelle 10.4), so no
            // gauge-free estimate exists.
            throw CoreException(ErrorCode::MATERIAL_DATA_MISSING,
                                "Tape-wound fill factor of " + materialName +
                                    ": electrical steel wound as a toroid or C core needs its tape thickness "
                                    "(laminationThickness) in MAS, and the material has none");
        }
        // (c) Estimate: each other manufacturer's published values for this alloy class are averaged per
        // manufacturer, and those per-manufacturer means are averaged, so that a maker printing several grades
        // counts once. The material's own manufacturer is left out ("other manufacturers").
        std::map<std::string, std::vector<double>> valuesPerMaker;
        for (const auto& entry : published_fill_factors()) {
            if (entry.alloyClass == alloyClass && entry.maker != maker) {
                valuesPerMaker[entry.maker].push_back(entry.value);
            }
        }
        if (valuesPerMaker.empty()) {
            throw CoreException(ErrorCode::MATERIAL_DATA_MISSING,
                                "Tape-wound fill factor of " + materialName + ": no laminationThickness in MAS and no "
                                "other manufacturer publishes a " + to_string(alloyClass) + " fill factor");
        }
        double sumOfMakerMeans = 0;
        std::string makerList;
        for (const auto& [otherMaker, values] : valuesPerMaker) {
            double makerMean = std::accumulate(values.begin(), values.end(), 0.0) / static_cast<double>(values.size());
            sumOfMakerMeans += makerMean;
            makerList += (makerList.empty() ? "" : ", ") + otherMaker + " " + format_significant(makerMean, 4);
        }
        double estimate = sumOfMakerMeans / static_cast<double>(valuesPerMaker.size());
        std::string message = "Tape-wound fill factor of " + materialName + " (" + maker +
                              "): MAS has no laminationThickness (ribbon thickness) and the maker publishes no fill "
                              "factor; estimated " + format_significant(estimate, 4) + " as the mean of other "
                              "manufacturers' published " + to_string(alloyClass) + " fill factors (" + makerList + ")";
        if (LogOnceScope::first_time("tape-wound fill factor: " + message)) {
            OM_WARNING_M("Core", message);
        }
        return TapeWoundFillFactor{estimate, "Estimated: no ribbon thickness in MAS and no value from " + maker +
                                                 "; mean of other manufacturers' published " +
                                                 to_string(alloyClass) + " fill factors (" + makerList + ")"};
    }

    double thickness = resolve_dimensional_values(coreMaterial.get_lamination_thickness().value());

    // (a) Magnetics' crystalline tape-wound toroids, by gauge.
    if (alloyClass == TapeWoundAlloyClass::CRYSTALLINE && isToroid && maker == "Magnetics") {
        for (const auto& [gauge, factor] : magneticsTapeWoundFillFactors) {
            if (std::abs(thickness - gauge) <= 0.01 * gauge) {
                return TapeWoundFillFactor{factor, "Magnetics 2016 Tape Wound Cores Catalog, Ae per tape thickness, " +
                                                       format_significant(gauge / 25.4e-6, 2) + " mil tape"};
            }
        }
    }

    // (b) VAC guide table by ribbon thickness.
    double thicknessInMm = thickness * 1000;
    std::string upperName = uppercase(materialName);
    bool isTrafopermN2 = upperName.find("TRAFOPERM N2") != std::string::npos;
    if (!isToroid && alloyClass == TapeWoundAlloyClass::CRYSTALLINE) {
        for (const auto& [alloy, row] : vacCutCoreRows) {
            if (upperName.find(alloy) != std::string::npos) {
                return TapeWoundFillFactor{interpolate_vac_column(row, thicknessInMm, materialName, "VAC Tabelle 10.17 row " + alloy),
                                           "VAC Tabelle 10.17 row " + alloy + ", " + format_significant(thicknessInMm * 1000, 3) + " um ribbon"};
            }
        }
    }
    // Toroids, and cut cores of alloys Tabelle 10.17 has no row for (any non-VAC alloy, and VITROVAC: "data on request"):
    // Tabelle 10.4. Every row of Tabelle 10.17 equals Tabelle 10.4 at the thicknesses both print (MUMETALL, PERMENORM
    // and VACOFLUX 48 the "other crystalline" column, TRAFOPERM N2 its own column), VACOPERM 100 in its trough being the
    // only exception, so Tabelle 10.4 is VAC's guide value for those cut cores too.
    // Nanocrystalline ribbons read the "all other crystalline alloys" column (the alloy is crystalline once annealed);
    // over 0.015-0.025 mm, where nanocrystalline ribbons lie, it equals the VITROVAC column (0.70, 0.80).
    if (alloyClass == TapeWoundAlloyClass::AMORPHOUS) {
        return TapeWoundFillFactor{interpolate_vac_column(vacToroidAmorphous, thicknessInMm, materialName, "VAC Tabelle 10.4 VITROVAC column"),
                                   "VAC Tabelle 10.4 VITROVAC column, " + format_significant(thicknessInMm * 1000, 3) + " um ribbon"};
    }
    if (isTrafopermN2) {
        return TapeWoundFillFactor{interpolate_vac_column(vacToroidTrafopermN2, thicknessInMm, materialName, "VAC Tabelle 10.4 TRAFOPERM N2 column"),
                                   "VAC Tabelle 10.4 TRAFOPERM N2 column, " + format_significant(thicknessInMm * 1000, 3) + " um ribbon"};
    }
    return TapeWoundFillFactor{interpolate_vac_column(vacToroidOtherCrystalline, thicknessInMm, materialName,
                                                      "VAC Tabelle 10.4 other crystalline alloys column"),
                               "VAC Tabelle 10.4 other crystalline alloys column, " + format_significant(thicknessInMm * 1000, 3) + " um ribbon"};
}

std::optional<double> Core::get_tape_wound_fill_factor(const CoreMaterial& coreMaterial, CoreShapeFamily shapeFamily) {
    auto fillFactor = get_tape_wound_fill_factor_with_source(coreMaterial, shapeFamily);
    if (!fillFactor) {
        return std::nullopt;
    }
    return fillFactor->value;
}

void Core::process_data() {
    // If the shape is a string, we have to load its data from the database
    if (std::holds_alternative<std::string>(get_functional_description().get_shape())) {

        auto shape_data = find_core_shape_by_name(std::get<std::string>(get_functional_description().get_shape()));
        shape_data.set_name(std::get<std::string>(get_functional_description().get_shape()));
        get_mutable_functional_description().set_shape(shape_data);
    }
    else {
        // The shape can also arrive as a full CoreShape object that merely REFERENCES the
        // standard catalog by name (type: "standard", family, name) instead of carrying its
        // own dimensions -- MAS's core/shape.json does not require "dimensions", so this is
        // just the object-shaped equivalent of the bare-string case above. ABT #626: this
        // branch used to be skipped for that case (get_shape() already holds a CoreShape, not
        // a std::string), so CorePiece::factory() below received a CoreShape with no
        // "dimensions" at all, and every per-family builder's
        // `get_shape().get_dimensions().value()` threw "bad optional access" for every
        // standard-by-name shape reference, 100% of the time. Resolve it from the database
        // the same way, keyed by name.
        auto& shape = std::get<CoreShape>(get_functional_description().get_shape());
        if (shape.get_type() == FunctionalDescriptionType::STANDARD && !shape.get_dimensions()) {
            if (!shape.get_name()) {
                throw std::runtime_error("Standard core shape is missing its dimensions and has no name to look it up by in the database");
            }
            auto shapeName = shape.get_name().value();
            auto shape_data = find_core_shape_by_name(shapeName);
            shape_data.set_name(shapeName);
            get_mutable_functional_description().set_shape(shape_data);
        }
    }

    // If the material is a string, we have to load its data from the database, unless it is dummy (in order to avoid
    // long loading operatings)
    if (_includeMaterialData && std::holds_alternative<std::string>(get_functional_description().get_material()) &&
        std::get<std::string>(get_functional_description().get_material()) != "dummy" &&
        std::get<std::string>(get_functional_description().get_material()) != "Dummy") {
        auto material_data = find_core_material_by_name(
            std::get<std::string>(get_functional_description().get_material()));
        // Moved in: set_material copies the record twice (into the union, then into the field) (ABT #1897).
        get_mutable_functional_description().get_mutable_material() = std::move(material_data);
    }

    // Automatically select effective parameter standard based on material type
    // Powder materials use IEC 63182, others use IEC 60205
    auto& settings = Settings::GetInstance();
    // The material is read in place, with the effects resolve_material() has (ABT #1897): a record already in the core
    // only drops the multi-grade memo (resolve_material() would also return a copy of it); a name is resolved and
    // written back, moved in rather than kept a second time; a multi-grade list goes through resolve_material().
    std::optional<CoreMaterial> resolvedMaterial;
    if (std::holds_alternative<CoreMaterial>(get_functional_description().get_material())) {
        _cachedResolvedMaterial.reset();
    }
    else if (std::holds_alternative<std::vector<MaterialElement>>(get_functional_description().get_material())) {
        resolvedMaterial = resolve_material();
    }
    else {
        auto material = resolve_material(get_functional_description().get_material());
        get_mutable_functional_description().get_mutable_material() = std::move(material);
        _cachedResolvedMaterial.reset();
    }
    const CoreMaterial& coreMaterial = resolvedMaterial ? *resolvedMaterial : std::get<CoreMaterial>(get_functional_description().get_material());
    if (coreMaterial.get_material() == MAS::MaterialType::POWDER) {
        settings.set_effective_parameter_standard(EffectiveParameterStandard::IEC_63182);
    } else {
        settings.set_effective_parameter_standard(EffectiveParameterStandard::IEC_60205);
    }

    // ABT #2372: the type decides how the pieces are assembled (a twoPieceSet mirrors the piece);
    // one that contradicts the family is refused here, where a shape given by name is first known.
    check_core_type_follows_shape_family(get_functional_description().get_type(),
                                         std::get<CoreShape>(get_functional_description().get_shape()), get_name());

    auto corePiece =
        CorePiece::factory(std::get<CoreShape>(get_functional_description().get_shape()));
    CoreProcessedDescription processedDescription;
    auto coreColumns = corePiece->get_columns();
    auto coreWindingWindow = corePiece->get_winding_window();
    auto coreEffectiveParameters = corePiece->get_partial_effective_parameters();

    // A windingOrder on an incoming winding window is user intent (how the coil is wound in
    // that window: U serpentine vs Z dragback), not geometry. The switch below rebuilds the
    // windows from the core piece and would silently drop it (ABT #352) — capture per window
    // index and re-apply after regeneration.
    size_t incomingNumberWindingWindows = 0;
    std::vector<std::optional<WindingOrder>> incomingWindingOrders;
    auto incomingProcessedDescription = get_processed_description();
    if (incomingProcessedDescription) {
        auto incomingWindingWindows = incomingProcessedDescription->get_winding_windows();
        for (const auto& windingWindow : incomingWindingWindows) {
            incomingWindingOrders.push_back(windingWindow.get_winding_order());
            incomingNumberWindingWindows++;
        }
    }

    // Fill factor of tape-wound cores (nanocrystalline, amorphous, and electrical steel wound as a toroid or C core):
    // the iron is a fraction of the gross section between the ribbon layers. Looked up from the material's ribbon
    // thickness and the makers' published values, see get_tape_wound_fill_factor (ABT #2234).
    auto tapeWoundFillFactor = get_tape_wound_fill_factor(
        coreMaterial, std::get<CoreShape>(get_functional_description().get_shape()).get_family());
    if (tapeWoundFillFactor) {
        double kf = tapeWoundFillFactor.value();
        coreEffectiveParameters.set_effective_area(coreEffectiveParameters.get_effective_area() * kf);
        coreEffectiveParameters.set_effective_volume(coreEffectiveParameters.get_effective_volume() * kf);
        coreEffectiveParameters.set_minimum_area(coreEffectiveParameters.get_minimum_area() * kf);
    }

    switch (get_functional_description().get_type()) {
        case CoreType::TOROIDAL:
        case CoreType::CLOSED_SHAPE: {
            processedDescription.set_columns(coreColumns);
            processedDescription.set_effective_parameters(coreEffectiveParameters);
            // The coating lines the inner (bore) surface of the ring, so the bore
            // available for winding is smaller than the bare-ferrite bore by the
            // coating thickness. Effective magnetic parameters stay bare ferrite
            // (set above); only the winding window shrinks. For uncoated cores
            // get_coating_thickness() is 0, so this is a no-op. The reduced radial
            // height propagates to turn placement via create_quick_bobbin(Core),
            // whose round-window branch reads coreWindingWindow.get_radial_height().
            auto windingWindow = corePiece->get_winding_window();
            // Only an EXPLICIT catalogue coating shrinks the winding window for turn
            // placement. get_coating_thickness() also returns a size-based default for
            // uncoated toroids, but that default exists for the capacitance dielectric
            // (winding-to-core), not geometry — applying it here would shift turn placement
            // on every uncoated toroid (no real coating displaces the winding), which is not
            // warranted by catalogue data and breaks established turn-placement.
            double coatingThickness = get_functional_description().get_coating() ? get_coating_thickness() : 0.0;
            if (coatingThickness > 0 && windingWindow.get_radial_height()) {
                double coatedRadialHeight = std::max(0.0, windingWindow.get_radial_height().value() - coatingThickness);
                windingWindow.set_radial_height(coatedRadialHeight);
                windingWindow.set_area(std::numbers::pi * pow(coatedRadialHeight, 2));
            }
            processedDescription.get_mutable_winding_windows().push_back(windingWindow);
            if (settings.get_core_per_column_winding_windows()) {
                appendPerColumnWindingWindows(processedDescription);
            }
            processedDescription.set_depth(corePiece->get_depth());
            processedDescription.set_height(corePiece->get_height());
            processedDescription.set_width(corePiece->get_width());
            break;
        }

        case CoreType::OPEN_SHAPE:
            // One piece, nothing doubled. The winding window is the drum's groove (a rectangular
            // window around the post), already set by the piece. The partial effective parameters
            // describe the FERRITE INTERNAL PATH only — magnetizing inductance for open shapes
            // routes through the open-core model in MagnetizingInductance.cpp (ABT #331).
            processedDescription.set_columns(coreColumns);
            processedDescription.set_effective_parameters(coreEffectiveParameters);
            processedDescription.get_mutable_winding_windows().push_back(corePiece->get_winding_window());
            processedDescription.set_depth(corePiece->get_depth());
            processedDescription.set_height(corePiece->get_height());
            processedDescription.set_width(corePiece->get_width());
            break;

        case CoreType::TWO_PIECE_SET:
            for (auto& column : coreColumns) {
                column.set_height(2 * column.get_height());
            }
            processedDescription.set_columns(coreColumns);

            coreEffectiveParameters.set_effective_length(2 * coreEffectiveParameters.get_effective_length());
            coreEffectiveParameters.set_effective_area(coreEffectiveParameters.get_effective_area());
            coreEffectiveParameters.set_effective_volume(2 * coreEffectiveParameters.get_effective_volume());
            coreEffectiveParameters.set_minimum_area(coreEffectiveParameters.get_minimum_area());
            processedDescription.set_effective_parameters(coreEffectiveParameters);

            coreWindingWindow.set_area(2 * coreWindingWindow.get_area().value());
            coreWindingWindow.set_height(2 * coreWindingWindow.get_height().value());
            processedDescription.get_mutable_winding_windows().push_back(coreWindingWindow);
            if (settings.get_core_per_column_winding_windows()) {
                appendPerColumnWindingWindows(processedDescription);
            }
            processedDescription.set_depth(corePiece->get_depth());
            processedDescription.set_height(corePiece->get_height() * 2);
            processedDescription.set_width(corePiece->get_width());
            break;
        case CoreType::PIECE_AND_PLATE:
            // A shaped piece closed by a FLAT PLATE, not by a mirrored second half. None of the
            // TWO_PIECE_SET doublings apply: the plate contributes no column, so the column height
            // and the winding window stay those of the single piece, and the piece class already
            // returns the effective parameters of the WHOLE assembly (see
            // piece_and_plate_shape_constants in CorePiece.cpp, which walks both legs, the piece's
            // own yoke AND the plate). Doubling here would count the circuit twice.
            //
            // This replaces a placeholder that copied TWO_PIECE_SET verbatim and so reported twice
            // the column height, effective length, effective volume and window height. Nothing in
            // MAS used the path at the time (0 pieceAndPlate cores against 6407 twoPieceSet and
            // 12371 toroidal), so no stored result changes; UI and PQI are its first users.
            processedDescription.set_columns(coreColumns);
            processedDescription.set_effective_parameters(coreEffectiveParameters);
            processedDescription.get_mutable_winding_windows().push_back(coreWindingWindow);
            if (settings.get_core_per_column_winding_windows()) {
                appendPerColumnWindingWindows(processedDescription);
            }
            processedDescription.set_depth(corePiece->get_depth());
            // NOT doubled: process_extra_data on a piece-and-plate class already reports the
            // assembled height (the piece plus the plate laid on it), unlike a mirrored half.
            processedDescription.set_height(corePiece->get_height());
            processedDescription.set_width(corePiece->get_width());
            break;
        default:
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Unknown type of core, available options are {TOROIDAL, TWO_PIECE_SET}");
    }
    {
        // ABT #379: a caller that DECLARED a multicolumn core (several winding windows, one per
        // column) must not have that silently reduced to the single window this switch rebuilds
        // from the family geometry. The symptom was remote from the cause: the coil's own
        // section-derived placement then resolved "window 2", ReluctanceNetwork found one window
        // and blamed the WINDING ("Winding Secondary references winding window 2 but the core has
        // 1"), naming the coil for something the core processing dropped. MKF already knows how
        // to build per-column windows (the machinery below, normally behind a setting), so honour
        // the declaration instead of discarding it.
        {
            auto& regeneratedWindingWindows = processedDescription.get_mutable_winding_windows();
            if (incomingNumberWindingWindows > regeneratedWindingWindows.size() &&
                processedDescription.get_columns().size() > 1) {
                appendPerColumnWindingWindows(processedDescription);
            }
            if (incomingNumberWindingWindows > processedDescription.get_winding_windows().size()) {
                // Still short: say so plainly rather than letting a downstream index error blame
                // the coil for a core that lost its windows here.
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                    "Core processing produced " +
                    std::to_string(processedDescription.get_winding_windows().size()) +
                    " winding window(s) but the supplied core described " +
                    std::to_string(incomingNumberWindingWindows) +
                    "; this shape family cannot be represented with that many windows");
            }
        }

        // Re-apply the captured winding orders (ABT #352). By index: window 0 is always the
        // main window on both sides; per-column windows appended behind it keep their slot.
        auto& regeneratedWindingWindows = processedDescription.get_mutable_winding_windows();
        for (size_t windowIndex = 0;
             windowIndex < regeneratedWindingWindows.size() && windowIndex < incomingWindingOrders.size();
             ++windowIndex) {
            if (incomingWindingOrders[windowIndex]) {
                regeneratedWindingWindows[windowIndex].set_winding_order(incomingWindingOrders[windowIndex]);
            }
        }
    }
    set_processed_description(processedDescription);
    // Default a missing numberStacks to 1 (single core); dereferencing the optional
    // directly would scale the effective area/volume by 0 — see create_geometrical_description.
    scale_to_stacks(get_number_stacks());
}

// ABT #1736: remanence and coercive force are tabulated up to some temperature, usually 100 C, and
// the hysteresis loop built from them is asked for up to the Curie temperature. Past the last data
// point the value goes linearly to ZERO AT THE MATERIAL'S OWN CURIE TEMPERATURE, where
// ferromagnetism ends, and stays zero above it. Extrapolating the table's last slope instead made
// remanence and coercive force cross zero below Curie (N87: Br at 149.8 C, Hc at 207 C, Curie
// 210 C; Fair-Rite 97: Br at 146 C, Hc at 175 C, Curie 220 C), where the loop is singular and the
// permeability came out as 0 or a few tens.
// Inside the data, and below its first point, the value is what interp() gives, as before.
// A material without a Curie temperature cannot be evaluated past its data: that throws.
// Anchored: remanence and coercive force (Alf, 2026-10-12) and the saturation field strength
// (Alf, 2026-10-17, ABT #1908). The saturation flux density also reaches zero at Curie, with the
// mean-field square-root law (get_magnetic_flux_density_saturation, ABT #2885).
static double interpolate_ferromagnetic_property_to_curie(const CoreMaterial& coreMaterial,
                                                          const std::vector<std::pair<double, double>>& data,
                                                          double temperature,
                                                          const std::string& propertyName) {
    if (data.empty()) {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Missing " + propertyName + " data in core material " + coreMaterial.get_name());
    }
    auto lastPoint = *std::max_element(data.begin(), data.end(), [](const std::pair<double, double>& a, const std::pair<double, double>& b) {
        return a.first < b.first;
    });
    if (temperature <= lastPoint.first) {
        // ABT #2235: below its first data point the table is extrapolated as before (interp() runs its end
        // slope), with a WARNING whatever the flag.
        auto firstPoint = *std::min_element(data.begin(), data.end(), [](const std::pair<double, double>& a, const std::pair<double, double>& b) {
            return a.first < b.first;
        });
        warn_if_material_temperature_outside_data(coreMaterial.get_name(), propertyName, firstPoint.first, lastPoint.first, temperature);
        return interp(data, temperature);
    }
    if (!coreMaterial.get_curie_temperature()) {
        // ABT #2235: without a Curie temperature the property has no end point to run down to.
        // Settings::allowMaterialDataExtrapolation holds it at its last tabulated value, with a WARNING; off (and
        // under any adviser) this throws as before.
        if (material_data_extrapolation_allowed(
                "Material " + coreMaterial.get_name() + ": its " + propertyName + " is tabulated up to " +
                    format_significant(lastPoint.first) + " C and it has no Curie temperature; above that the " + propertyName +
                    " is held at its last tabulated value",
                {MaterialDataAskedQuantity::TEMPERATURE, temperature, ""})) {
            return lastPoint.second;
        }
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING,
            "Core material " + coreMaterial.get_name() + " has no Curie temperature: its " + propertyName + " cannot be evaluated at " +
            std::to_string(temperature) + " C, above its last data point at " + std::to_string(lastPoint.first) + " C");
    }
    double curieTemperature = coreMaterial.get_curie_temperature().value();
    if (temperature >= curieTemperature || lastPoint.first >= curieTemperature) {
        return 0;
    }
    return lastPoint.second * (curieTemperature - temperature) / (curieTemperature - lastPoint.first);
}

// ABT #1951 (Alf, 2026-10-18): a material may tabulate saturation at several field strengths at ONE
// temperature (TDK prints Bs of its NiZn grades GT1, GT2, GT6, GT9, L5, L6, L8F and L9H at two
// fields, e.g. 1.6 and 4 kA/m). Bsat is the value at the highest field strength and that field is
// Hsat; the lower-field points stay in the material as curve data. Interpolating in temperature over
// two points at one temperature was 0/0 and gave NaN. Two DIFFERENT flux densities at the same field
// and temperature contradict each other: that throws.
// Returns one (temperature, Bsat) or (temperature, Hsat) pair per tabulated temperature.
static std::vector<std::pair<double, double>> saturation_points_at_highest_field(const CoreMaterial& coreMaterial, bool fluxDensity) {
    std::map<double, std::pair<double, double>> highestFieldPointPerTemperature;  // temperature -> (H, B)
    for (const auto& datum : coreMaterial.get_saturation()) {
        const double temperature = datum.get_temperature();
        const double field = datum.get_magnetic_field();
        const double flux = datum.get_magnetic_flux_density();
        auto it = highestFieldPointPerTemperature.find(temperature);
        if (it == highestFieldPointPerTemperature.end() || field > it->second.first) {
            highestFieldPointPerTemperature[temperature] = {field, flux};
        }
        else if (field == it->second.first && flux != it->second.second) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_MATERIAL_DATA,
                "Core material " + coreMaterial.get_name() + " tabulates two different saturation flux densities, " +
                std::to_string(it->second.second) + " T and " + std::to_string(flux) + " T, at the same field " +
                std::to_string(field) + " A/m and temperature " + std::to_string(temperature) + " C");
        }
    }
    std::vector<std::pair<double, double>> data;
    for (const auto& [temperature, point] : highestFieldPointPerTemperature) {
        data.push_back({temperature, fluxDensity ? point.second : point.first});
    }
    return data;
}

double Core::get_magnetic_flux_density_saturation(const CoreMaterial& coreMaterial, double temperature, bool proportion) {
    auto defaults = Defaults();
    const auto& saturationData = coreMaterial.get_saturation();
    std::vector<std::pair<double, double>> data;

    if (saturationData.size() == 0) {
        // A silently-substituted B_sat produces trustworthy-looking saturation
        // verdicts for materials with missing catalog data. Fail loudly instead
        // (matches the H-sat sibling getter, FIX M-2).
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Missing saturation data in core material " + coreMaterial.get_name());
    }
    data = saturation_points_at_highest_field(coreMaterial, true);

    // ABT #2885 (Alf, 2026-12-03): past its last tabulated point, a material with a Curie temperature has its
    // saturation flux density fall to zero at Curie with the mean-field law of a ferromagnet's spontaneous
    // magnetisation, Bsat = B_last ((Tc - T) / (Tc - T_last))^(1/2). Running the table's end slope (or holding a
    // one-point table) left Bsat well above zero where remanence, coercive force and saturation field strength had
    // nearly reached it (N87 at 205 C: Br 0.003 T against Bsat 0.24 T), a loop no knee passes through. Against the
    // 322 MAS materials that tabulate Bsat at 25 and 100 C, the law from the 25 C point predicts the 100 C value
    // within 2.9 % (median; 17.7 % 90th percentile), where holding was 27 % and a straight line 23 %. The exponent is
    // the mean-field one, not fitted. At and above Curie there is no saturation flux density: refused below.
    // ABT #2235: below its first point, and above its last for a material with no Curie temperature, the
    // table is extrapolated as before (interp() runs its end slope), with a WARNING whatever the flag. data is
    // sorted by temperature (one point per temperature).
    const bool pastDataTowardsCurie = coreMaterial.get_curie_temperature() && temperature > data.back().first &&
                                      data.back().first < coreMaterial.get_curie_temperature().value();
    double saturationMagneticFluxDensity;
    if (pastDataTowardsCurie) {
        const double curieTemperature = coreMaterial.get_curie_temperature().value();
        if (temperature >= curieTemperature) {
            throw MaterialException(ErrorCode::MATERIAL_INVALID_PROPERTY,
                                    "Material " + coreMaterial.get_name() + " is not ferromagnetic at or above its Curie temperature (" +
                                        format_significant(curieTemperature) + " C): it has no saturation flux density at " +
                                        format_significant(temperature) + " C",
                                    coreMaterial.get_name());
        }
        saturationMagneticFluxDensity = data.back().second * std::sqrt((curieTemperature - temperature) / (curieTemperature - data.back().first));
    }
    else {
        warn_if_material_temperature_outside_data(coreMaterial.get_name(), "saturation flux density", data.front().first,
                                                 data.back().first, temperature);
        saturationMagneticFluxDensity = interp(data, temperature);
    }
    // A material's saturation flux density is positive. Where the extrapolated table reaches zero or below
    // (A10, DN100H above 200 C) it says nothing physical: that is refused whatever the flag, not clamped.
    if (!(saturationMagneticFluxDensity > 0)) {
        throw MaterialException(ErrorCode::MATERIAL_INVALID_PROPERTY,
                                "Material " + coreMaterial.get_name() + ": its extrapolated saturation flux density at " +
                                    format_significant(temperature) + " C is unphysical (" +
                                    format_significant(saturationMagneticFluxDensity) + " T); its data runs from " +
                                    format_significant(data.front().first) + " C to " + format_significant(data.back().first) + " C",
                                coreMaterial.get_name());
    }

    if (proportion)
        return defaults.maximumProportionMagneticFluxDensitySaturation * saturationMagneticFluxDensity;
    else
        return saturationMagneticFluxDensity;
}

double Core::get_magnetic_flux_density_saturation(double temperature, bool proportion) {
    auto coreMaterial = resolve_material();
    return get_magnetic_flux_density_saturation(coreMaterial, temperature, proportion);
}

double Core::get_magnetic_flux_density_saturation(const CoreMaterial& coreMaterial, bool proportion) {
    return get_magnetic_flux_density_saturation(coreMaterial, 25, proportion);
}
double Core::get_magnetic_flux_density_saturation(bool proportion) {
    return get_magnetic_flux_density_saturation(25, proportion);
}

double Core::get_magnetic_field_strength_saturation(const CoreMaterial& coreMaterial, double temperature) {
    const auto& saturationData = coreMaterial.get_saturation();
    std::vector<std::pair<double, double>> data;

    if (saturationData.size() == 0) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_MATERIAL_DATA, "Missing saturation data for magnetic field strength"); // FIX M-2
        // throw std::runtime_error("Missing saturation data in core material");
    }
    data = saturation_points_at_highest_field(coreMaterial, false);

    // ABT #1908 (Alf, 2026-10-17): past its last tabulated point the saturation field strength goes
    // linearly to zero at the Curie temperature, as remanence and coercive force do. Extrapolating the
    // table's monotonic Hermite spline instead crossed zero far below Curie (DMR71: 211.2 C, Curie 255 C;
    // DMR24: 241.1 C, Curie 280 C), where the magnetisation curve cannot be built.
    double saturationMagneticFieldStrength = interpolate_ferromagnetic_property_to_curie(coreMaterial, data, temperature, "saturation field strength");

    return saturationMagneticFieldStrength;
}

double Core::get_magnetic_field_strength_saturation(double temperature) {
    auto coreMaterial = resolve_material();
    return get_magnetic_field_strength_saturation(coreMaterial, temperature);
}

double Core::get_ferromagnetic_property_to_curie(const CoreMaterial& coreMaterial, const std::vector<std::pair<double, double>>& data,
                                               double temperature, const std::string& propertyName) {
    return interpolate_ferromagnetic_property_to_curie(coreMaterial, data, temperature, propertyName);
}

double Core::get_remanence(const CoreMaterial& coreMaterial, double temperature, bool returnZeroIfMissing) {
    if (!coreMaterial.get_remanence()) {
        if (returnZeroIfMissing) {
            return 0;
        }
        else {
            return std::numeric_limits<double>::quiet_NaN();
        }
    }
    auto remanenceData = coreMaterial.get_remanence().value();
    std::vector<std::pair<double, double>> data;

    if (remanenceData.size() == 0) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_MATERIAL_DATA, "Missing remanence data in core material");
    }
    for (auto& datum : remanenceData) {
        data.push_back(std::pair<double, double>{datum.get_temperature(), datum.get_magnetic_flux_density()});
    }

    double remanence = interpolate_ferromagnetic_property_to_curie(coreMaterial, data, temperature, "remanence");

    return remanence;
}

double Core::get_remanence(double temperature) {
    auto coreMaterial = resolve_material();
    return get_remanence(coreMaterial, temperature);
}

double Core::get_curie_temperature(const CoreMaterial& coreMaterial) {
    if (!coreMaterial.get_curie_temperature()) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return coreMaterial.get_curie_temperature().value();
}

double Core::get_curie_temperature() {
    auto coreMaterial = resolve_material();
    return get_curie_temperature(coreMaterial);
}

double Core::get_coercive_force(const CoreMaterial& coreMaterial, double temperature, bool returnZeroIfMissing) {
    if (!coreMaterial.get_coercive_force()) {
        if (returnZeroIfMissing) {
            return 0;
        }
        else {
            return std::numeric_limits<double>::quiet_NaN();
        }
    }
    auto coerciveForceData = coreMaterial.get_coercive_force().value();
    std::vector<std::pair<double, double>> data;

    if (coerciveForceData.size() == 0) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_MATERIAL_DATA, "Missing coercive force data in core material");
    }
    for (auto& datum : coerciveForceData) {
        data.push_back(std::pair<double, double>{datum.get_temperature(), datum.get_magnetic_field()});
    }

    double coerciveForce = interpolate_ferromagnetic_property_to_curie(coreMaterial, data, temperature, "coercive force");

    return coerciveForce;
}

double Core::get_coercive_force(double temperature) {
    auto coreMaterial = resolve_material();
    return get_coercive_force(coreMaterial, temperature);
}


double Core::get_initial_permeability(double temperature){
    auto coreMaterial = resolve_material();
    return get_initial_permeability(coreMaterial, temperature);
}

double Core::get_initial_permeability(const CoreMaterial& coreMaterial, double temperature){
    InitialPermeability initialPermeability;
    auto initialPermeabilityValue = initialPermeability.get_initial_permeability(coreMaterial, temperature, std::nullopt, std::nullopt);
    return initialPermeabilityValue;
}

double Core::get_effective_permeability(double temperature){
    auto constants = Constants();
    auto reluctance = get_reluctance(temperature);
    if (!get_processed_description()) {
        process_data();
    }
    auto effectiveLength = get_processed_description().value().get_effective_parameters().get_effective_length();
    auto effectiveArea = get_processed_description().value().get_effective_parameters().get_effective_area();
    double effectivePermeability = effectiveLength / (reluctance * effectiveArea) / constants.vacuumPermeability;
    return effectivePermeability;
}

double Core::get_reluctance(double temperature){
    auto coreMaterial = resolve_material();
    InitialPermeability initialPermeability;
    auto initialPermeabilityValue = initialPermeability.get_initial_permeability(coreMaterial, temperature, std::nullopt, std::nullopt);
    auto reluctanceModel = ReluctanceModel::factory();

    auto magnetizingInductanceOutput = reluctanceModel->get_core_reluctance(*this, initialPermeabilityValue);
    double calculatedReluctance = magnetizingInductanceOutput.get_core_reluctance();
    return calculatedReluctance;
}

double Core::get_resistivity(double temperature){
    auto coreMaterial = resolve_material();
    return get_resistivity(coreMaterial, temperature);
}

double Core::get_resistivity(CoreMaterial coreMaterial, double temperature){
    auto resistivityModel = ResistivityModel::factory(ResistivityModels::CORE_MATERIAL);
    auto resistivity = (*resistivityModel).get_resistivity(coreMaterial, temperature);
    return resistivity;
}

double Core::get_density(const CoreMaterial& coreMaterial) {
    if (!coreMaterial.get_density()) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return coreMaterial.get_density().value();
}

double Core::get_density() {
    auto coreMaterial = resolve_material();
    return get_density(coreMaterial);
}

std::vector<ColumnElement> Core::get_columns() const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    return get_processed_description().value().get_columns();
}

WindingWindowElement Core::get_winding_window(size_t windingWindowIndex) const {
    if (get_processed_description()) {
        return get_processed_description().value().get_winding_windows()[windingWindowIndex];
    }
    else {
        return WindingWindowElement();
    }
}

std::vector<WindingWindowElement> Core::get_winding_windows() const {
    if (get_processed_description()) {
        return get_processed_description().value().get_winding_windows();
    }
    else {
        return std::vector<WindingWindowElement>();
    }
}

size_t Core::get_main_column_index() const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    auto columns = get_processed_description().value().get_columns();
    if (columns.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Core has no columns");
    }
    for (size_t columnIndex = 0; columnIndex < columns.size(); ++columnIndex) {
        if (columns[columnIndex].get_type() == ColumnType::CENTRAL) {
            return columnIndex;
        }
    }
    return 0;
}

size_t Core::get_winding_window_column_index(size_t windingWindowIndex) const {
    if (!get_processed_description()) {
        throw CoreNotProcessedException();
    }
    auto windingWindows = get_processed_description().value().get_winding_windows();
    if (windingWindowIndex >= windingWindows.size()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                    "Winding window index " + std::to_string(windingWindowIndex) + " out of range: core has " +
                                        std::to_string(windingWindows.size()) + " winding windows");
    }
    auto column = windingWindows[windingWindowIndex].get_column();
    if (!column) {
        return get_main_column_index();
    }
    auto columns = get_processed_description().value().get_columns();
    if (column.value() < 0 || static_cast<size_t>(column.value()) >= columns.size()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                    "Winding window " + std::to_string(windingWindowIndex) + " references column " +
                                        std::to_string(column.value()) + " but core has " + std::to_string(columns.size()) + " columns");
    }
    return static_cast<size_t>(column.value());
}

std::string Core::get_material_family() const {
    if (resolve_material().get_family())
        return resolve_material().get_family().value();
    else
        return "";
}

CoreShapeFamily Core::get_shape_family() const {
    return resolve_shape().get_family();
}

std::string Core::get_shape_name() const {
    if (resolve_shape().get_name())
        return resolve_shape().get_name().value();
    else
        return "Custom";
}

int64_t Core::get_number_stacks() const {
    if (get_functional_description().get_number_stacks()) {
        return get_functional_description().get_number_stacks().value();
    }
    else {
        return 1;
    }
}

std::string Core::get_material_name() const {
    return resolve_material().get_name();
}

std::vector<VolumetricCoreLossesMethodType> Core::get_available_core_losses_methods() const {
    auto coreMaterial = resolve_material();
    return get_available_core_losses_methods(coreMaterial);
}

std::vector<VolumetricCoreLossesMethodType> Core::get_available_core_losses_methods(CoreMaterial coreMaterial){
    std::vector<VolumetricCoreLossesMethodType> methods;
    auto volumetricLossesMethodsVariants = coreMaterial.get_volumetric_losses();
    for (auto& volumetricLossesMethodVariant : volumetricLossesMethodsVariants) {
        auto volumetricLossesMethods = volumetricLossesMethodVariant.second;
        for (auto& volumetricLossesMethod : volumetricLossesMethods) {
            if (std::holds_alternative<CoreLossesMethodData>(volumetricLossesMethod)) {
                auto methodData = std::get<CoreLossesMethodData>(volumetricLossesMethod);
                if (std::find(methods.begin(), methods.end(), methodData.get_method()) == methods.end()) {
                    methods.push_back(methodData.get_method());
                }
            }
        }
    }
    return methods;
}


MAS::MagneticApplication Core::resolve_material_application() {
    auto coreMaterial = resolve_material();
    auto application = resolve_material_application(coreMaterial);
    get_mutable_functional_description().set_material(coreMaterial);
    return application;
}

MAS::MagneticApplication Core::resolve_material_application(CoreMaterial& coreMaterial) {
    auto tags = coreMaterial.get_application();
    if (tags && !tags->empty()) {
        return tags->front();
    }
    coreMaterial.set_application(std::vector<MAS::MagneticApplication>{guess_material_application(coreMaterial)});
    return coreMaterial.get_application().value().front();
}

MAS::MagneticApplication Core::guess_material_application() {
    auto coreMaterial = resolve_material();
    return guess_material_application(coreMaterial);
}

MAS::MagneticApplication Core::guess_material_application(CoreMaterial coreMaterial) {
    auto tags = coreMaterial.get_application();
    if (tags && !tags->empty()) {
        return tags->front();
    }
    for (auto method : get_available_core_losses_methods(coreMaterial)) {
        if (method == VolumetricCoreLossesMethodType::LOSS_FACTOR) {
            if (coreMaterial.get_permeability().get_complex()) {
                return MAS::MagneticApplication::INTERFERENCE_SUPPRESSION;
            }
            return MAS::MagneticApplication::SIGNAL_PROCESSING;
        }
    }
    return MAS::MagneticApplication::POWER;
}

bool Core::check_material_application(MAS::MagneticApplication application) {
    return check_material_application(resolve_material_in_place(), application);
}

bool Core::check_material_application(const CoreMaterial& coreMaterial, MAS::MagneticApplication application) {
    // Narrow fix for Interference Suppression queries: modern power ferrites
    // (N87, 3C94, …) ship complex-permeability curves to help EMI analysis,
    // and the complex-permeability heuristic below misclassifies them as
    // Interference Suppression, letting N87 win the CMC core adviser. With
    // MAS application tags populated (411/411), trust the manufacturer's
    // classification here. Signal-Processing-tagged materials (ACME A-series,
    // TDK K10, Fair-Rite 61, …) are genuinely dual-use for broadband EMI
    // suppression and can be CMC candidates — BUT the impedance filter needs
    // a complex-permeability table, so only admit Signal Processing materials
    // that actually ship one. Materials with just an initial-permeability
    // curve (e.g. Ferroxcube 3E6) would throw MATERIAL_DATA_MISSING when the
    // impedance model tries to read Z(f). Power-tagged materials (N87, 3C94,
    // 67, 77) are correctly kept out. Other primary-query applications
    // (Power / Signal Processing) still use the heuristic so older catalogs
    // and tests behave the same as before. Materials may carry MULTIPLE tags
    // (e.g. powder cores tagged ["power", "interferenceSuppression"]) — the
    // checks below use membership semantics so dual-tagged entries pass for
    // every advertised application.
    auto tagsOpt = coreMaterial.get_application();
    auto contains = [&](MAS::MagneticApplication a) {
        if (!tagsOpt) return false;
        const auto& tags = tagsOpt.value();
        return std::find(tags.begin(), tags.end(), a) != tags.end();
    };

    if (application == MAS::MagneticApplication::INTERFERENCE_SUPPRESSION && tagsOpt) {
        // The IS pipeline's MagneticFilterMinimumImpedance reads complex
        // permeability and throws MATERIAL_DATA_MISSING otherwise. Admit
        // materials that either ship explicit complex µ data OR have a
        // frequency-dependent initial-permeability fit
        // (ComplexPermeability::calculate_complex_permeability_from_frequency_dependent_initial_permeability
        // auto-derives µ′(f), µ″(f) via the Dowell-sheet model for those).
        // Powder materials lacking BOTH (e.g. MPP 19 — Magnetics, no
        // frequencyFactor polynomial published) get skipped so dual-tagged
        // catalog entries can't crash CMC/DMC adviser runs.
        bool hasExplicitComplex = mas_access::complex_ref(coreMaterial.get_permeability()).has_value();
        bool canDeriveComplex = InitialPermeability::has_frequency_dependency(coreMaterial);
        if (!hasExplicitComplex && !canDeriveComplex) {
            return false;
        }
        if (contains(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION)) return true;
        if (contains(MAS::MagneticApplication::SIGNAL_PROCESSING)) return true;
        return false;
    }

    if (tagsOpt && contains(application)) {
        return true;
    }

    if (coreMaterial.get_permeability().get_complex()) {
        if (application == MAS::MagneticApplication::INTERFERENCE_SUPPRESSION) {
            return true;
        }
    }

    for (auto method : get_available_core_losses_methods(coreMaterial)) {
        if (method == VolumetricCoreLossesMethodType::LOSS_FACTOR) {
            if (application == MAS::MagneticApplication::SIGNAL_PROCESSING) {
                return true;
            }
        }
        else {
            if (application == MAS::MagneticApplication::POWER) {
                return true;
            }
        }
    }
    return false;
}

MAS::MagneticApplication Core::guess_material_application(std::string coreMaterialName) {
    auto coreMaterial = find_core_material_by_name(coreMaterialName);
    return guess_material_application(coreMaterial);
}

CoreType Core::get_type() const {
    return get_functional_description().get_type();
}

bool fits_one_dimension(CoreProcessedDescription coreProcessedDescription, double dimension) {
    if (coreProcessedDescription.get_depth() <= dimension || coreProcessedDescription.get_height() <= dimension || coreProcessedDescription.get_width() <= dimension) {
        return true;
    }
    return false;
}

bool fits_two_dimensions(CoreProcessedDescription coreProcessedDescription, double firstDimension, double secondDimension) {
    if ((coreProcessedDescription.get_depth() <= firstDimension && (coreProcessedDescription.get_height() <= secondDimension || coreProcessedDescription.get_width() <= secondDimension)) ||
        (coreProcessedDescription.get_height() <= firstDimension && (coreProcessedDescription.get_depth() <= secondDimension || coreProcessedDescription.get_width() <= secondDimension)) ||
        (coreProcessedDescription.get_width() <= firstDimension && (coreProcessedDescription.get_height() <= secondDimension || coreProcessedDescription.get_depth() <= secondDimension))) {
        return true;
    }
    return false;
}

bool fits_three_dimensions(CoreProcessedDescription coreProcessedDescription, double firstDimension, double secondDimension, double thirdDimension) {
    if ((coreProcessedDescription.get_depth() <= firstDimension && coreProcessedDescription.get_height() <= secondDimension && coreProcessedDescription.get_width() <= thirdDimension) ||
        (coreProcessedDescription.get_depth() <= firstDimension && coreProcessedDescription.get_height() <= thirdDimension && coreProcessedDescription.get_width() <= secondDimension) ||
        (coreProcessedDescription.get_depth() <= secondDimension && coreProcessedDescription.get_height() <= firstDimension && coreProcessedDescription.get_width() <= thirdDimension) ||
        (coreProcessedDescription.get_depth() <= secondDimension && coreProcessedDescription.get_height() <= thirdDimension && coreProcessedDescription.get_width() <= firstDimension) ||
        (coreProcessedDescription.get_depth() <= thirdDimension && coreProcessedDescription.get_height() <= firstDimension && coreProcessedDescription.get_width() <= secondDimension) ||
        (coreProcessedDescription.get_depth() <= thirdDimension && coreProcessedDescription.get_height() <= secondDimension && coreProcessedDescription.get_width() <= firstDimension)){
        return true;
    }
    return false;
}

bool Core::fits(MaximumDimensions maximumDimensions, bool allowRotation) {
    if (!get_processed_description()) {
        process_data();
    }

    auto coreProcessedDescription = get_processed_description().value();

    if (!maximumDimensions.get_depth() && !maximumDimensions.get_height() && !maximumDimensions.get_width()) {
        return true;
    }
    else if (maximumDimensions.get_depth() && !maximumDimensions.get_height() && !maximumDimensions.get_width()) {
        auto depth = maximumDimensions.get_depth().value();
        if (allowRotation) {
            return fits_one_dimension(coreProcessedDescription, depth);
        }
        else {
            return coreProcessedDescription.get_depth() <= depth;
        }
    }
    else if (!maximumDimensions.get_depth() && maximumDimensions.get_height() && !maximumDimensions.get_width()) {
        auto height = maximumDimensions.get_height().value();
        if (allowRotation) {
            return fits_one_dimension(coreProcessedDescription, height);
        }
        else {
            return coreProcessedDescription.get_height() <= height;
        }
    }
    else if (!maximumDimensions.get_depth() && !maximumDimensions.get_height() && maximumDimensions.get_width()) {
        auto width = maximumDimensions.get_width().value();
        if (allowRotation) {
            return fits_one_dimension(coreProcessedDescription, width);
        }
        else {
            return coreProcessedDescription.get_width() <= width;
        }
    }
    else if (maximumDimensions.get_depth() && maximumDimensions.get_height() && !maximumDimensions.get_width()) {
        auto depth = maximumDimensions.get_depth().value();
        auto height = maximumDimensions.get_height().value();
        if (allowRotation) {
            return fits_two_dimensions(coreProcessedDescription, depth, height);
        }
        else {
            return coreProcessedDescription.get_depth() <= depth && coreProcessedDescription.get_height() <= height;
        }
    }
    else if (!maximumDimensions.get_depth() && maximumDimensions.get_height() && maximumDimensions.get_width()) {
        auto width = maximumDimensions.get_width().value();
        auto height = maximumDimensions.get_height().value();
        if (allowRotation) {
            return fits_two_dimensions(coreProcessedDescription, width, height);
        }
        else {
            return coreProcessedDescription.get_width() <= width && coreProcessedDescription.get_height() <= height;
        }
    }
    else if (maximumDimensions.get_depth() && !maximumDimensions.get_height() && maximumDimensions.get_width()) {
        auto width = maximumDimensions.get_width().value();
        auto depth = maximumDimensions.get_depth().value();
        if (allowRotation) {
            return fits_two_dimensions(coreProcessedDescription, width, depth);
        }
        else {
            return coreProcessedDescription.get_depth() <= depth && coreProcessedDescription.get_width() <= width;
        }
    }
    else if (maximumDimensions.get_depth() && maximumDimensions.get_height() && maximumDimensions.get_width()) {
        auto depth = maximumDimensions.get_depth().value();
        auto height = maximumDimensions.get_height().value();
        auto width = maximumDimensions.get_width().value();
        if (allowRotation) {
            return fits_three_dimensions(coreProcessedDescription, depth, height, width);
        }
        else {
            return coreProcessedDescription.get_depth() <= depth && coreProcessedDescription.get_height() <= height && coreProcessedDescription.get_width() <= width;
        }
    }
    else {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Not sure how this happened");
    }
}

std::vector<double> Core::get_maximum_dimensions() {
    if (!get_processed_description()) {
        process_data();
    }

    auto coreProcessedDescription = get_processed_description().value();
    return {coreProcessedDescription.get_width(), coreProcessedDescription.get_height(), coreProcessedDescription.get_depth()};
}

Core Core::create_quick_core(std::string coreShapeName, std::string coreMaterialName, std::vector<CoreGap> gapping, int64_t numberStacks) {
    Core core;
    auto coreShape = find_core_shape_by_name(coreShapeName);
    core.set_shape(coreShape);
    if (coreMaterialName != "Dummy" && coreMaterialName != "dummy") {
        auto coreMaterial = find_core_material_by_name(coreMaterialName);
        core.set_material(coreMaterial);
    }
    else {
        core.get_mutable_functional_description().set_material(coreMaterialName);
    }
    core.set_number_stacks(numberStacks);
    core.set_gapping(gapping);
    core.set_name("Quick core with " + coreMaterialName + " " + coreShapeName);
    core.set_type(core_type_for_shape_family(coreShape.get_family()));

    core.process_data();
    core.process_gap();
    return core;
}


// See the note on the declaration in Core.h (ABT #267/#407). Two jobs: run the legacy-form
// migration that the Core(json) constructor runs, so a json -> Core conversion cannot disagree
// with construction; and refuse a shape family string the enum does not know, instead of letting
// the generated converter leave it default-constructed at CoreShapeFamily::BLOCK.
void from_json(const json& j, Core& x) {
    json migrated = j;
    OpenMagnetics::compat::migrate_pre_1_0(migrated);

    // An inline shape carries its family as a string. The generated enum converter has no way to
    // report "I did not recognise this", so check it here by round-tripping: serialise the value
    // the converter produced and compare it with what we were given. A mismatch means the string
    // was not in the enum and we are holding value 0 by accident.
    if (migrated.contains("functionalDescription") &&
        migrated["functionalDescription"].contains("shape") &&
        migrated["functionalDescription"]["shape"].is_object() &&
        migrated["functionalDescription"]["shape"].contains("family") &&
        migrated["functionalDescription"]["shape"]["family"].is_string()) {
        auto declaredFamily = migrated["functionalDescription"]["shape"]["family"].get<std::string>();
        // Value-initialised: the generated converter does not touch the enum for a string it
        // does not know, and an uninitialised one made this check depend on the stack's contents
        // (a RelWithDebInfo build read garbage and the serialiser threw its own nameless error).
        MAS::CoreShapeFamily parsedFamily{};
        MAS::from_json(migrated["functionalDescription"]["shape"]["family"], parsedFamily);
        json roundTripped;
        MAS::to_json(roundTripped, parsedFamily);
        if (roundTripped.get<std::string>() != declaredFamily) {
            std::string shapeName = "<unnamed>";
            if (migrated["functionalDescription"]["shape"].contains("name") &&
                migrated["functionalDescription"]["shape"]["name"].is_string()) {
                shapeName = migrated["functionalDescription"]["shape"]["name"].get<std::string>();
            }
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Unrecognised core shape family '" + declaredFamily + "' on shape '" + shapeName +
                "'; it is not a value of the MAS CoreShapeFamily enum and would otherwise be read as '" +
                roundTripped.get<std::string>() + "'");
        }
    }

    MAS::from_json(migrated, static_cast<MAS::MagneticCore&>(x));

    // ABT #2372: a stated type that contradicts the family is refused, not processed as written
    // (an EI read as twoPieceSet is mirrored: twice the path length and volume). A shape given by
    // name is checked once process_data has looked it up.
    if (std::holds_alternative<CoreShape>(x.get_functional_description().get_shape())) {
        check_core_type_follows_shape_family(x.get_functional_description().get_type(),
                                             std::get<CoreShape>(x.get_functional_description().get_shape()), x.get_name());
    }
}

void check_core_type_follows_shape_family(CoreType type, const CoreShape& shape, const std::optional<std::string>& coreName) {
    auto expected = core_type_for_shape_family(shape.get_family());
    if (type == expected) {
        return;
    }
    json typeJson, expectedJson, familyJson;
    MAS::to_json(typeJson, type);
    MAS::to_json(expectedJson, expected);
    MAS::to_json(familyJson, shape.get_family());
    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
        "Core " + (coreName ? "'" + coreName.value() + "'" : std::string("<unnamed>")) + " has type '" +
        typeJson.get<std::string>() + "', which contradicts its shape family '" + familyJson.get<std::string>() +
        "' (shape '" + shape.get_name().value_or("<unnamed>") + "'): a '" + familyJson.get<std::string>() +
        "' core is a '" + expectedJson.get<std::string>() + "'");
}

namespace {

// ABT #1218: the members core/spacer.json and core/piece.json define. Both are
// `additionalProperties: false`, so these are also the ONLY keys each variant may carry.
const std::vector<std::string> spacerElementKeys = {"type", "insulationMaterial", "dimensions", "coordinates"};
const std::vector<std::string> pieceElementKeys = {"type", "material", "shape", "coordinates", "rotation", "machining"};

// The generated serialiser writes an unset optional as a `null` value under its key. MAS models
// "unset" as the key being absent (no member of the core schemas is nullable), so drop those keys
// at every depth. A REQUIRED member is never optional in the generated struct, so it is never
// null here and is never dropped.
void drop_unset_keys(json& node) {
    if (node.is_object()) {
        for (auto it = node.begin(); it != node.end();) {
            if (it.value().is_null()) {
                it = node.erase(it);
            }
            else {
                drop_unset_keys(it.value());
                ++it;
            }
        }
    }
    else if (node.is_array()) {
        for (auto& element : node) {
            drop_unset_keys(element);
        }
    }
}

// Keep on a serialised geometricalDescription element only the keys of the variant its `type`
// names. The generated serialiser always writes `type` (it is required in both variants).
void keep_only_variant_keys(json& element) {
    const auto& type = element.at("type");
    const auto& allowedKeys = (type.get<std::string>() == "spacer") ? spacerElementKeys : pieceElementKeys;
    for (auto it = element.begin(); it != element.end();) {
        if (std::find(allowedKeys.begin(), allowedKeys.end(), it.key()) == allowedKeys.end()) {
            it = element.erase(it);
        }
        else {
            ++it;
        }
    }
}

} // anonymous namespace

json geometrical_description_element_to_json(const CoreGeometricalDescriptionElement& element) {
    json j;
    MAS::to_json(j, element);
    keep_only_variant_keys(j);
    drop_unset_keys(j);
    return j;
}

void to_json(json& j, const Core& x) {
    MAS::to_json(j, static_cast<const MAS::MagneticCore&>(x));
    if (j.contains("geometricalDescription") && j.at("geometricalDescription").is_array()) {
        for (auto& element : j.at("geometricalDescription")) {
            keep_only_variant_keys(element);
        }
    }
    drop_unset_keys(j);
}

} // namespace OpenMagnetics
