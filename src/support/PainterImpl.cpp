#include "physical_models/WindingLosses.h"
#include "support/Painter.h"
#include "physical_models/CoreMagneticFluxDensity.h"
#include "support/Utils.h"
#include "support/CciCoordinatesData.h"
#include <cfloat>
#include <cmath>
#include <map>
#include <set>
#include <algorithm>
#include <sstream>
#include <iomanip>
#include <iostream>
#include "support/Exceptions.h"
#include <magic_enum.hpp>

namespace OpenMagnetics {

std::vector<SVG::Point> scale_points(std::vector<SVG::Point> points, double imageHeight, double scale = 1) {
    auto constants = Constants();
    std::vector<SVG::Point> scaledPoints;
    for (auto& point : points) {
        scaledPoints.push_back(SVG::Point(point.first * scale, (imageHeight / 2 - point.second) * scale));
    }
    return scaledPoints;
}

std::vector<double> Painter::get_image_size(Magnetic magnetic) {
    auto& core = magnetic.get_mutable_core();

    if (!core.get_processed_description()) {
        core.process_data();
    }
    auto processedDescription = core.get_processed_description().value();
    auto mainColumn = core.find_closest_column_by_coordinates({0, 0, 0});
    
    double showingCoreWidth;
    auto family = core.get_shape_family();
    switch (family) {
        case CoreShapeFamily::C:
        case CoreShapeFamily::U:
        case CoreShapeFamily::UR:
        case CoreShapeFamily::UT:
        case CoreShapeFamily::UI:
            _extraDimension = 1;
            showingCoreWidth = (processedDescription.get_width() - mainColumn.get_width() / 2);
            break;
        case CoreShapeFamily::T:
            _extraDimension = Coil::calculate_external_proportion_for_wires_in_toroidal_cores(magnetic.get_core(), magnetic.get_coil());
            showingCoreWidth = processedDescription.get_width() * _extraDimension;
            break;
        default:
            _extraDimension = 1;
            showingCoreWidth = processedDescription.get_width() / 2;
            break;
    }

    double showingCoreHeight = processedDescription.get_height() * _extraDimension;
    return {showingCoreWidth, showingCoreHeight};
}


void Painter::paint_round_wire(double xCoordinate, double yCoordinate, Wire wire, std::optional<std::string> label) {
    if (!wire.get_outer_diameter()) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire is missing outerDiameter");
    }

    double outerDiameter = resolve_dimensional_values(wire.get_outer_diameter().value());
    double conductingDiameter = resolve_dimensional_values(wire.get_conducting_diameter().value());
    double insulationThickness = (outerDiameter - conductingDiameter) / 2;
    auto coating = wire.resolve_coating();
    size_t numberLines = 0;
    double strokeWidth = 0;
    double lineRadiusIncrease = 0;
    double currentLineDiameter = conductingDiameter;
    auto coatingColor = settings.get_painter_color_insulation();
    if (coating) {
        CoatingInfo coatingInfo = process_coating(insulationThickness, coating.value());
        strokeWidth = coatingInfo.strokeWidth;
        numberLines = coatingInfo.numberLines;
        lineRadiusIncrease = coatingInfo.lineRadiusIncrease;
        coatingColor = coatingInfo.coatingColor;
    }
    coatingColor = std::regex_replace(std::string(coatingColor), std::regex("0x"), "#");

    SVG::Group* shapes = _root.add_child<SVG::Group>();

    double opacity = 1;
    // if (_fieldPainted) {
    //     opacity = 0.25;
    // }
    // Paint insulation
    {
        std::string cssClassName = generate_random_string();

        _root.style("." + cssClassName).set_attr("fill", coatingColor).set_attr("opacity", opacity);
        paint_circle(xCoordinate, yCoordinate, outerDiameter / 2, cssClassName, shapes, 360, 0, {0, 0}, label);
    }

    // Paint copper
    {
        if (!wire.get_conducting_diameter()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire is missing conducting diameter");
        }
        std::string colorClass;
        // if (_fieldPainted) {
        //     colorClass = "copper_translucent";
        // }
        // else {
            colorClass = "copper";
        // }
        paint_circle(xCoordinate, yCoordinate, conductingDiameter / 2, colorClass, shapes, 360, 0, {0, 0}, label);
    }

    // Paint layer separation lines
    {
        std::string cssClassName = generate_random_string();
        _root.style("." + cssClassName).set_attr("opacity", opacity).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_lines()), std::regex("0x"), "#"));
        
        for (size_t i = 0; i < numberLines; ++i) {
            paint_circle(xCoordinate, yCoordinate, currentLineDiameter / 2, cssClassName, shapes, 360, 0, {0, 0}, label);
            currentLineDiameter += lineRadiusIncrease;
        }
    }
}

void Painter::paint_rounded_rectangle(double xCoordinate, double yCoordinate, double width, double height, double cornerRadius,
                                      std::string cssClassName, SVG::Group* group, std::optional<std::string> label) {
    if (!(width > 0) || !(height > 0) || !(cornerRadius >= 0) || 2 * cornerRadius > std::min(width, height) * (1 + 1e-9)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Painter: a rounded rectangle needs positive sides and a corner radius of at most half its short side (" +
            std::to_string(width * 1e3) + " x " + std::to_string(height * 1e3) + " mm, radius " + std::to_string(cornerRadius * 1e3) + " mm)");
    }
    const double radius = std::min(cornerRadius, std::min(width, height) / 2);
    const size_t samplesPerCorner = 16;
    const double halfWidth = width / 2 - radius;
    const double halfHeight = height / 2 - radius;
    // Corner centres counter-clockwise from the top right, each arc a quarter turn on from the last.
    const double centres[4][2] = {{halfWidth, halfHeight}, {-halfWidth, halfHeight}, {-halfWidth, -halfHeight}, {halfWidth, -halfHeight}};
    std::vector<SVG::Point> points;
    for (size_t corner = 0; corner < 4; ++corner) {
        for (size_t k = 0; k <= samplesPerCorner; ++k) {
            const double angle = std::numbers::pi / 2 * (double(corner) + double(k) / double(samplesPerCorner));
            points.push_back(SVG::Point(xCoordinate + centres[corner][0] + radius * std::cos(angle),
                                        yCoordinate + centres[corner][1] + radius * std::sin(angle)));
        }
    }
    if (group == nullptr) {
        group = _root.add_child<SVG::Group>();
    }
    auto shape = group->add_child<SVG::Polygon>(scale_points(points, 0, _scale));
    shape->set_attr("class", cssClassName);
    if (label) {
        shape->add_child<SVG::Title>(escape_xml(label.value()));
    }
}

void Painter::paint_compressed_litz_wire(double xCoordinate, double yCoordinate, Wire wire, double width, double height,
                                         double cornerRadius, std::optional<std::string> label) {
    const double serving = Wire::litz_serving_thickness(wire);
    if (!(width - 2 * serving > 0) || !(height - 2 * serving > 0) || cornerRadius < serving) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "Painter: litz turn '" + label.value_or("unnamed") + "' is compressed into a " + std::to_string(width * 1e3) + " x " +
            std::to_string(height * 1e3) + " mm shape with corner radius " + std::to_string(cornerRadius * 1e3) +
            " mm, which does not hold its serving of " + std::to_string(serving * 1e3) + " mm a side");
    }
    auto coating = wire.resolve_coating();
    std::string coatingColor = settings.get_painter_color_insulation();
    if (serving > 0) {
        coatingColor = process_coating(serving, coating.value()).coatingColor;
    }
    coatingColor = std::regex_replace(std::string(coatingColor), std::regex("0x"), "#");
    auto shapes = _root.add_child<SVG::Group>();
    std::string cssClassName = generate_random_string();
    _root.style("." + cssClassName).set_attr("opacity", _opacity).set_attr("fill", coatingColor);
    paint_rounded_rectangle(xCoordinate, yCoordinate, width, height, cornerRadius, cssClassName, shapes, label);
    paint_rounded_rectangle(xCoordinate, yCoordinate, width - 2 * serving, height - 2 * serving, cornerRadius - serving, "copper", shapes, label);
}

void Painter::paint_litz_turn(double xCoordinate, double yCoordinate, const Wire& wire, const Turn& turn, const std::string& label) {
    const auto shape = turn.get_cross_sectional_shape();
    if (shape && (shape.value() == TurnCrossSectionalShape::RECTANGULAR || shape.value() == TurnCrossSectionalShape::OVAL)) {
        if (!turn.get_dimensions() || turn.get_dimensions()->size() < 2) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Painter: litz turn '" + turn.get_name() + "' is compressed but states no dimensions");
        }
        const double width = turn.get_dimensions().value()[0];
        const double height = turn.get_dimensions().value()[1];
        const double cornerRadius = shape.value() == TurnCrossSectionalShape::OVAL ? std::min(width, height) / 2
                                                                                  : Wire::compressed_litz_corner_radius(Wire::round_litz_outer_diameter(wire), width, height);
        paint_compressed_litz_wire(xCoordinate, yCoordinate, wire, width, height, cornerRadius, label);
        return;
    }
    paint_litz_wire(xCoordinate, yCoordinate, wire, label);
}

void Painter::paint_litz_wire(double xCoordinate, double yCoordinate, Wire wire, std::optional<std::string> label) {
    if (!wire.get_outer_diameter()) {
        wire.set_nominal_value_outer_diameter(wire.calculate_outer_diameter());
    }

    bool simpleMode = settings.get_painter_simple_litz();
    auto coating = wire.resolve_coating();
    // The branches below dereference the optional with ->; the old null-check at the
    // coating-color block came AFTER those dereferences (UB on a coating-less litz).
    if (!coating) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Litz wire has no resolvable coating to paint");
    }
    size_t numberConductors = wire.get_number_conductors().value();

    double outerDiameter = resolve_dimensional_values(wire.get_outer_diameter().value());
    auto strand = wire.resolve_strand();
    double strandOuterDiameter = resolve_dimensional_values(strand.get_outer_diameter().value());
    double conductingDiameter = 0;


    if (coating->get_type() == InsulationWireCoatingType::BARE) {
        conductingDiameter = outerDiameter;
        auto strandCoating = Wire::resolve_coating(strand);
        double strandConductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
        auto conductingDiameterTheory = Wire::get_outer_diameter_bare_litz(strandConductingDiameter, numberConductors, strandCoating->get_grade().value());
        if (conductingDiameterTheory > conductingDiameter) {
            conductingDiameter = conductingDiameterTheory;
            outerDiameter = conductingDiameterTheory;
            wire.set_nominal_value_outer_diameter(outerDiameter);
            // set_image_size(wire);
        }

    }
    else if (coating->get_type() == InsulationWireCoatingType::SERVED) {
        if (!coating->get_number_layers()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Number layers missing in litz served");
        }
        auto strandCoating = Wire::resolve_coating(strand);
        double strandConductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
        conductingDiameter = Wire::get_outer_diameter_bare_litz(strandConductingDiameter, numberConductors, strandCoating->get_grade().value());
        if (outerDiameter <= conductingDiameter) {
            double servedThickness = Wire::get_serving_thickness_from_standard(coating->get_number_layers().value(), outerDiameter);
            outerDiameter = conductingDiameter + 2 * servedThickness;
            wire.set_nominal_value_outer_diameter(outerDiameter);
            // set_image_size(wire);
        }
    }
    else if (coating->get_type() == InsulationWireCoatingType::INSULATED) {
        auto strandCoating = Wire::resolve_coating(strand);
        double strandConductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
        conductingDiameter = Wire::get_outer_diameter_bare_litz(strandConductingDiameter, numberConductors, strandCoating->get_grade().value());
        if (outerDiameter <= conductingDiameter) {
            double insulationThickness = coating->get_number_layers().value() * coating->get_thickness_layers().value();
            outerDiameter = conductingDiameter + 2 * insulationThickness;
            wire.set_nominal_value_outer_diameter(outerDiameter);
            // set_image_size(wire);
        }
    }
    else {
        throw NotImplementedException("Coating type not implemented for Litz yet");
    }

    double insulationThickness = (outerDiameter - conductingDiameter) / 2;
    if (insulationThickness < 0) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Insulation thickness cannot be negative");
    }

    size_t numberLines = 0;
    double strokeWidth = 0;
    double lineRadiusIncrease = 0;
    double currentLineDiameter = conductingDiameter;
    auto coatingColor = settings.get_painter_color_insulation();
    if (coating) {
        CoatingInfo coatingInfo = process_coating(insulationThickness, coating.value());
        strokeWidth = coatingInfo.strokeWidth;
        numberLines = coatingInfo.numberLines;
        lineRadiusIncrease = coatingInfo.lineRadiusIncrease;
        coatingColor = coatingInfo.coatingColor;
    }


    coatingColor = std::regex_replace(std::string(coatingColor), std::regex("0x"), "#");

    auto shapes = _root.add_child<SVG::Group>();

    // Paint insulation
    {
        std::string cssClassName = generate_random_string();
        _root.style("." + cssClassName).set_attr("opacity", _opacity).set_attr("fill", coatingColor);
        paint_circle(xCoordinate, yCoordinate, outerDiameter / 2, cssClassName, shapes, 360, 0, {0, 0}, label);
    }
    // Paint layer separation lines
    {
        std::string cssClassName = generate_random_string();
        _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_lines()), std::regex("0x"), "#"));
        
        for (size_t i = 0; i < numberLines; ++i) {
            paint_circle(xCoordinate, yCoordinate, currentLineDiameter / 2, cssClassName, shapes, 360, 0, {0, 0}, label);
            currentLineDiameter += lineRadiusIncrease;
        }
    }

    if (simpleMode) {
        paint_circle(xCoordinate, yCoordinate, conductingDiameter / 2, "copper", shapes, 360, 0, {0, 0}, label);
    }
    else {
        // Contour
        {
            paint_circle(xCoordinate, yCoordinate, conductingDiameter / 2, "white", shapes, 360, 0, {0, 0}, label);
        }

        bool advancedMode = settings.get_painter_advanced_litz();
        const auto* cciCoords = get_cci_coordinates(numberConductors);

        if (cciCoords) {
            for (size_t i = 0; i < numberConductors; ++i) {
                double internalXCoordinate = conductingDiameter / 2 * (*cciCoords)[i].first;
                double internalYCoordinate = conductingDiameter / 2 * (*cciCoords)[i].second;

                if (advancedMode) {
                    // The strand sits at the TURN's centre plus the packing offset. Negating the
                    // whole y mirrored every strand about the coil axis, so a turn at +16 mm had
                    // its copper drawn at -16 mm: the upper turns came out as empty outlines and
                    // their strands piled onto the lower ones (only invisible in the single-wire
                    // preview, where the turn is at y=0 and the two agree). Same expression as
                    // the simple branch below.
                    Painter::paint_round_wire(xCoordinate + internalXCoordinate, yCoordinate - internalYCoordinate, strand);
                }
                else {
                    paint_circle(xCoordinate + internalXCoordinate, yCoordinate - internalYCoordinate, strandOuterDiameter / 2, "copper", shapes, 360, 0, {0, 0}, label);
                }
            }
        }
        else {
            double currentRadius = 0;
            double currentAngle = 0;
            double angleCoveredThisLayer = 0;
            double strandAngle = 360;
            for (size_t i = 0; i < numberConductors; ++i) {
                double internalXCoordinate = currentRadius * cos(currentAngle / 180 * std::numbers::pi);
                double internalYCoordinate = currentRadius * sin(currentAngle / 180 * std::numbers::pi);

                if (advancedMode) {
                    // Same mirrored-y bug as the cci branch above.
                    Painter::paint_round_wire(xCoordinate + internalXCoordinate, yCoordinate - internalYCoordinate, strand);
                }
                else {
                    paint_circle(xCoordinate + internalXCoordinate, yCoordinate - internalYCoordinate, strandOuterDiameter / 2, "copper", shapes, 360, 0, {0, 0}, label);
                }

                if (currentRadius > 0) {
                    strandAngle = wound_distance_to_angle(strandOuterDiameter, currentRadius);
                }

                if (angleCoveredThisLayer + strandAngle * 1.99 > 360) {
                    currentRadius += strandOuterDiameter;
                    if (currentRadius + strandOuterDiameter / 2 > conductingDiameter / 2) {
                        // We cut down some strands to avoid visual error, which should be done only at thousands of strands due to cci_coords files
                        break;
                    }
                    angleCoveredThisLayer = 0;
                }
                else {
                    currentAngle += strandAngle;
                    angleCoveredThisLayer += strandAngle;
                }
            }
        }

    }
}

void Painter::paint_rectangle(double xCoordinate, double yCoordinate, double xDimension, double yDimension) {
    return paint_rectangle(xCoordinate, yCoordinate, xDimension, yDimension, "point");
}

void Painter::paint_rectangle(double xCoordinate, double yCoordinate, double xDimension, double yDimension, std::string cssClassName, SVG::Group* group, double angle, std::vector<double> center, std::optional<std::string> label) {
    std::vector<SVG::Point> turnPoints = {};
    turnPoints.push_back(SVG::Point(xCoordinate - xDimension / 2, yCoordinate + yDimension / 2));
    turnPoints.push_back(SVG::Point(xCoordinate + xDimension / 2, yCoordinate + yDimension / 2));
    turnPoints.push_back(SVG::Point(xCoordinate + xDimension / 2, yCoordinate - yDimension / 2));
    turnPoints.push_back(SVG::Point(xCoordinate - xDimension / 2, yCoordinate - yDimension / 2));
    if (group == nullptr) {
        group = _root.add_child<SVG::Group>();
    }
    // The polygon is taken from add_child directly: looking it up again through _root.get_children walks the whole
    // drawing, which made painting n field points cost n^2.
    auto turnSvg = group->add_child<SVG::Polygon>(scale_points(turnPoints, 0, _scale));
    turnSvg->set_attr("class", cssClassName);
    if (angle != 0) {
        turnSvg->set_attr("transform", "rotate( " + std::to_string(-(angle)) + " " + std::to_string(center[0] * _scale) + " " + std::to_string(center[1] * _scale) + ") ");
    }
    if (label) {
        turnSvg->add_child<SVG::Title>(escape_xml(label.value()));
    }
}

void Painter::paint_circle(double xCoordinate, double yCoordinate, double radius) {
    return paint_circle(xCoordinate, yCoordinate, radius, "point");
}

void Painter::paint_circle(double xCoordinate, double yCoordinate, double radius, std::string cssClassName, SVG::Group* group, double fillAngle, double angle, std::vector<double> center, std::optional<std::string> label) {
    if (group == nullptr) {
        group = _root.add_child<SVG::Group>();
    }
    auto turnSvg = group->add_child<SVG::Circle>(xCoordinate * _scale, -yCoordinate * _scale, radius * _scale);
    turnSvg->set_attr("class", cssClassName);

    // auto group = _root.add_child<SVG::Group>();
    // *group << SVG::Circle(xCoordinate * _scale, -yCoordinate * _scale, radius * _scale);
    if (angle != 0) {
        turnSvg->set_attr("transform", "rotate( " + std::to_string(angle) + " " + std::to_string(center[0]) + " " + std::to_string(center[1]) + ")");
    }

    if (fillAngle < 360) {
        double circlePerimeter = std::numbers::pi * 2 * radius * _scale;
        double angleProportion = fillAngle / 360;
        std::string termination = angleProportion < 1? "butt" : "round";
        group->set_attr("stroke-linecap", termination);
        group->set_attr("stroke-dashoffset", "0");
        group->set_attr("stroke-dasharray", std::to_string(circlePerimeter * angleProportion) + " " + std::to_string(circlePerimeter * (1 - angleProportion)));
    }
    if (label) {
        turnSvg->add_child<SVG::Title>(escape_xml(label.value()));
    }
}

void Painter::paint_rectangular_wire(double xCoordinate, double yCoordinate, Wire wire, double angle, std::vector<double> center, std::optional<std::string> label) {
    double outerWidth = 0;
    double outerHeight = 0;
    if (wire.get_outer_width()) {
        outerWidth = resolve_dimensional_values(wire.get_outer_width().value());
    }
    else {
        if (!wire.get_conducting_width()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire is missing both outerWidth and conductingWidth");
        }
        outerWidth = resolve_dimensional_values(wire.get_conducting_width().value());
    }
    if (wire.get_outer_height()) {
        outerHeight = resolve_dimensional_values(wire.get_outer_height().value());
    }
    else {
        if (!wire.get_conducting_height()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire is missing both outerHeight and conductingHeight");
        }
        outerHeight = resolve_dimensional_values(wire.get_conducting_height().value());
    }
    double conductingWidth = resolve_dimensional_values(wire.get_conducting_width().value());
    double conductingHeight = resolve_dimensional_values(wire.get_conducting_height().value());
    double insulationThicknessInWidth = (outerWidth - conductingWidth) / 2;
    double insulationThicknessInHeight = (outerHeight - conductingHeight) / 2;
    auto coating = wire.resolve_coating();
    size_t numberLines = 0;
    double strokeWidth = 0;
    double lineWidthIncrease = 0;
    double lineHeightIncrease = 0;
    double currentLineWidth = conductingWidth;
    double currentLineHeight = conductingHeight;

    std::string coatingColor = settings.get_painter_color_insulation();
    if (coating) {
        InsulationWireCoatingType insulationWireCoatingType = coating->get_type().value();

        switch (insulationWireCoatingType) {
            case InsulationWireCoatingType::BARE:
                break;
            case InsulationWireCoatingType::ENAMELLED:
                if (!coating->get_grade()) {
                    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Enamelled wire missing grade");
                }
                numberLines = coating->get_grade().value() + 1;
                lineWidthIncrease = insulationThicknessInWidth / coating->get_grade().value() * 2;
                lineHeightIncrease = insulationThicknessInHeight / coating->get_grade().value() * 2;
                coatingColor = settings.get_painter_color_enamel();
                break;
            default:
                json insulationWireCoatingTypeJson;
                to_json(insulationWireCoatingTypeJson, insulationWireCoatingType);
                throw NotImplementedException("Coating type plot not implemented yet: " + to_string(insulationWireCoatingTypeJson));
        }
        strokeWidth = std::min(lineWidthIncrease / 10 / numberLines, lineHeightIncrease / 10 / numberLines);
    }
    coatingColor = std::regex_replace(std::string(coatingColor), std::regex("0x"), "#");

    SVG::Group* shapes = _root.add_child<SVG::Group>();
    // Paint insulation
    {
        std::string cssClassName = generate_random_string();

        _root.style("." + cssClassName).set_attr("opacity", _opacity).set_attr("fill", coatingColor);
        paint_rectangle(xCoordinate, yCoordinate, outerWidth, outerHeight, cssClassName, shapes, angle, center);
    }

    // Paint copper
    {                
        paint_rectangle(xCoordinate, yCoordinate, conductingWidth, conductingHeight, "copper", shapes, angle, center);
    }

    // Paint layer separation lines

    {
        std::string cssClassName = generate_random_string();
        _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_lines()), std::regex("0x"), "#"));
        for (size_t i = 0; i < numberLines; ++i) {
            paint_rectangle(xCoordinate, yCoordinate, currentLineWidth, currentLineHeight, cssClassName, shapes, angle, center);
            currentLineWidth += lineWidthIncrease;
            currentLineHeight += lineHeightIncrease;
        }
    }
}

// Alf, 2026-10-27 ("when we are working with real windings ... ALWAYS paint in Painter the full
// magnetic, not just +x"): the sections whose copper and insulation are rings round the MAIN
// column, whose axis is x = 0, so each crosses the XY plane at its station and again at -x. Empty
// unless real winding is on, so the ideal-winding drawing is unchanged. Empty for a planar coil
// too: a printed trace is a spiral on its board, and its -x crossing is not its +x one reflected;
// MKF's turn data gives only the +x one. A section in a window of a LATERAL column wraps that
// column, not the main one, and is left out (its turns state their second crossing themselves).
// ABT #2747: painterWholeSection with ideal winding (real winding already draws what it draws): what the +x half shows
// beyond the turns, circles and layers (connection bands, copper outside the window) is reflected to -x too. Not for a
// planar coil, whose -x crossing is not its +x one reflected.
bool Painter::mirrorIdealWholeSection(Coil coil) {
    return settings.get_painter_whole_section() && !settings.get_coil_use_real_winding_geometry() && !coil.is_planar();
}

bool Painter::draws_whole_section() {
    return settings.get_coil_use_real_winding_geometry() || settings.get_painter_whole_section();
}

std::set<std::string> Painter::sections_wound_round_the_main_column(Magnetic& magnetic) {
    std::set<std::string> names;
    if (!draws_whole_section()) {
        return names;
    }
    auto& coil = magnetic.get_mutable_coil();
    if (coil.is_planar()) {
        return names;
    }
    if (!coil.get_sections_description()) {
        throw CoilNotProcessedException("Painter: the whole-magnetic view needs the winding sections");
    }
    auto mainColumn = magnetic.get_mutable_core().find_closest_column_by_coordinates({0, 0, 0});
    if (mainColumn.get_coordinates()[0] != 0) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Painter: the whole-magnetic view reflects the main column's rings about its axis, but the main column sits at x = " +
                std::to_string(mainColumn.get_coordinates()[0]) + " m, not at x = 0");
    }
    auto bobbin = coil.resolve_bobbin();
    if (!bobbin.get_processed_description()) {
        throw CoilNotProcessedException("Painter: the whole-magnetic view needs the bobbin's processed description");
    }
    const auto windows = bobbin.get_processed_description().value().get_winding_windows();
    const auto mainColumnEdge = windows.at(0).get_column();
    const auto sections = coil.get_sections_description().value();
    for (const auto& section : sections) {
        const size_t windowIndex = coil.resolve_section_winding_window_index(section);
        const auto columnEdge = windows.at(windowIndex).get_column();
        const bool lateral = columnEdge && mainColumnEdge && columnEdge.value() != mainColumnEdge.value();
        if (!lateral) {
            names.insert(section.get_name());
        }
    }
    return names;
}

std::map<size_t, std::vector<double>> Painter::far_crossings_round_the_main_column(Coil& coil, const std::set<std::string>& mainColumnSections) {
    std::map<size_t, std::vector<double>> farCrossingByTurn;
    if (mainColumnSections.empty()) {
        return farCrossingByTurn;
    }
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Painter: the whole-section view needs the turns");
    }
    const auto turns = coil.get_turns_description().value();
    // ABT #2257 (Alf, 2026-11-04): under real winding the far crossings are the conductor's REVOLUTIONS half way round,
    // from MKF's own turn geometry, keyed by the station each revolution leaves.
    std::map<size_t, std::vector<double>> revolutionByStation;
    const bool realWinding = settings.get_coil_use_real_winding_geometry();
    if (realWinding) {
        for (const auto& revolution : coil.get_revolutions_at_half_path()) {
            revolutionByStation[revolution.fromTurn] = revolution.coordinates;
        }
    }
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        const auto& turn = turns[turnIndex];
        // A turn that states its second crossing itself (additionalCoordinates) is drawn from it.
        if (turn.get_additional_coordinates()) {
            continue;
        }
        if (!turn.get_section()) {
            throw CoilNotProcessedException("Painter: turn '" + turn.get_name() + "' names no section, so the whole-section view cannot tell which column it wraps");
        }
        if (!mainColumnSections.contains(turn.get_section().value())) {
            continue;
        }
        if (realWinding) {
            const auto revolution = revolutionByStation.find(turnIndex);
            if (revolution != revolutionByStation.end()) {
                farCrossingByTurn[turnIndex] = {-revolution->second[0], revolution->second[1]};
            }
        }
        else {
            // ABT #2747: an ideal turn is a ring about the main column (axis x = 0): it crosses -x at its own height.
            farCrossingByTurn[turnIndex] = {-turn.get_coordinates()[0], turn.get_coordinates()[1]};
        }
    }
    return farCrossingByTurn;
}

bool Painter::wraps_the_main_column(const std::set<std::string>& mainColumnSections, const std::optional<std::string>& section,
                                    const std::string& what) {
    if (mainColumnSections.empty()) {
        return false;
    }
    if (!section) {
        throw CoilNotProcessedException("Painter: " + what + " names no section, so the whole-magnetic view cannot tell which column it wraps");
    }
    return mainColumnSections.contains(section.value());
}

void Painter::paint_two_piece_set_coil_sections(Magnetic magnetic) {
    auto constants = Constants();

    if (!magnetic.get_coil().get_sections_description()) {
        throw CoilNotProcessedException("Winding sections not created");
    }

    auto sections = magnetic.get_coil().get_sections_description().value();

    auto shapes = _root.add_child<SVG::Group>();
    const auto mainColumnSections = sections_wound_round_the_main_column(magnetic);
    for (size_t i = 0; i < sections.size(); ++i){
        // Alf, 2026-10-27, real winding: a section round the main column is drawn at -x as well.
        std::vector<double> sides = {1.0};
        if (mainColumnSections.contains(sections[i].get_name())) {
            sides.push_back(-1.0);
        }
        for (double side : sides) {
            if (sections[i].get_type() == ElectricalType::CONDUCTION) {
                _root.style(".section_" + std::to_string(i)).set_attr("opacity", _opacity).set_attr("fill", constants.coilPainterColorsScaleSections[i % constants.coilPainterColorsScaleSections.size()]);
                paint_rectangle(side * sections[i].get_coordinates()[0], sections[i].get_coordinates()[1], sections[i].get_dimensions()[0], sections[i].get_dimensions()[1], "section_" + std::to_string(i), shapes);
            }
            else {
                paint_rectangle(side * sections[i].get_coordinates()[0], sections[i].get_coordinates()[1], sections[i].get_dimensions()[0], sections[i].get_dimensions()[1], "insulation", shapes);
            }
        }
    }
    paint_two_piece_set_margin(magnetic);
}

void Painter::paint_coil_connections(Magnetic magnetic) {
    auto coil = magnetic.get_coil();
    auto reservedSpaces = coil.get_connection_reserved_spaces();
    if (reservedSpaces.empty()) {
        return;
    }
    // A core that encloses the winding but states no lead exit (a catalogue drumRing: no base plate M)
    // gives its terminal leads no route (Coil::get_connection_layout refuses them): checked from the
    // core's own dimensions, its terminal leads are not painted; the in-window transitions are.
    OpenMagnetics::Core core = magnetic.get_core();
    const bool terminalLeadsHaveNoRoute = core.get_lead_exit_refusal().has_value();
    auto shapes = _root.add_child<SVG::Group>();
    // Two translucent colours: inter-layer / inter-section transitions vs entrance/exit terminal
    // leads. Transparency lets overlapping leads and the turns beneath them stay visible.
    _root.style(".connection_transition").set_attr("opacity", "0.5").set_attr("fill", "#1E88E5");  // blue
    _root.style(".connection_terminal").set_attr("opacity", "0.5").set_attr("fill", "#FF00FF");     // magenta
    // ABT #685 (Alf, 2026-08-16): when real winding was requested but the ABT #650 gate DECLINED
    // to apply the blocking (ideal wind does not fit), the markers exist but the turns were never
    // displaced around them — a normal-looking overlay would masquerade as a real layout (it did:
    // pushpull's turns sat a full radius inside their "reserved" rows). Paint the markers as RED
    // DASHED OUTLINES so the declined state is unmistakable at a glance.
    const bool blockingDeclined = settings.get_coil_use_real_winding_geometry() &&
                                  !coil.is_real_winding_blocking_applied();
    // Spec section 17 (Alf, 2026-11-04, "Draw them in red"): a terminal lead whose route carries
    // findings (it meets a core leg, another lead, does not fit its lanes, ...) is painted RED, with
    // every finding's witness as its title, so the picture shows which leads a real part cannot have.
    _root.style(".connection_terminal_finding").set_attr("opacity", "0.6").set_attr("fill", "#E53935");   // red
    std::map<std::tuple<std::string, int64_t, ConnectionKind, std::string, std::string>, std::string> findingsOfLead;
    if (!terminalLeadsHaveNoRoute &&
        std::any_of(reservedSpaces.begin(), reservedSpaces.end(), [](const auto& space) { return space.isTerminal; })) {
        for (const auto& route : coil.get_connection_layout().routes) {
            if (route.findings.empty() ||
                (route.kind != ConnectionKind::TERMINAL_ENTRANCE && route.kind != ConnectionKind::TERMINAL_EXIT)) {
                continue;
            }
            std::string witness = route.winding + " parallel " + std::to_string(route.parallel) +
                                  (route.kind == ConnectionKind::TERMINAL_ENTRANCE ? " entrance" : " exit") + " lead:";
            for (const auto& finding : route.findings) {
                witness += "\n" + std::string(magic_enum::enum_name(finding.kind)) + ": " + finding.witness;
            }
            findingsOfLead[{route.winding, route.parallel, route.kind, route.fromTurn, route.toTurn}] = witness;
        }
    }
    if (blockingDeclined) {
        for (const char* cls : {".connection_transition", ".connection_terminal", ".connection_terminal_finding"}) {
            _root.style(cls)
                .set_attr("opacity", "0.85")
                .set_attr("fill", "none")
                .set_attr("stroke", "#FF0000")
                .set_attr("stroke-width", "2")
                .set_attr("stroke-dasharray", "6,4");
        }
    }
    for (const auto& space : reservedSpaces) {
        // Only the centre-to-centre / centre-to-border link entries (no layer) are drawn; the
        // per-layer entries are squeeze-only book-keeping for the filling factor.
        if (!space.layer.empty()) {
            continue;
        }
        // ABT #492: a Z interleaved return's dragback routes on the core's front/back (YZ) face —
        // out of this XY drawing plane — so it must not be painted here (a dedicated YZ view is a
        // separate future feature).
        if (space.plane == RoutePlane::FRONT_YZ) {
            continue;
        }
        // ABT #2879: a toroid's Z return lies on the top face, over the turns: drawn below as its arc.
        if (space.plane == RoutePlane::TOROID_TOP_FACE) {
            continue;
        }
        if (space.isTerminal && terminalLeadsHaveNoRoute) {
            continue;
        }
        std::string cssClassName = space.isTerminal ? "connection_terminal" : "connection_transition";
        std::optional<std::string> label;
        if (space.isTerminal) {
            const auto found = findingsOfLead.find({space.winding, space.parallel, space.kind, space.fromTurn, space.toTurn});
            if (found != findingsOfLead.end()) {
                cssClassName = "connection_terminal_finding";
                label = found->second;
            }
        }
        // paint_rectangle rotates around center*_scale while scale_points flips y (y -> -y*_scale), so
        // the rotation pivot's y must be negated to match the drawn polygon's centre.
        paint_rectangle(space.coordinates[0], space.coordinates[1], space.dimensions[0], space.dimensions[1], cssClassName, shapes, space.rotation, {space.coordinates[0], -space.coordinates[1]}, label);
        // ABT #2747: ideal winding drawn whole: the band is a ring round the main column too, so its -x half is the +x one
        // reflected about x = 0 (same class, so the same colour; rotation and pivot mirror with it).
        if (mirrorIdealWholeSection(coil)) {
            paint_rectangle(-space.coordinates[0], space.coordinates[1], space.dimensions[0], space.dimensions[1], cssClassName, shapes, -space.rotation, {-space.coordinates[0], -space.coordinates[1]}, label);
        }
    }
    // ABT #2879: a toroid's Z return, seen from +Z: the riser's step out to its lane and the arc at the lane radius, as a
    // stroke one wire OD wide over the turns, then the wrap's bottom-face path to the next ring's first turn, dashed (it
    // lies under the core). The title gives the numbers MKF laid it with.
    if (std::any_of(reservedSpaces.begin(), reservedSpaces.end(),
                    [](const auto& space) { return space.plane == RoutePlane::TOROID_TOP_FACE; })) {
        for (const auto& route : coil.get_connection_layout().routes) {
            if (!route.toroidalReturn) {
                continue;
            }
            const auto& arc = route.toroidalReturn.value();
            const size_t landingPoints = arc.landingWaypoints.size();
            if (route.waypoints.size() < landingPoints + 2) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT,
                    "Painter: the toroidal Z return from '" + route.fromTurn + "' carries no arc waypoints");
            }
            auto top = shapes->add_child<SVG::Path>();
            for (size_t k = 1; k + landingPoints < route.waypoints.size(); ++k) {
                top->line_to(route.waypoints[k][0] * _scale, -route.waypoints[k][1] * _scale);
            }
            top->set_attr("stroke", "#1E88E5");
            top->set_attr("stroke-width", arc.wireOuterDiameter * _scale);
            top->set_attr("fill", "none");
            top->set_attr("opacity", 0.6);
            top->set_attr("stroke-linecap", "round");
            std::ostringstream title;
            title << std::fixed << std::setprecision(3) << route.winding << " parallel " << route.parallel
                  << " Z return (top face) from '" << route.fromTurn << "' to '" << route.toTurn << "': lane "
                  << arc.laneIndex << " at r = " << arc.laneRadius * 1e3 << " mm, " << arc.laneHeight * 1e3
                  << " mm over the top face, from " << arc.startAzimuth * 180 / std::numbers::pi << " deg to "
                  << arc.dropAzimuth * 180 / std::numbers::pi << " deg (sweep " << arc.sweep * 180 / std::numbers::pi << " deg)";
            top->add_child<SVG::Title>(escape_xml(title.str()));
            auto bottom = shapes->add_child<SVG::Path>();
            for (size_t k = route.waypoints.size() - landingPoints; k < route.waypoints.size(); ++k) {
                bottom->line_to(route.waypoints[k][0] * _scale, -route.waypoints[k][1] * _scale);
            }
            bottom->set_attr("stroke", "#1E88E5");
            bottom->set_attr("stroke-width", arc.wireOuterDiameter * _scale);
            bottom->set_attr("fill", "none");
            bottom->set_attr("opacity", 0.4);
            bottom->set_attr("stroke-dasharray", "4,3");
            bottom->add_child<SVG::Title>(escape_xml(route.winding + " parallel " + std::to_string(route.parallel) +
                                                     " Z return wrap, bottom face, to '" + route.toTurn + "'"));
        }
    }
    // Spec section 15 (Alf, 2026-10-26: "The sleeve goes only until the winding layers start"): a
    // sleeved terminal lead's sleeve is drawn, as an outline of its outer diameter, only over the
    // stretch MKF planned it on (ConnectionRoute::sleeveSpan, from the window border); the lead is its
    // reserved bare wire elsewhere. A span past the route's end lies on the attach turn, which this
    // section shows as the turn itself.
    bool anySleeved = false;
    for (const auto& space : reservedSpaces) {
        anySleeved = anySleeved || space.sleeveOuterDiameter.has_value();
    }
    if (!anySleeved) {
        return;
    }
    _root.style(".connection_sleeve")
        .set_attr("fill", "none")
        .set_attr("stroke", "#00897B")
        .set_attr("stroke-width", "1.5")
        .set_attr("stroke-dasharray", "4,2");
    const auto layout = coil.get_connection_layout();
    for (const auto& route : layout.routes) {
        if (!route.sleeveOuterDiameter ||
            (route.kind != ConnectionKind::TERMINAL_ENTRANCE && route.kind != ConnectionKind::TERMINAL_EXIT)) {
            continue;
        }
        if (!route.sleeveSpan) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Painter: the " + std::string(route.kind == ConnectionKind::TERMINAL_ENTRANCE ? "entrance" : "exit") +
                " lead of winding '" + route.winding + "' parallel " + std::to_string(route.parallel) +
                " is sleeved, but its sleeve states no overlapIntoWinding, so where the sleeve ends is unknown");
        }
        auto fromBorder = route.waypoints;
        if (route.kind == ConnectionKind::TERMINAL_EXIT) {
            std::reverse(fromBorder.begin(), fromBorder.end());
        }
        const double diameter = route.sleeveOuterDiameter.value();
        double left = route.sleeveSpan.value();
        for (size_t k = 0; k + 1 < fromBorder.size() && left > 0; ++k) {
            const auto& a = fromBorder[k];
            const auto& b = fromBorder[k + 1];
            const double length = std::hypot(b.at(0) - a.at(0), b.at(1) - a.at(1));
            if (!(length > 0)) {
                continue;
            }
            const double drawn = std::min(length, left);
            const double t = drawn / length;
            const double endX = a.at(0) + t * (b.at(0) - a.at(0));
            const double endY = a.at(1) + t * (b.at(1) - a.at(1));
            const double centreX = (a.at(0) + endX) / 2;
            const double centreY = (a.at(1) + endY) / 2;
            const double angle = std::atan2(b.at(1) - a.at(1), b.at(0) - a.at(0)) * 180.0 / std::numbers::pi;
            paint_rectangle(centreX, centreY, drawn, diameter, "connection_sleeve", shapes, angle, {centreX, -centreY},
                            "sleeve of " + route.winding + " parallel " + std::to_string(route.parallel));
            left -= drawn;
        }
    }
}

void Painter::paint_toroidal_coil_sections(Magnetic magnetic) {

    if (!magnetic.get_coil().get_sections_description()) {
        throw CoilNotProcessedException("Winding sections not created");
    }

    double initialRadius = get_toroidal_initial_radius(magnetic);

    auto sections = magnetic.get_coil().get_sections_description().value();

    for (size_t i = 0; i < sections.size(); ++i){
        {
            // Toroids never render insulation sections: they are the inter-winding gap (a
            // visualization artifact), not a physical part the user added. Drawing them as
            // radial arcs produces stray wedge/triangle shapes — especially with a core coating,
            // which shrinks the winding window so the gap no longer collapses onto the axis.
            // Only conduction sections draw here; user-defined margins draw separately in
            // paint_toroidal_margin.
            if (sections[i].get_type() != ElectricalType::CONDUCTION) {
                continue;
            }
            double strokeWidth = sections[i].get_dimensions()[0];
            double circleDiameter = (initialRadius - sections[i].get_coordinates()[0]) * 2;

            // A section whose radial extent reaches/crosses the toroid axis would
            // render as a pie wedge (stroke-inner-edge <= 0) rather than a radial
            // rectangle. Common case: full-window insulation spacers in contiguous
            // toroidal layouts. Render as a polygon — same geometry as the
            // drawSpacer path of paint_toroidal_margin.
            //
            // For INSULATION-type sections in this configuration the wedge is a
            // visualization artifact (the inter-winding gap), not a physical part
            // the user added. Skip it; the spacer rectangle in
            // paint_toroidal_margin still draws when margin > 0.
            if (strokeWidth >= circleDiameter - 1e-12) {
                if (sections[i].get_type() != ElectricalType::CONDUCTION) {
                    continue;
                }
                double centerAngleDeg = sections[i].get_coordinates()[1];
                double angularWidthDeg = sections[i].get_dimensions()[1];
                double rectangleWidth = (initialRadius / 2.0) * angularWidthDeg * std::numbers::pi / 180.0;
                std::string cssClassName = generate_random_string();
                const std::string color = std::regex_replace(std::string(settings.get_painter_color_copper()),     std::regex("0x"), "#");
                _root.style("." + cssClassName).set_attr("fill", color);
                paint_rectangle(0, initialRadius / 2.0, rectangleWidth, initialRadius,
                                cssClassName, nullptr, -90.0 + centerAngleDeg, {0, 0});
                continue;
            }

            double angleProportion = sections[i].get_dimensions()[1] / 360;
            std::string termination = angleProportion < 1? "butt" : "round";

            std::string cssClassName = generate_random_string();
            if (sections[i].get_type() == ElectricalType::CONDUCTION) {
                _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_copper()), std::regex("0x"), "#"));
            }
            else {
                _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_insulation()), std::regex("0x"), "#"));
            }

            paint_circle(0, 0, circleDiameter / 2, cssClassName, nullptr, sections[i].get_dimensions()[1], -(sections[i].get_coordinates()[1] + sections[i].get_dimensions()[1] / 2), {0, 0});
        }
    }

    paint_toroidal_margin(magnetic);
}

void Painter::paint_two_piece_set_coil_layers(Magnetic magnetic) {
    auto constants = Constants();
    Coil coil = magnetic.get_coil();
    if (!coil.get_layers_description()) {
        throw CoilNotProcessedException("Winding layers not created");
    }

    auto layers = coil.get_layers_description().value();

    WiringTechnology coilType = WiringTechnology::WOUND;
    if (coil.get_groups_description()) {
        coilType = coil.get_groups_description().value()[0].get_type();
    }

    // Skip layer painting for planar coils - FR4 board and turns are painted separately
    if (coilType == WiringTechnology::PRINTED) {
        return;
    }

    auto shapes = _root.add_child<SVG::Group>();
    const auto mainColumnSections = sections_wound_round_the_main_column(magnetic);
    for (size_t i = 0; i < layers.size(); ++i){
        // Alf, 2026-10-27, real winding: a layer round the main column is drawn at -x as well.
        std::vector<double> sides = {1.0};
        if (wraps_the_main_column(mainColumnSections, layers[i].get_section(), "layer '" + layers[i].get_name() + "'")) {
            sides.push_back(-1.0);
        }
        for (double side : sides) {
            if (layers[i].get_type() == ElectricalType::CONDUCTION) {
                _root.style(".layer_" + std::to_string(i)).set_attr("opacity", _opacity).set_attr("fill", constants.coilPainterColorsScaleLayers[i % constants.coilPainterColorsScaleLayers.size()]);
                paint_rectangle(side * layers[i].get_coordinates()[0], layers[i].get_coordinates()[1], layers[i].get_dimensions()[0], layers[i].get_dimensions()[1], "layer_" + std::to_string(i), shapes);
            }
            else {
                paint_rectangle(side * layers[i].get_coordinates()[0], layers[i].get_coordinates()[1], layers[i].get_dimensions()[0], layers[i].get_dimensions()[1], "insulation", shapes);
            }
        }
    }
    paint_two_piece_set_margin(magnetic);
}

void Painter::paint_toroidal_coil_layers(Magnetic magnetic) {
    Coil winding = magnetic.get_coil();
    if (magnetic.has_core() && !magnetic.get_core().get_processed_description()) {
        throw CoreNotProcessedException();
    }

    if (!winding.get_layers_description()) {
        throw CoilNotProcessedException("Winding layers not created");
    }

    auto layers = winding.get_layers_description().value();
    double initialRadius = get_toroidal_initial_radius(magnetic);

    for (size_t i = 0; i < layers.size(); ++i){
        {
            // Toroids never render insulation layers — same rationale as
            // paint_toroidal_coil_sections (inter-winding gap artifact, not a physical part).
            if (layers[i].get_type() != ElectricalType::CONDUCTION) {
                continue;
            }
            double strokeWidth = layers[i].get_dimensions()[0];
            double circleDiameter = (initialRadius - layers[i].get_coordinates()[0]) * 2;

            // Same wedge-at-origin collapse as in paint_toroidal_coil_sections:
            // full-winding-window spacers must be drawn as radial rectangles.
            // INSULATION-type layers are visualization artifacts here; skip them
            // (the user-defined margin rectangle, if any, is drawn separately).
            if (strokeWidth >= circleDiameter - 1e-12) {
                if (layers[i].get_type() != ElectricalType::CONDUCTION) {
                    continue;
                }
                double centerAngleDeg = layers[i].get_coordinates()[1];
                double angularWidthDeg = layers[i].get_dimensions()[1];
                double rectangleWidth = (initialRadius / 2.0) * angularWidthDeg * std::numbers::pi / 180.0;
                std::string cssClassName = generate_random_string();
                const std::string color = std::regex_replace(std::string(settings.get_painter_color_copper()),     std::regex("0x"), "#");
                _root.style("." + cssClassName).set_attr("fill", color);
                paint_rectangle(0, initialRadius / 2.0, rectangleWidth, initialRadius,
                                cssClassName, nullptr, -90.0 + centerAngleDeg, {0, 0});
                continue;
            }

            double angleProportion = layers[i].get_dimensions()[1] / 360;
            std::string termination = angleProportion < 1? "butt" : "round";

            std::string cssClassName = generate_random_string();
            if (layers[i].get_type() == ElectricalType::CONDUCTION) {
                _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_copper()), std::regex("0x"), "#"));
            }
            else {
                _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_insulation()), std::regex("0x"), "#"));
            }
            paint_circle(0, 0, circleDiameter / 2, cssClassName, nullptr, layers[i].get_dimensions()[1], -(layers[i].get_coordinates()[1] + layers[i].get_dimensions()[1] / 2), {0, 0});
        }
    }

    paint_toroidal_margin(magnetic);
}

void Painter::paint_two_piece_set_coil_turns(Magnetic magnetic, bool skipMarginAndLayers) {
    auto constants = Constants();
    Coil coil = magnetic.get_coil();
    auto wirePerWinding = coil.get_wires();

    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Winding turns not created");
    }

    auto turns = coil.get_turns_description().value();
    const auto mainColumnSections = sections_wound_round_the_main_column(magnetic);
    // The far crossings, drawn at -x (far_crossings_round_the_main_column).
    const auto farCrossingByTurn = far_crossings_round_the_main_column(coil, mainColumnSections);

    auto shapes = _root.add_child<SVG::Group>();

    WiringTechnology coilType = WiringTechnology::WOUND;

    if (coil.get_groups_description()) {
        coilType = coil.get_groups_description().value()[0].get_type(); // TODO: take into account more groups
    }

    // Only paint insulation layers and margin if not skipped
    if (!skipMarginAndLayers && coil.get_layers_description()) {
        auto layers = coil.get_layers_description().value();
        
        if (coilType == WiringTechnology::WOUND) {
            for (size_t i = 0; i < layers.size(); ++i){
                if (layers[i].get_type() == ElectricalType::INSULATION) {
                    paint_rectangle(layers[i].get_coordinates()[0], layers[i].get_coordinates()[1], layers[i].get_dimensions()[0], layers[i].get_dimensions()[1], "insulation", shapes);
                    if (wraps_the_main_column(mainColumnSections, layers[i].get_section(), "layer '" + layers[i].get_name() + "'")) {
                        paint_rectangle(-layers[i].get_coordinates()[0], layers[i].get_coordinates()[1], layers[i].get_dimensions()[0], layers[i].get_dimensions()[1], "insulation", shapes);
                    }
                }
            }
            paint_two_piece_set_margin(magnetic);
        }
    }
    
    if (coilType == WiringTechnology::PRINTED){
        std::string styleClass = "fr4";
        if (!_fieldPainted) {
            // styleClass = "fr4_translucent";
            auto group = coil.get_groups_description().value()[0]; // TODO: take into account more groups
            paint_rectangle(group.get_coordinates()[0], group.get_coordinates()[1], group.get_dimensions()[0], group.get_dimensions()[1], styleClass, shapes);
        }
    }

    for (size_t i = 0; i < turns.size(); ++i){

        auto windingIndex = coil.get_winding_index_by_name(turns[i].get_winding());
        auto wire = wirePerWinding[windingIndex];
        auto paintTurnAt = [&](double turnX, double turnY, const std::string& label) {
            if (wirePerWinding[windingIndex].get_type() == WireType::ROUND) {
                paint_round_wire(turnX, turnY, wirePerWinding[windingIndex], label);
            }
            else if (wirePerWinding[windingIndex].get_type() == WireType::LITZ) {
                paint_litz_turn(turnX, turnY, wirePerWinding[windingIndex], turns[i], label);
            }
            else {
                {
                    _root.style(".turn_" + std::to_string(i)).set_attr("opacity", _opacity).set_attr("fill", constants.coilPainterColorsScaleTurns[turns[i].get_parallel() % constants.coilPainterColorsScaleTurns.size()]);
                    double xCoordinate = turnX;
                    double yCoordinate = turnY;
                    double outerWidth = 0;
                    double outerHeight = 0;
                    if (wire.get_outer_width()) {
                        outerWidth = resolve_dimensional_values(wire.get_outer_width().value());
                    }
                    else {
                        if (!wire.get_conducting_width()) {
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire is missing both outerWidth and conductingWidth");
                        }
                        outerWidth = resolve_dimensional_values(wire.get_conducting_width().value());
                    }
                    if (wire.get_outer_height()) {
                        outerHeight = resolve_dimensional_values(wire.get_outer_height().value());
                    }
                    else {
                        if (!wire.get_conducting_height()) {
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire is missing both outerHeight and conductingHeight");
                        }
                        outerHeight = resolve_dimensional_values(wire.get_conducting_height().value());
                    }
                    paint_rectangle(xCoordinate, yCoordinate, outerWidth, outerHeight, "turn_" + std::to_string(i), shapes, 0, {0, 0}, label);
                }

                if (wire.get_conducting_width() && wire.get_conducting_height()) {
                    double xCoordinate = turnX;
                    double yCoordinate = turnY;
                    double conductingWidth = resolve_dimensional_values(wire.get_conducting_width().value());
                    double conductingHeight = resolve_dimensional_values(wire.get_conducting_height().value());
                    paint_rectangle(xCoordinate, yCoordinate, conductingWidth, conductingHeight, "copper", shapes, 0, {0, 0}, label);
                }
            }
        };
        paintTurnAt(turns[i].get_coordinates()[0], turns[i].get_coordinates()[1], turns[i].get_name());
        // Alf, 2026-10-27: under real winding the whole magnetic is drawn. ABT #2257 (Alf, 2026-11-04):
        // each entry is a STATION, the conductor's crossing of this plane on +x, and a layer of N turns
        // lays N+1 of them; the -x side is crossed once per REVOLUTION, N times, half way between the
        // two stations the revolution joins, because the turn climbs along its slope while it goes round
        // the column (Coil::get_revolutions_at_half_path). The far crossing of a revolution round the
        // main column (axis x = 0) is that point reflected to -x. A turn that already states its second
        // crossing (additionalCoordinates) is drawn from that below instead.
        // ABT #2747: with ideal winding and painterWholeSection, the far crossing is the turn's own reflected about x = 0.
        const auto farCrossing = farCrossingByTurn.find(i);
        if (farCrossing != farCrossingByTurn.end()) {
            paintTurnAt(farCrossing->second[0], farCrossing->second[1], turns[i].get_name() + " (far side)");
        }

        // Second cross-section crossing (multi-column winding): a turn intersects the
        // drawing plane twice; draw the additional coordinates like the toroidal
        // painter does for the outer halves.
        if (turns[i].get_additional_coordinates()) {
            auto additionalCoordinatesList = turns[i].get_additional_coordinates().value();
            for (auto& additionalCoordinates : additionalCoordinatesList) {
                if (additionalCoordinates.size() < 2) {
                    continue;
                }
                if (wirePerWinding[windingIndex].get_type() == WireType::ROUND) {
                    paint_round_wire(additionalCoordinates[0], additionalCoordinates[1], wirePerWinding[windingIndex], turns[i].get_name());
                }
                else if (wirePerWinding[windingIndex].get_type() == WireType::LITZ) {
                    paint_litz_turn(additionalCoordinates[0], additionalCoordinates[1], wirePerWinding[windingIndex], turns[i], turns[i].get_name());
                }
                else if (wire.get_outer_width() && wire.get_outer_height()) {
                    paint_rectangle(additionalCoordinates[0], additionalCoordinates[1],
                                    resolve_dimensional_values(wire.get_outer_width().value()),
                                    resolve_dimensional_values(wire.get_outer_height().value()),
                                    "turn_" + std::to_string(i), shapes, 0, {0, 0}, turns[i].get_name());
                }
            }
        }
    }
}

// ABT #685 (Alf, 2026-08-18): "add in the painter for toroidals ... in translucent copper
// colour the connection between inner and outer crossings, as they would be wound later, with
// straight segments, not with the curved Z, and drawing the core on top of the ones below it and
// the crossing on top of the core in the ones that go on top."
//
// A toroidal turn is two runs across the core's faces: the wire leaves its INNER station, crosses
// the TOP face outward to its own outer crossing, comes down the rim, and crosses the BOTTOM face
// back to the NEXT turn's inner station. Both are straight in this projection -- deliberately not
// the round-Z the 3D builder may draw, because what is being reviewed here is the path MKF's
// layout implies, not the fillets that realize it.
//
// `below` selects which half, and the caller paints the below-core half BEFORE the core and the
// above-core half after it, so the drawing stacks the way the wire actually lies.
void Painter::paint_toroidal_turn_connections(Magnetic magnetic, bool below) {
    auto core = magnetic.get_mutable_core();
    if (core.get_shape_family() != CoreShapeFamily::T) {
        return;   // concentric cores have no face crossings to draw
    }
    Coil coil = magnetic.get_coil();
    if (!coil.get_turns_description()) {
        return;
    }
    auto turns = coil.get_turns_description().value();
    auto wirePerWinding = coil.get_wires();
    // The NEXT station of the same conductor, in winding order: that is where the below-core
    // return lands.
    std::map<std::pair<std::string, int64_t>, size_t> previousOfConductor;
    std::map<size_t, size_t> nextTurnIndex;
    for (size_t i = 0; i < turns.size(); ++i) {
        auto key = std::make_pair(turns[i].get_winding(), turns[i].get_parallel());
        auto found = previousOfConductor.find(key);
        if (found != previousOfConductor.end()) {
            nextTurnIndex[found->second] = i;
        }
        previousOfConductor[key] = i;
    }
    auto shapes = _root.add_child<SVG::Group>();
    const std::string copperColor =
        std::regex_replace(std::string(settings.get_painter_color_copper()), std::regex("0x"), "#");
    // TERMINALS. ABT #685 (Alf, 2026-08-18/19): "the pink terminal in all their length, not just
    // until the core ... outward past the core's outer radius, as the MVB++" and "the input
    // terminal below the core, the output terminals over the core". So the entrance is drawn in
    // the below-core pass (the core covers it) and the exit in the over-core pass (it covers the
    // core), the same stacking the face crossings use. A conductor's FIRST station carries the
    // input, its LAST the output -- and those stations have no outer crossing of their own.
    double coreOuterRadius = 0.0;
    if (magnetic.has_core() && magnetic.get_core().get_processed_description()) {
        coreOuterRadius = magnetic.get_core().get_processed_description().value().get_width() / 2;
    }
    std::map<std::pair<std::string, int64_t>, std::pair<size_t, size_t>> firstLastOfConductor;
    for (size_t i = 0; i < turns.size(); ++i) {
        auto key = std::make_pair(turns[i].get_winding(), turns[i].get_parallel());
        auto found = firstLastOfConductor.find(key);
        if (found == firstLastOfConductor.end()) {
            firstLastOfConductor[key] = {i, i};
        }
        else {
            found->second.second = i;
        }
    }
    const std::string terminalColor = "#FF00FF";
    for (const auto& [key, firstLast] : firstLastOfConductor) {
        const size_t stationIndex = below ? firstLast.first : firstLast.second;
        const auto& station = turns[stationIndex];
        if (station.get_coordinates().size() < 2) {
            continue;
        }
        const double sx = station.get_coordinates()[0], sy = station.get_coordinates()[1];
        const double stationRadius = std::hypot(sx, sy);
        if (stationRadius < 1e-12) {
            continue;
        }
        auto windingIndexT = coil.get_winding_index_by_name(station.get_winding());
        double odT = wirePerWinding[windingIndexT].get_outer_diameter()
                         ? resolve_dimensional_values(wirePerWinding[windingIndexT].get_outer_diameter().value())
                         : wirePerWinding[windingIndexT].get_maximum_outer_height();
        // Radially outward, past the core, by the same two-OD margin the 3D leads clear it with.
        const double reach = std::max(coreOuterRadius, stationRadius) + 2.0 * odT;
        const double ux = sx / stationRadius, uy = sy / stationRadius;
        auto lead = shapes->add_child<SVG::Path>();
        lead->line_to(sx * _scale, -sy * _scale);
        lead->line_to(ux * reach * _scale, -uy * reach * _scale);
        lead->set_attr("stroke", terminalColor);
        lead->set_attr("stroke-width", odT * _scale);
        lead->set_attr("fill", "none");
        lead->set_attr("opacity", 0.8);
        lead->set_attr("stroke-linecap", "round");
        lead->add_child<SVG::Title>(escape_xml(station.get_name() +
                                    (below ? " input terminal (under the core)"
                                           : " output terminal (over the core)")));
    }
    for (size_t i = 0; i < turns.size(); ++i) {
        if (!turns[i].get_additional_coordinates()) {
            continue;
        }
        auto additionalCoordinates = turns[i].get_additional_coordinates().value();
        if (additionalCoordinates.empty() || additionalCoordinates[0].size() < 2) {
            continue;
        }
        const double outerX = additionalCoordinates[0][0];
        const double outerY = additionalCoordinates[0][1];
        double innerX = 0, innerY = 0;
        if (below) {
            auto found = nextTurnIndex.find(i);
            if (found == nextTurnIndex.end()) {
                continue;   // last station of its conductor: its return is the exit terminal
            }
            innerX = turns[found->second].get_coordinates()[0];
            innerY = turns[found->second].get_coordinates()[1];
        }
        else {
            innerX = turns[i].get_coordinates()[0];
            innerY = turns[i].get_coordinates()[1];
        }
        auto windingIndex = coil.get_winding_index_by_name(turns[i].get_winding());
        double od = 0;
        if (wirePerWinding[windingIndex].get_outer_diameter()) {
            od = resolve_dimensional_values(wirePerWinding[windingIndex].get_outer_diameter().value());
        }
        else {
            od = wirePerWinding[windingIndex].get_maximum_outer_height();
        }
        auto path = shapes->add_child<SVG::Path>();
        path->line_to(outerX * _scale, -outerY * _scale);
        path->line_to(innerX * _scale, -innerY * _scale);
        path->set_attr("stroke", copperColor);
        path->set_attr("stroke-width", od * _scale);
        path->set_attr("fill", "none");
        path->set_attr("opacity", 0.5);
        path->set_attr("stroke-linecap", "round");
        path->add_child<SVG::Title>(escape_xml(turns[i].get_name() +
                                    (below ? " return (under the core)" : " crossing (over the core)")));
    }
}

void Painter::paint_toroidal_coil_turns(Magnetic magnetic, bool skipMarginAndLayers) {
    Coil winding = magnetic.get_coil();
    auto wirePerWinding = winding.get_wires();

    double initialRadius = get_toroidal_initial_radius(magnetic);

    if (!winding.get_turns_description()) {
        throw CoilNotProcessedException("Winding turns not created");
    }

    auto turns = winding.get_turns_description().value();

    for (size_t i = 0; i < turns.size(); ++i){

        if (!turns[i].get_coordinate_system()) {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Turn is missing coordinate system");
        }
        if (!turns[i].get_rotation()) {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Turn is missing rotation");
        }
        if (turns[i].get_coordinate_system().value() != CoordinateSystem::CARTESIAN) {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Painter: Turn coordinates are not in cartesian");
        }

        auto windingIndex = winding.get_winding_index_by_name(turns[i].get_winding());
        auto wire = wirePerWinding[windingIndex];
        double xCoordinate = turns[i].get_coordinates()[0];
        double yCoordinate = turns[i].get_coordinates()[1];
        if (wirePerWinding[windingIndex].get_type() == WireType::ROUND) {
            paint_round_wire(xCoordinate, yCoordinate, wire);
        }
        else if ( wirePerWinding[windingIndex].get_type() == WireType::LITZ) {
            paint_litz_wire(xCoordinate, yCoordinate, wire);
        }
        else {
            // For rectangular wires, compute the geometric angle from the toroid center (origin)
            // to the turn position. This ensures the wide side aligns radially.
            // In SVG coordinates: SVG_x = x, SVG_y = -y, so the geometric angle is atan2(-y, x)
            // which gives us the angle in SVG space. We negate it in paint_rectangle, so pass
            // the physical angle: atan2(y, x) converted to degrees.
            double turnAngle = std::atan2(yCoordinate, xCoordinate) * 180.0 / std::numbers::pi;
            std::vector<double> turnCenter = {(xCoordinate), (-yCoordinate)};
            paint_rectangular_wire(xCoordinate, yCoordinate, wire, turnAngle, turnCenter);
        }

        if (turns[i].get_additional_coordinates()) {
            auto additionalCoordinates = turns[i].get_additional_coordinates().value();

            for (auto additionalCoordinate : additionalCoordinates){
                double xAdditionalCoordinate = additionalCoordinate[0];
                double yAdditionalCoordinate = additionalCoordinate[1];
                if (wirePerWinding[windingIndex].get_type() == WireType::ROUND) {
                    paint_round_wire(xAdditionalCoordinate, yAdditionalCoordinate, wire);
                }
                else if (wirePerWinding[windingIndex].get_type() == WireType::LITZ) {
                    paint_litz_wire(xAdditionalCoordinate, yAdditionalCoordinate, wire);
                }
                else {
                    // Same geometric angle calculation for additional coordinates
                    double turnAngle = std::atan2(yAdditionalCoordinate, xAdditionalCoordinate) * 180.0 / std::numbers::pi;
                    std::vector<double> turnCenter = {(xAdditionalCoordinate), (-yAdditionalCoordinate)};
                    paint_rectangular_wire(xAdditionalCoordinate, yAdditionalCoordinate, wire, turnAngle, turnCenter);
                }
            }
        }
    }

    // Only paint insulation layers and margin if not skipped
    if (!skipMarginAndLayers) {
        // Toroids never render insulation layers: they are the inter-winding gap artifact, not a
        // physical part the user added (any real spacer is drawn by paint_toroidal_margin below).
        // Drawing them as radial arcs produced stray wedge/triangle shapes — worse with a core
        // coating, which shrinks the winding window so the gap no longer collapses onto the axis
        // and the old wedge-collapse guard (strokeWidth >= circleDiameter) missed it.
        paint_toroidal_margin(magnetic);
    }
    // _root.autoscale();
}

void Painter::paint_two_piece_set_bobbin(Magnetic magnetic) {
    auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
    if (!bobbin.get_processed_description()) {
        throw CoilException(ErrorCode::COIL_NOT_PROCESSED,
                            "The bobbin's dimensions and winding window have not been computed (it carries only its "
                            "functional description), so it cannot be drawn. Select the bobbin again, or let the "
                            "engine build one from the core");
    }
    auto bobbinProcessedDescription = bobbin.get_processed_description().value();

    std::vector<double> bobbinCoordinates = std::vector<double>({0, 0, 0});
    if (bobbinProcessedDescription.get_coordinates()) {
        bobbinCoordinates = bobbinProcessedDescription.get_coordinates().value();
    }

    auto shapes = _root.add_child<SVG::Group>();

    // Floor the rendered wall/column thickness at 1 SVG user-unit so bobbins whose
    // processedDescription has sub-pixel thicknesses (e.g. legacy MAS files written
    // before the database-min clamp landed in Bobbin::create_quick_bobbin) still show
    // up. New bobbins built from create_quick_bobbin already have physical thicknesses.
    double minPixelData = (_scale > 0) ? (1.0 / _scale) : 0.0;
    double wallThickness = std::max(bobbinProcessedDescription.get_wall_thickness(), minPixelData);
    double columnThickness = std::max(bobbinProcessedDescription.get_column_thickness(), minPixelData);

    double bobbinOuterWidth = bobbinCoordinates[0] + bobbinProcessedDescription.get_column_width().value() + bobbinProcessedDescription.get_winding_windows()[0].get_width().value();

    // Multi-column winding: windows wrapping different columns are separate regions,
    // not stacked chambers of one split bobbin — summing their heights would draw a
    // bobbin several times too tall. Draw the main window's chamber and mirror it
    // when any window sits on the negative-x side. Same-column multi-window bobbins
    // (true split bobbins) keep the historical stacked-height sum.
    auto bobbinWindingWindows = bobbinProcessedDescription.get_winding_windows();
    bool perColumnWindows = false;
    if (bobbinWindingWindows.size() > 1) {
        std::set<int64_t> distinctColumns;
        for (auto& windingWindow : bobbinWindingWindows) {
            distinctColumns.insert(windingWindow.get_column().value_or(0));
        }
        perColumnWindows = distinctColumns.size() > 1;
    }

    // Only windows that actually host a winding get a bobbin drawn, and when the
    // main column and a lateral column are BOTH wound they share the window region:
    // each bobbin's flanges stop at the window midline (half the winding window
    // width), matching the winder's region split, so the two bobbins cannot overlap.
    std::set<size_t> usedWindowIndexes;
    for (auto& winding : magnetic.get_coil().get_functional_description()) {
        usedWindowIndexes.insert(winding.get_winding_window() ? static_cast<size_t>(winding.get_winding_window().value()) : 0);
    }
    if (magnetic.get_coil().get_sections_description()) {
        auto placedSections = magnetic.get_coil().get_sections_description().value();
        for (auto& section : placedSections) {
            if (section.get_winding_window()) {
                usedWindowIndexes.insert(static_cast<size_t>(section.get_winding_window().value()));
            }
        }
    }
    bool mainColumnWound = !perColumnWindows;
    bool lateralColumnWound = false;
    if (perColumnWindows) {
        auto mainColumnEdgeForSharing = bobbinWindingWindows[0].get_column();
        for (auto windowIndex : usedWindowIndexes) {
            if (windowIndex >= bobbinWindingWindows.size()) {
                continue;  // invalid placements throw in the winder, not while drawing
            }
            auto columnEdge = bobbinWindingWindows[windowIndex].get_column();
            if (columnEdge && (!mainColumnEdgeForSharing || columnEdge.value() != mainColumnEdgeForSharing.value())) {
                lateralColumnWound = true;
            }
            else {
                mainColumnWound = true;
            }
        }
    }
    // The windows that host a lateral winding, each with the core column it wraps.
    auto coreColumns = magnetic.get_mutable_core().get_columns();
    std::map<size_t, size_t> woundLateralColumns;
    if (perColumnWindows) {
        auto mainColumnEdge = bobbinWindingWindows[0].get_column();
        for (size_t windowIndex = 1; windowIndex < bobbinWindingWindows.size(); ++windowIndex) {
            auto& windingWindow = bobbinWindingWindows[windowIndex];
            auto columnEdge = windingWindow.get_column();
            bool lateralWound = columnEdge && (!mainColumnEdge || columnEdge.value() != mainColumnEdge.value());
            if (!lateralWound || !windingWindow.get_coordinates() || !usedWindowIndexes.contains(windowIndex)) {
                continue;
            }
            if (columnEdge.value() < 0 || static_cast<size_t>(columnEdge.value()) >= coreColumns.size()) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                    "Winding window " + std::to_string(windowIndex) + " references core column " +
                        std::to_string(columnEdge.value()) + " but the core has " + std::to_string(coreColumns.size()) + " columns");
            }
            woundLateralColumns[windowIndex] = static_cast<size_t>(columnEdge.value());
        }
    }
    else if (bobbinWindingWindows[0].get_column() && bobbinWindingWindows[0].get_coordinates()) {
        // Windows that all wrap one column (one former, or a split bobbin's stacked chambers) name that column.
        // When it is not the core's main one, as for a lone coil on a two-leg core's second leg, the former is
        // drawn on it like a lateral one. Drawn on the main leg, it stood where no turn was.
        auto columnEdge = bobbinWindingWindows[0].get_column().value();
        if (columnEdge >= 0 && static_cast<size_t>(columnEdge) < coreColumns.size() &&
            static_cast<size_t>(columnEdge) != magnetic.get_mutable_core().get_main_column_index()) {
            woundLateralColumns[0] = static_cast<size_t>(columnEdge);
            mainColumnWound = false;
        }
    }

    // The reflection axis that maps the main bobbin's wall face onto the leg face:
    // the CORE window's midline, halfway between the main leg's face and the facing
    // face of the lateral column. Reflecting the main polygon across it puts the
    // lateral bobbin's wall on the WINDOW side of the leg (a wall reflected across
    // the bobbin-window center would land inside the ferrite), and clipping the
    // main flanges to it splits the shared region into equal winding spaces.
    // It comes from the core's columns, never from the main bobbin's own window:
    // that window ends at the midline only when the winder cuts it there, and starts
    // at the tube, so its midpoint is the core window's midline only when it runs
    // the whole way to the lateral leg and the tube sits on the main leg. With a
    // bore larger than the leg, or a window cut at the midline, the midpoint of the
    // bobbin's window clipped the main flanges short of the midline and drew the
    // lateral bobbin about the wrong axis, off its own leg.
    auto coreWindowMidlineOf = [&](size_t columnIndex) {
        auto& mainColumn = coreColumns[magnetic.get_mutable_core().get_main_column_index()];
        auto& lateralColumn = coreColumns[columnIndex];
        double mainX = mainColumn.get_coordinates()[0];
        double mainFace = mainX + mainColumn.get_width() / 2;
        double lateralFace = mainX + std::abs(lateralColumn.get_coordinates()[0] - mainX) - lateralColumn.get_width() / 2;
        return (mainFace + lateralFace) / 2;
    };
    // Where the main column and a lateral one are both wound, every former's flanges stop at the midline.
    auto cutAtMidline = [&](double outerWidth) {
        if (mainColumnWound && lateralColumnWound) {
            for (auto& [windowIndex, columnIndex] : woundLateralColumns) {
                outerWidth = std::min(outerWidth, coreWindowMidlineOf(columnIndex));
            }
        }
        return outerWidth;
    };
    bobbinOuterWidth = cutAtMidline(bobbinOuterWidth);

    double bobbinOuterHeight = wallThickness;
    if (perColumnWindows) {
        bobbinOuterHeight += bobbinWindingWindows[0].get_height().value() + wallThickness;
    }
    else {
        for (auto& windingWindow: bobbinWindingWindows) {
            bobbinOuterHeight += windingWindow.get_height().value();
            bobbinOuterHeight += wallThickness;
        }
    }

    // The +x half of one former on the main leg's frame: its tube from the bore to the column width, and a flange
    // at each end of its chamber reaching outerWidth.
    auto formerPoints = [&](double columnWidth, double tubeThickness, double flangeThickness, double outerWidth,
                            double outerHeight, double centreY) {
        std::vector<SVG::Point> points;
        points.push_back(SVG::Point(bobbinCoordinates[0] + columnWidth - tubeThickness, centreY + outerHeight / 2));
        points.push_back(SVG::Point(outerWidth, centreY + outerHeight / 2));
        points.push_back(SVG::Point(outerWidth, centreY + outerHeight / 2 - flangeThickness));
        points.push_back(SVG::Point(bobbinCoordinates[0] + columnWidth, centreY + outerHeight / 2 - flangeThickness));
        points.push_back(SVG::Point(bobbinCoordinates[0] + columnWidth, centreY - outerHeight / 2 + flangeThickness));
        points.push_back(SVG::Point(outerWidth, centreY - outerHeight / 2 + flangeThickness));
        points.push_back(SVG::Point(outerWidth, centreY - outerHeight / 2));
        points.push_back(SVG::Point(bobbinCoordinates[0] + columnWidth - tubeThickness, centreY - outerHeight / 2));
        return points;
    };
    std::vector<SVG::Point> bobbinPoints = formerPoints(bobbinProcessedDescription.get_column_width().value(), columnThickness,
                                                        wallThickness, bobbinOuterWidth, bobbinOuterHeight, bobbinCoordinates[1]);

    // The record that owns a window, with the window's index in it. With a bobbin list it is the element whose windows
    // hold the merged one (the merge appends them in list order, and the ring network's formerRecord reads it the same
    // way); else it is the one bobbin.
    struct OwnRecord {
        CoreBobbinProcessedDescription record;
        size_t localWindow = 0;
        bool isListElement = false;
    };
    auto ownRecordOf = [&](size_t windowIndex) {
        OwnRecord own{bobbinProcessedDescription, windowIndex, false};
        const auto& list = magnetic.get_coil().get_per_column_bobbins();
        if (!list || list->empty()) {
            return own;
        }
        size_t start = 0;
        for (const auto& element : list.value()) {
            Bobbin candidate = std::holds_alternative<Bobbin>(element) ? std::get<Bobbin>(element)
                                                                       : find_bobbin_by_name(std::get<std::string>(element));
            if (!candidate.get_processed_description()) {
                break;   // Coil::merge_per_column_bobbins refuses such an element; draw from the merged record
            }
            const size_t count = candidate.get_processed_description()->get_winding_windows().size();
            if (windowIndex < start + count) {
                own = {candidate.get_processed_description().value(), windowIndex - start, true};
                break;
            }
            start += count;
        }
        return own;
    };
    // The outer face of a lateral former's tube on the main leg's frame, by the ring network's rule (ringFormer,
    // ring_former_outlines). From the lateral leg's own axis it stands at the record's column width when the record's
    // window for the leg starts there, else at the leg's half width plus the record's tube. The reflection across the
    // core window's midline keeps a point's distance from the legs' faces, not from their axes, so on the main frame
    // the face stands (w_main - w_lateral) / 2 further out. On legs of equal width that is 0.0, which keeps the bits.
    auto lateralTubeFaceOnMainFrame = [&](const OwnRecord& own, size_t columnIndex) {
        const auto& lateralColumn = coreColumns[columnIndex];
        const auto& mainColumn = coreColumns[magnetic.get_mutable_core().get_main_column_index()];
        const auto& window = own.record.get_winding_windows()[own.localWindow];
        const double columnWidth = own.record.get_column_width().value_or(own.record.get_column_depth());
        const double axisX = lateralColumn.get_coordinates()[0];
        const bool isRecordFormer = window.get_coordinates() && window.get_width() &&
            std::abs(std::abs(window.get_coordinates().value()[0] - axisX) - window.get_width().value() / 2.0 - columnWidth) <= 1e-6;
        const double fromAxis = isRecordFormer ? columnWidth : lateralColumn.get_width() / 2.0 + own.record.get_column_thickness();
        return fromAxis + (mainColumn.get_width() - lateralColumn.get_width()) / 2.0;
    };
    // With a window per column, a lateral former is its own: the record that owns its window gives the tube and flange
    // thickness, and the window gives the chamber's height, its place along the leg and the flange reach. A list
    // element's tube stands where the field puts it (lateralTubeFaceOnMainFrame). One bobbin whose windows name several
    // columns keeps its column width on the main frame, the main former's gap to the leg's face, as before: that record
    // has one column width, which sizes the main leg's tube, and every multi-column shell plot draws from it.
    auto lateralFormerPoints = [&](size_t windowIndex, size_t columnIndex) {
        const auto own = ownRecordOf(windowIndex);
        const auto& record = own.record;
        const auto& window = bobbinWindingWindows[windowIndex];
        const auto& mainWindow = bobbinWindingWindows[0];
        double ownWallThickness = std::max(record.get_wall_thickness(), minPixelData);
        double ownColumnThickness = std::max(record.get_column_thickness(), minPixelData);
        double tubeFace = own.isListElement ? lateralTubeFaceOnMainFrame(own, columnIndex)
                                            : record.get_column_width().value_or(record.get_column_depth());
        double outerWidth = cutAtMidline(bobbinCoordinates[0] + tubeFace + window.get_width().value());
        double outerHeight = ownWallThickness;
        outerHeight += window.get_height().value() + ownWallThickness;
        double centreY = bobbinCoordinates[1];
        if (window.get_coordinates() && mainWindow.get_coordinates() &&
            window.get_coordinates().value()[1] != mainWindow.get_coordinates().value()[1]) {
            centreY += window.get_coordinates().value()[1] - mainWindow.get_coordinates().value()[1];
        }
        return formerPoints(tubeFace, ownColumnThickness, ownWallThickness, outerWidth, outerHeight, centreY);
    };
    // A lone former on a lateral leg, the one bobbin with its windows all on that leg: the main polygon's chambers and
    // thicknesses, with its tube where the field puts it.
    auto loneFormerPoints = [&](size_t columnIndex) {
        const double tubeFace = lateralTubeFaceOnMainFrame({bobbinProcessedDescription, 0, false}, columnIndex);
        return formerPoints(tubeFace, columnThickness, wallThickness,
                            cutAtMidline(bobbinCoordinates[0] + tubeFace + bobbinWindingWindows[0].get_width().value()),
                            bobbinOuterHeight, bobbinCoordinates[1]);
    };

    auto addBobbinPolygon = [&](const std::vector<SVG::Point>& points) {
        auto polygon = shapes->add_child<SVG::Polygon>(scale_points(points, 0, _scale));
        polygon->set_attr("class", _fieldPainted ? "bobbin_translucent" : "bobbin");
    };
    auto reflectAcross = [](const std::vector<SVG::Point>& points, double axisX) {
        std::vector<SVG::Point> reflectedPoints;
        for (auto& point : points) {
            reflectedPoints.push_back(SVG::Point(2 * axisX - point.first, point.second));
        }
        return reflectedPoints;
    };
    auto mirrorSideOf = [](const std::vector<SVG::Point>& points) {
        std::vector<SVG::Point> mirroredPoints;
        for (auto& point : points) {
            mirroredPoints.push_back(SVG::Point(-point.first, point.second));
        }
        return mirroredPoints;
    };

    // The historical polygon is only the +x HALF of the main bobbin (the column wall
    // plus the flanges on one side of the leg). Whenever the drawing shows the whole
    // leg — per-column multi-window plots and the asymmetric C/U/UR/UT/UI families — draw
    // the other half too (its reflection across the leg axis at x=0).
    auto coreShapeFamily = magnetic.get_mutable_core().get_shape_family();
    bool fullMainLegDrawn = perColumnWindows || coreShapeFamily == MAS::CoreShapeFamily::C ||
                            coreShapeFamily == MAS::CoreShapeFamily::U || coreShapeFamily == MAS::CoreShapeFamily::UR ||
                            coreShapeFamily == MAS::CoreShapeFamily::UT || coreShapeFamily == MAS::CoreShapeFamily::UI;
    if (mainColumnWound) {
        addBobbinPolygon(bobbinPoints);
        if (fullMainLegDrawn) {
            addBobbinPolygon(mirrorSideOf(bobbinPoints));
        }
        else if (draws_whole_section()) {
            // Alf, 2026-10-27: under real winding (ABT #2747: or painterWholeSection) the whole magnetic is drawn. The bobbin wraps its
            // column all round (one column width, wall and column thickness and winding window for
            // the whole former), so its -x half is the same section across the bobbin's own axis.
            addBobbinPolygon(reflectAcross(bobbinPoints, bobbinCoordinates[0]));
        }
    }

    if (!woundLateralColumns.empty()) {
        // One bobbin per lateral-wound window, wrapping ITS column, drawn as BOTH halves: the window-side half (its
        // own polygon on the main leg's frame, reflected across the core window's midline, which keeps the polygon's
        // distance from the leg's face) and the outside-core half (that polygon reflected again across the leg's
        // axis). Side-mirrored for negative-x windows.
        for (auto& [windowIndex, columnIndex] : woundLateralColumns) {
            auto& windingWindow = bobbinWindingWindows[windowIndex];
            double legAxisX = std::abs(coreColumns[columnIndex].get_coordinates()[0]);
            bool mirrorSide = windingWindow.get_coordinates().value()[0] < 0;

            auto formerHalf = perColumnWindows ? lateralFormerPoints(windowIndex, columnIndex) : loneFormerPoints(columnIndex);
            auto innerHalf = reflectAcross(formerHalf, coreWindowMidlineOf(columnIndex));
            auto outerHalf = reflectAcross(innerHalf, legAxisX);
            if (mirrorSide) {
                innerHalf = mirrorSideOf(innerHalf);
                outerHalf = mirrorSideOf(outerHalf);
            }
            addBobbinPolygon(innerHalf);
            addBobbinPolygon(outerHalf);
        }
    }
}

void Painter::paint_two_piece_set_core(Core core) {
    std::vector<SVG::Point> topPiecePoints = {};
    std::vector<SVG::Point> bottomPiecePoints = {};
    std::vector<std::vector<SVG::Point>> gapChunks = {};
    CoreShape shape = core.resolve_shape();
    auto processedDescription = core.get_processed_description().value();
    auto rightColumn = core.find_closest_column_by_coordinates(std::vector<double>({processedDescription.get_width() / 2, 0, -processedDescription.get_depth() / 2}));
    auto mainColumn = core.find_closest_column_by_coordinates({0, 0, 0});
    auto family = core.get_shape_family();
    double showingCoreWidth;
    double showingMainColumnWidth;
    switch (family) {
        case MAS::CoreShapeFamily::C:
        case MAS::CoreShapeFamily::U:
        case MAS::CoreShapeFamily::UR:
        case MAS::CoreShapeFamily::UT:
        case MAS::CoreShapeFamily::UI:
            showingMainColumnWidth = mainColumn.get_width() / 2;
            showingCoreWidth = processedDescription.get_width() - mainColumn.get_width() / 2;
            break;
        default:
            showingCoreWidth = processedDescription.get_width() / 2;
            showingMainColumnWidth = mainColumn.get_width() / 2;
    }

    // One half of the core's cross-section: the main leg's half plus the lateral leg `lateralColumn`
    // with its own width and gaps. The +x half is built from the column nearest +x.
    struct CoreHalf {
        std::vector<SVG::Point> top;
        std::vector<SVG::Point> bottom;
        std::vector<std::vector<SVG::Point>> gapChunks;
    };
    auto buildCoreHalf = [&](ColumnElement lateralColumn) {
        std::vector<SVG::Point> topPiecePoints = {};
        std::vector<SVG::Point> bottomPiecePoints = {};
        std::vector<std::vector<SVG::Point>> gapChunks = {};
        double lateralColumnWidth;
        if (lateralColumn.get_minimum_width()) {
            lateralColumnWidth = lateralColumn.get_minimum_width().value();
        }
        else {
            lateralColumnWidth = lateralColumn.get_width();
        }

        auto gapsInMainColumn = core.find_gaps_by_column(mainColumn);
        std::sort(gapsInMainColumn.begin(), gapsInMainColumn.end(), [](const CoreGap& lhs, const CoreGap& rhs) { return lhs.get_coordinates().value()[1] > rhs.get_coordinates().value()[1];});

        auto gapsInLateralColumn = core.find_gaps_by_column(lateralColumn);
        std::sort(gapsInLateralColumn.begin(), gapsInLateralColumn.end(), [](const CoreGap& lhs, const CoreGap& rhs) { return lhs.get_coordinates().value()[1] > rhs.get_coordinates().value()[1];});

        double lowestHeightTopCoreMainColumn = 0;
        double lowestHeightTopCoreLateralColumn = 0;
        double highestHeightBottomCoreMainColumn = 0;
        double highestHeightBottomCoreLateralColumn = 0;
        double topCoreOffset = 0;
        double bottomCoreOffset = 0;
        if (gapsInMainColumn.size() == 0) {
            lowestHeightTopCoreMainColumn = 0;
            highestHeightBottomCoreMainColumn = 0;
        }
        else {
            if (gapsInMainColumn.front().get_type() != GapType::ADDITIVE) {
                lowestHeightTopCoreMainColumn = gapsInMainColumn.front().get_coordinates().value()[1] + gapsInMainColumn.front().get_length() / 2;
                highestHeightBottomCoreMainColumn = gapsInMainColumn.back().get_coordinates().value()[1] - gapsInMainColumn.back().get_length() / 2;
            }
            else {
                topCoreOffset = gapsInMainColumn.front().get_length() / 2;
                bottomCoreOffset = -gapsInMainColumn.front().get_length() / 2;
            }
        }
        if (gapsInLateralColumn.size() == 0) {
            lowestHeightTopCoreLateralColumn = 0;
            highestHeightBottomCoreLateralColumn = 0;
        }
        else {
            if (gapsInLateralColumn.front().get_type() != GapType::ADDITIVE) {
                lowestHeightTopCoreLateralColumn = gapsInLateralColumn.front().get_coordinates().value()[1] + gapsInLateralColumn.front().get_length() / 2;
                highestHeightBottomCoreLateralColumn = gapsInLateralColumn.back().get_coordinates().value()[1] - gapsInLateralColumn.back().get_length() / 2;
            }
            else {
            }
        }

        // C/U/UR/UT/UI draw the whole (asymmetric) core, so the main leg must be shown in
        // full: its left face sits at -width/2 of the main column, not at the leg's
        // axis. Symmetric families keep x=0 (the left half is drawn as a mirror).
        double mainLegLeftEdge = 0;
        // UT is the same asymmetric U piece (closed by a plate), with unequal legs.
        if (family == MAS::CoreShapeFamily::C || family == MAS::CoreShapeFamily::U || family == MAS::CoreShapeFamily::UR ||
            family == MAS::CoreShapeFamily::UT || family == MAS::CoreShapeFamily::UI) {
            mainLegLeftEdge = -showingMainColumnWidth;
        }

        topPiecePoints.push_back(SVG::Point(mainLegLeftEdge, topCoreOffset + processedDescription.get_height() / 2));
        topPiecePoints.push_back(SVG::Point(showingCoreWidth, topCoreOffset + processedDescription.get_height() / 2));
        topPiecePoints.push_back(SVG::Point(showingCoreWidth, topCoreOffset + lowestHeightTopCoreLateralColumn));
        topPiecePoints.push_back(SVG::Point(showingCoreWidth - lateralColumnWidth, topCoreOffset + lowestHeightTopCoreLateralColumn));
        topPiecePoints.push_back(SVG::Point(showingCoreWidth - lateralColumnWidth, topCoreOffset + lateralColumn.get_height() / 2));
        topPiecePoints.push_back(SVG::Point(showingMainColumnWidth, topCoreOffset + mainColumn.get_height() / 2));
        topPiecePoints.push_back(SVG::Point(showingMainColumnWidth, topCoreOffset + lowestHeightTopCoreMainColumn));
        topPiecePoints.push_back(SVG::Point(mainLegLeftEdge, topCoreOffset + lowestHeightTopCoreMainColumn));

        for (size_t i = 1; i < gapsInMainColumn.size(); ++i)
        {
            std::vector<SVG::Point> chunk;
            chunk.push_back(SVG::Point(mainLegLeftEdge, gapsInMainColumn[i - 1].get_coordinates().value()[1] - gapsInMainColumn[i - 1].get_length() / 2));
            chunk.push_back(SVG::Point(showingMainColumnWidth, gapsInMainColumn[i - 1].get_coordinates().value()[1] - gapsInMainColumn[i - 1].get_length() / 2));
            chunk.push_back(SVG::Point(showingMainColumnWidth, gapsInMainColumn[i].get_coordinates().value()[1] + gapsInMainColumn[i].get_length() / 2));
            chunk.push_back(SVG::Point(mainLegLeftEdge, gapsInMainColumn[i].get_coordinates().value()[1] + gapsInMainColumn[i].get_length() / 2));
            gapChunks.push_back(chunk);
        }
        for (size_t i = 1; i < gapsInLateralColumn.size(); ++i)
        {
            std::vector<SVG::Point> chunk;
            chunk.push_back(SVG::Point(showingCoreWidth - lateralColumnWidth, gapsInLateralColumn[i - 1].get_coordinates().value()[1] - gapsInLateralColumn[i - 1].get_length() / 2));
            chunk.push_back(SVG::Point(showingCoreWidth, gapsInLateralColumn[i - 1].get_coordinates().value()[1] - gapsInLateralColumn[i - 1].get_length() / 2));
            chunk.push_back(SVG::Point(showingCoreWidth, gapsInLateralColumn[i].get_coordinates().value()[1] + gapsInLateralColumn[i].get_length() / 2));
            chunk.push_back(SVG::Point(showingCoreWidth - lateralColumnWidth, gapsInLateralColumn[i].get_coordinates().value()[1] + gapsInLateralColumn[i].get_length() / 2));
            gapChunks.push_back(chunk);
        }

        bottomPiecePoints.push_back(SVG::Point(mainLegLeftEdge, bottomCoreOffset - processedDescription.get_height() / 2));
        bottomPiecePoints.push_back(SVG::Point(showingCoreWidth, bottomCoreOffset - processedDescription.get_height() / 2));
        bottomPiecePoints.push_back(SVG::Point(showingCoreWidth, bottomCoreOffset + highestHeightBottomCoreLateralColumn));
        bottomPiecePoints.push_back(SVG::Point(showingCoreWidth - lateralColumnWidth, bottomCoreOffset + highestHeightBottomCoreLateralColumn));
        bottomPiecePoints.push_back(SVG::Point(showingCoreWidth - lateralColumnWidth, bottomCoreOffset - lateralColumn.get_height() / 2));
        bottomPiecePoints.push_back(SVG::Point(showingMainColumnWidth, bottomCoreOffset - mainColumn.get_height() / 2));
        bottomPiecePoints.push_back(SVG::Point(showingMainColumnWidth, bottomCoreOffset + highestHeightBottomCoreMainColumn));
        bottomPiecePoints.push_back(SVG::Point(mainLegLeftEdge, bottomCoreOffset + highestHeightBottomCoreMainColumn));
        return CoreHalf{topPiecePoints, bottomPiecePoints, gapChunks};
    };
    auto rightHalf = buildCoreHalf(rightColumn);
    topPiecePoints = rightHalf.top;
    bottomPiecePoints = rightHalf.bottom;
    gapChunks = rightHalf.gapChunks;

    // Multi-column winding: with per-column winding windows the coil can occupy the
    // left window, so draw the full mirror-symmetric silhouette instead of the
    // historical right half. C/U/UR/UT/UI shapes keep their asymmetric full drawing;
    // single-window cores keep the historical half view untouched.
    bool mirrorLeftHalf = processedDescription.get_winding_windows().size() > 1 &&
                          family != MAS::CoreShapeFamily::C && family != MAS::CoreShapeFamily::U &&
                          family != MAS::CoreShapeFamily::UR && family != MAS::CoreShapeFamily::UT &&
                          family != MAS::CoreShapeFamily::UI;
    auto mirrorPoints = [](const std::vector<SVG::Point>& points) {
        std::vector<SVG::Point> mirroredPoints;
        for (auto& point : points) {
            mirroredPoints.push_back(SVG::Point(-point.first, point.second));
        }
        return mirroredPoints;
    };

    auto shapes = _root.add_child<SVG::Group>();
    auto addFerritePolygon = [&](const std::vector<SVG::Point>& points) {
        auto polygon = shapes->add_child<SVG::Polygon>(scale_points(points, 0, _scale));
        polygon->set_attr("class", "ferrite");
    };
    addFerritePolygon(topPiecePoints);
    addFerritePolygon(bottomPiecePoints);
    for (auto& chunk : gapChunks) {
        addFerritePolygon(chunk);
    }
    if (mirrorLeftHalf) {
        addFerritePolygon(mirrorPoints(topPiecePoints));
        addFerritePolygon(mirrorPoints(bottomPiecePoints));
        for (auto& chunk : gapChunks) {
            addFerritePolygon(mirrorPoints(chunk));
        }
    }
    // Alf, 2026-10-27: under real winding every view shows the WHOLE magnetic, not its +x half.
    // The -x half is built from the core's OWN data there: the main leg (centred on x = 0, so its
    // half is the same leg and the same gaps) and the lateral column nearest -x, with that
    // column's width, height and gaps. C/U/UR/UT/UI already draw their whole core.
    const bool wholeCoreDrawn = mirrorLeftHalf || family == MAS::CoreShapeFamily::C || family == MAS::CoreShapeFamily::U ||
                                family == MAS::CoreShapeFamily::UR || family == MAS::CoreShapeFamily::UT ||
                                family == MAS::CoreShapeFamily::UI;
    if (draws_whole_section() && !wholeCoreDrawn) {
        if (mainColumn.get_coordinates()[0] != 0) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Painter: the whole-magnetic view draws the -x half about the main column's axis, but the main column sits at x = " +
                    std::to_string(mainColumn.get_coordinates()[0]) + " m, not at x = 0");
        }
        auto leftColumn = core.find_closest_column_by_coordinates(std::vector<double>({-processedDescription.get_width() / 2, 0, -processedDescription.get_depth() / 2}));
        auto leftHalf = buildCoreHalf(leftColumn);
        addFerritePolygon(mirrorPoints(leftHalf.top));
        addFerritePolygon(mirrorPoints(leftHalf.bottom));
        for (auto& chunk : leftHalf.gapChunks) {
            addFerritePolygon(mirrorPoints(chunk));
        }
    }

    _root.autoscale();
}

void Painter::paint_toroidal_core(Core core) {
    auto processedDescription = core.get_processed_description().value();
    auto mainColumn = core.find_closest_column_by_coordinates({0, 0, 0});

    double strokeWidth = mainColumn.get_width();
    double circleDiameter = processedDescription.get_width() - strokeWidth;

    // Draw the core coating (if any) as a ring UNDER the ferrite, sharing the same centre radius.
    // The coating lines both the bore and the OD, so it widens the drawn cross-section by the
    // coating thickness on EACH side (stroke += 2*coating). Without it the winding — which is
    // wound over the coated bore/OD — appears to float over bare ferrite. Only an explicit
    // catalogue coating is drawn; a no-op otherwise.
    double coatingThickness = core.get_functional_description().get_coating() ? core.get_coating_thickness() : 0.0;
    if (coatingThickness > 0) {
        std::string coatingCssClassName = generate_random_string();
        _root.style("." + coatingCssClassName).set_attr("stroke-width", (strokeWidth + 2 * coatingThickness) * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_insulation()), std::regex("0x"), "#"));
        paint_circle(0, 0, circleDiameter / 2, coatingCssClassName, nullptr);
    }

    std::string cssClassName = generate_random_string();
    _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_ferrite()), std::regex("0x"), "#"));
    paint_circle(0, 0, circleDiameter / 2, cssClassName, nullptr);
}

void Painter::paint_two_piece_set_margin(Magnetic magnetic) {
    auto sections = magnetic.get_coil().get_sections_description().value();
    // Alf, 2026-10-27, real winding: a margin of a section round the main column is a ring too,
    // so it is drawn at -x as well.
    const auto mainColumnSections = sections_wound_round_the_main_column(magnetic);
    for (size_t i = 0; i < sections.size(); ++i){
        const bool farSide = mainColumnSections.contains(sections[i].get_name());
        if (sections[i].get_margin()) {
            // ABT #227.7: a lateral-window section's margin must be framed against ITS
            // OWN window, not window 0's -- otherwise the margin rectangle for a
            // multi-column lateral winding is drawn using the main column's window
            // frame, in the wrong location entirely.
            size_t sectionWindowIndex = magnetic.get_mutable_coil().resolve_section_winding_window_index(sections[i]);
            auto margins = Coil::resolve_margin(sections[i]);
            if (margins[0] > 0) {
                auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
                auto bobbinProcessedDescription = bobbin.get_processed_description().value();
                std::vector<double> bobbinCoordinates = std::vector<double>({0, 0, 0});
                if (bobbinProcessedDescription.get_coordinates()) {
                    bobbinCoordinates = bobbinProcessedDescription.get_coordinates().value();
                }
                auto windingWindowDimensions = bobbin.get_winding_window_dimensions(sectionWindowIndex);
                auto windingWindowCoordinates = bobbin.get_winding_window_coordinates(sectionWindowIndex);
                auto sectionsOrientation = bobbin.get_winding_window_sections_orientation(sectionWindowIndex);
                double xCoordinate;
                double yCoordinate;
                double marginWidth;
                double marginHeight;
                if (sectionsOrientation == WindingOrientation::OVERLAPPING) {
                    xCoordinate = sections[i].get_coordinates()[0];
                    yCoordinate = bobbinCoordinates[1] + windingWindowCoordinates[1] + windingWindowDimensions[1] / 2 - margins[0] / 2;
                    marginWidth = sections[i].get_dimensions()[0];
                    marginHeight = margins[0];
                }
                else {
                    xCoordinate = bobbinCoordinates[0] + windingWindowCoordinates[0] - windingWindowDimensions[0] / 2 + margins[0] / 2;
                    yCoordinate = sections[i].get_coordinates()[1];
                    marginWidth =  margins[0];
                    marginHeight = sections[i].get_dimensions()[1];
                }
                paint_rectangle(xCoordinate, yCoordinate, marginWidth, marginHeight, "margin");
                if (farSide) {
                    paint_rectangle(-xCoordinate, yCoordinate, marginWidth, marginHeight, "margin");
                }
            }
            if (margins[1] > 0) {
                auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
                auto bobbinProcessedDescription = bobbin.get_processed_description().value();
                std::vector<double> bobbinCoordinates = std::vector<double>({0, 0, 0});
                if (bobbinProcessedDescription.get_coordinates()) {
                    bobbinCoordinates = bobbinProcessedDescription.get_coordinates().value();
                }
                auto margins = Coil::resolve_margin(sections[i]);
                auto windingWindowDimensions = bobbin.get_winding_window_dimensions(sectionWindowIndex);
                auto windingWindowCoordinates = bobbin.get_winding_window_coordinates(sectionWindowIndex);
                auto sectionsOrientation = bobbin.get_winding_window_sections_orientation(sectionWindowIndex);
                std::vector<std::vector<double>> marginPoints = {};
                double xCoordinate;
                double yCoordinate;
                double marginWidth;
                double marginHeight;
                if (sectionsOrientation == WindingOrientation::OVERLAPPING) {
                    xCoordinate = sections[i].get_coordinates()[0];
                    yCoordinate = bobbinCoordinates[1] + windingWindowCoordinates[1] - windingWindowDimensions[1] / 2 + margins[1] / 2;
                    marginWidth = sections[i].get_dimensions()[0];
                    marginHeight = margins[1];
                }
                else {
                    xCoordinate = bobbinCoordinates[0] + windingWindowCoordinates[0] + windingWindowDimensions[0] / 2 - margins[1] / 2;
                    yCoordinate = sections[i].get_coordinates()[1];
                    marginWidth = margins[1];
                    marginHeight = sections[i].get_dimensions()[1];
                }
                paint_rectangle(xCoordinate, yCoordinate, marginWidth, marginHeight, "margin");
                if (farSide) {
                    paint_rectangle(-xCoordinate, yCoordinate, marginWidth, marginHeight, "margin");
                }
            }
        }
    }
}

void Painter::paint_toroidal_margin(Magnetic magnetic) {
    bool drawSpacer = settings.get_painter_draw_spacer();
    if (!magnetic.get_coil().get_sections_description()) {
        throw CoilNotProcessedException("Winding sections not created");
    }
    auto sections = magnetic.get_coil().get_sections_description().value();

    if (sections.size() == 1) {
        return;
    }

    auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();

    auto bobbinProcessedDescription = bobbin.get_processed_description().value();
    auto windingWindows = bobbinProcessedDescription.get_winding_windows();
    auto sectionOrientation = windingWindows[0].get_sections_orientation();

    double windingWindowRadialHeight = get_toroidal_initial_radius(magnetic);
    for (size_t i = 0; i < sections.size(); ++i){
        if (sections[i].get_margin()) {
            auto margins = Coil::resolve_margin(sections[i]);

            if (sectionOrientation == WindingOrientation::CONTIGUOUS) {
                // FLAT-BAR MARGINS (user ruling 2026-10-03): the sections of a toroid are separated
                // by a bar through the window, a slab about the radial line at each section
                // boundary, and a section's margin on one side is the half of that slab on its
                // side. Each half is drawn as a rectangle, margin thick, from the ring axis to the
                // window wall along the boundary line the winder placed it on (the section's edge
                // minus the bar's angle, Coil::toroidal_section_margin_angles). The two halves
                // either side of a boundary make up the whole bar.
                if (sections[i].get_type() != ElectricalType::CONDUCTION) {
                    continue;
                }
                const auto barAngles = magnetic.get_mutable_coil().toroidal_section_margin_angles(sections[i]);
                const double sectionStart = sections[i].get_coordinates()[1] - sections[i].get_dimensions()[1] / 2;
                const double sectionEnd = sections[i].get_coordinates()[1] + sections[i].get_dimensions()[1] / 2;
                std::string cssClassName = "spacer";
                if (!drawSpacer) {
                    cssClassName = generate_random_string();
                    _root.style("." + cssClassName).set_attr("fill", std::regex_replace(std::string(settings.get_painter_color_margin()), std::regex("0x"), "#")).set_attr("stroke", "none");
                }
                for (size_t side = 0; side < 2; ++side) {
                    if (margins[side] <= 0) {
                        continue;
                    }
                    const double boundaryAngle = side == 0 ? sectionStart - barAngles.first : sectionEnd + barAngles.second;
                    // In the rectangle's own frame the boundary line is the +y axis; after the
                    // rotation onto boundaryAngle, -x points toward higher angles (side 0's section)
                    // and +x toward lower ones (side 1's).
                    const double xCoordinate = side == 0 ? -margins[side] / 2 : margins[side] / 2;
                    paint_rectangle(xCoordinate, windingWindowRadialHeight / 2, margins[side], windingWindowRadialHeight, cssClassName, nullptr, -90 + boundaryAngle, {0, 0});
                }
            }
            else {
                if (margins[0] > 0) {
                    double strokeWidth = margins[0];
                    double circleDiameter = (windingWindowRadialHeight - (sections[i].get_coordinates()[0] - sections[i].get_dimensions()[0] / 2) + margins[0] / 2) * 2;

                    if (strokeWidth >= circleDiameter - 1e-12) continue;

                    double angle = wound_distance_to_angle(sections[i].get_dimensions()[1], circleDiameter / 2 + strokeWidth / 2);
                    if (sections[i].get_type() == ElectricalType::CONDUCTION) {
                        std::string cssClassName = generate_random_string();
                        _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_margin()), std::regex("0x"), "#"));
                        paint_circle(0, 0, circleDiameter / 2, cssClassName, nullptr, angle, -(sections[i].get_coordinates()[1] - sections[i].get_dimensions()[1] / 2), {0, 0});
                    }
                }
                if (margins[1] > 0) {

                    double strokeWidth = margins[1];
                    double circleDiameter = (windingWindowRadialHeight - (sections[i].get_coordinates()[0] + sections[i].get_dimensions()[0] / 2) - margins[1] / 2) * 2;

                    if (strokeWidth >= circleDiameter - 1e-12) continue;

                    double angle = wound_distance_to_angle(sections[i].get_dimensions()[1], circleDiameter / 2 + strokeWidth / 2);
                    if (sections[i].get_type() == ElectricalType::CONDUCTION) {
                        std::string cssClassName = generate_random_string();
                        _root.style("." + cssClassName).set_attr("stroke-width", strokeWidth * _scale).set_attr("fill", "none").set_attr("stroke", std::regex_replace(std::string(settings.get_painter_color_margin()), std::regex("0x"), "#"));
                        paint_circle(0, 0, circleDiameter / 2, cssClassName, nullptr, angle, -(sections[i].get_coordinates()[1] + sections[i].get_dimensions()[1] / 2 + angle), {0, 0});
                    }
                }
            }
        }
    }
}

void Painter::set_image_size(Wire wire) {
    // The wire's canvas: its outer size plus the same margin, 10 % of its larger side, on all
    // four sides, so the wire sits centred with equal space left/right and top/bottom.
    _extraDimension = 0.1;
    double margin = std::max(wire.get_maximum_outer_width(), wire.get_maximum_outer_height()) * _extraDimension;
    _imageWidth = wire.get_maximum_outer_width() + 2 * margin;
    _imageHeight = wire.get_maximum_outer_height() + 2 * margin;
}

void Painter::set_image_size(Magnetic magnetic) {
    auto aux = get_image_size(magnetic);

    _imageWidth = aux[0];
    _imageHeight = aux[1];
}

void Painter::paint_wire(Wire wire) {
    set_image_size(wire);
    _scale = constants.coilPainterScale * 10;

    switch (wire.get_type()) {
        case WireType::ROUND:
            paint_round_wire(_imageWidth / 2, 0, wire);
            break;
        case WireType::LITZ:
            paint_litz_wire(_imageWidth / 2, 0, wire);
            break;
        case WireType::PLANAR:
        case WireType::FOIL:
        case WireType::RECTANGULAR:
            paint_rectangular_wire(_imageWidth / 2, 0, wire, 0, {0, 0});
            break;
        default:
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown error");
    }
    // Frame the drawing with the wire's canvas, centred on the wire (painted at x = _imageWidth / 2,
    // y = 0), instead of the content's bounding box: the canvas keeps the margin of
    // set_image_size(Wire) on every side.
    std::stringstream viewBox;
    viewBox << std::fixed << std::setprecision(2)
            << 0.0 << " " << -_imageHeight / 2 * _scale << " "
            << _imageWidth * _scale << " " << _imageHeight * _scale;
    _root.set_attr("viewBox", viewBox.str());
    _root.set_attr("width", _imageWidth * _scale).set_attr("height", _imageHeight * _scale);
    _frameFixedByWire = true;
}

void Painter::paint_core(Magnetic magnetic) {
    Core core = magnetic.get_core();
    set_image_size(magnetic);
    CoreShape shape = core.resolve_shape();
    _coreFamily = shape.get_family();
    switch(shape.get_family()) {
        case CoreShapeFamily::T:
            return paint_toroidal_core(core);
            break;
        case CoreShapeFamily::DRUM:
        case CoreShapeFamily::ROD:
        case CoreShapeFamily::DRUM_RING:
        case CoreShapeFamily::DRUM_SEMISHIELDED:
        case CoreShapeFamily::DRUM_PLATE:
        case CoreShapeFamily::MOLDED:
            // Single-solid / piece-and-closer families: no mirrored halves to reconstruct.
            return paint_drum_family_core(core);
            break;
        case CoreShapeFamily::EI:
        case CoreShapeFamily::UI:
        case CoreShapeFamily::PQI:
            // A shaped piece closed by a flat bar (ABT #2372): drawn as the piece plus its plate, not
            // as a mirrored half-set.
            if (core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE) {
                return paint_piece_and_plate_core(core);
            }
            return paint_two_piece_set_core(core);
            break;
        default:
            return paint_two_piece_set_core(core);
            break;
    }
}

// ABT #2372: the 2D cross-section of a piece-and-plate core (EI, UI, PQI) in the processed frame. The
// columns span -D/2..+D/2 (Core::create_geometrical_description), the leg tips meet the plate at +D/2
// and the plate, B2 thick, lies above them; the piece's back is at D/2 - B. Gaps are drawn where MKF
// placed them: a ground gap at the centre leg tip (between the leg and the plate), a residual gap at
// each leg tip, distributed gaps as chunks down the leg; a spacer lifts the plate off the legs.
void Painter::paint_piece_and_plate_core(Core core) {
    CoreShape shape = core.resolve_shape();
    auto dimensions = flatten_dimensions(shape.get_dimensions().value());
    if (dimensions.find("B2") == dimensions.end() || !(dimensions["B2"] > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Painter: piece-and-plate shape '" + shape.get_name().value_or("?") + "' has no positive plate thickness B2");
    }
    double plateThickness = dimensions["B2"];
    auto processedDescription = core.get_processed_description().value();
    auto rightColumn = core.find_closest_column_by_coordinates(std::vector<double>({processedDescription.get_width() / 2, 0, -processedDescription.get_depth() / 2}));
    auto mainColumn = core.find_closest_column_by_coordinates({0, 0, 0});
    auto family = core.get_shape_family();
    const bool uShaped = family == MAS::CoreShapeFamily::UI;
    double showingMainColumnWidth = mainColumn.get_width() / 2;
    double showingCoreWidth = uShaped ? processedDescription.get_width() - mainColumn.get_width() / 2 : processedDescription.get_width() / 2;
    double mainLegLeftEdge = uShaped ? -showingMainColumnWidth : 0;
    double legTip = mainColumn.get_coordinates()[1] + mainColumn.get_height() / 2;
    double pieceBack = legTip - (processedDescription.get_height() - plateThickness);

    double spacer = 0;
    for (auto& gap : core.get_functional_description().get_gapping()) {
        if (gap.get_type() == GapType::ADDITIVE) {
            spacer = std::max(spacer, gap.get_length());
        }
    }
    double pieceOffset = -spacer / 2;
    double plateOffset = spacer / 2;

    struct PieceHalf {
        std::vector<SVG::Point> piece;
        std::vector<std::vector<SVG::Point>> chunks;
    };
    // The top of a leg's piece material and the chunks a column's gaps leave above it.
    auto legTopAndChunks = [&](ColumnElement column, double left, double right, std::vector<std::vector<SVG::Point>>& chunks) {
        auto gaps = core.find_gaps_by_column(column);
        std::vector<CoreGap> cutGaps;
        for (auto& gap : gaps) {
            if (gap.get_type() != GapType::ADDITIVE) {
                cutGaps.push_back(gap);
            }
        }
        std::sort(cutGaps.begin(), cutGaps.end(), [](const CoreGap& lhs, const CoreGap& rhs) { return lhs.get_coordinates().value()[1] < rhs.get_coordinates().value()[1];});
        double columnTip = column.get_coordinates()[1] + column.get_height() / 2;
        if (cutGaps.empty()) {
            return columnTip;
        }
        double top = cutGaps.front().get_coordinates().value()[1] - cutGaps.front().get_length() / 2;
        for (size_t i = 0; i < cutGaps.size(); ++i) {
            double chunkBottom = cutGaps[i].get_coordinates().value()[1] + cutGaps[i].get_length() / 2;
            double chunkTop = i + 1 < cutGaps.size() ? cutGaps[i + 1].get_coordinates().value()[1] - cutGaps[i + 1].get_length() / 2 : columnTip;
            if (chunkTop > chunkBottom) {
                chunks.push_back({SVG::Point(left, pieceOffset + chunkBottom), SVG::Point(right, pieceOffset + chunkBottom),
                                  SVG::Point(right, pieceOffset + chunkTop), SVG::Point(left, pieceOffset + chunkTop)});
            }
        }
        return top;
    };
    auto buildHalf = [&](ColumnElement lateralColumn) {
        PieceHalf half;
        double lateralColumnWidth = lateralColumn.get_minimum_width() ? lateralColumn.get_minimum_width().value() : lateralColumn.get_width();
        double mainTop = legTopAndChunks(mainColumn, mainLegLeftEdge, showingMainColumnWidth, half.chunks);
        double lateralTop = legTopAndChunks(lateralColumn, showingCoreWidth - lateralColumnWidth, showingCoreWidth, half.chunks);
        double lateralBottom = lateralColumn.get_coordinates()[1] - lateralColumn.get_height() / 2;
        double mainBottom = mainColumn.get_coordinates()[1] - mainColumn.get_height() / 2;
        half.piece = {SVG::Point(mainLegLeftEdge, pieceOffset + pieceBack), SVG::Point(showingCoreWidth, pieceOffset + pieceBack),
                      SVG::Point(showingCoreWidth, pieceOffset + lateralTop), SVG::Point(showingCoreWidth - lateralColumnWidth, pieceOffset + lateralTop),
                      SVG::Point(showingCoreWidth - lateralColumnWidth, pieceOffset + lateralBottom), SVG::Point(showingMainColumnWidth, pieceOffset + mainBottom),
                      SVG::Point(showingMainColumnWidth, pieceOffset + mainTop), SVG::Point(mainLegLeftEdge, pieceOffset + mainTop)};
        return half;
    };
    auto mirrorPoints = [](const std::vector<SVG::Point>& points) {
        std::vector<SVG::Point> mirroredPoints;
        for (auto& point : points) {
            mirroredPoints.push_back(SVG::Point(-point.first, point.second));
        }
        return mirroredPoints;
    };

    auto shapes = _root.add_child<SVG::Group>();
    auto addFerritePolygon = [&](const std::vector<SVG::Point>& points) {
        *shapes << SVG::Polygon(scale_points(points, 0, _scale));
        _root.get_children<SVG::Polygon>().back()->set_attr("class", "ferrite");
    };
    auto rightHalf = buildHalf(rightColumn);
    addFerritePolygon(rightHalf.piece);
    for (auto& chunk : rightHalf.chunks) {
        addFerritePolygon(chunk);
    }
    // The +x half of the plate (the whole plate for a U piece, drawn whole like the U itself).
    std::vector<SVG::Point> plate = {SVG::Point(mainLegLeftEdge, plateOffset + legTip), SVG::Point(showingCoreWidth, plateOffset + legTip),
                                     SVG::Point(showingCoreWidth, plateOffset + legTip + plateThickness), SVG::Point(mainLegLeftEdge, plateOffset + legTip + plateThickness)};
    addFerritePolygon(plate);

    // The -x half, as paint_two_piece_set_core does: with per-column winding windows, or under real
    // winding (the whole magnetic), from the lateral column nearest -x. A U piece is already whole.
    bool drawLeftHalf = !uShaped && (processedDescription.get_winding_windows().size() > 1 || draws_whole_section());
    if (drawLeftHalf) {
        if (mainColumn.get_coordinates()[0] != 0) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Painter: the whole-magnetic view draws the -x half about the main column's axis, but the main column sits at x = " +
                    std::to_string(mainColumn.get_coordinates()[0]) + " m, not at x = 0");
        }
        auto leftColumn = core.find_closest_column_by_coordinates(std::vector<double>({-processedDescription.get_width() / 2, 0, -processedDescription.get_depth() / 2}));
        auto leftHalf = buildHalf(leftColumn);
        addFerritePolygon(mirrorPoints(leftHalf.piece));
        for (auto& chunk : leftHalf.chunks) {
            addFerritePolygon(mirrorPoints(chunk));
        }
        addFerritePolygon(mirrorPoints(plate));
    }

    _root.autoscale();
}

// ABT #366/#362/#357: 2D cross-section for the drum family and molded bodies, drawn directly
// from the shape letters as axis-symmetric rectangles in the winding painter's frame
// (x = radial distance from the axis, y = height; historical right-half view). The two-piece
// reconstruction in paint_two_piece_set_core assumes a mirrored half-set and drew these
// families as nonsense.
void Painter::paint_drum_family_core(Core core) {
    CoreShape shape = core.resolve_shape();
    auto dimensions = flatten_dimensions(shape.get_dimensions().value());
    auto family = shape.get_family();

    auto shapes = _root.add_child<SVG::Group>();
    // Alf, 2026-10-27: under real winding the whole magnetic is drawn. These bodies are solids of
    // revolution given by radii (the shape letters), so the -x half is the same radii at -x.
    const bool wholeBodyDrawn = draws_whole_section();
    auto addRectangle = [&](double innerRadius, double outerRadius, double bottom, double top) {
        std::vector<SVG::Point> points = {
            {innerRadius, bottom}, {outerRadius, bottom}, {outerRadius, top}, {innerRadius, top}};
        auto polygon = shapes->add_child<SVG::Polygon>(scale_points(points, 0, _scale));
        polygon->set_attr("class", "ferrite");
        if (wholeBodyDrawn) {
            std::vector<SVG::Point> farSide = {
                {-innerRadius, bottom}, {-outerRadius, bottom}, {-outerRadius, top}, {-innerRadius, top}};
            shapes->add_child<SVG::Polygon>(scale_points(farSide, 0, _scale))->set_attr("class", "ferrite");
        }
    };

    // The letters a family must state; a missing one is a data error, never a zero-sized part.
    auto letter = [&](const std::string& name) {
        auto it = dimensions.find(name);
        if (it == dimensions.end()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Painter: core shape " + shape.get_name().value_or("") + " has no dimension " + name);
        }
        return it->second;
    };

    if (family == CoreShapeFamily::ROD) {
        // A cylinder of diameter A and length B, bored through by H when the shape gives one
        // (the same reading as MKF's rod piece: no H, no bore).
        double radius = letter("A") / 2;
        double halfLength = letter("B") / 2;
        double boreRadius = dimensions.count("H") ? dimensions.at("H") / 2 : 0;
        addRectangle(boreRadius, radius, -halfLength, halfLength);
    }
    else if (family == CoreShapeFamily::DRUM_PLATE) {
        // A rectangular drum and its lid, not a body of revolution: drawn whole, in the frame its coil is drawn in
        // (vertical along the post axis, centred on it; x across the drum height B, centred on the post). The post F
        // sits in the middle of B with the winding window (B - F) / 2 on either side (CorePieceDrumPlate), the two
        // flanges D thick at the post's ends span all of B, and the lid J closes them on the +x side over its length K
        // (A when not given).
        double halfLength = letter("A") / 2;
        double halfHeight = letter("B") / 2;
        double postHalfHeight = letter("F") / 2;
        double flangeThickness = letter("D");
        double lidThickness = letter("J");
        double lidHalfLength = dimensions.count("K") && dimensions.at("K") > 0 ? dimensions.at("K") / 2 : halfLength;
        auto addBox = [&](double left, double right, double bottom, double top) {
            std::vector<SVG::Point> points = {{left, bottom}, {right, bottom}, {right, top}, {left, top}};
            shapes->add_child<SVG::Polygon>(scale_points(points, 0, _scale))->set_attr("class", "ferrite");
        };
        addBox(-postHalfHeight, postHalfHeight, -halfLength + flangeThickness, halfLength - flangeThickness);
        addBox(-halfHeight, halfHeight, halfLength - flangeThickness, halfLength);
        addBox(-halfHeight, halfHeight, -halfLength, -halfLength + flangeThickness);
        addBox(halfHeight, halfHeight + lidThickness, -lidHalfLength, lidHalfLength);
    }
    else if (family == CoreShapeFamily::MOLDED) {
        // Post + two plates + return shell around the (empty-drawn) coil cavity.
        // Pot-core letters: D cavity height, E cavity OD, F post diameter.
        double bodyHalfWidth = dimensions["A"] / 2;
        double bodyHalfHeight = dimensions["B"] / 2;
        double cavityHalfHeight = dimensions["D"] / 2;
        double cavityRadius = dimensions["E"] / 2;
        double postRadius = dimensions["F"] / 2;
        addRectangle(0, postRadius, -cavityHalfHeight, cavityHalfHeight);
        addRectangle(0, bodyHalfWidth, cavityHalfHeight, bodyHalfHeight);
        addRectangle(0, bodyHalfWidth, -bodyHalfHeight, -cavityHalfHeight);
        addRectangle(cavityRadius, bodyHalfWidth, -cavityHalfHeight, cavityHalfHeight);
    }
    else {
        // Drum body: post between two flanges (drum letters; A2 asymmetric flanges are drawn
        // with the primary A — a refinement once the top/bottom assignment is standardised).
        double flangeRadius = dimensions["A"] / 2;
        double halfHeight = dimensions["B"] / 2;
        double postRadius = dimensions["C"] / 2;
        double topFlangeThickness = dimensions["D"];
        double bottomFlangeThickness = dimensions["F"];
        addRectangle(0, postRadius, -halfHeight + bottomFlangeThickness, halfHeight - topFlangeThickness);
        addRectangle(0, flangeRadius, halfHeight - topFlangeThickness, halfHeight);
        addRectangle(0, flangeRadius, -halfHeight, -halfHeight + bottomFlangeThickness);
        if (family == CoreShapeFamily::DRUM_RING) {
            addRectangle(dimensions["K"] / 2, dimensions["J"] / 2, -dimensions["L"] / 2, dimensions["L"] / 2);
        }
        else if (family == CoreShapeFamily::DRUM_SEMISHIELDED) {
            addRectangle(flangeRadius, dimensions["J"] / 2, -dimensions["L"] / 2, dimensions["L"] / 2);
        }
    }
    _root.autoscale();
}

void Painter::paint_bobbin(Magnetic magnetic) {
    Core core = magnetic.get_core();
    _imageHeight = core.get_processed_description()->get_height();

    // A bobbin with NO WALL and NO COLUMN is not a physical part, and drawing one puts an
    // object in the picture that does not exist. MKF synthesises exactly that whenever the
    // wire goes straight onto the core: a MOULDED inductor has its coil embedded in the
    // composite and no former at all, and drum-family parts are wound in the core's own
    // groove. The 3-D viewer already skips it on this same test; the 2-D painter drew it, so
    // the two views disagreed about whether a bobbin was there.
    //
    // Thickness, not family, is the test — it is the property that says whether the bobbin
    // encloses any material, and it keeps holding for any family that later gets a
    // zero-thickness placeholder.
    auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
    if (bobbin.get_processed_description()) {
        auto processed = bobbin.get_processed_description().value();
        if (processed.get_wall_thickness() <= 0 && processed.get_column_thickness() <= 0) {
            return;
        }
    }

    CoreShape shape = core.resolve_shape();
    switch(shape.get_family()) {
        case CoreShapeFamily::T:
            break;
        default:
            return paint_two_piece_set_bobbin(magnetic);
            break;
    }
}

void Painter::paint_shunts(Magnetic magnetic) {
    if (!magnetic.get_shunts()) {
        return;
    }
    auto shunts = magnetic.get_shunts().value();
    for (size_t shuntIndex = 0; shuntIndex < shunts.size(); ++shuntIndex) {
        auto& shunt = shunts[shuntIndex];
        auto coordinates = shunt.get_coordinates();
        auto dimensions = shunt.get_dimensions();
        if (coordinates.size() < 2 || dimensions.size() < 2) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Painter: magnetic shunt " + std::to_string(shuntIndex) + " needs x, y coordinates and width, height");
        }
        double x0 = coordinates[0] - dimensions[0] / 2;
        double x1 = coordinates[0] + dimensions[0] / 2;
        // The 2D section shows the +x half only; a sheet lying entirely at x < 0 is not in it.
        if (x1 <= 0) {
            continue;
        }
        x0 = std::max(0.0, x0);
        std::string label = shunt.get_name() ? shunt.get_name().value() : "Shunt " + std::to_string(shuntIndex);
        paint_rectangle((x0 + x1) / 2, coordinates[1], x1 - x0, dimensions[1], "shunt", nullptr, 0, {0, 0}, label);
    }
}

bool Painter::prepare_coil_canvas(Magnetic& magnetic) {
    // Sets _imageHeight for a coil paint and reports whether the coil should be
    // laid out as a toroid. When a core is present its geometry drives both, as
    // before. When the magnetic has no core (a chip bead, or a coil painted in
    // isolation) the canvas height and layout family are taken from the coil's
    // bobbin winding window instead.
    if (magnetic.has_core()) {
        Core core = magnetic.get_core();
        _imageHeight = core.get_processed_description()->get_height();
        return core.resolve_shape().get_family() == CoreShapeFamily::T;
    }

    auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
    auto windingWindowDimensions = bobbin.get_winding_window_dimensions();
    if (bobbin.get_winding_window_shape() == WindingWindowShape::ROUND) {
        // Round winding window => toroidal. dimensions = {radialHeight, angle};
        // the drawing spans roughly the inner diameter (2 x inner radius).
        _imageHeight = windingWindowDimensions[0] * 2;
        return true;
    }
    // Rectangular winding window => two-piece. dimensions = {width, height}.
    _imageHeight = windingWindowDimensions[1];
    return false;
}

double Painter::get_toroidal_initial_radius(Magnetic& magnetic) {
    // The toroid inner radius (D_inner / 2) about which toroidal sections and
    // turns are positioned. With a core: outer radius minus the radial thickness
    // of the main column. Without a core: the coil bobbin's round winding-window
    // radial height, which is that same inner radius.
    if (magnetic.has_core()) {
        auto processedDescription = magnetic.get_core().get_processed_description().value();
        auto mainColumn = magnetic.get_mutable_core().find_closest_column_by_coordinates({0, 0, 0});
        return processedDescription.get_width() / 2 - mainColumn.get_width();
    }
    auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
    return bobbin.get_winding_window_dimensions()[0];
}

void Painter::paint_coil_sections(Magnetic magnetic) {
    if (prepare_coil_canvas(magnetic)) {
        return paint_toroidal_coil_sections(magnetic);
    }
    return paint_two_piece_set_coil_sections(magnetic);
}

void Painter::paint_coil_layers(Magnetic magnetic) {
    if (magnetic.has_core() && !magnetic.get_core().get_processed_description()) {
        throw CoreNotProcessedException();
    }
    if (prepare_coil_canvas(magnetic)) {
        return paint_toroidal_coil_layers(magnetic);
    }
    return paint_two_piece_set_coil_layers(magnetic);
}

void Painter::paint_coil_turns(Magnetic magnetic, bool skipMarginAndLayers) {
    // ABT #3574: a field plot is one section of a real winding, the one half way round (PainterInterface takes it before
    // calculating the field). Its turns are drawn in that same section, not at their crossings, which lie half a pitch
    // away and are one more than the turns.
    if (_fieldPainted && magnetic.get_coil().has_opening_crossings()) {
        magnetic.set_coil(Coil(magnetic.get_coil()).section_at_azimuth(Coil::azimuthShown).coil);
    }
    if (prepare_coil_canvas(magnetic)) {
        return paint_toroidal_coil_turns(magnetic, skipMarginAndLayers);
    }
    return paint_two_piece_set_coil_turns(magnetic, skipMarginAndLayers);
}

std::string Painter::get_color(double minimumValue, double maximumValue, std::string minimumColor, std::string maximumColor, double value) {
    // A NaN field value is a defect upstream; it has no colour. +-inf is an ordinary value at the end
    // of the scale (log10 of a zero field is -inf) and clamps to the end colour like any other value
    // beyond the colour bar. Every colour leaves through the same interpolation below, so the result
    // is always "#rrggbb": the settings store colours as "0x..." and returning one of them unchanged
    // put "0x2b35f5", which is not an SVG colour, into the image.
    if (std::isnan(value)) {
        throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT, "Painter colour scale was given a NaN value");
    }
    if (!std::isfinite(minimumValue) || !std::isfinite(maximumValue) || !(maximumValue > minimumValue)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Painter colour scale needs finite limits with maximum > minimum, got [" +
                                    std::to_string(minimumValue) + ", " + std::to_string(maximumValue) + "]");
    }

    // Clamp the value
    value = clamp(value, minimumValue, maximumValue);
    
    // Calculate interpolation factor (0.0 at minimumValue, 1.0 at maximumValue)
    double t = (value - minimumValue) / (maximumValue - minimumValue);
    
    // Convert hex colors to RGB
    uint32_t minColor = hex_to_uint(minimumColor);
    uint32_t maxColor = hex_to_uint(maximumColor);
    
    // Extract RGB components
    uint8_t minR = (minColor >> 16) & 0xFF;
    uint8_t minG = (minColor >> 8) & 0xFF;
    uint8_t minB = minColor & 0xFF;
    
    uint8_t maxR = (maxColor >> 16) & 0xFF;
    uint8_t maxG = (maxColor >> 8) & 0xFF;
    uint8_t maxB = maxColor & 0xFF;
    
    // Linearly interpolate each channel
    uint8_t r = static_cast<uint8_t>(minR + t * (maxR - minR));
    uint8_t g = static_cast<uint8_t>(minG + t * (maxG - minG));
    uint8_t b = static_cast<uint8_t>(minB + t * (maxB - minB));
    
    // Combine into final color
    uint32_t result = (r << 16) + (g << 8) + b;
    
    // Convert back to hex string
    return uint_to_hex(result, "#");
}


void Painter::paint_field_point(double xCoordinate, double yCoordinate, double xDimension, double yDimension, std::string color, std::string label) {

    // One group for the points of a field and one CSS class per colour: a class and a group per point made a 200 x 200
    // plot 11 MB of 40000 style rules.
    if (_fieldPointGroup == nullptr) {
        _fieldPointGroup = _root.add_child<SVG::Group>();
    }
    auto cssClass = _fieldPointClasses.find(color);
    if (cssClass == _fieldPointClasses.end()) {
        std::string cssClassName = generate_random_string();
        _root.style("." + cssClassName).set_attr("opacity", _opacity).set_attr("fill", color).set_attr("stroke", color);
        cssClass = _fieldPointClasses.emplace(color, cssClassName).first;
    }
    paint_rectangle(xCoordinate, yCoordinate, xDimension, yDimension, cssClass->second, _fieldPointGroup, 0, {0, 0}, label);
}


namespace {
// The stretch {start, end} painted for each coordinate of one axis of a grid: from halfway to its neighbour on each side,
// so the stretches tile the axis; at its ends the outer half is as long as the inner one.
std::map<double, std::pair<double, double>> grid_cell_extents(const std::set<double>& coordinates) {
    std::vector<double> sorted(coordinates.begin(), coordinates.end());
    std::map<double, std::pair<double, double>> extents;
    for (size_t index = 0; index < sorted.size(); ++index) {
        double before = index > 0 ? sorted[index] - sorted[index - 1] : sorted[index + 1] - sorted[index];
        double after = index + 1 < sorted.size() ? sorted[index + 1] - sorted[index] : before;
        extents[sorted[index]] = {sorted[index] - before / 2, sorted[index] + after / 2};
    }
    return extents;
}
}  // namespace

void Painter::paint_magnetic_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex, std::optional<ComplexField> inputField) {
    set_image_size(magnetic);
    _fieldPainted = true;
    _fieldPointGroup = nullptr;
    bool logarithmicScale = settings.get_painter_logarithmic_scale();

    // One field, painted the same way for every core. A toroid's field comes from
    // calculate_magnetic_field as well: it dispatches to the ring-plane field of the toroidal
    // leakage model (calculate_toroidal_magnetic_field), which covers the bore, the ferrite and the
    // outside. An inputField is painted as given, toroid or not.
    ComplexField field = inputField ? inputField.value() : calculate_magnetic_field(operatingPoint, magnetic, harmonicIndex);
    // ABT #2747: under painterWholeSection (or real winding) the geometry is drawn whole, but the field only where the
    // field step computes it. On a single-window core that is the +x window: the field step's frame is that window
    // (CoilMesherCenterModel images every turn there), so it has no H of its own for the -x window, and a reflected
    // copy of the +x one is not drawn in its place.

    // |H| (peak of the harmonic), or log10 |H|. A zero field has log10 = -inf, which is the bottom
    // of the scale (get_color clamps it); it is left out of the percentiles only.
    auto module_of = [&](const ComplexFieldPoint& datum) {
        double module = hypot(datum.get_real(), datum.get_imaginary());
        return logarithmicScale ? log10(module) : module;
    };
    std::vector<double> modules;
    for (const auto& datum : field.get_data()) {
        double value = module_of(datum);
        if (std::isnan(value)) {
            throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT, "Magnetic field to paint has a NaN value");
        }
        if (std::isfinite(value)) {
            modules.push_back(value);
        }
    }
    if (modules.empty()) {
        modules.push_back(0.0);
    }

    std::sort(modules.begin(), modules.end());
    size_t index05 = static_cast<size_t>(0.02 * (modules.size() - 1));
    size_t index95 = static_cast<size_t>(0.98 * (modules.size() - 1));
    double minimumModule = settings.get_painter_minimum_value_colorbar().value_or(modules[index05]);
    double maximumModule = settings.get_painter_maximum_value_colorbar().value_or(modules[index95]);
    if (minimumModule == maximumModule) {
        minimumModule = maximumModule - 1;
    }

    auto magneticFieldMinimumColor = settings.get_painter_color_magnetic_field_minimum();
    auto magneticFieldMaximumColor = settings.get_painter_color_magnetic_field_maximum();
    auto [pixelXDimension, pixelYDimension] = Painter::get_pixel_dimensions(magnetic);
    // A given field comes on its own grid, not on the painter's, and its cells need not be equal (the leakage field's
    // follow the coil's layers): when its points fill a rectangular grid, each is painted over its own cell.
    std::map<double, std::pair<double, double>> cellExtentsX;
    std::map<double, std::pair<double, double>> cellExtentsY;
    if (inputField) {
        std::set<double> abscissas;
        std::set<double> ordinates;
        for (const auto& datum : field.get_data()) {
            abscissas.insert(datum.get_point()[0]);
            ordinates.insert(datum.get_point()[1]);
        }
        if (abscissas.size() > 1 && ordinates.size() > 1 && abscissas.size() * ordinates.size() == field.get_data().size()) {
            cellExtentsX = grid_cell_extents(abscissas);
            cellExtentsY = grid_cell_extents(ordinates);
        }
    }

    for (const auto& datum : field.get_data()) {
        double value = module_of(datum);
        auto color = get_color(minimumModule, maximumModule, magneticFieldMinimumColor, magneticFieldMaximumColor, value);
        std::stringstream stream;
        stream << std::scientific << std::setprecision(1) << value;
        std::string label = stream.str() + (logarithmicScale ? " log10(A/m)" : " A/m");
        auto& point = datum.get_point();
        if (cellExtentsX.empty()) {
            paint_field_point(point[0], point[1], pixelXDimension, pixelYDimension, color, label);
        }
        else {
            const auto [startX, endX] = cellExtentsX.at(point[0]);
            const auto [startY, endY] = cellExtentsY.at(point[1]);
            paint_field_point((startX + endX) / 2, (startY + endY) / 2, endX - startX, endY - startY, color, label);
        }
    }
}

namespace {
// SMIL <animate>: the cell's fill stepping through the waveform's samples.
class SvgAnimate : public SVG::Element {
  protected:
    std::string tag() override { return "animate"; }
};

// An element the SVG library has no class for (defs, clipPath).
class SvgTaggedElement : public SVG::Element {
  public:
    explicit SvgTaggedElement(std::string elementTag) : _elementTag(std::move(elementTag)) {}

  protected:
    std::string tag() override { return _elementTag; }

  private:
    std::string _elementTag;
};

// The clock of the core flux density animation, shared by the B-H loop animation so the two SVGs play in step: the
// period's samples thinned to at most 64 frames, each held 1/64 of 2 s.
const size_t coreFluxDensityAnimationMaximumFrames = 64;
const std::string coreFluxDensityAnimationDuration = "2s";
std::vector<size_t> core_flux_density_animation_frames(size_t numberSamples) {
    std::vector<size_t> frames;
    size_t numberFrames = std::min(numberSamples, coreFluxDensityAnimationMaximumFrames);
    for (size_t frame = 0; frame < numberFrames; ++frame) {
        frames.push_back(frame * numberSamples / numberFrames);
    }
    return frames;
}
}  // namespace

void Painter::paint_core_flux_density(Magnetic magnetic, OperatingPoint operatingPoint, CoreFluxDensityView view, ColorPalette palette, bool showColorBar) {
    set_image_size(magnetic);
    auto core = magnetic.get_core();
    _coreFamily = core.get_shape_family();
    auto result = CoreMagneticFluxDensity::calculate_waveform(magnetic, operatingPoint);
    const size_t numberCells = result.cells.size();
    const bool losses = view == CoreFluxDensityView::VOLUMETRIC_LOSSES;
    std::optional<CoreLossDensityMap> lossMap;
    if (losses) {
        lossMap = CoreMagneticFluxDensity::calculate_core_losses(magnetic, result);
    }

    // The samples the animation steps through: the whole period, thinned to at most 64 frames.
    std::vector<size_t> frames;
    if (view == CoreFluxDensityView::ANIMATION) {
        frames = core_flux_density_animation_frames(result.fluxDensities.size());
    }
    std::vector<double> values(numberCells, 0);
    double largest = 0;
    for (size_t cell = 0; cell < numberCells; ++cell) {
        switch (view) {
            case CoreFluxDensityView::PEAK:
                values[cell] = result.peakFluxDensities[cell];
                break;
            case CoreFluxDensityView::ALTERNATING_AMPLITUDE:
                values[cell] = result.alternatingFluxDensityAmplitudes[cell];
                break;
            case CoreFluxDensityView::ANIMATION:
                values[cell] = result.peakFluxDensities[cell];
                break;
            case CoreFluxDensityView::VOLUMETRIC_LOSSES:
                values[cell] = lossMap->volumetricLosses[cell];
                break;
        }
        if (std::isnan(values[cell])) {
            throw InvalidInputException(ErrorCode::CALCULATION_INVALID_RESULT, "Core flux density to paint has a NaN value");
        }
        largest = std::max(largest, values[cell]);
    }
    // The scale spans the map's own range, so its structure shows whatever the flux level.
    double smallest = values.empty() ? 0.0 : *std::min_element(values.begin(), values.end());
    double minimumValue = settings.get_painter_minimum_value_colorbar().value_or(smallest);
    double maximumValue = settings.get_painter_maximum_value_colorbar().value_or(largest);
    if (!(maximumValue > minimumValue)) {
        // A uniform map: a span of 0.1 % around its one value, so every cell takes the palette's low end.
        maximumValue = minimumValue + std::max(1e-3 * std::abs(minimumValue), 1e-9);
    }
    auto colorOf = [&](double value) {
        uint32_t color = get_uint_color_from_palette((value - minimumValue) / (maximumValue - minimumValue), palette);
        std::stringstream stream;
        stream << "#" << std::hex << std::setw(6) << std::setfill('0') << color;
        return stream.str();
    };
    auto milliTesla = [losses](double value) {
        std::stringstream stream;
        if (losses) {
            stream << std::fixed << std::setprecision(0) << value / 1000 << " kW/m3";
        }
        else {
            stream << std::fixed << std::setprecision(0) << value * 1000 << " mT";
        }
        return stream.str();
    };

    // The Painter draws a symmetric two-piece set from its main column's axis out, and its -x half too when the
    // winding windows are per column or the whole section is drawn (real winding, or painterWholeSection, ABT #2747): the
    // map's cells are that +x half, mirrored here.
    auto family = core.get_shape_family();
    bool toroid = family == CoreShapeFamily::T;
    const bool drawnWhole = family == CoreShapeFamily::U || family == CoreShapeFamily::UR || family == CoreShapeFamily::UT ||
                            family == CoreShapeFamily::C || family == CoreShapeFamily::UI || family == CoreShapeFamily::DRUM_PLATE;
    bool mirror = !toroid && !drawnWhole &&
                  (core.get_processed_description()->get_winding_windows().size() > 1 || draws_whole_section());

    auto group = _root.add_child<SVG::Group>();
    auto saturatedGroup = _root.add_child<SVG::Group>();
    std::string saturatedClass = generate_random_string();
    _root.style("." + saturatedClass).set_attr("fill", "none").set_attr("stroke", "#ff0000").set_attr("stroke-width", std::to_string(2e-5 * _scale));
    double minX = std::numeric_limits<double>::max(), maxX = std::numeric_limits<double>::lowest();
    double minY = std::numeric_limits<double>::max(), maxY = std::numeric_limits<double>::lowest();
    for (size_t cell = 0; cell < numberCells; ++cell) {
        for (int side = 0; side < (mirror ? 2 : 1); ++side) {
            std::vector<SVG::Point> points;
            for (const auto& point : result.cells[cell].polygon) {
                double x = side == 0 ? point[0] : -point[0];
                points.push_back(SVG::Point(x, point[1]));
                minX = std::min(minX, x);
                maxX = std::max(maxX, x);
                minY = std::min(minY, point[1]);
                maxY = std::max(maxY, point[1]);
            }
            auto scaled = scale_points(points, 0, _scale);
            auto polygon = group->add_child<SVG::Polygon>(scaled);
            std::string color = colorOf(values[cell]);
            // The stroke in the fill's colour closes the hairline seams between neighbouring cells.
            polygon->set_attr("fill", color).set_attr("stroke", color).set_attr("stroke-width", std::to_string(1e-5 * _scale));
            std::string label = result.cells[cell].region + ": " + milliTesla(values[cell]);
            polygon->add_child<SVG::Title>(escape_xml(label));
            if (view == CoreFluxDensityView::ANIMATION) {
                std::string colors;
                for (size_t frame = 0; frame < frames.size(); ++frame) {
                    colors += (frame == 0 ? "" : ";") + colorOf(std::abs(result.fluxDensities[frames[frame]][cell]));
                }
                auto animate = polygon->add_child<SvgAnimate>();
                animate->set_attr("attributeName", "fill").set_attr("values", colors).set_attr("dur", coreFluxDensityAnimationDuration)
                    .set_attr("repeatCount", "indefinite").set_attr("calcMode", "discrete");
            }
            if (view == CoreFluxDensityView::PEAK && values[cell] >= result.saturationFluxDensity) {
                auto outline = saturatedGroup->add_child<SVG::Polygon>(scaled);
                outline->set_attr("class", saturatedClass);
            }
        }
    }

    if (showColorBar && numberCells > 0) {
        double extentX = maxX - minX;
        double extentY = maxY - minY;
        double barWidth = extentX * 0.06;
        double barHeight = extentY * 0.7;
        double barX = maxX + extentX * 0.12;
        double barY = (maxY + minY) / 2;
        // A toroid's SVG is flipped upside down on export (y up): mirror the bar about its centre so it still reads
        // low at the bottom, and un-mirror each label's glyphs.
        auto barPosition = [&](double y) { return toroid ? 2 * barY - y : y; };
        const size_t numberSteps = 32;
        for (size_t step = 0; step < numberSteps; ++step) {
            double value = minimumValue + (static_cast<double>(step) + 0.5) / numberSteps * (maximumValue - minimumValue);
            double stepHeight = barHeight / numberSteps;
            double stepY = barY - barHeight / 2 + (static_cast<double>(step) + 0.5) * stepHeight;
            std::string cssClassName = generate_random_string();
            _root.style("." + cssClassName).set_attr("fill", colorOf(value)).set_attr("stroke", colorOf(value));
            paint_rectangle(barX, barPosition(stepY), barWidth, stepHeight, cssClassName, group);
        }
        std::string outlineClass = generate_random_string();
        _root.style("." + outlineClass).set_attr("fill", "none").set_attr("stroke", "#000000").set_attr("stroke-width", "1");
        paint_rectangle(barX, barY, barWidth, barHeight, outlineClass, group);
        double fontSize = barHeight * _scale * 0.06;
        auto addText = [&](double x, double y, const std::string& content, const std::string& anchor) {
            double textY = -barPosition(y) * _scale;
            auto* text = _root.add_child<SVG::Text>(x * _scale, textY, escape_xml(content));
            text->set_attr("font-size", std::to_string(fontSize)).set_attr("fill", "#000000").set_attr("text-anchor", anchor);
            if (toroid) {
                text->set_attr("transform", "matrix(1 0 0 -1 0 " + std::to_string(2 * textY) + ")");
            }
        };
        for (double position : {0.0, 0.5, 1.0}) {
            double value = minimumValue + position * (maximumValue - minimumValue);
            addText(barX + barWidth * 0.7, barY - barHeight / 2 + position * barHeight, milliTesla(value), "start");
        }
        if (view != CoreFluxDensityView::ALTERNATING_AMPLITUDE && !losses && result.saturationFluxDensity > minimumValue &&
            result.saturationFluxDensity < maximumValue) {
            double position = (result.saturationFluxDensity - minimumValue) / (maximumValue - minimumValue);
            addText(barX - barWidth * 0.7, barY - barHeight / 2 + position * barHeight, "Bsat", "end");
        }
        // An invisible frame around the bar and its labels: the export's autoscale frames shapes, not text.
        std::string frameClass = generate_random_string();
        _root.style("." + frameClass).set_attr("fill", "none").set_attr("stroke", "none");
        // The loss labels (kW/m3) and the two-line caption run wider than the flux density ones.
        if (losses) {
            paint_rectangle(barX + barWidth * 4.5, barY + barHeight * 0.05, barWidth * 11, barHeight * 1.5, frameClass, group);
        }
        else {
            paint_rectangle(barX + barWidth * 1.5, barY, barWidth * 7, barHeight * 1.35, frameClass, group);
        }
        std::string caption = view == CoreFluxDensityView::ALTERNATING_AMPLITUDE ? "B amplitude" : "|B| peak";
        if (view == CoreFluxDensityView::ANIMATION) {
            caption = "|B| over the period";
        }
        if (losses) {
            std::stringstream stream;
            stream << "total " << std::setprecision(3) << lossMap->coreLosses << " W";
            addText(barX - barWidth / 2, barY + barHeight / 2 + barHeight * 0.16, "core losses", "start");
            addText(barX - barWidth / 2, barY + barHeight / 2 + barHeight * 0.08, stream.str(), "start");
        }
        else {
            addText(barX, barY + barHeight / 2 + barHeight * 0.06, caption, "middle");
        }
    }
}

namespace {
// The sample of largest |B|; of the samples at that |B| (a repeated vertex where H steps), the one of largest |H|.
size_t bh_loop_peak_index(const RoshenDynamicBhLoop& loop) {
    if (loop.magneticFluxDensity.empty() || loop.magneticFluxDensity.size() != loop.magneticFieldStrength.size() ||
        loop.magneticFluxDensity.size() != loop.time.size()) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "B-H plot: the loop has no samples, or not one H and one time per B");
    }
    size_t peak = 0;
    for (size_t index = 1; index < loop.magneticFluxDensity.size(); ++index) {
        double magnitude = std::abs(loop.magneticFluxDensity[index]);
        double peakMagnitude = std::abs(loop.magneticFluxDensity[peak]);
        if (magnitude > peakMagnitude ||
            (magnitude == peakMagnitude && std::abs(loop.magneticFieldStrength[index]) > std::abs(loop.magneticFieldStrength[peak]))) {
            peak = index;
        }
    }
    return peak;
}

// A value with `significant` significant digits, fixed notation.
std::string bh_format_significant(double value, int significant) {
    if (!std::isfinite(value)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "B-H plot: a value to print is not finite");
    }
    std::stringstream stream;
    int decimals = 0;
    if (value != 0) {
        decimals = std::max(0, significant - 1 - static_cast<int>(std::floor(std::log10(std::abs(value)))));
    }
    stream << std::fixed << std::setprecision(decimals) << value;
    return stream.str();
}

// Ticks at 1, 2 or 5 times a power of ten, about eight across [minimum, maximum].
std::vector<double> nice_ticks(double minimum, double maximum, double& step) {
    double rawStep = (maximum - minimum) / 8;
    double magnitude = std::pow(10, std::floor(std::log10(rawStep)));
    double normalized = rawStep / magnitude;
    step = (normalized < 1.5 ? 1 : normalized < 3 ? 2 : normalized < 7 ? 5 : 10) * magnitude;
    std::vector<double> ticks;
    for (double tick = std::ceil(minimum / step) * step; tick <= maximum + 1e-9 * step; tick += step) {
        ticks.push_back(std::abs(tick) < 1e-9 * step ? 0.0 : tick);
    }
    return ticks;
}

std::string format_tick(double value, double step) {
    int decimals = std::max(0, -static_cast<int>(std::floor(std::log10(step) + 1e-9)));
    std::stringstream stream;
    stream << std::fixed << std::setprecision(decimals) << value;
    return stream.str();
}

std::string format_attribute(double value) {
    std::stringstream stream;
    stream << std::setprecision(17) << value;
    return stream.str();
}

std::string bh_loop_name(const BhLoopPlotLoop& plotLoop) {
    switch (plotLoop.source) {
        case BhLoopSource::CORE:
            return "Core";
        case BhLoopSource::CORNER_CELL:
            return "Corner";
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT, "B-H plot: unknown loop source");
}

std::string bh_loop_color(BhLoopSource source) {
    switch (source) {
        case BhLoopSource::CORE:
            return "#1f77b4";
        case BhLoopSource::CORNER_CELL:
            return "#d62728";
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT, "B-H plot: unknown loop source");
}

std::string bh_loop_source_attribute(BhLoopSource source) {
    return std::string(magic_enum::enum_name(source));
}

// A frame's instant within a periodic signal sampled from start over one period.
double bh_instant_in_period(double frameTime, double start, double period) {
    double elapsed = frameTime - start;
    if (elapsed < 0 || elapsed > period * (1 + 1e-9)) {
        elapsed -= std::floor(elapsed / period) * period;
    }
    return start + elapsed;
}

// Where a sampled signal is at an instant: the samples' linear interpolation (the last sample past the end). The
// fraction along the step comes back too, for interpolating anything else sampled at the same times.
std::pair<size_t, double> bh_sample_position(const std::vector<double>& time, double instant) {
    size_t upper = std::upper_bound(time.begin(), time.end(), instant) - time.begin();
    if (upper >= time.size()) {
        return {time.size() - 1, 0.0};
    }
    size_t lower = upper == 0 ? 0 : upper - 1;
    double fraction = upper == 0 || time[upper] == time[lower] ? 0.0 : (instant - time[lower]) / (time[upper] - time[lower]);
    return {lower, fraction};
}

double bh_interpolate(const std::vector<double>& values, std::pair<size_t, double> position) {
    auto [lower, fraction] = position;
    if (fraction == 0 || lower + 1 >= values.size()) {
        return values[lower];
    }
    return values[lower] + fraction * (values[lower + 1] - values[lower]);
}
}  // namespace

BhLoopPlot Painter::calculate_bh_loop_plot(Magnetic magnetic, OperatingPoint operatingPoint) {
    auto core = magnetic.get_core();
    const double temperature = operatingPoint.get_conditions().get_ambient_temperature();
    // The map, at the operating point's ambient temperature and frequency (calculate_waveform's own).
    auto waveform = CoreMagneticFluxDensity::calculate_waveform(magnetic, operatingPoint);

    BhLoopPlot plot;
    auto material = core.resolve_material();
    plot.materialName = material.get_name();
    auto shape = core.resolve_shape();
    if (shape.get_name()) {
        plot.shapeName = shape.get_name().value();
    }
    plot.frequency = waveform.frequency;
    plot.temperature = temperature;
    plot.saturationFluxDensity = waveform.saturationFluxDensity;
    plot.majorLoop = CoreLossesRoshenModel::get_major_bh_loop(material, temperature);

    CoreLossesRoshenModel roshen;
    BhLoopPlotLoop coreLoop;
    coreLoop.source = BhLoopSource::CORE;
    coreLoop.loop = roshen.get_dynamic_bh_loop(magnetic, operatingPoint, temperature);
    coreLoop.peakIndex = bh_loop_peak_index(coreLoop.loop);
    plot.loops.push_back(coreLoop);

    // The most loaded (largest peak |B|) cell of each role.
    auto mostLoadedCell = [&](CoreFluxDensityRegionRole role) {
        std::optional<size_t> found;
        for (size_t cell = 0; cell < waveform.cells.size(); ++cell) {
            if (waveform.cells[cell].role != role || waveform.cells[cell].air) {
                continue;
            }
            if (!found || waveform.peakFluxDensities[cell] > waveform.peakFluxDensities[found.value()]) {
                found = cell;
            }
        }
        return found;
    };
    auto addCellLoop = [&](BhLoopSource source, size_t cell) {
        BhLoopPlotLoop cellLoop;
        cellLoop.source = source;
        cellLoop.cellIndex = cell;
        cellLoop.region = waveform.cells[cell].region;
        cellLoop.loop = CoreMagneticFluxDensity::calculate_cell_bh_loop(core, waveform, cell);
        cellLoop.peakIndex = bh_loop_peak_index(cellLoop.loop);
        plot.loops.push_back(cellLoop);
    };
    // A toroid or a rod has no corner.
    auto cornerCell = mostLoadedCell(CoreFluxDensityRegionRole::CORNER);
    if (cornerCell) {
        addCellLoop(BhLoopSource::CORNER_CELL, cornerCell.value());
    }

    for (size_t frame : core_flux_density_animation_frames(waveform.fluxDensities.size())) {
        plot.frameTimes.push_back(waveform.time[frame]);
    }

    const auto& excitation = operatingPoint.get_excitations_per_winding()[0];
    if (!excitation.get_current()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "B-H plot: the first winding's excitation has no current");
    }
    auto standardized = Inputs::standardize_waveform(excitation.get_current().value(), excitation.get_frequency());
    if (!standardized.get_waveform() || !standardized.get_waveform()->get_time()) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "B-H plot: the first winding's current has no sampled waveform");
    }
    plot.currentTime = standardized.get_waveform()->get_time().value();
    plot.current = standardized.get_waveform()->get_data();
    if (plot.currentTime.size() != plot.current.size() || plot.current.size() < 2) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "B-H plot: the first winding's current waveform has no time for every sample");
    }
    plot.currentWindingName = magnetic.get_coil().get_functional_description()[0].get_name();
    return plot;
}

void Painter::paint_bh_loop(Magnetic magnetic, OperatingPoint operatingPoint) {
    paint_bh_loop(calculate_bh_loop_plot(magnetic, operatingPoint));
}

void Painter::paint_bh_loop(const BhLoopPlot& plot) {
    paint_bh_loop_graph(plot, false);
}

void Painter::paint_bh_loop_animation(Magnetic magnetic, OperatingPoint operatingPoint) {
    paint_bh_loop_animation(calculate_bh_loop_plot(magnetic, operatingPoint));
}

void Painter::paint_bh_loop_animation(const BhLoopPlot& plot) {
    paint_bh_loop_graph(plot, true);
}

void Painter::paint_bh_waveform_animation(Magnetic magnetic, OperatingPoint operatingPoint) {
    paint_bh_waveform_animation(calculate_bh_loop_plot(magnetic, operatingPoint));
}

void Painter::paint_bh_waveform_animation(const BhLoopPlot& plot) {
    if (plot.loops.empty() || plot.frameTimes.empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "B-H waveform plot: no loop or no animation frames");
    }
    if (plot.current.size() < 2 || plot.currentTime.size() != plot.current.size()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "B-H waveform plot: the plot has no current waveform");
    }
    // The canvas, as paint_bh_loop's: two panels sharing the time axis (current above, B below) and the legend to the right.
    const double plotLeft = 90;
    const double plotTop = 20;
    const double plotWidth = 620;
    const double panelHeight = 230;
    const double panelGap = 40;
    const double legendLeft = plotLeft + plotWidth + 30;
    const double lineHeight = 34;
    const double width = legendLeft + 260;
    const double height = plotTop + 2 * panelHeight + panelGap + 70;
    const double milli = 1000;
    const double micro = 1e6;

    _root = SVG::SVG();
    _frameFixedByPlot = true;
    _coreFamily = std::nullopt;
    _root.set_attr("width", std::to_string(static_cast<int>(width)));
    _root.set_attr("height", std::to_string(static_cast<int>(height)));
    _root.set_attr("viewBox", "0 0 " + std::to_string(static_cast<int>(width)) + " " + std::to_string(static_cast<int>(height)));

    auto addText = [&](SVG::Element* parent, double x, double y, const std::string& content, double fontSize, const std::string& color,
                       const std::string& anchor) {
        auto* text = parent->add_child<SVG::Text>(x, y, escape_xml(content));
        text->set_attr("font-size", bh_format_significant(fontSize, 3)).set_attr("fill", color).set_attr("text-anchor", anchor);
        return text;
    };
    auto addLine = [&](SVG::Element* parent, double x1, double y1, double x2, double y2, const std::string& color, double strokeWidth) {
        // SVG::Line takes (x1, x2, y1, y2).
        auto* line = parent->add_child<SVG::Line>(x1, x2, y1, y2);
        line->set_attr("stroke", color).set_attr("stroke-width", bh_format_significant(strokeWidth, 3));
        return line;
    };

    // One period from the core loop's start, the instants the B-H loop's dots are at.
    const auto& coreLoop = plot.loops[0].loop;
    const double period = 1 / coreLoop.frequency;
    const double start = coreLoop.time.front();
    auto toX = [&](double time) { return plotLeft + (time - start) / period * plotWidth; };

    struct Signal {
        std::string attribute;
        std::string color;
        const std::vector<double>* time;
        const std::vector<double>* values;
        double scale;
    };
    struct Panel {
        double top;
        std::string label;
        std::vector<Signal> signals;
    };
    std::vector<Panel> panels(2);
    panels[0].top = plotTop;
    panels[0].label = "i (A)";
    panels[0].signals.push_back({"CURRENT", "#444444", &plot.currentTime, &plot.current, 1.0});
    panels[1].top = plotTop + panelHeight + panelGap;
    panels[1].label = "B (mT)";
    for (const auto& plotLoop : plot.loops) {
        panels[1].signals.push_back({bh_loop_source_attribute(plotLoop.source), bh_loop_color(plotLoop.source), &plotLoop.loop.time,
                                     &plotLoop.loop.magneticFluxDensity, milli});
    }

    double stepTime;
    auto ticksTime = nice_ticks(0, period * micro, stepTime);
    for (const auto& panel : panels) {
        double minimum = std::numeric_limits<double>::max(), maximum = std::numeric_limits<double>::lowest();
        for (const auto& signal : panel.signals) {
            for (double value : *signal.values) {
                minimum = std::min(minimum, value * signal.scale);
                maximum = std::max(maximum, value * signal.scale);
            }
        }
        if (!(maximum > minimum)) {
            // A constant signal: a band around it, so it is drawn mid-panel.
            double pad = std::max(std::abs(maximum) * 0.1, 1e-9);
            minimum -= pad;
            maximum += pad;
        }
        double span = maximum - minimum;
        minimum -= 0.08 * span;
        maximum += 0.08 * span;
        auto toY = [&](double value) { return panel.top + panelHeight - (value - minimum) / (maximum - minimum) * panelHeight; };

        auto* grid = _root.add_child<SVG::Group>();
        double stepValue;
        for (double tick : nice_ticks(minimum, maximum, stepValue)) {
            double y = toY(tick);
            addLine(grid, plotLeft, y, plotLeft + plotWidth, y, tick == 0 ? "#9a9a9a" : "#e4e4e4", 1);
            addLine(grid, plotLeft - 6, y, plotLeft, y, "#444444", 1);
            addText(grid, plotLeft - 10, y + 5, format_tick(tick, stepValue), 16, "#333333", "end");
        }
        bool bottomPanel = &panel == &panels.back();
        for (double tick : ticksTime) {
            double x = toX(start + tick / micro);
            addLine(grid, x, panel.top, x, panel.top + panelHeight, "#e4e4e4", 1);
            if (bottomPanel) {
                addLine(grid, x, panel.top + panelHeight, x, panel.top + panelHeight + 6, "#444444", 1);
                addText(grid, x, panel.top + panelHeight + 24, format_tick(tick, stepTime), 16, "#333333", "middle");
            }
        }
        auto* frame = _root.add_child<SVG::Rect>(plotLeft, panel.top, plotWidth, panelHeight);
        frame->set_attr("fill", "none").set_attr("stroke", "#444444").set_attr("stroke-width", "1.2");
        auto* yLabel = addText(&_root, 0, 0, panel.label, 18, "#222222", "middle");
        yLabel->set_attr("transform", "translate(" + bh_format_significant(plotLeft - 62, 4) + " " +
                                          bh_format_significant(panel.top + panelHeight / 2, 4) + ") rotate(-90)");

        for (const auto& signal : panel.signals) {
            const auto& time = *signal.time;
            const auto& values = *signal.values;
            // The signal over one period from start, as the frames read it.
            std::stringstream d;
            d << std::fixed << std::setprecision(2);
            const size_t numberPoints = 400;
            for (size_t index = 0; index <= numberPoints; ++index) {
                double instant = start + period * static_cast<double>(index) / numberPoints;
                double value = bh_interpolate(values, bh_sample_position(time, bh_instant_in_period(instant, time.front(), period)));
                d << (index == 0 ? "M " : " L ") << toX(instant) << " " << toY(value * signal.scale);
            }
            auto* path = _root.add_child<SVG::Path>();
            path->set_attr("d", d.str()).set_attr("fill", "none").set_attr("stroke", signal.color).set_attr("stroke-width", "2.2")
                .set_attr("stroke-linejoin", "round").set_attr("class", "bh_waveform").set_attr("data-signal", signal.attribute);

            std::string positionsX, positionsY, values_;
            for (size_t frameIndex = 0; frameIndex < plot.frameTimes.size(); ++frameIndex) {
                double instant = bh_instant_in_period(plot.frameTimes[frameIndex], start, period);
                double value = bh_interpolate(values, bh_sample_position(time, bh_instant_in_period(instant, time.front(), period)));
                std::string separator = frameIndex == 0 ? "" : ";";
                positionsX += separator + bh_format_significant(toX(instant), 6);
                positionsY += separator + bh_format_significant(toY(value * signal.scale), 6);
                values_ += separator + format_attribute(value);
            }
            auto* dot = _root.add_child<SVG::Circle>(toX(start), toY(values.front() * signal.scale), 6);
            dot->set_attr("fill", signal.color).set_attr("stroke", "#ffffff").set_attr("stroke-width", "1.5").set_attr("class", "bh_waveform_dot")
                .set_attr("data-signal", signal.attribute).set_attr("data-values", values_);
            const std::vector<std::pair<std::string, std::string>> dotAnimations{{"cx", positionsX}, {"cy", positionsY}};
            for (const auto& [attribute, animationValues] : dotAnimations) {
                auto* animation = dot->add_child<SvgAnimate>();
                animation->set_attr("attributeName", attribute).set_attr("values", animationValues).set_attr("dur", coreFluxDensityAnimationDuration)
                    .set_attr("repeatCount", "indefinite").set_attr("calcMode", "discrete");
            }
        }
    }
    addText(&_root, plotLeft + plotWidth / 2, height - 14, "t (\xC2\xB5s)", 18, "#222222", "middle");

    auto* legend = _root.add_child<SVG::Group>();
    double y = plotTop + 20;
    auto addEntry = [&](const std::string& color, const std::string& label) {
        addLine(legend, legendLeft, y - 6, legendLeft + 34, y - 6, color, 3);
        addText(legend, legendLeft + 44, y, label, 16, "#222222", "start");
        y += lineHeight;
    };
    addEntry("#444444", "Current, " + plot.currentWindingName);
    for (const auto& plotLoop : plot.loops) {
        addEntry(bh_loop_color(plotLoop.source), "B, " + bh_loop_name(plotLoop));
    }
}

void Painter::paint_bh_loop_graph(const BhLoopPlot& plot, bool animated) {
    if (plot.loops.empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "B-H plot: no loop to draw");
    }
    if (animated && plot.frameTimes.empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "B-H plot: the animation has no frames");
    }
    // The canvas, in pixels: the plot area and, to its right, the legend (as the field plots' colour bar).
    const double plotLeft = 90;
    const double plotTop = 20;
    const double plotWidth = 620;
    const double plotHeight = 540;
    const double legendLeft = plotLeft + plotWidth + 30;
    const double lineHeight = 34;
    const double width = legendLeft + 260;
    const double height = plotTop + plotHeight + 70;
    const double milli = 1000;

    _root = SVG::SVG();
    _frameFixedByPlot = true;
    _coreFamily = std::nullopt;
    _root.set_attr("width", std::to_string(static_cast<int>(width)));
    _root.set_attr("height", std::to_string(static_cast<int>(height)));
    _root.set_attr("viewBox", "0 0 " + std::to_string(static_cast<int>(width)) + " " + std::to_string(static_cast<int>(height)));

    // The axes span every loop and the origin in H, and B_sat either way in B.
    double minimumH = 0, maximumH = 0;
    double minimumB = -plot.saturationFluxDensity, maximumB = plot.saturationFluxDensity;
    for (const auto& plotLoop : plot.loops) {
        for (double value : plotLoop.loop.magneticFieldStrength) {
            minimumH = std::min(minimumH, value);
            maximumH = std::max(maximumH, value);
        }
        for (double value : plotLoop.loop.magneticFluxDensity) {
            minimumB = std::min(minimumB, value);
            maximumB = std::max(maximumB, value);
        }
    }
    if (!(maximumH > minimumH) || !(maximumB > minimumB)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "B-H plot: the loops span no field strength or flux density");
    }
    double spanH = maximumH - minimumH;
    double spanB = maximumB - minimumB;
    minimumH -= 0.06 * spanH;
    maximumH += 0.06 * spanH;
    minimumB -= 0.05 * spanB;
    maximumB += 0.05 * spanB;
    auto toX = [&](double fieldStrength) { return plotLeft + (fieldStrength - minimumH) / (maximumH - minimumH) * plotWidth; };
    auto toY = [&](double fluxDensity) { return plotTop + plotHeight - (fluxDensity - minimumB) / (maximumB - minimumB) * plotHeight; };
    auto addText = [&](SVG::Element* parent, double x, double y, const std::string& content, double fontSize, const std::string& color,
                       const std::string& anchor) {
        auto* text = parent->add_child<SVG::Text>(x, y, escape_xml(content));
        text->set_attr("font-size", bh_format_significant(fontSize, 3)).set_attr("fill", color).set_attr("text-anchor", anchor);
        return text;
    };
    auto addLine = [&](SVG::Element* parent, double x1, double y1, double x2, double y2, const std::string& color, double strokeWidth) {
        // SVG::Line takes (x1, x2, y1, y2).
        auto* line = parent->add_child<SVG::Line>(x1, x2, y1, y2);
        line->set_attr("stroke", color).set_attr("stroke-width", bh_format_significant(strokeWidth, 3));
        return line;
    };
    auto pathData = [&](const std::vector<double>& fieldStrength, const std::vector<double>& fluxDensity) {
        std::stringstream stream;
        stream << std::fixed << std::setprecision(2);
        for (size_t index = 0; index < fieldStrength.size(); ++index) {
            stream << (index == 0 ? "M " : " L ") << toX(fieldStrength[index]) << " " << toY(fluxDensity[index]);
        }
        return stream.str();
    };

    // Grid, ticks and their labels.
    double stepH, stepB;
    auto ticksH = nice_ticks(minimumH, maximumH, stepH);
    auto ticksB = nice_ticks(minimumB * milli, maximumB * milli, stepB);
    auto* grid = _root.add_child<SVG::Group>();
    for (double tick : ticksH) {
        double x = toX(tick);
        addLine(grid, x, plotTop, x, plotTop + plotHeight, tick == 0 ? "#9a9a9a" : "#e4e4e4", 1);
        addLine(grid, x, plotTop + plotHeight, x, plotTop + plotHeight + 6, "#444444", 1);
        addText(grid, x, plotTop + plotHeight + 24, format_tick(tick, stepH), 16, "#333333", "middle");
    }
    for (double tick : ticksB) {
        double y = toY(tick / milli);
        addLine(grid, plotLeft, y, plotLeft + plotWidth, y, tick == 0 ? "#9a9a9a" : "#e4e4e4", 1);
        addLine(grid, plotLeft - 6, y, plotLeft, y, "#444444", 1);
        addText(grid, plotLeft - 10, y + 5, format_tick(tick, stepB), 16, "#333333", "end");
    }
    auto* frame = _root.add_child<SVG::Rect>(plotLeft, plotTop, plotWidth, plotHeight);
    frame->set_attr("fill", "none").set_attr("stroke", "#444444").set_attr("stroke-width", "1.2");
    addText(&_root, plotLeft + plotWidth / 2, plotTop + plotHeight + 56, "H (A/m)", 18, "#222222", "middle");
    auto* yLabel = addText(&_root, 0, 0, "B (mT)", 18, "#222222", "middle");
    yLabel->set_attr("transform", "translate(" + bh_format_significant(plotLeft - 62, 4) + " " + bh_format_significant(plotTop + plotHeight / 2, 4) +
                                      ") rotate(-90)");

    // Everything on the axes is clipped to the plot area: the major loop runs far past the operating loops.
    std::string clipId = "bhPlotArea" + generate_random_string();
    auto* definitions = _root.add_child<SvgTaggedElement>("defs");
    auto* clipPath = definitions->add_child<SvgTaggedElement>("clipPath");
    clipPath->set_attr("id", clipId);
    clipPath->add_child<SVG::Rect>(plotLeft, plotTop, plotWidth, plotHeight);
    auto* plotArea = _root.add_child<SVG::Group>();
    plotArea->set_attr("clip-path", "url(#" + clipId + ")");

    // The static major loop, both branches, only where it is on the axes (its grid runs to +-Hs in 0.1 A/m steps).
    {
        const auto& fieldStrength = plot.majorLoop.magneticFieldStrength;
        double reach = 0.05 * (maximumH - minimumH);
        std::vector<size_t> visible;
        for (size_t index = 0; index < fieldStrength.size(); ++index) {
            if (fieldStrength[index] >= minimumH - reach && fieldStrength[index] <= maximumH + reach) {
                visible.push_back(index);
            }
        }
        const size_t maximumPoints = 1500;
        size_t stride = std::max<size_t>(1, visible.size() / maximumPoints);
        for (const auto* branch : {&plot.majorLoop.upperMagneticFluxDensity, &plot.majorLoop.lowerMagneticFluxDensity}) {
            std::vector<double> branchH, branchB;
            for (size_t position = 0; position < visible.size(); position += stride) {
                branchH.push_back(fieldStrength[visible[position]]);
                branchB.push_back((*branch)[visible[position]]);
            }
            if (!visible.empty() && (visible.size() - 1) % stride != 0) {
                branchH.push_back(fieldStrength[visible.back()]);
                branchB.push_back((*branch)[visible.back()]);
            }
            if (branchH.size() < 2) {
                continue;
            }
            auto* path = plotArea->add_child<SVG::Path>();
            path->set_attr("d", pathData(branchH, branchB)).set_attr("fill", "none").set_attr("stroke", "#8c8c8c")
                .set_attr("stroke-width", "1.4").set_attr("stroke-dasharray", "6 4").set_attr("class", "bh_major_loop");
        }
    }

    // B_sat at the operating temperature, either way.
    const std::string saturationColor = "#ff7f0e";
    for (double sign : {1.0, -1.0}) {
        double y = toY(sign * plot.saturationFluxDensity);
        auto* line = addLine(plotArea, plotLeft, y, plotLeft + plotWidth, y, saturationColor, 1.6);
        line->set_attr("stroke-dasharray", "10 5").set_attr("class", "bh_saturation");
        line->set_attr("data-saturation-flux-density", format_attribute(sign * plot.saturationFluxDensity));
    }

    // The loops: the core's last, on top.
    std::vector<size_t> drawingOrder;
    for (size_t loopIndex = plot.loops.size(); loopIndex-- > 0;) {
        drawingOrder.push_back(loopIndex);
    }
    for (size_t loopIndex : drawingOrder) {
        const auto& plotLoop = plot.loops[loopIndex];
        const auto& loop = plotLoop.loop;
        std::string color = bh_loop_color(plotLoop.source);
        bool isCore = plotLoop.source == BhLoopSource::CORE;
        std::string d = pathData(loop.magneticFieldStrength, loop.magneticFluxDensity);
        auto* path = plotArea->add_child<SVG::Path>();
        path->set_attr("d", d).set_attr("fill", "none").set_attr("stroke", color).set_attr("stroke-width", isCore ? "2.4" : "1.8")
            .set_attr("stroke-linejoin", "round").set_attr("class", "bh_loop").set_attr("data-source", bh_loop_source_attribute(plotLoop.source));
        if (animated) {
            // The full loop faint, and its trace drawing itself over the period.
            path->set_attr("opacity", "0.22");
            std::vector<double> arcLength(loop.time.size(), 0);
            for (size_t index = 1; index < loop.time.size(); ++index) {
                arcLength[index] = arcLength[index - 1] + std::hypot(toX(loop.magneticFieldStrength[index]) - toX(loop.magneticFieldStrength[index - 1]),
                                                                     toY(loop.magneticFluxDensity[index]) - toY(loop.magneticFluxDensity[index - 1]));
            }
            if (!(arcLength.back() > 0)) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "B-H plot: a loop has no length to animate");
            }
            const double period = 1 / loop.frequency;
            const double start = loop.time.front();
            std::string offsets, positionsX, positionsY;
            for (size_t frameIndex = 0; frameIndex < plot.frameTimes.size(); ++frameIndex) {
                // The frame's instant within this loop's period (both are periodic; the loop starts at its excitation's t0).
                auto position = bh_sample_position(loop.time, bh_instant_in_period(plot.frameTimes[frameIndex], start, period));
                double fieldStrength = bh_interpolate(loop.magneticFieldStrength, position);
                double fluxDensity = bh_interpolate(loop.magneticFluxDensity, position);
                double length = bh_interpolate(arcLength, position);
                std::string separator = frameIndex == 0 ? "" : ";";
                offsets += separator + bh_format_significant(1 - length / arcLength.back(), 4);
                positionsX += separator + bh_format_significant(toX(fieldStrength), 6);
                positionsY += separator + bh_format_significant(toY(fluxDensity), 6);
            }
            auto* trace = plotArea->add_child<SVG::Path>();
            trace->set_attr("d", d).set_attr("fill", "none").set_attr("stroke", color).set_attr("stroke-width", isCore ? "2.6" : "2")
                .set_attr("stroke-linejoin", "round").set_attr("pathLength", "1").set_attr("stroke-dasharray", "1 1")
                .set_attr("stroke-dashoffset", "1").set_attr("class", "bh_trace").set_attr("data-source", bh_loop_source_attribute(plotLoop.source));
            auto* traceAnimation = trace->add_child<SvgAnimate>();
            traceAnimation->set_attr("attributeName", "stroke-dashoffset").set_attr("values", offsets)
                .set_attr("dur", coreFluxDensityAnimationDuration).set_attr("repeatCount", "indefinite").set_attr("calcMode", "discrete");
            auto* dot = plotArea->add_child<SVG::Circle>(toX(loop.magneticFieldStrength.front()), toY(loop.magneticFluxDensity.front()), isCore ? 6.5 : 5.5);
            dot->set_attr("fill", color).set_attr("stroke", "#ffffff").set_attr("stroke-width", "1.5").set_attr("class", "bh_dot")
                .set_attr("data-source", bh_loop_source_attribute(plotLoop.source));
            const std::vector<std::pair<std::string, std::string>> dotAnimations{{"cx", positionsX}, {"cy", positionsY}};
            for (const auto& [attribute, values] : dotAnimations) {
                auto* animation = dot->add_child<SvgAnimate>();
                animation->set_attr("attributeName", attribute).set_attr("values", values).set_attr("dur", coreFluxDensityAnimationDuration)
                    .set_attr("repeatCount", "indefinite").set_attr("calcMode", "discrete");
            }
        }

        // The peak point and, biased, the DC point.
        double peakH = loop.magneticFieldStrength[plotLoop.peakIndex];
        double peakB = loop.magneticFluxDensity[plotLoop.peakIndex];
        auto* peak = plotArea->add_child<SVG::Circle>(toX(peakH), toY(peakB), isCore ? 5 : 4);
        peak->set_attr("fill", "#ffffff").set_attr("stroke", color).set_attr("stroke-width", "2").set_attr("class", "bh_peak")
            .set_attr("data-source", bh_loop_source_attribute(plotLoop.source)).set_attr("data-field-strength", format_attribute(peakH))
            .set_attr("data-flux-density", format_attribute(peakB));
        bool biased = loop.magneticFluxDensityDcBias != 0;
        if (biased) {
            double x = toX(loop.magneticFieldStrengthDcBias);
            double y = toY(loop.magneticFluxDensityDcBias);
            auto* dcPoint = plotArea->add_child<SVG::Path>();
            std::stringstream cross;
            cross << std::fixed << std::setprecision(2) << "M " << x - 6 << " " << y - 6 << " L " << x + 6 << " " << y + 6 << " M " << x - 6 << " "
                  << y + 6 << " L " << x + 6 << " " << y - 6;
            dcPoint->set_attr("d", cross.str()).set_attr("stroke", color).set_attr("stroke-width", "2.2").set_attr("fill", "none")
                .set_attr("class", "bh_dc_point").set_attr("data-source", bh_loop_source_attribute(plotLoop.source))
                .set_attr("data-field-strength", format_attribute(loop.magneticFieldStrengthDcBias))
                .set_attr("data-flux-density", format_attribute(loop.magneticFluxDensityDcBias));
        }
    }

    // Legend: one line per loop (its name and f * oint H dB, the split in data attributes), the major loop and B_sat.
    auto* legend = _root.add_child<SVG::Group>();
    double y = plotTop + 20;
    auto addEntry = [&](const std::string& color, double strokeWidth, const std::string& dashes, const std::string& label) {
        auto* swatch = addLine(legend, legendLeft, y - 6, legendLeft + 34, y - 6, color, strokeWidth);
        if (!dashes.empty()) {
            swatch->set_attr("stroke-dasharray", dashes);
        }
        auto* text = addText(legend, legendLeft + 44, y, label, 16, "#222222", "start");
        y += lineHeight;
        return text;
    };
    for (const auto& plotLoop : plot.loops) {
        const auto& loop = plotLoop.loop;
        auto* lossText = addEntry(bh_loop_color(plotLoop.source), 3, "",
                                  bh_loop_name(plotLoop) + "  " + bh_format_significant(loop.totalVolumetricLosses / 1000, 3) + " kW/m\xC2\xB3");
        lossText->set_attr("class", "bh_legend_losses").set_attr("data-source", bh_loop_source_attribute(plotLoop.source))
            .set_attr("data-total-volumetric-losses", format_attribute(loop.totalVolumetricLosses))
            .set_attr("data-hysteresis-volumetric-losses", format_attribute(loop.hysteresisVolumetricLosses))
            .set_attr("data-eddy-current-volumetric-losses", format_attribute(loop.eddyCurrentVolumetricLosses))
            .set_attr("data-excess-volumetric-losses", format_attribute(loop.excessVolumetricLosses));
    }
    addEntry("#8c8c8c", 1.6, "6 4", plot.materialName + " major loop");
    addEntry(saturationColor, 1.6, "10 5", "Bsat " + bh_format_significant(plot.saturationFluxDensity * milli, 3) + " mT");
}

void Painter::paint_electric_field(OperatingPoint operatingPoint, Magnetic magnetic, size_t harmonicIndex, std::optional<Field> inputField, ElectricFieldVisualizationModel model, ColorPalette colorPalette) {
    set_image_size(magnetic);
    _fieldPointGroup = nullptr;
    double minimumModule = DBL_MAX;
    double maximumModule = 0;
    _fieldPainted = true;
    std::vector<double> modules;
    // settings.set_painter_number_points_x(4);
    // settings.set_painter_number_points_y(4);
    bool logarithmicScale = settings.get_painter_logarithmic_scale();
    
    // Get output unit setting
    ElectricFieldOutputUnit outputUnit = settings.get_electric_field_output_unit();
    
    // For SDF_PHYSICS model, determine if we need to convert from J/m³ to V/m
    // SDF_PHYSICS naturally outputs energy density (J/m³)
    // LEGACY outputs values that were labeled as V/m (though the physics may not be accurate)
    bool needsConversion = (model == ElectricFieldVisualizationModel::SDF_PHYSICS && 
                            outputUnit == ElectricFieldOutputUnit::VOLTS_PER_METER);
    
    // Vacuum permittivity for conversion: |E| = sqrt(2*u/ε₀)
    constexpr double epsilon0 = 8.854187817e-12;  // F/m

    Field field;
    if (inputField) {
        field = inputField.value();
    }
    else {
        field = calculate_electric_field(operatingPoint, magnetic, harmonicIndex, model);
    }

    auto [pixelXDimension, pixelYDimension] = Painter::get_pixel_dimensions(magnetic);

    for (size_t i = 0; i < field.get_data().size(); ++i) {
        auto datum = field.get_data()[i];
        double rawValue = datum.get_value();
        
        // Convert from J/m³ to V/m if needed
        if (needsConversion && rawValue > 0) {
            rawValue = std::sqrt(2.0 * rawValue / epsilon0);
        }

        double value;
        if (logarithmicScale) {
            value = log10(fabs(rawValue));
        }
        else {
            value = rawValue;
        }
        // Only add finite values
        if (std::isfinite(value)) {
            modules.push_back(value);
        }
    }
    
    // Handle empty or invalid data
    if (modules.empty()) {
        modules.push_back(0.0);
    }
    
    std::sort(modules.begin(), modules.end());
    size_t index05 = static_cast<size_t>(0.02 * (modules.size() - 1));
    size_t index95 = static_cast<size_t>(0.98 * (modules.size() - 1));
    double percentile05Value = modules[index05];
    double percentile95Value = modules[index95];

    if (!settings.get_painter_maximum_value_colorbar().has_value()) {
        maximumModule = percentile95Value;
    }
    if (!settings.get_painter_minimum_value_colorbar().has_value()) {
        minimumModule = percentile05Value;
    }

    if (settings.get_painter_maximum_value_colorbar().has_value()) {
        maximumModule = settings.get_painter_maximum_value_colorbar().value();
    }
    if (settings.get_painter_minimum_value_colorbar().has_value()) {
        minimumModule = settings.get_painter_minimum_value_colorbar().value();
    }
    if (minimumModule == maximumModule) {
        minimumModule = maximumModule - 1;
    }

    auto magneticFieldMinimumColor = settings.get_painter_color_magnetic_field_minimum();
    auto magneticFieldMaximumColor = settings.get_painter_color_magnetic_field_maximum();

    auto windingWindow = magnetic.get_mutable_core().get_winding_window();
    auto core = magnetic.get_core();
    auto family = core.get_shape_family();

    // Paint winding window background with minimum color from palette
    // For rectangular cores, use winding window dimensions
    // For toroidal cores, use the processed core dimensions
    std::string cssClassName = generate_random_string();
    auto bgColor = get_color(minimumModule, maximumModule, magneticFieldMinimumColor, magneticFieldMaximumColor, minimumModule);
    bgColor = std::regex_replace(std::string(bgColor), std::regex("0x"), "#");
    _root.style("." + cssClassName).set_attr("opacity", _opacity).set_attr("fill", bgColor);

    // Determine label based on output unit
    // Both LEGACY and SDF_PHYSICS now output J/m³ (volumetric energy density)
    std::string unitLabel;
    if (outputUnit == ElectricFieldOutputUnit::VOLTS_PER_METER) {
        unitLabel = " V/m";
    } else {
        unitLabel = " J/m^3";
    }

    if (family != MAS::CoreShapeFamily::T) {
        // Rectangular cores - use winding window
        if (windingWindow.get_width() && windingWindow.get_coordinates() && windingWindow.get_height()) {
            auto coords = windingWindow.get_coordinates().value();
            if (coords.size() >= 2) {
                paint_rectangle(coords[0] + windingWindow.get_width().value() / 2, coords[1], windingWindow.get_width().value(), windingWindow.get_height().value(), cssClassName);
            }
        }
    } else {
        // Toroidal cores - paint background using full image size (includes extra space for additional turns)
        // _imageWidth and _imageHeight are already set by set_image_size(magnetic) which includes extraDimension
        // Add 15% margin to ensure background covers the full viewBox even after autoscale adjustments
        double margin = 1.15;
        paint_rectangle(0, 0, _imageWidth * margin, _imageHeight * margin, cssClassName, nullptr, 0, {0, 0}, "0" + unitLabel);
    }

    for (auto datum : field.get_data()) {
        double rawValue = datum.get_value();
        
        // Convert from J/m³ to V/m if needed
        if (needsConversion && rawValue > 0) {
            rawValue = std::sqrt(2.0 * rawValue / epsilon0);
        }
        
        double value;
        if (logarithmicScale) {
            value = log10(fabs(rawValue));
        }
        else {
            value = rawValue;
        }
        auto color = get_color(minimumModule, maximumModule, magneticFieldMinimumColor, magneticFieldMaximumColor, value);

        std::stringstream stream;
        stream << std::scientific << std::setprecision(1) << value;
        std::string label = stream.str() + unitLabel;
        auto& point = datum.get_point();
        if (point.size() >= 2) {
            paint_field_point(point[0], point[1], pixelXDimension, pixelYDimension, color, label);
        }
    }
}

void Painter::paint_wire_losses(Magnetic magnetic, std::optional<Outputs> outputs, std::optional<OperatingPoint> operatingPoint, double temperature) {
    set_image_size(magnetic);
    auto constants = Constants();
    Coil coil = magnetic.get_coil();
    double minimumModule = DBL_MAX;
    double maximumModule = 0;
    std::vector<double> modules;
    std::vector<double> modulesToSort;
    bool logarithmicScale = settings.get_painter_logarithmic_scale();

    if (!outputs && !operatingPoint) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing both outputs and operatingPoint in paint_wire_losses");
    }
    if (!outputs && operatingPoint) {
        WindingLossesOutput windingLossesOutput = WindingLosses().calculate_losses(magnetic, operatingPoint.value(), temperature);
        outputs = Outputs();
        outputs->set_winding_losses(windingLossesOutput);
    }

    // Build a map from turn name to total losses for lookup
    std::map<std::string, double> lossesPerTurnByName;
    if (outputs && outputs->get_winding_losses() && outputs->get_winding_losses()->get_winding_losses_per_turn()) {
        auto windingLossesPerTurn = outputs->get_winding_losses()->get_winding_losses_per_turn().value();
        for (auto windingLossesthisTurn : windingLossesPerTurn) {
            double totalLoss = WindingLosses::get_total_winding_losses(windingLossesthisTurn);
            if (windingLossesthisTurn.get_name().has_value()) {
                lossesPerTurnByName[windingLossesthisTurn.get_name().value()] = totalLoss;
            }
            modules.push_back(totalLoss);
            modulesToSort.push_back(totalLoss);
        }
    }

    if (modulesToSort.empty()) {
        modulesToSort.push_back(0.0);
    }
    std::sort(modulesToSort.begin(), modulesToSort.end());
    size_t index05 = static_cast<size_t>(0.02 * (modulesToSort.size() - 1));
    size_t index95 = static_cast<size_t>(0.98 * (modulesToSort.size() - 1));
    double percentile05Value = modulesToSort[index05];
    double percentile95Value = modulesToSort[index95];

    if (!settings.get_painter_maximum_value_colorbar().has_value()) {
        maximumModule = percentile95Value;
    }
    if (!settings.get_painter_minimum_value_colorbar().has_value()) {
        minimumModule = percentile05Value;
    }

    if (settings.get_painter_maximum_value_colorbar().has_value()) {
        maximumModule = settings.get_painter_maximum_value_colorbar().value();
    }
    if (settings.get_painter_minimum_value_colorbar().has_value()) {
        minimumModule = settings.get_painter_minimum_value_colorbar().value();
    }
    if (minimumModule == maximumModule) {
        minimumModule = maximumModule - 1;
    }

    // Swap min/max colors so low losses are blue (cold) and high losses are red (hot)
    auto windingLossesMaximumColor = settings.get_painter_color_magnetic_field_maximum();
    auto windingLossesMinimumColor = settings.get_painter_color_magnetic_field_minimum();

    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Winding turns not created");
    }

    auto turns = coil.get_turns_description().value();
    auto shapes = _root.add_child<SVG::Group>();

    for (size_t i = 0; i < turns.size(); ++i){
        std::string turnName = turns[i].get_name();
        
        // Look up loss value by turn name only. Positional fallback colored the
        // WRONG turn whenever per-turn losses lacked names or names mismatched.
        double lossValue;
        auto it = lossesPerTurnByName.find(turnName);
        if (it != lossesPerTurnByName.end()) {
            lossValue = it->second;
        } else {
            logEntry("No named winding-loss entry for turn '" + turnName + "', leaving it uncolored", "Painter", 2);
            continue;
        }

        // Check for NaN or invalid loss values and raise exception
        if (!std::isfinite(lossValue)) {
            throw InvalidInputException(ErrorCode::INVALID_LOSS_DATA, "Winding loss for turn '" + turnName + "' is NaN or infinite");
        }
        if (lossValue < 0) {
            throw InvalidInputException(ErrorCode::INVALID_LOSS_DATA, "Winding loss for turn '" + turnName + "' is negative: " + std::to_string(lossValue));
        }

        double value;
        if (logarithmicScale) {
            // For log scale, handle zero or negative values
            if (lossValue <= 0) {
                value = minimumModule;  // Use minimum value for zero/negative losses
            } else {
                value = log10(lossValue);
            }
        }
        else {
            value = lossValue;
        }
        auto color = get_color(minimumModule, maximumModule, windingLossesMinimumColor, windingLossesMaximumColor, value);

        std::stringstream stream;
        stream << std::scientific << std::setprecision(2) << lossValue;
        std::string label = stream.str() + " W";

        if (turns[i].get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND) {
            double xCoordinate = turns[i].get_coordinates()[0];
            double yCoordinate = turns[i].get_coordinates()[1];
            double diameter = turns[i].get_dimensions().value()[0];
            std::string cssClassName = generate_random_string();
            _root.style("." + cssClassName).set_attr("fill", color);
            paint_circle(xCoordinate, yCoordinate, diameter / 2, cssClassName, shapes, 360, 0, {0, 0}, label);
        }
        else {
            if (turns[i].get_dimensions().value()[0] && turns[i].get_dimensions().value()[1]) {
                double xCoordinate = turns[i].get_coordinates()[0];
                double yCoordinate = turns[i].get_coordinates()[1];
                double conductingWidth = turns[i].get_dimensions().value()[0];
                double conductingHeight = turns[i].get_dimensions().value()[1];
                std::string cssClassName = generate_random_string();
                _root.style("." + cssClassName).set_attr("fill", color);
                paint_rectangle(xCoordinate, yCoordinate, conductingWidth, conductingHeight, cssClassName, shapes, 0, {0, 0}, label);
            }
        }

        // Paint additional coordinates if present (e.g., outer half of toroidal turns)
        if (turns[i].get_additional_coordinates()) {
            auto additionalCoords = turns[i].get_additional_coordinates().value();
            std::string additionalLabel = label + " (outer)";

            for (size_t addIdx = 0; addIdx < additionalCoords.size(); ++addIdx) {
                double xCoord = additionalCoords[addIdx][0];
                double yCoord = additionalCoords[addIdx][1];

                if (turns[i].get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND) {
                    double diameter = turns[i].get_dimensions().value()[0];
                    std::string cssClassName = generate_random_string();
                    _root.style("." + cssClassName).set_attr("fill", color);
                    paint_circle(xCoord, yCoord, diameter / 2, cssClassName, shapes, 360, 0, {0, 0}, additionalLabel);
                } else {
                    if (turns[i].get_dimensions().value()[0] && turns[i].get_dimensions().value()[1]) {
                        double conductingWidth = turns[i].get_dimensions().value()[0];
                        double conductingHeight = turns[i].get_dimensions().value()[1];

                        // Get rotation angle if available (for rectangular wires in toroidal cores)
                        double turnAngle = 0;
                        std::vector<double> turnCenter = {xCoord, -yCoord};
                        if (turns[i].get_rotation()) {
                            turnAngle = turns[i].get_rotation().value();
                        }

                        std::string cssClassName = generate_random_string();
                        _root.style("." + cssClassName).set_attr("fill", color);
                        paint_rectangle(xCoord, yCoord, conductingWidth, conductingHeight, cssClassName, shapes, turnAngle, turnCenter, additionalLabel);
                    }
                }
            }
        }
    }
}

namespace {
// The leg whose axis is nearest to x: a coil sits on one side of its leg, and the window is shared at its midline.
size_t nearest_leg(const std::vector<ColumnElement>& columns, double x) {
    size_t nearest = 0;
    for (size_t i = 1; i < columns.size(); ++i) {
        if (std::abs(x - columns[i].get_coordinates()[0]) < std::abs(x - columns[nearest].get_coordinates()[0])) {
            nearest = i;
        }
    }
    return nearest;
}

// The leg each section of a two-leg coil is wound on, as the ring network reads it (TemperatureRing.cpp, readRingCoil):
// the column of the bobbin window the section names, a window without one being the main column's. A turn or tape that
// names no section is on the column of the bobbin's one window; with more windows the network refuses the coil.
struct RingCoilColumns {
    std::map<std::string, size_t> columnOfSection;
    std::optional<size_t> sectionlessColumn;
};

RingCoilColumns ring_coil_columns(const Coil& coil, const Core& core) {
    RingCoilColumns reading;
    const auto& bobbinVariant = coil.get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description()) {
        return reading;
    }
    const auto windows = std::get<Bobbin>(bobbinVariant).get_processed_description()->get_winding_windows();
    auto columnOfWindow = [&](size_t windowIndex) {
        const auto edge = windows[windowIndex].get_column();
        return edge ? static_cast<size_t>(edge.value()) : core.get_main_column_index();
    };
    if (coil.get_sections_description()) {
        const auto sections = coil.get_sections_description().value();
        for (const auto& section : sections) {
            const size_t windowIndex = coil.resolve_section_winding_window_index(section);
            if (windowIndex < windows.size()) {
                reading.columnOfSection[section.get_name()] = columnOfWindow(windowIndex);
            }
        }
    }
    if (windows.size() == 1) {
        reading.sectionlessColumn = columnOfWindow(0);
    }
    return reading;
}

// The leg a turn or tape of a two-leg coil is wound on: its section's, as the network's woundColumnOfSection reads it
// (Temperature.cpp). When the legs differ in width, an item of the wider leg's coil can stand nearer the other leg's
// axis, so the nearest axis is no rule; it stands in only where the network has no answer and refuses the coil.
size_t ring_item_column(const RingCoilColumns& reading, const std::optional<std::string>& section,
                        const std::vector<ColumnElement>& columns, double x) {
    if (section) {
        const auto found = reading.columnOfSection.find(section.value());
        if (found != reading.columnOfSection.end()) {
            return found->second;
        }
    }
    else if (reading.sectionlessColumn) {
        return reading.sectionlessColumn.value();
    }
    return nearest_leg(columns, x);
}

// One wound leg's former on a two-leg core, as the ring network reads it (TemperatureRing.cpp: formerRecord, ringFormer
// and resolveRing). The coil plot places a bobbin list's formers and a lone record's former by the same rule. With one
// record whose windows name both legs it draws the lateral former as the main one reflected across the window's
// midline, which keeps the main tube's gap to the leg's face. Where that record's lateral window does not start at its
// column width from the lateral leg's axis, this takes the leg plus the wall, and the coil plot's tube stands the main
// tube's bore clearance further out; where it does, the coil plot's tube stands (w_main - w_lateral) / 2 nearer the
// axis. The coil plot also draws a zero flange one SVG unit thick.
struct RingFormerOutline {
    size_t column = 0;
    double axisX = 0;
    double halfWidth = 0;           // the tube's outer face from the leg's axis [m]
    double wall = 0;                // the tube's wall: the record's columnThickness [m]
    double flange = 0;              // the record's wallThickness; 0 on a bare tube [m]
    double reach = 0;               // the outline's outer edge from the leg's axis: the flanges', else the tube's [m]
    double bottomY = 0, topY = 0;   // the ends of the leg's bobbin window [m]
};

// The formers of the wound legs whose tube has a wall. A leg is wound when a conduction section names a bobbin window
// on its column. The tube's outer face stands at the record's column width from the leg's axis when the record's window
// starts there, else at the leg plus the record's column wall. The flanges reach a window's width past the tube, cut at
// the window's midline when both legs are wound, as the coil plot draws them.
std::vector<RingFormerOutline> ring_former_outlines(const Coil& coil, const Core& core) {
    std::vector<RingFormerOutline> formers;
    const auto& bobbinVariant = coil.get_bobbin();
    if (!std::holds_alternative<Bobbin>(bobbinVariant) || !std::get<Bobbin>(bobbinVariant).get_processed_description() ||
        !coil.get_sections_description()) {
        return formers;
    }
    // A planar winding on a two-leg core takes the concentric network, which has no former wall: the ring runs only
    // when the first winding's wire is not planar (Temperature.cpp, createThermalNodes and extractWireProperties).
    const auto windings = coil.get_functional_description();
    if (!windings.empty() && std::holds_alternative<Wire>(windings[0].get_wire()) &&
        std::get<Wire>(windings[0].get_wire()).get_type() == WireType::PLANAR) {
        return formers;
    }
    const auto windows = std::get<Bobbin>(bobbinVariant).get_processed_description()->get_winding_windows();
    const auto columns = core.get_processed_description()->get_columns();
    std::map<size_t, size_t> windowOfColumn;
    const auto sections = coil.get_sections_description().value();
    for (const auto& section : sections) {
        if (section.get_type() != ElectricalType::CONDUCTION) continue;
        const size_t windowIndex = coil.resolve_section_winding_window_index(section);
        if (windowIndex >= windows.size()) continue;
        const auto edge = windows[windowIndex].get_column();
        const size_t column = edge ? static_cast<size_t>(edge.value()) : core.get_main_column_index();
        if (column < columns.size()) windowOfColumn.emplace(column, windowIndex);
    }
    for (const auto& [column, windowIndex] : windowOfColumn) {
        // With a bobbin list, the element that owns the merged window; else the one bobbin.
        Bobbin record = std::get<Bobbin>(bobbinVariant);
        size_t localWindow = windowIndex;
        bool isRecordFound = true;
        const auto& list = coil.get_per_column_bobbins();
        if (list && !list->empty()) {
            isRecordFound = false;
            size_t start = 0;
            for (const auto& element : list.value()) {
                Bobbin candidate = std::holds_alternative<Bobbin>(element) ? std::get<Bobbin>(element)
                                                                         : find_bobbin_by_name(std::get<std::string>(element));
                // An element with no processed description has no windows to count, so the record that owns the
                // leg's window is unknown: the leg gets no wall, rather than one read from the wrong record.
                if (!candidate.get_processed_description()) {
                    break;
                }
                const size_t count = candidate.get_processed_description()->get_winding_windows().size();
                if (windowIndex < start + count) {
                    record = candidate;
                    localWindow = windowIndex - start;
                    isRecordFound = true;
                    break;
                }
                start += count;
            }
        }
        if (!isRecordFound) {
            continue;
        }
        const auto processed = record.get_processed_description().value();
        const auto& merged = windows[windowIndex];
        if (processed.get_column_thickness() <= 0 || localWindow >= processed.get_winding_windows().size() ||
            !merged.get_coordinates() || !merged.get_width() || !merged.get_height()) {
            continue;
        }
        const auto window = processed.get_winding_windows()[localWindow];
        RingFormerOutline former;
        former.column = column;
        former.axisX = columns[column].get_coordinates()[0];
        former.wall = processed.get_column_thickness();
        const double columnWidth = processed.get_column_width().value_or(processed.get_column_depth());
        const bool isRecordFormer = window.get_coordinates() && window.get_width() &&
            std::abs(std::abs(window.get_coordinates().value()[0] - former.axisX) - window.get_width().value() / 2.0 - columnWidth) <= 1e-6;
        former.halfWidth = isRecordFormer ? columnWidth : columns[column].get_width() / 2.0 + former.wall;
        former.flange = processed.get_wall_thickness();
        former.reach = former.flange > 0 ? former.halfWidth + merged.get_width().value() : former.halfWidth;
        former.bottomY = merged.get_coordinates().value()[1] - merged.get_height().value() / 2.0;
        former.topY = merged.get_coordinates().value()[1] + merged.get_height().value() / 2.0;
        formers.push_back(former);
    }
    if (windowOfColumn.size() == 2 && columns.size() == 2) {
        const size_t lower = columns[0].get_coordinates()[0] <= columns[1].get_coordinates()[0] ? 0 : 1;
        const double nearFace = columns[lower].get_coordinates()[0] + columns[lower].get_width() / 2.0;
        const double farFace = columns[1 - lower].get_coordinates()[0] - columns[1 - lower].get_width() / 2.0;
        const double midline = (nearFace + farFace) / 2.0;
        for (auto& former : formers) {
            former.reach = std::max(former.halfWidth, std::min(former.reach, std::abs(midline - former.axisX)));
        }
    }
    return formers;
}

// The former's section on one side of its leg (side +1: +x, -1: -x): the tube's wall from the bore to its outer face
// over the window, with a flange at each end of the window.
std::vector<SVG::Point> ring_former_section(const RingFormerOutline& former, double side) {
    const double bore = former.halfWidth - former.wall;
    auto at = [&](double fromAxis, double y) { return SVG::Point(former.axisX + side * fromAxis, y); };
    if (former.flange <= 0) {
        return {at(bore, former.topY), at(former.halfWidth, former.topY), at(former.halfWidth, former.bottomY),
                at(bore, former.bottomY)};
    }
    return {at(bore, former.topY + former.flange), at(former.reach, former.topY + former.flange),
            at(former.reach, former.topY), at(former.halfWidth, former.topY),
            at(former.halfWidth, former.bottomY), at(former.reach, former.bottomY),
            at(former.reach, former.bottomY - former.flange), at(bore, former.bottomY - former.flange)};
}

// The items of one leg's coil that face its former with nothing between them and the leg: the turns and tapes that no
// other item of that coil hides from the leg over their whole height. They need not touch the former; the network
// charges the air between them and it. The ring network joins exactly these items to the leg through the wall
// (Temperature.cpp, createRingCoilToLegConnections and unshadowedShares). The painter does not see the network, so it
// builds the items from the coil as the network builds its turn and tape nodes, and returns the names the network gives
// them: a turn's own name, a tape's "L_<index>".
std::vector<std::string> ring_first_layer_items(Coil& coil, const RingCoilColumns& reading, const std::vector<ColumnElement>& columns,
                                                size_t column) {
    struct Item {
        double inner, bottom, top;   // the face toward the leg, from the leg's axis, and the height span [m]
        std::string node;            // the network's name for it
    };
    const double axisX = columns[column].get_coordinates()[0];
    // The window lies on the +x side of the leg at lower x and on the -x side of the other (TemperatureRing.cpp,
    // resolveRing: RingLeg::sign); an item's face toward the leg is measured outward from the axis on that side
    // (Temperature.cpp, itemsOfLeg).
    const size_t lowerLeg = columns.size() == 2 && columns[1].get_coordinates()[0] < columns[0].get_coordinates()[0] ? 1 : 0;
    const double sign = column == lowerLeg ? 1.0 : -1.0;
    std::vector<Item> items;
    auto add = [&](double x, double y, double width, double height, const std::string& node) {
        const double inner = sign > 0 ? (x - width / 2.0) - axisX : axisX - (x + width / 2.0);
        items.push_back({inner, y - height / 2.0, y + height / 2.0, node});
    };
    // Tapes first, then turns: the network builds its nodes in that order (createThermalNodes), so two items at the same
    // distance from the leg enter the sort below in the order the network's own sort starts from.
    if (coil.get_layers_description()) {
        // The tapes as createInsulationLayerNodes builds them (Temperature.cpp). Its index counts every insulation layer
        // that has two coordinates and two dimensions, the ones it then drops among them.
        size_t tapeIndex = 0;
        const auto layersDescription = coil.get_layers_description().value();
        for (const auto& layer : layersDescription) {
            if (layer.get_type() != ElectricalType::INSULATION || layer.get_coordinates().size() < 2 ||
                layer.get_dimensions().size() < 2) {
                continue;
            }
            const std::string node = "L_" + std::to_string(tapeIndex++);
            double x = layer.get_coordinates()[0], y = layer.get_coordinates()[1];
            double width = layer.get_dimensions()[0], height = layer.get_dimensions()[1];
            // A layer drawn under 1e-9 m thick is the winder's marker between touching layers, not a tape. The network
            // drops it unless the coil states a thickness for it, so it hides nothing from the leg. A Cartesian
            // CONTIGUOUS layer lies across the window and is drawn [radial span, thickness]; any other is drawn
            // [thickness, height]. This is the rule of isCartesianLayerAcrossWindow in Temperature.cpp.
            const auto coordinateSystem = layer.get_coordinate_system();
            const bool isAcrossWindow = (!coordinateSystem || coordinateSystem.value() == MAS::CoordinateSystem::CARTESIAN) &&
                                        layer.get_orientation() == WindingOrientation::CONTIGUOUS;
            double& drawnThickness = isAcrossWindow ? height : width;
            if (drawnThickness < 1e-9) {
                const double statedThickness = coil.get_insulation_layer_thickness(layer);
                if (!(statedThickness > 1e-9)) {
                    continue;
                }
                drawnThickness = statedThickness;
            }
            if (coordinateSystem && coordinateSystem.value() == MAS::CoordinateSystem::POLAR) {
                // The network turns a polar layer on a core that is not a toroid into a Cartesian one: the radius and
                // angle become x and y, and the angular span in millidegrees becomes the arc at that radius.
                const double radius = x;
                const double angle = y * std::numbers::pi / 180.0;
                x = radius * std::cos(angle);
                y = radius * std::sin(angle);
                height = radius * (height / 1000.0 * std::numbers::pi / 180.0);
            }
            if (ring_item_column(reading, layer.get_section(), columns, x) != column) {
                continue;
            }
            add(x, y, width, height, node);
        }
    }
    if (coil.get_turns_description()) {
        const auto turnsDescription = coil.get_turns_description().value();
        for (const auto& turn : turnsDescription) {
            if (turn.get_coordinates().size() < 2 || !turn.get_dimensions() || turn.get_dimensions()->empty() ||
                ring_item_column(reading, turn.get_section(), columns, turn.get_coordinates()[0]) != column) {
                continue;
            }
            const auto dimensions = turn.get_dimensions().value();
            add(turn.get_coordinates()[0], turn.get_coordinates()[1], dimensions[0], dimensions.size() >= 2 ? dimensions[1] : dimensions[0],
                turn.get_name());
        }
    }
    // Two items whose faces stand at the same distance from the leg and whose heights overlap can still come out in
    // another order than the network's: its sort (unshadowedShares, Temperature.cpp) is not stable, so which of them
    // hides the other is not fixed there. Such items overlap each other.
    std::stable_sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.inner < b.inner; });
    const double tolerance = 1e-7;   // m: the network's kEnclosureGeometryTolerance
    std::vector<std::pair<double, double>> hidden;   // disjoint height spans already hidden from the leg
    std::vector<std::string> firstLayer;
    for (const auto& item : items) {
        if (item.top <= item.bottom) {
            continue;   // unshadowedShares gives an item with no height no share, and lets it hide nothing
        }
        double hiddenHeight = 0;
        for (const auto& [low, high] : hidden) {
            hiddenHeight += std::max(0.0, std::min(high, item.top) - std::max(low, item.bottom));
        }
        if (item.top - item.bottom - hiddenHeight > tolerance) {
            firstLayer.push_back(item.node);
        }
        double low = item.bottom, high = item.top;
        std::vector<std::pair<double, double>> merged;
        for (const auto& span : hidden) {
            if (span.second < low || span.first > high) {
                merged.push_back(span);
            }
            else {
                low = std::min(low, span.first);
                high = std::max(high, span.second);
            }
        }
        merged.push_back({low, high});
        hidden = merged;
    }
    return firstLayer;
}
}  // namespace

void Painter::paint_temperature_field(Magnetic magnetic, const std::map<std::string, double>& nodeTemperatures, bool showColorBar, ColorPalette palette, double ambientTemperature, const std::string& textColor, const std::string& bgColor) {
    set_image_size(magnetic);
    _scale = constants.coilPainterScale;
    
    if (nodeTemperatures.empty()) {
        return;
    }
    
    // Find temperature range for color mapping (skip NaN/inf values)
    double minimumTemperature = DBL_MAX;
    double maximumTemperature = -DBL_MAX;
    for (const auto& [name, temp] : nodeTemperatures) {
        if (!std::isfinite(temp)) continue;  // Skip invalid temperatures
        if (temp < minimumTemperature) minimumTemperature = temp;
        if (temp > maximumTemperature) maximumTemperature = temp;
    }
    
    // If no valid temperatures found, fall back to ambient
    if (minimumTemperature == DBL_MAX || maximumTemperature == -DBL_MAX) {
        minimumTemperature = ambientTemperature;
        maximumTemperature = ambientTemperature + 1.0;
    }
    
    // Use the provided ambient temperature as the color scale minimum
    // This ensures the color scale shows the full range from ambient to max temp
    minimumTemperature = ambientTemperature;
    
    // Apply colorbar settings if provided
    if (settings.get_painter_minimum_value_colorbar().has_value()) {
        minimumTemperature = settings.get_painter_minimum_value_colorbar().value();
    }
    if (settings.get_painter_maximum_value_colorbar().has_value()) {
        maximumTemperature = settings.get_painter_maximum_value_colorbar().value();
    }
    if (minimumTemperature == maximumTemperature || !std::isfinite(minimumTemperature) || !std::isfinite(maximumTemperature)) {
        minimumTemperature = ambientTemperature;
        maximumTemperature = ambientTemperature + 1.0;
    }
    
    // Helper lambda to get color from temperature using the selected palette
    auto getColorForTemperature = [&](double temp) -> std::string {
        if (!std::isfinite(temp)) {
            // Return gray for invalid temperatures
            return "#808080";
        }
        double ratio = (temp - minimumTemperature) / (maximumTemperature - minimumTemperature);
        ratio = clamp(ratio, 0.0, 1.0);
        uint32_t colorUint = get_uint_color_from_palette(ratio, palette);
        return uint_to_hex(colorUint, "#");
    };
    
    Coil coil = magnetic.get_coil();
    Core core = magnetic.get_mutable_core();
    
    auto shapes = _root.add_child<SVG::Group>();
    
    // Helper function to find a node temperature by exact name match
    auto findNodeTemperatureExact = [&nodeTemperatures](const std::string& name) -> std::optional<double> {
        auto it = nodeTemperatures.find(name);
        if (it != nodeTemperatures.end()) {
            return it->second;
        }
        return std::nullopt;
    };
    
    // Helper function to find a node temperature by partial name match
    auto findNodeTemperature = [&nodeTemperatures](const std::string& prefix) -> std::optional<double> {
        for (const auto& [name, temp] : nodeTemperatures) {
            if (name.find(prefix) != std::string::npos) {
                return temp;
            }
        }
        return std::nullopt;
    };
    
    // Paint core regions with their temperatures
    // Look for core-related node names (e.g., "Core_Column_0", "Core_Top_Yoke", etc.)
    auto processedElements = core.get_processed_description().value();
    auto columns = processedElements.get_columns();
    auto family = core.get_shape_family();
    
    // Get the main column and calculate 2D view geometry (same as paint_two_piece_set_core)
    auto mainColumn = core.find_closest_column_by_coordinates({0, 0, 0});
    auto rightColumn = core.find_closest_column_by_coordinates(
        std::vector<double>({processedElements.get_width() / 2, 0, -processedElements.get_depth() / 2}));
    
    double showingCoreWidth;
    double showingMainColumnWidth;
    switch (family) {
        case MAS::CoreShapeFamily::C:
        case MAS::CoreShapeFamily::U:
        case MAS::CoreShapeFamily::UR:
        case MAS::CoreShapeFamily::UT:
        case MAS::CoreShapeFamily::UI:
            showingMainColumnWidth = mainColumn.get_width() / 2;
            showingCoreWidth = processedElements.get_width() - mainColumn.get_width() / 2;
            break;
        default:
            showingCoreWidth = processedElements.get_width() / 2;
            showingMainColumnWidth = mainColumn.get_width() / 2;
    }
    
    double rightColumnWidth;
    if (rightColumn.get_minimum_width()) {
        rightColumnWidth = rightColumn.get_minimum_width().value();
    }
    else {
        rightColumnWidth = rightColumn.get_width();
    }
    
    double coreHeight = processedElements.get_height();
    double mainColumnHeight = mainColumn.get_height();

    // Calculate full dimensions including winding window (using same logic as get_image_size)
    double fullWidth = showingCoreWidth;
    double fullHeight = coreHeight;
    if (family == MAS::CoreShapeFamily::T) {
        // For toroidal cores, _extraDimension was calculated in get_image_size via set_image_size
        // For non-toroidal, _extraDimension = 1
        fullWidth = showingCoreWidth * _extraDimension;
        fullHeight = coreHeight * _extraDimension;
    }

    // A two-leg core (C, U, UR, UT, UI) is drawn where its parts stand: each leg at its own x, full width, each
    // yoke at its own thickness, and the second crossings of the turns and the far sides of the tapes on the canvas.
    // The extent is worked out first, so the background and the colour bar both follow it. The concentric families
    // keep their half view, which starts at x = 0.
    const bool isRing = family == MAS::CoreShapeFamily::C || family == MAS::CoreShapeFamily::U ||
                        family == MAS::CoreShapeFamily::UR || family == MAS::CoreShapeFamily::UT ||
                        family == MAS::CoreShapeFamily::UI;
    double ringMinX = 0, ringMaxX = 0, ringMinY = 0, ringMaxY = 0;
    double ringLegsMinX = 0, ringLegsMaxX = 0;   // the legs alone: the yokes span these, not the turns
    double ringLegHeight = 0, ringTopYoke = 0, ringBottomYoke = 0;
    std::set<size_t> ringLegsWithCrossings;
    // The leg each section of a two-leg coil is wound on. A turn or tape belongs to its section's leg, as in the
    // network, not to the leg whose axis is nearest: a wide leg's coil can stand nearer the narrow leg's axis, and a
    // coil can run past the window's midline toward a bare leg.
    RingCoilColumns ringColumns;
    // A two-leg core's former walls that are drawn, each with its painted temperature; empty off a ring.
    struct RingWall {
        RingFormerOutline former;
        double temperature;
    };
    std::vector<RingWall> ringWalls;
    if (isRing) {
        ringLegHeight = columns[0].get_height();
        const double yokes = coreHeight - ringLegHeight;
        ringTopYoke = yokes / 2;
        ringBottomYoke = yokes / 2;
        // The plate of a piece-and-plate core is the top yoke, B2 thick.
        if (core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE) {
            auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
            if (dimensions.contains("B2")) {
                ringTopYoke = dimensions["B2"];
                ringBottomYoke = yokes - ringTopYoke;
            }
        }
        ringMinX = std::numeric_limits<double>::max();
        ringMaxX = std::numeric_limits<double>::lowest();
        for (const auto& column : columns) {
            ringMinX = std::min(ringMinX, column.get_coordinates()[0] - column.get_width() / 2);
            ringMaxX = std::max(ringMaxX, column.get_coordinates()[0] + column.get_width() / 2);
        }
        ringLegsMinX = ringMinX;
        ringLegsMaxX = ringMaxX;
        ringMinY = -(ringLegHeight / 2 + ringBottomYoke);
        ringMaxY = ringLegHeight / 2 + ringTopYoke;
        ringColumns = ring_coil_columns(coil, core);
        auto widen = [&](double x, double y, double halfWidth, double halfHeight) {
            ringMinX = std::min(ringMinX, x - halfWidth);
            ringMaxX = std::max(ringMaxX, x + halfWidth);
            ringMinY = std::min(ringMinY, y - halfHeight);
            ringMaxY = std::max(ringMaxY, y + halfHeight);
        };
        if (coil.get_turns_description()) {
            const auto ringTurns = coil.get_turns_description().value();
            for (const auto& turn : ringTurns) {
                if (turn.get_coordinates().size() < 2 || !turn.get_dimensions() || turn.get_dimensions().value().empty()) {
                    continue;
                }
                const auto dimensions = turn.get_dimensions().value();
                const double halfWidth = dimensions[0] / 2;
                const double halfHeight = (dimensions.size() >= 2 ? dimensions[1] : dimensions[0]) / 2;
                widen(turn.get_coordinates()[0], turn.get_coordinates()[1], halfWidth, halfHeight);
                if (turn.get_additional_coordinates()) {
                    // A bobbin window can name a column the core lacks. The network refuses such a coil; the plot
                    // gives that column no far sides, which keeps the columns[leg] reads below inside the core.
                    const size_t leg = ring_item_column(ringColumns, turn.get_section(), columns, turn.get_coordinates()[0]);
                    if (leg < columns.size()) {
                        ringLegsWithCrossings.insert(leg);
                    }
                    const auto allCrossings = turn.get_additional_coordinates().value();
                    for (const auto& crossing : allCrossings) {
                        if (crossing.size() >= 2) {
                            widen(crossing[0], crossing[1], halfWidth, halfHeight);
                        }
                    }
                }
            }
        }
        // A tape wraps its own coil's leg: when that leg's turns show their second crossings, the tape's far side
        // stands at the mirror image of its near side about the leg's axis.
        if (coil.get_layers_description()) {
            const auto ringLayers = coil.get_layers_description().value();
            for (const auto& layer : ringLayers) {
                if (layer.get_type() != MAS::ElectricalType::INSULATION || layer.get_coordinates().size() < 2 ||
                    layer.get_dimensions().size() < 2) {
                    continue;
                }
                const double x = layer.get_coordinates()[0];
                widen(x, layer.get_coordinates()[1], layer.get_dimensions()[0] / 2, layer.get_dimensions()[1] / 2);
                const size_t leg = ring_item_column(ringColumns, layer.get_section(), columns, x);
                if (ringLegsWithCrossings.count(leg)) {
                    widen(2 * columns[leg].get_coordinates()[0] - x, layer.get_coordinates()[1],
                          layer.get_dimensions()[0] / 2, layer.get_dimensions()[1] / 2);
                }
            }
        }
        // The formers. The network gives a former no node: it charges the wall in series between the leg and the items
        // nearest it, turns and tapes (createRingCoilToLegConnections), so the wall's temperature lies between those two
        // and is painted at their midpoint. A leg none of whose first-layer items has a temperature in the map, as after
        // a core-only solve, gets no wall: the plot shows only what the network solved. A former stands on both sides
        // of its leg, and its flanges reach past the turns on the room side.
        for (const auto& former : ring_former_outlines(coil, core)) {
            const auto legTemperature = findNodeTemperatureExact("Core_Column_" + std::to_string(former.column));
            double firstLayerSum = 0;
            size_t firstLayerCount = 0;
            for (const auto& node : ring_first_layer_items(coil, ringColumns, columns, former.column)) {
                if (auto itemTemperature = findNodeTemperatureExact(node)) {
                    firstLayerSum += itemTemperature.value();
                    ++firstLayerCount;
                }
            }
            if (!legTemperature || firstLayerCount == 0) {
                continue;
            }
            ringWalls.push_back({former, (legTemperature.value() + firstLayerSum / static_cast<double>(firstLayerCount)) / 2});
            widen(former.axisX, (former.topY + former.bottomY) / 2, former.reach, (former.topY - former.bottomY) / 2 + former.flange);
        }
    }

    // Add ambient temperature background covering the full area (core + winding window)
    if (isRing) {
        auto ambientColor = uint_to_hex(get_uint_color_from_palette(0.0, palette), "#");
        std::string bgClassName = generate_random_string();
        _root.style("." + bgClassName).set_attr("fill", ambientColor).set_attr("opacity", "1.0");
        paint_rectangle((ringMinX + ringMaxX) / 2, (ringMinY + ringMaxY) / 2, ringMaxX - ringMinX, ringMaxY - ringMinY, bgClassName, shapes);
    }
    else if (family != MAS::CoreShapeFamily::T) {
        auto ambientColor = uint_to_hex(get_uint_color_from_palette(0.0, palette), "#");
        std::string bgClassName = generate_random_string();
        _root.style("." + bgClassName).set_attr("fill", ambientColor).set_attr("opacity", "1.0");
        // Background covers full width and height including winding window area
        // Position at center (0,0) with dimensions extending in positive x and both y directions
        paint_rectangle(fullWidth / 2, 0, fullWidth, fullHeight, bgClassName, shapes);
    }

    // Paint columns with matching 2D view geometry
    // Skip for toroidal cores as they use segments instead
    if (family != MAS::CoreShapeFamily::T) {
        for (size_t i = 0; i < columns.size(); ++i) {
            auto column = columns[i];
            std::string nodeName = "Core_Column_" + std::to_string(i);
        
        auto tempOpt = findNodeTemperature(nodeName);
        if (!tempOpt) {
            tempOpt = findNodeTemperature("Core");
        }
        
        if (tempOpt) {
            double temp = tempOpt.value();
            auto color = getColorForTemperature(temp);
            
            std::stringstream stream;
            stream << std::fixed << std::setprecision(1) << temp;
            std::string label = nodeName + ": " + stream.str() + " °C";
            
            // Determine column position in 2D view (matching paint_two_piece_set_core)
            double xCoord, colWidth, colHeight;
            if (isRing) {
                xCoord = column.get_coordinates()[0];
                colWidth = column.get_width();
                colHeight = column.get_height();
            }
            else if (column.get_type() == ColumnType::CENTRAL) {
                // Central column: x from 0 to mainColumnWidth/2
                xCoord = showingMainColumnWidth / 2;
                colWidth = showingMainColumnWidth;
                colHeight = column.get_height();
            } else {
                // Lateral column: x from showingCoreWidth-rightColumnWidth to showingCoreWidth
                xCoord = showingCoreWidth - rightColumnWidth / 2;
                colWidth = rightColumnWidth;
                colHeight = column.get_height();
            }
            
            std::string cssClassName = generate_random_string();
            _root.style("." + cssClassName).set_attr("fill", color).set_attr("opacity", 1.0);
            paint_rectangle(xCoord, 0, colWidth, colHeight, cssClassName, shapes, 0, {0, 0}, label);
        }
        }
    }
    
    // A two-leg core's former walls, at the midpoint of the leg's temperature and the mean of the first-layer items'
    // (worked out with the extent above). Left out, the wall read as background, which is air. The clearance between
    // the bore and the leg stays background.
    for (const auto& [former, temp] : ringWalls) {
        std::stringstream stream;
        stream << std::fixed << std::setprecision(1) << temp;
        const std::string label = "Bobbin_Column_" + std::to_string(former.column) + " (between leg and first layer): " +
                                  stream.str() + " °C";
        std::string cssClassName = generate_random_string();
        _root.style("." + cssClassName).set_attr("fill", getColorForTemperature(temp)).set_attr("opacity", 1.0);
        for (double side : {1.0, -1.0}) {
            auto* section = shapes->add_child<SVG::Polygon>(scale_points(ring_former_section(former, side), 0, _scale));
            section->set_attr("class", cssClassName);
            section->add_child<SVG::Title>(escape_xml(label));
        }
    }

    // Paint top yoke
    // Skip for toroidal cores as they don't have yokes
    if (family != MAS::CoreShapeFamily::T) {
        auto topYokeTempOpt = findNodeTemperatureExact("Core_Top_Yoke");
        if (!topYokeTempOpt) {
            topYokeTempOpt = findNodeTemperature("Core");
        }
        if (topYokeTempOpt) {
        double temp = topYokeTempOpt.value();
        auto color = getColorForTemperature(temp);
        
        std::stringstream stream;
        stream << std::fixed << std::setprecision(1) << temp;
        std::string label = "Core_Top_Yoke: " + stream.str() + " °C";
        
        // Top yoke: from y=mainColumnHeight/2 to y=coreHeight/2, full width
        double yokeHeight = (coreHeight - mainColumnHeight) / 2;
        double yokeY = mainColumnHeight / 2 + yokeHeight / 2;
        double yokeX = showingCoreWidth / 2;
        double yokeWidth = showingCoreWidth;
        if (isRing) {
            // Over both legs, from the first leg's left edge, at its own thickness
            yokeHeight = ringTopYoke;
            yokeY = ringLegHeight / 2 + yokeHeight / 2;
            yokeX = (ringLegsMinX + ringLegsMaxX) / 2;
            yokeWidth = ringLegsMaxX - ringLegsMinX;
        }
        
            std::string cssClassName = generate_random_string();
            _root.style("." + cssClassName).set_attr("fill", color).set_attr("opacity", 1.0);
            paint_rectangle(yokeX, yokeY, yokeWidth, yokeHeight, cssClassName, shapes, 0, {0, 0}, label);
        }
    }
    
    // Paint bottom yoke
    // Skip for toroidal cores as they don't have yokes
    if (family != MAS::CoreShapeFamily::T) {
    auto bottomYokeTempOpt = findNodeTemperatureExact("Core_Bottom_Yoke");
    if (!bottomYokeTempOpt) {
        bottomYokeTempOpt = findNodeTemperature("Core");
    }
    if (bottomYokeTempOpt) {
        double temp = bottomYokeTempOpt.value();
        auto color = getColorForTemperature(temp);
        
        std::stringstream stream;
        stream << std::fixed << std::setprecision(1) << temp;
        std::string label = "Core_Bottom_Yoke: " + stream.str() + " °C";
        
        // Bottom yoke: from y=-coreHeight/2 to y=-mainColumnHeight/2, full width
        double yokeHeight = (coreHeight - mainColumnHeight) / 2;
        double yokeY = -(mainColumnHeight / 2 + yokeHeight / 2);
        double yokeX = showingCoreWidth / 2;
        double yokeWidth = showingCoreWidth;
        if (isRing) {
            yokeHeight = ringBottomYoke;
            yokeY = -(ringLegHeight / 2 + yokeHeight / 2);
            yokeX = (ringLegsMinX + ringLegsMaxX) / 2;
            yokeWidth = ringLegsMaxX - ringLegsMinX;
        }
        
            std::string cssClassName = generate_random_string();
            _root.style("." + cssClassName).set_attr("fill", color).set_attr("opacity", 1.0);
            paint_rectangle(yokeX, yokeY, yokeWidth, yokeHeight, cssClassName, shapes, 0, {0, 0}, label);
        }
    }
    
    // Paint toroidal core segments if toroidal shape
    if (family == MAS::CoreShapeFamily::T) {
        // Get toroidal core dimensions
        // For toroids, the processedElements.get_width() gives outer diameter
        // and mainColumn.get_width() gives the core cross-section thickness
        double outerDiameter = processedElements.get_width();
        double coreThickness = mainColumn.get_width();
        double innerDiameter = outerDiameter - 2 * coreThickness;
        double outerRadius = outerDiameter / 2;
        double innerRadius = innerDiameter / 2;
        
        // Paint winding window (inside toroid) with ambient temperature color
        auto ambientColor = getColorForTemperature(ambientTemperature);
        
        std::stringstream stream;
        stream << std::fixed << std::setprecision(1) << ambientTemperature;
        std::string label = "Winding Window: " + stream.str() + " °C";
        
        // For toroidal winding window, paint inner circle
        std::string cssClassName = generate_random_string();
        _root.style("." + cssClassName).set_attr("fill", ambientColor).set_attr("opacity", "1.0");
        paint_circle(0, 0, innerRadius, cssClassName, shapes, 360, 0, {0, 0}, label);
        
        // Find the maximum turn radius to determine outer ring extent
        double maxTurnRadius = innerRadius;
        if (coil.get_turns_description()) {
            auto turns = coil.get_turns_description().value();
            for (const auto& turn : turns) {
                double x = turn.get_coordinates()[0];
                double y = turn.get_coordinates()[1];
                double turnRadius = std::sqrt(x * x + y * y);
                if (turn.get_dimensions().value()[0]) {
                    double wireDiameter = turn.get_dimensions().value()[0];
                    turnRadius += wireDiameter / 2;
                }
                maxTurnRadius = std::max(maxTurnRadius, turnRadius);
                
                // Check additional coordinates
                if (turn.get_additional_coordinates()) {
                    auto addCoords = turn.get_additional_coordinates().value();
                    for (const auto& coord : addCoords) {
                        double xAdd = coord[0];
                        double yAdd = coord[1];
                        double addRadius = std::sqrt(xAdd * xAdd + yAdd * yAdd);
                        if (turn.get_dimensions().value()[0]) {
                            double wireDiameter = turn.get_dimensions().value()[0];
                            addRadius += wireDiameter / 2;
                        }
                        maxTurnRadius = std::max(maxTurnRadius, addRadius);
                    }
                }
            }
        }
        
        // Number of segments (should match Temperature.cpp)
        const int numSegments = 8;
        const double anglePerSegment = 2.0 * std::numbers::pi / numSegments;
        
        // Draw each segment as an arc
        for (int i = 0; i < numSegments; ++i) {
            std::string nodeName = "Core_Segment_" + std::to_string(i);
            auto tempOpt = findNodeTemperatureExact(nodeName);
            
            // Get temperature: use segment temp if available, otherwise use ambient
            double temp;
            std::string label;
            if (tempOpt) {
                temp = tempOpt.value();
                std::stringstream stream;
                stream << std::fixed << std::setprecision(1) << temp;
                label = nodeName + ": " + stream.str() + " °C";
            } else {
                temp = ambientTemperature;
                label = nodeName + ": No temperature data";
            }
            auto color = getColorForTemperature(temp);
            
            // Calculate start and end angles (start from top, go clockwise)
            // In SVG, angles are measured clockwise from 3 o'clock
            // We want to start from top (12 o'clock = -90 degrees)
            double startAngle = -std::numbers::pi / 2.0 + i * anglePerSegment;
            double endAngle = startAngle + anglePerSegment;
            
            // Calculate points for the arc path
            // Start point on outer circle
            double x1 = outerRadius * std::cos(startAngle);
            double y1 = outerRadius * std::sin(startAngle);
            
            // End point on outer circle
            double x2 = outerRadius * std::cos(endAngle);
            double y2 = outerRadius * std::sin(endAngle);
            
            // End point on inner circle
            double x3 = innerRadius * std::cos(endAngle);
            double y3 = innerRadius * std::sin(endAngle);
            
            // Start point on inner circle
            double x4 = innerRadius * std::cos(startAngle);
            double y4 = innerRadius * std::sin(startAngle);
            
            // Create SVG path for the arc segment (annular sector)
            // M = move to, A = arc, L = line, Z = close path
            // Scale coordinates by _scale like paint_circle and paint_rectangle do
            std::stringstream pathData;
            pathData << "M " << (x1 * _scale) << "," << (-y1 * _scale)  // Move to start on outer circle
                     << " A " << (outerRadius * _scale) << "," << (outerRadius * _scale)  // Arc on outer circle
                     << " 0 0 0 "  // x-axis-rotation, large-arc-flag, sweep-flag (counter-clockwise)
                     << (x2 * _scale) << "," << (-y2 * _scale)  // End point on outer circle
                     << " L " << (x3 * _scale) << "," << (-y3 * _scale)  // Line to inner circle
                     << " A " << (innerRadius * _scale) << "," << (innerRadius * _scale)  // Arc on inner circle
                     << " 0 0 1 "  // clockwise for proper annular sector
                     << (x4 * _scale) << "," << (-y4 * _scale)  // Back to start on inner circle
                     << " Z";  // Close path
            
            // Add the path to the SVG
            std::string cssClassName = generate_random_string();
            _root.style("." + cssClassName)
                .set_attr("fill", color)
                .set_attr("opacity", "1.0");
            auto* path = shapes->add_child<SVG::Path>();
            path->set_attr("d", pathData.str());
            path->set_attr("class", cssClassName);
            path->add_child<SVG::Title>(escape_xml(label));
        }
        
        // Paint ambient area outside the core (where additional turns are located)
        if (maxTurnRadius > outerRadius) {
            std::stringstream ambientLabelStream;
            ambientLabelStream << std::fixed << std::setprecision(1) << ambientTemperature;
            std::string ambientLabel = "Ambient Area: " + ambientLabelStream.str() + " °C";
            
            std::string ambientClassName = generate_random_string();
            _root.style("." + ambientClassName).set_attr("fill", ambientColor).set_attr("opacity", "1.0");
            
            // Create a ring from outerRadius to maxTurnRadius
            // Draw it as numSegments segments to match the core segments
            for (int i = 0; i < numSegments; ++i) {
                double startAngle = -std::numbers::pi / 2.0 + i * anglePerSegment;
                double endAngle = startAngle + anglePerSegment;
                
                // Points on maxTurnRadius (outer ring)
                double x1 = maxTurnRadius * std::cos(startAngle);
                double y1 = maxTurnRadius * std::sin(startAngle);
                double x2 = maxTurnRadius * std::cos(endAngle);
                double y2 = maxTurnRadius * std::sin(endAngle);
                
                // Points on outerRadius (inner ring - edge of core)
                double x3 = outerRadius * std::cos(endAngle);
                double y3 = outerRadius * std::sin(endAngle);
                double x4 = outerRadius * std::cos(startAngle);
                double y4 = outerRadius * std::sin(startAngle);
                
                // Create path for this ambient segment
                std::stringstream ambientPathData;
                ambientPathData << "M " << (x1 * _scale) << "," << (-y1 * _scale)
                               << " A " << (maxTurnRadius * _scale) << "," << (maxTurnRadius * _scale)
                               << " 0 0 0 "
                               << (x2 * _scale) << "," << (-y2 * _scale)
                               << " L " << (x3 * _scale) << "," << (-y3 * _scale)
                               << " A " << (outerRadius * _scale) << "," << (outerRadius * _scale)
                               << " 0 0 1 "
                               << (x4 * _scale) << "," << (-y4 * _scale)
                               << " Z";
                
                auto* ambientPath = shapes->add_child<SVG::Path>();
                ambientPath->set_attr("d", ambientPathData.str());
                ambientPath->set_attr("class", ambientClassName);
                ambientPath->add_child<SVG::Title>(escape_xml(ambientLabel));
            }
        }
    }
    
    // Paint bobbin if present - bobbin is a variant<Bobbin, string>
    // Skip bobbin for toroidal cores as they don't have a traditional bobbin structure
    auto bobbinVariant = magnetic.get_coil().get_bobbin();
    if (family != MAS::CoreShapeFamily::T && std::holds_alternative<Bobbin>(bobbinVariant)) {
        
        // Draw each bobbin wall separately with its actual dimensions
        // Look for bobbin nodes by their specific names
        for (const auto& [name, temp] : nodeTemperatures) {
            if (name.find("Bobbin_") == 0) {
                auto color = getColorForTemperature(temp);
                
                std::stringstream stream;
                stream << std::fixed << std::setprecision(1) << temp;
                std::string label = name + ": " + stream.str() + " °C";
                
                std::string cssClassName = generate_random_string();
                _root.style("." + cssClassName).set_attr("fill", color).set_attr("opacity", "1.0");
                
                // Get bobbin wall dimensions from the node temperature data
                // The node positions and dimensions are stored in the Temperature object
                // Use bobbin's own coordinate system (not winding window coordinates)
                auto windingWindow = core.get_winding_window();
                if (windingWindow.get_width()) {
                    double wwY = windingWindow.get_coordinates().value()[1];
                    double wwHeight = windingWindow.get_height().value();
                    
                    // Get bobbin processed description for actual dimensions
                    auto bobbinProcessed = std::get<Bobbin>(bobbinVariant).get_processed_description();
                    double columnThickness = 0.002;  // Default 2mm
                    if (bobbinProcessed) {
                        columnThickness = bobbinProcessed->get_column_thickness();
                    }
                    
                    // Calculate bobbin column position
                    // The bobbin sits on top of the core column
                    // Column left edge is at: showingMainColumnWidth (edge of core column)
                    // Column right edge is at: showingMainColumnWidth + columnThickness
                    double columnLeftEdge = showingMainColumnWidth;
                    double columnRightEdge = showingMainColumnWidth + columnThickness;
                    
                    // Calculate bobbin yoke vertical positions
                    // Yokes sit on top/bottom of the core column (where core yokes end)
                    
                    // First pass: draw the bobbin column wall
                    if (name.find("CentralColumn") != std::string::npos) {
                        // Central column wall - vertical strip
                        // Positioned at the right edge of the core column
                        double xCoord = (columnLeftEdge + columnRightEdge) / 2;
                        double yCoord = wwY;
                        double width = columnThickness;
                        double height = wwHeight;
                        paint_rectangle(xCoord, yCoord, width, height, cssClassName, shapes, 0, {0, 0}, label);
                    }
                }
            }
        }
    }
    
    // Second pass: draw bobbin yokes on top of the column
    auto bobbinVariant2 = magnetic.get_coil().get_bobbin();
    if (family != MAS::CoreShapeFamily::T && std::holds_alternative<Bobbin>(bobbinVariant2)) {
        for (const auto& [name, temp] : nodeTemperatures) {
            if (name.find("Bobbin_") == 0 && (name.find("TopYoke") != std::string::npos || name.find("BottomYoke") != std::string::npos)) {
                auto color = getColorForTemperature(temp);
                
                std::stringstream stream;
                stream << std::fixed << std::setprecision(1) << temp;
                std::string label = name + ": " + stream.str() + " °C";
                
                std::string cssClassName = generate_random_string();
                _root.style("." + cssClassName).set_attr("fill", color).set_attr("opacity", "1.0");
                
                auto windingWindow = core.get_winding_window();
                if (windingWindow.get_width()) {
                    double wwWidth = windingWindow.get_width().value();
                    
                    auto bobbinProcessed = std::get<Bobbin>(bobbinVariant2).get_processed_description();
                    double wallThickness = 0.002;
                    if (bobbinProcessed) {
                        wallThickness = bobbinProcessed->get_wall_thickness();
                    }
                    
                    double columnLeftEdge = showingMainColumnWidth;
                    double coreColumnTopY = mainColumnHeight / 2;
                    double coreColumnBottomY = -mainColumnHeight / 2;
                    
                    double xCoord, yCoord, width, height;
                    
                    if (name.find("TopYoke") != std::string::npos) {
                        // Top yoke - full winding window width, flush against core
                        xCoord = columnLeftEdge + wwWidth / 2;
                        yCoord = coreColumnTopY - wallThickness / 2;
                        width = wwWidth;
                        height = wallThickness;
                        paint_rectangle(xCoord, yCoord, width, height, cssClassName, shapes, 0, {0, 0}, label);
                    } else if (name.find("BottomYoke") != std::string::npos) {
                        // Bottom yoke - full winding window width, flush against core
                        xCoord = columnLeftEdge + wwWidth / 2;
                        yCoord = coreColumnBottomY + wallThickness / 2;
                        width = wwWidth;
                        height = wallThickness;
                        paint_rectangle(xCoord, yCoord, width, height, cssClassName, shapes, 0, {0, 0}, label);
                    }
                }
            }
        }
    }
    
    // Paint insulation layers with their temperatures
    // Look for insulation layer nodes (e.g., "L_0", "L_1" for concentric, "IL_0_0_i", "IL_0_0_o" for toroidal)
    for (const auto& [name, temp] : nodeTemperatures) {
        // Handle concentric core insulation layers (L_0, L_1, etc.)
        if (name.find("L_") == 0 && name.find("IL_") != 0) {
            // Extract layer index from node name (L_<index>)
            std::string idxStr = name.substr(2);  // Skip "L_"
            size_t layerIdx = std::stoull(idxStr);
            
            // Find the insulation layer by index
            if (coil.get_layers_description()) {
                auto layers = coil.get_layers_description().value();
                size_t insulationIdx = 0;
                for (size_t layerFullIdx = 0; layerFullIdx < layers.size(); layerFullIdx++) {
                    const auto& layer = layers[layerFullIdx];
                    if (layer.get_type() == MAS::ElectricalType::INSULATION) {
                        if (insulationIdx == layerIdx) {
                            auto color = getColorForTemperature(temp);
                            
                            std::stringstream stream;
                            stream << std::fixed << std::setprecision(1) << temp;
                            std::string label = name + ": " + stream.str() + " °C";
                            
                            // Get layer geometry
                            if (layer.get_coordinates().size() >= 2 && layer.get_dimensions().size() >= 2) {
                                double xCoord = layer.get_coordinates()[0];
                                double yCoord = layer.get_coordinates()[1];
                                double width = layer.get_dimensions()[0];
                                double height = layer.get_dimensions()[1];
                                
                                // For planar wire coils, extend FR4 layer height by half the
                                // wire conducting height of each adjacent conduction layer.
                                // This fills the visual gap between FR4 and copper layers.
                                bool isPlanarWire = false;
                                auto wires = coil.get_wires();
                                for (const auto& wire : wires) {
                                    if (wire.get_type() == WireType::PLANAR) {
                                        isPlanarWire = true;
                                        break;
                                    }
                                }
                                
                                if (isPlanarWire && coil.get_turns_description()) {
                                    auto turns = coil.get_turns_description().value();
                                    
                                    // Helper to get wire conducting height from turns in a conduction layer
                                    auto getConductingHeight = [&](const Layer& conductionLayer) -> double {
                                        std::string conductionLayerName = conductionLayer.get_name();
                                        for (const auto& turn : turns) {
                                            if (turn.get_layer().has_value() && turn.get_layer().value() == conductionLayerName) {
                                                if (turn.get_dimensions().has_value() && turn.get_dimensions().value().size() >= 2) {
                                                    return turn.get_dimensions().value()[1];
                                                }
                                            }
                                        }
                                        return 0.0;
                                    };
                                    
                                    double topExtension = 0.0;
                                    double bottomExtension = 0.0;
                                    
                                    // Check layer above (lower index = closer to top in planar stacking)
                                    if (layerFullIdx > 0 && layers[layerFullIdx - 1].get_type() == MAS::ElectricalType::CONDUCTION) {
                                        topExtension = getConductingHeight(layers[layerFullIdx - 1]) / 2.0;
                                    }
                                    // Check layer below (higher index = closer to bottom in planar stacking)
                                    if (layerFullIdx + 1 < layers.size() && layers[layerFullIdx + 1].get_type() == MAS::ElectricalType::CONDUCTION) {
                                        bottomExtension = getConductingHeight(layers[layerFullIdx + 1]) / 2.0;
                                    }
                                    
                                    height += topExtension + bottomExtension;
                                    yCoord += (bottomExtension - topExtension) / 2.0;
                                }
                                
                                // Draw insulation layer filled with temperature color
                                std::string cssClassName = generate_random_string();
                                _root.style("." + cssClassName).set_attr("fill", color).set_attr("opacity", "1.0");
                                paint_rectangle(xCoord, yCoord, width, height, cssClassName, shapes, 0, {0, 0}, label);
                                // The far side of the wrap: the near side mirrored about the axis of its own coil's leg
                                if (isRing) {
                                    const size_t leg = ring_item_column(ringColumns, layer.get_section(), columns, xCoord);
                                    if (ringLegsWithCrossings.count(leg)) {
                                        const double axis = columns[leg].get_coordinates()[0];
                                        paint_rectangle(2 * axis - xCoord, yCoord, width, height, cssClassName, shapes, 0, {0, 0},
                                                        name + " (far side): " + stream.str() + " °C");
                                    }
                                }
                            }
                            break;
                        }
                        insulationIdx++;
                    }
                }
            }
        }
        // Handle toroidal insulation layer nodes (IL_<layer>_<segment>_<i/o>)
        else if (name.find("IL_") == 0 && family == MAS::CoreShapeFamily::T) {
            auto color = getColorForTemperature(temp);
            
            // Parse node name: IL_<layer>_<segment>_<i/o>
            std::vector<std::string> parts;
            std::stringstream ss(name);
            std::string part;
            while (std::getline(ss, part, '_')) {
                parts.push_back(part);
            }
            
            if (parts.size() >= 4) {
                size_t layerIdx = std::stoull(parts[1]);
                size_t segmentIdx = std::stoull(parts[2]);
                std::string innerOuter = parts[3]; // "i" or "o"
                
                // Find the insulation layer
                if (coil.get_layers_description()) {
                    auto layers = coil.get_layers_description().value();
                    
                    // Get core dimensions to calculate initialRadius (core outer radius)
                    auto processedDescription = core.get_processed_description().value();
                    auto mainColumn = core.find_closest_column_by_coordinates({0, 0, 0});
                    double initialRadius = processedDescription.get_width() / 2 - mainColumn.get_width();
                    
                    size_t insulationIdx = 0;
                    for (const auto& layer : layers) {
                        if (layer.get_type() == MAS::ElectricalType::INSULATION) {
                            if (insulationIdx == layerIdx) {
                                // Calculate radius based on inner (_i) or outer (_o) node
                                double layerRadialPos = layer.get_coordinates()[0]; // Distance from winding window edge
                                double radialThickness = layer.get_dimensions()[0];
                                if (radialThickness < 1e-6) {
                                    radialThickness = 0.00005; // Default 50 microns
                                }
                                
                                double radius;
                                if (innerOuter == "i") {
                                    // Inner node - at inner surface of insulation (closer to core)
                                    radius = initialRadius - layerRadialPos - radialThickness;
                                } else {
                                    // Outer node - at outer surface of insulation (farther from core)
                                    // Use additionalCoordinates if available (like in paint_toroidal_coil_turns)
                                    if (layer.get_additional_coordinates()) {
                                        double outerRadialPos = layer.get_additional_coordinates().value()[0][0];
                                        radius = initialRadius - outerRadialPos;
                                    } else {
                                        // Fallback: use inner position
                                        radius = initialRadius - layerRadialPos;
                                    }
                                }
                                
                                double circleDiameter = radius * 2;
                                double anglePerSegment = 360.0 / 8.0; // 8 segments
                                double startAngle = segmentIdx * anglePerSegment;
                                double endAngle = (segmentIdx + 1) * anglePerSegment;
                                
                                // Create style with all attributes at once
                                std::string cssClassName = generate_random_string();
                                _root.style("." + cssClassName)
                                    .set_attr("stroke", color)
                                    .set_attr("fill", "none")
                                    .set_attr("opacity", "1.0")
                                    .set_attr("stroke-width", std::to_string(radialThickness * _scale));
                                
                                paint_circle(0, 0, circleDiameter / 2, cssClassName, shapes, 
                                            endAngle - startAngle, -startAngle - (endAngle - startAngle) / 2, {0, 0});
                                break;
                            }
                            insulationIdx++;
                        }
                    }
                }
            }
        }
    }
    
    // Paint coil turns with their temperatures
    if (coil.get_turns_description()) {
        auto turns = coil.get_turns_description().value();
        
        for (size_t i = 0; i < turns.size(); ++i) {
            auto& turn = turns[i];
            std::string turnName = turn.get_name();
            
            // Try to find temperature for this specific turn
            std::optional<double> tempOpt;
            
            // First try exact match with turn name
            auto it = nodeTemperatures.find(turnName);
            if (it != nodeTemperatures.end()) {
                tempOpt = it->second;
            } else {
                // Try with _inner or _outer suffix for toroidal turns with split nodes
                // Note: Node names use capitalized "_Inner" and "_Outer"
                auto innerIt = nodeTemperatures.find(turnName + "_Inner");
                auto outerIt = nodeTemperatures.find(turnName + "_Outer");
                if (innerIt != nodeTemperatures.end() && outerIt != nodeTemperatures.end()) {
                    // Average the inner and outer temperatures
                    tempOpt = (innerIt->second + outerIt->second) / 2.0;
                } else if (innerIt != nodeTemperatures.end()) {
                    tempOpt = innerIt->second;
                } else if (outerIt != nodeTemperatures.end()) {
                    tempOpt = outerIt->second;
                } else {
                    // Fallback: try layer or coil-wide temperature
                    tempOpt = findNodeTemperature("Coil_Layer");
                    if (!tempOpt) {
                        tempOpt = findNodeTemperature("Coil");
                    }
                }
            }
            
            if (tempOpt) {
                double temp = tempOpt.value();
                auto color = getColorForTemperature(temp);
                
                std::stringstream stream;
                stream << std::fixed << std::setprecision(1) << temp;
                std::string label = turnName + ": " + stream.str() + " °C";
                
                // Check if turn has cross_sectional_shape and dimensions
                bool isRound = false;
                if (turn.get_cross_sectional_shape().has_value()) {
                    isRound = (turn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND);
                }
                
                if (!turn.get_dimensions().has_value() || turn.get_dimensions().value().empty()) {
                    throw std::runtime_error("Turn '" + turnName + "' is missing dimensions required for temperature visualization");
                }
                
                double xCoordinate = turn.get_coordinates()[0];
                double yCoordinate = turn.get_coordinates()[1];
                double conductingWidth = turn.get_dimensions().value()[0];
                double conductingHeight = turn.get_dimensions().value().size() >= 2 ? turn.get_dimensions().value()[1] : turn.get_dimensions().value()[0];
                
                // Get rotation angle if available (for rectangular wires in toroidal cores)
                double turnAngle = 0;
                std::vector<double> turnCenter = {xCoordinate, -yCoordinate};
                if (turn.get_rotation()) {
                    turnAngle = turn.get_rotation().value();
                }
                
                std::string cssClassName = generate_random_string();
                _root.style("." + cssClassName).set_attr("fill", color).set_attr("opacity", "1.0");
                
                if (isRound) {
                    paint_circle(xCoordinate, yCoordinate, conductingWidth / 2, cssClassName, shapes, 360, 0, {0, 0}, label);
                } else {
                    paint_rectangle(xCoordinate, yCoordinate, conductingWidth, conductingHeight, cssClassName, shapes, turnAngle, turnCenter, label);
                }
                
                // Paint additional coordinates if present (e.g., outer half of toroidal turns)
                if (turn.get_additional_coordinates()) {
                    auto additionalCoords = turn.get_additional_coordinates().value();
                    
                    for (size_t addIdx = 0; addIdx < additionalCoords.size(); ++addIdx) {
                        // For toroidal turns, additional coords have _Outer suffix in thermal nodes
                        std::string additionalNodeName = turnName + "_Outer";
                        auto addTempIt = nodeTemperatures.find(additionalNodeName);
                        
                        double additionalTemp = temp;  // Default to same as main turn
                        std::string additionalLabel = turnName + "_outer";
                        
                        if (addTempIt != nodeTemperatures.end()) {
                            additionalTemp = addTempIt->second;
                            std::stringstream addStream;
                            addStream << std::fixed << std::setprecision(1) << additionalTemp;
                            additionalLabel = turnName + "_outer: " + addStream.str() + " °C";
                        }
                        
                        auto additionalColor = getColorForTemperature(additionalTemp);
                        
                        // Check if turn has cross_sectional_shape and dimensions
                        bool isRoundAdd = false;
                        if (turn.get_cross_sectional_shape().has_value()) {
                            isRoundAdd = (turn.get_cross_sectional_shape().value() == TurnCrossSectionalShape::ROUND);
                        }
                        
                        if (!turn.get_dimensions().has_value() || turn.get_dimensions().value().empty()) {
                            throw std::runtime_error("Turn '" + turnName + "' additional coordinate " + std::to_string(addIdx) + " is missing dimensions required for temperature visualization");
                        }
                        
                        double xCoord = additionalCoords[addIdx][0];
                        double yCoord = additionalCoords[addIdx][1];
                        double conductingWidth = turn.get_dimensions().value()[0];
                        double conductingHeight = turn.get_dimensions().value().size() >= 2 ? turn.get_dimensions().value()[1] : turn.get_dimensions().value()[0];
                        
                        // Get rotation angle if available (for rectangular wires in toroidal cores)
                        double turnAngle = 0;
                        std::vector<double> turnCenter = {xCoord, -yCoord};
                        if (turn.get_rotation()) {
                            turnAngle = turn.get_rotation().value();
                        }
                        
                        std::string cssClassName = generate_random_string();
                        _root.style("." + cssClassName).set_attr("fill", additionalColor).set_attr("opacity", "1.0");
                        
                        if (isRoundAdd) {
                            paint_circle(xCoord, yCoord, conductingWidth / 2, cssClassName, shapes, 360, 0, {0, 0}, additionalLabel);
                        } else {
                            paint_rectangle(xCoord, yCoord, conductingWidth, conductingHeight, cssClassName, shapes, turnAngle, turnCenter, additionalLabel);
                        }
                    }
                }
            }
        }
    }
    
    // Add temperature color bar on the right side
    if (showColorBar) {
        // Find the extent of all geometry
        double minX = 0, maxX = 0;
        double minY = 0, maxY = 0;
        
        // Check core geometry
        if (family == MAS::CoreShapeFamily::T) {
            // Toroidal: centered at origin, symmetric
            double halfWidth = processedElements.get_width() / 2;
            minX = -halfWidth;
            maxX = halfWidth;
            minY = -halfWidth;
            maxY = halfWidth;
        } else if (isRing) {
            minX = ringMinX;
            maxX = ringMaxX;
            double verticalMargin = coreHeight * 0.1;
            minY = ringMinY - verticalMargin;
            maxY = ringMaxY + verticalMargin;
        } else {
            // Concentric cores: start at x=0
            minX = 0;
            maxX = showingCoreWidth;
            // Add margin to top and bottom for concentric cores
            double verticalMargin = coreHeight * 0.1;  // 10% margin on top and bottom
            minY = -coreHeight / 2 - verticalMargin;
            maxY = coreHeight / 2 + verticalMargin;
        }
        
        // Check turn positions to find actual extent
        if (coil.get_turns_description()) {
            auto turns = coil.get_turns_description().value();
            for (const auto& turn : turns) {
                auto coords = turn.get_coordinates();
                if (coords.size() >= 2) {
                    double turnX = coords[0];
                    double turnY = coords[1];
                    double turnRadius = 0;
                    if (turn.get_dimensions().has_value() && !turn.get_dimensions().value().empty()) {
                        turnRadius = turn.get_dimensions().value()[0] / 2;
                    }
                    minX = std::min(minX, turnX - turnRadius);
                    maxX = std::max(maxX, turnX + turnRadius);
                    minY = std::min(minY, turnY - turnRadius);
                    maxY = std::max(maxY, turnY + turnRadius);
                    
                    // For toroidal turns, also check additional coordinates (outer half of turn)
                    if (family == MAS::CoreShapeFamily::T && turn.get_additional_coordinates()) {
                        auto addCoords = turn.get_additional_coordinates().value();
                        for (const auto& addCoord : addCoords) {
                            if (addCoord.size() >= 2) {
                                double addX = addCoord[0];
                                double addY = addCoord[1];
                                minX = std::min(minX, addX - turnRadius);
                                maxX = std::max(maxX, addX + turnRadius);
                                minY = std::min(minY, addY - turnRadius);
                                maxY = std::max(maxY, addY + turnRadius);
                            }
                        }
                    }
                }
            }
        }
        
        // Position color bar on the right with some margin
        double marginFactor = 0.15;  // 15% margin from rightmost geometry
        // A two-leg core's picture starts at its own left edge, which can be left of x = 0
        const double extentLeft = isRing ? minX : 0.0;
        double barWidth = (maxX - extentLeft) * 0.08;  // 8% of horizontal extent
        double barHeight = (maxY - minY) * 0.7;  // 70% of vertical extent
        double barX = maxX + (maxX - extentLeft) * marginFactor;
        double barY = (maxY + minY) / 2;
        
        // Draw white background box for color bar area (very tight fit)
        double textHeight = barHeight * 0.08;
        double textWidthEstimate = textHeight * 3.5;  // ~3-4 chars for "100°C"
        double whiteBgPaddingX = barWidth * 0.03;  // Minimal horizontal padding
        double whiteBgPaddingY = textHeight * 0.2;  // Minimal vertical padding
        // Total width: bar + small gap + text + minimal padding on both sides
        double whiteBgWidth = barWidth + barWidth * 0.15 + textWidthEstimate + whiteBgPaddingX * 2;
        double whiteBgHeight = barHeight + whiteBgPaddingY * 2;
        // Position: left edge at barX - barWidth/2 (start of color bar), centered
        double whiteBgCenterX = (barX - barWidth / 2) + whiteBgWidth / 2;
        std::string whiteBgClass = generate_random_string();
        // Use configurable background color if provided, otherwise default to white
        std::string effectiveBgColor = bgColor.empty() ? "#FFFFFF" : bgColor;
        _root.style("." + whiteBgClass).set_attr("fill", effectiveBgColor).set_attr("opacity", "1.0");
        paint_rectangle(whiteBgCenterX, barY, whiteBgWidth, whiteBgHeight, whiteBgClass, shapes);
        
        size_t numSteps = 20;
        
        // Draw color bar rectangles
        for (size_t i = 0; i < numSteps; ++i) {
            double t = static_cast<double>(i) / numSteps;
            double temp = minimumTemperature + t * (maximumTemperature - minimumTemperature);
            auto color = getColorForTemperature(temp);
            
            double stepHeight = barHeight / numSteps;
            // Y goes from bottom (low temp at i=0) to top (high temp at i=numSteps-1)
            double stepY = barY - barHeight / 2 + (i + 0.5) * stepHeight;
            
            std::string cssClassName = generate_random_string();
            _root.style("." + cssClassName).set_attr("fill", color);
            paint_rectangle(barX, stepY, barWidth, stepHeight, cssClassName, shapes);
        }
        
        // Add outline around color bar
        std::string outlineClass = generate_random_string();
        _root.style("." + outlineClass).set_attr("fill", "none").set_attr("stroke", textColor).set_attr("stroke-width", "1");
        paint_rectangle(barX, barY, barWidth, barHeight, outlineClass, shapes);
        
        // Add temperature labels
        std::vector<std::pair<double, std::string>> labels;
        labels.push_back({1.0, std::to_string(static_cast<int>(std::round(maximumTemperature))) + "°C"});
        labels.push_back({0.5, std::to_string(static_cast<int>(std::round((minimumTemperature + maximumTemperature) / 2))) + "°C"});
        labels.push_back({0.0, std::to_string(static_cast<int>(std::round(minimumTemperature))) + "°C"});
        
        for (const auto& [position, label] : labels) {
            double labelY = barY - barHeight / 2 + position * barHeight;
            // Adjust top label position to stay within white box
            if (position == 1.0) {
                labelY -= textHeight * 0.8;  // Move top label down
            }
            // Text position needs to be in scaled coordinates for SVG::Text
            // Position text closer to the color bar
            double textX = (barX + barWidth * 0.6) * _scale;
            double textY = -labelY * _scale;  // Note: SVG Y is inverted
            auto* text = _root.add_child<SVG::Text>(textX, textY, escape_xml(label));
            text->set_attr("font-size", std::to_string(barHeight * _scale * 0.08));
            text->set_attr("fill", textColor);
            text->set_attr("text-anchor", "start");
        }
        
        // Update viewBox to include the color bar
        double colorBarRight = barX - barWidth/2 + whiteBgWidth + whiteBgPaddingX;
        double colorBarTop = barY + barHeight / 2 + whiteBgPaddingY;
        double colorBarBottom = barY - barHeight / 2 - whiteBgPaddingY;
        
        // Find overall bounds
        double newMinX = minX;
        double newMaxX = std::max(maxX, colorBarRight);
        double newMinY = std::min(minY, colorBarBottom);
        double newMaxY = std::max(maxY, colorBarTop);
        
        double viewBoxWidth = newMaxX - newMinX;
        double viewBoxHeight = newMaxY - newMinY;
        
        // Update the image dimensions only (viewBox will be set by autoscale in export_svg)
        _imageWidth = viewBoxWidth;
        _imageHeight = viewBoxHeight;
    }
}

std::string Painter::export_svg() {
    // Autoscale to fit all content before exporting, except a wire drawing, which paint_wire
    // already framed with the wire's own canvas.
    if (!_frameFixedByWire && !_frameFixedByPlot) {
        _root.autoscale();
    }
    
    std::string svgString;
    
    // For toroidal cores, ensure symmetric viewBox and flip Y-axis so the SVG
    // matches the physical/3D coordinate system (Y pointing up instead of SVG convention Y-down)
    if (_coreFamily.has_value() && _coreFamily.value() == CoreShapeFamily::T) {
        // Parse the current viewBox attribute
        auto viewBoxAttr = _root.attr.find("viewBox");
        if (viewBoxAttr != _root.attr.end()) {
            std::stringstream viewBoxStream(viewBoxAttr->second);
            double minX, minY, width, height;
            viewBoxStream >> minX >> minY >> width >> height;
            
            double maxX = minX + width;
            double maxY = minY + height;
            
            // Calculate maximum extent from origin (0,0) in each direction
            // For toroidal cores, the center should be at (0,0)
            double maxExtent = std::max({
                std::abs(minX), std::abs(maxX),
                std::abs(minY), std::abs(maxY)
            });
            
            // Create symmetric viewBox centered on origin (0,0)
            double newMinX = -maxExtent;
            double newMinY = -maxExtent;
            double newWidth = 2.0 * maxExtent;
            double newHeight = 2.0 * maxExtent;
            
            // Update the viewBox and dimensions for a square SVG
            std::stringstream newViewBox;
            newViewBox << std::fixed << std::setprecision(2)
                    << newMinX << " "
                    << newMinY << " "
                    << newWidth << " "
                    << newHeight;
            _root.set_attr("viewBox", newViewBox.str());
            _root.set_attr("width", newWidth);
            _root.set_attr("height", newHeight);
        }
        
        // Get the SVG string and wrap the content in a group that flips Y-axis
        // This converts from SVG convention (Y-down) to physical convention (Y-up)
        svgString = std::string(_root);
        
        // Find the end of the opening <svg ...> tag
        auto svgTagEnd = svgString.find('>');
        if (svgTagEnd != std::string::npos) {
            // Find the closing </svg> tag
            auto closingTag = svgString.rfind("</svg>");
            if (closingTag != std::string::npos) {
                std::string opening = svgString.substr(0, svgTagEnd + 1);
                std::string content = svgString.substr(svgTagEnd + 1, closingTag - svgTagEnd - 1);
                std::string closing = svgString.substr(closingTag);
                svgString = opening + "\n<g transform=\"scale(1,-1)\">" + content + "</g>\n" + closing;
            }
        }
    }
    else {
        svgString = std::string(_root);
    }
    
    if (!_filepath.empty()) {
        // _filepath is the target directory (the ctor strips the filename).
        // create_directories (plural) builds any missing nested components, not
        // just one level; and an unchecked ofstream silently dropped the SVG on
        // an open failure (read-only dir, bad path).
        if (!std::filesystem::exists(_filepath)) {
            std::filesystem::create_directories(_filepath);
        }
        auto outputPath = _filepath;
        outputPath.replace_filename(_filename);
        std::ofstream outfile(outputPath);
        if (!outfile.is_open()) {
            throw std::runtime_error("Failed to open SVG output file for writing: " + outputPath.string());
        }
        outfile << svgString;
    }
    return svgString;
}

void Painter::paint_waveform_svg(
    const Waveform& waveform,
    const std::string& name,
    const std::string& color,
    double xOffset,
    double yOffset,
    double plotWidth,
    double plotHeight) {
    
    auto data = waveform.get_data();
    if (data.empty()) return;
    
    std::optional<std::vector<double>> timeOpt = waveform.get_time();
    std::vector<double> time;
    if (timeOpt && !timeOpt->empty()) {
        time = timeOpt.value();
    } else {
        // Generate time axis from 0 to 1
        time.resize(data.size());
        for (size_t i = 0; i < data.size(); ++i) {
            time[i] = static_cast<double>(i) / static_cast<double>(data.size() - 1);
        }
    }
    
    // Find min/max for scaling
    double minVal = *std::min_element(data.begin(), data.end());
    double maxVal = *std::max_element(data.begin(), data.end());
    double minTime = *std::min_element(time.begin(), time.end());
    double maxTime = *std::max_element(time.begin(), time.end());
    
    // Add padding
    double valRange = maxVal - minVal;
    if (valRange < 1e-12) valRange = 1.0;
    double timeRange = maxTime - minTime;
    if (timeRange < 1e-12) timeRange = 1.0;
    
    minVal -= valRange * 0.1;
    maxVal += valRange * 0.1;
    valRange = maxVal - minVal;
    
    // Create path string
    std::stringstream pathData;
    for (size_t i = 0; i < data.size(); ++i) {
        double x = xOffset + ((time[i] - minTime) / timeRange) * plotWidth;
        double y = yOffset + plotHeight - ((data[i] - minVal) / valRange) * plotHeight;
        
        if (i == 0) {
            pathData << "M " << x << " " << y;
        } else {
            pathData << " L " << x << " " << y;
        }
    }
    
    // Add path element
    std::string cssClassName = generate_random_string();
    _root.style("." + cssClassName)
        .set_attr("fill", "none")
        .set_attr("stroke", color)
        .set_attr("stroke-width", "1.5");
    
    auto* path = _root.add_child<SVG::Path>();
    path->set_attr("d", pathData.str());
    path->set_attr("class", cssClassName);
    
    // Add label
    auto* text = _root.add_child<SVG::Text>(xOffset + 5, yOffset + 15, escape_xml(name));
    text->set_attr("font-size", "12");
    text->set_attr("fill", color);
    
    // Add axis lines
    std::string axisClass = generate_random_string();
    _root.style("." + axisClass)
        .set_attr("stroke", "#888888")
        .set_attr("stroke-width", "1")
        .set_attr("fill", "none");
    
    // SVG::Line constructor takes (x1, x2, y1, y2) - NOT (x1, y1, x2, y2)
    
    // X-axis (bottom) - horizontal line from left to right at bottom of plot
    auto* xAxis = _root.add_child<SVG::Line>(xOffset, xOffset + plotWidth, yOffset + plotHeight, yOffset + plotHeight);
    xAxis->set_attr("class", axisClass);
    
    // Y-axis (left) - vertical line from top to bottom at left of plot
    auto* yAxis = _root.add_child<SVG::Line>(xOffset, xOffset, yOffset, yOffset + plotHeight);
    yAxis->set_attr("class", axisClass);
    
    // X-axis top border
    auto* xAxisTop = _root.add_child<SVG::Line>(xOffset, xOffset + plotWidth, yOffset, yOffset);
    xAxisTop->set_attr("class", axisClass);
    
    // Y-axis right border  
    auto* yAxisRight = _root.add_child<SVG::Line>(xOffset + plotWidth, xOffset + plotWidth, yOffset, yOffset + plotHeight);
    yAxisRight->set_attr("class", axisClass);
    
    // Add value labels
    std::stringstream maxLabel, minLabel;
    maxLabel << std::scientific << std::setprecision(2) << maxVal;
    minLabel << std::scientific << std::setprecision(2) << minVal;
    
    auto* maxText = _root.add_child<SVG::Text>(xOffset - 60, yOffset + 12, escape_xml(maxLabel.str()));
    maxText->set_attr("font-size", "10");
    maxText->set_attr("fill", "#666666");
    
    auto* minText = _root.add_child<SVG::Text>(xOffset - 60, yOffset + plotHeight, escape_xml(minLabel.str()));
    minText->set_attr("font-size", "10");
    minText->set_attr("fill", "#666666");
}

std::string Painter::paint_operating_point_waveforms(
    const OperatingPoint& operatingPoint,
    const std::string& title,
    double width,
    double height) {
    
    std::vector<Waveform> waveforms;
    std::vector<std::string> waveformNames;
    
    const auto& excitations = operatingPoint.get_excitations_per_winding();
    
    // Collect all windings' voltage and current waveforms
    for (size_t i = 0; i < excitations.size(); ++i) {
        const auto& excitation = excitations[i];
        std::string windingName = excitation.get_name().value_or("Winding " + std::to_string(i));
        
        // Add voltage waveform if present
        if (excitation.get_voltage() && excitation.get_voltage()->get_waveform()) {
            waveforms.push_back(excitation.get_voltage()->get_waveform().value());
            waveformNames.push_back(windingName + " Voltage (V)");
        }
        
        // Add current waveform if present
        if (excitation.get_current() && excitation.get_current()->get_waveform()) {
            waveforms.push_back(excitation.get_current()->get_waveform().value());
            waveformNames.push_back(windingName + " Current (A)");
        }
    }
    
    if (waveforms.empty()) {
        return "";  // No waveforms to plot
    }
    
    // Reset root SVG
    _root = SVG::SVG();
    _root.set_attr("width", std::to_string(static_cast<int>(width)));
    _root.set_attr("height", std::to_string(static_cast<int>(height)));
    _root.set_attr("viewBox", "0 0 " + std::to_string(static_cast<int>(width)) + " " + std::to_string(static_cast<int>(height)));
    
    // Add white background
    auto* bg = _root.add_child<SVG::Rect>(0, 0, width, height);
    bg->set_attr("fill", "#ffffff");
    
    // Add title
    auto* titleText = _root.add_child<SVG::Text>(width / 2, 25, escape_xml(title));
    titleText->set_attr("font-size", "16");
    titleText->set_attr("font-weight", "bold");
    titleText->set_attr("text-anchor", "middle");
    titleText->set_attr("fill", "#333333");
    
    // Calculate layout
    size_t numPlots = waveforms.size();
    double margin = 80;
    double plotSpacing = 20;
    double availableHeight = height - margin - 40;  // Top and bottom margins
    double plotHeight = (availableHeight - (numPlots - 1) * plotSpacing) / numPlots;
    double plotWidth = width - 2 * margin;
    
    // Color palette
    std::vector<std::string> colors = {
        "#1f77b4",  // Blue
        "#ff7f0e",  // Orange
        "#2ca02c",  // Green
        "#d62728",  // Red
        "#9467bd",  // Purple
        "#8c564b",  // Brown
        "#e377c2",  // Pink
        "#7f7f7f",  // Gray
        "#bcbd22",  // Olive
        "#17becf"   // Cyan
    };
    
    // Draw each waveform
    for (size_t i = 0; i < numPlots; ++i) {
        double yOffset = 50 + i * (plotHeight + plotSpacing);
        std::string color = colors[i % colors.size()];
        
        paint_waveform_svg(waveforms[i], waveformNames[i], color, margin, yOffset, plotWidth, plotHeight);
    }
    
    return export_svg();
}

std::string Painter::paint_thermal_circuit_schematic(
    const std::vector<ThermalNetworkNode>& nodes,
    const std::vector<ThermalResistanceElement>& resistances,
    double width,
    double height,
    bool showQuadrantLabels) {
    
    // Configurable colors for thermal visualization
    const std::string COLOR_AMBIENT = "#4CAF50";      // Green - exposed to ambient air
    const std::string COLOR_CONDUCTION = "#FF9800";   // Orange - thermal conduction
    const std::string COLOR_NO_CONNECTION = "#795548"; // Brown - no thermal path
    
    // Create a new SVG root for the schematic
    _root = SVG::SVG();
    _root.set_attr("width", std::to_string(static_cast<int>(width)));
    _root.set_attr("height", std::to_string(static_cast<int>(height)));
    _root.set_attr("viewBox", "0 0 " + std::to_string(static_cast<int>(width)) + " " + std::to_string(static_cast<int>(height)));
    
    // Add white background
    auto* bg = _root.add_child<SVG::Rect>(0, 0, width, height);
    bg->set_attr("fill", "#ffffff");
    
    if (nodes.empty()) {
        return export_svg();
    }
    
    // Detect if this is a concentric core (not toroidal) - needed for proper scaling
    bool isConcentricCore = false;
    for (const auto& node : nodes) {
        if (node.part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
            node.part == ThermalNodePartType::CORE_LATERAL_COLUMN ||
            node.part == ThermalNodePartType::CORE_TOP_YOKE ||
            node.part == ThermalNodePartType::CORE_BOTTOM_YOKE) {
            isConcentricCore = true;
            break;
        }
    }
    
    // =========================================================================
    // Calculate minimum node separation and scale factor for schematic
    // This ensures nodes don't overlap, especially with quadrant visualization
    // =========================================================================
    double minNodeSeparation = std::numeric_limits<double>::max();
    
    // Find minimum distance between ANY two non-ambient nodes (not just connected ones)
    // This is critical for dense layouts like T36 with many turns
    for (size_t i = 0; i < nodes.size(); i++) {
        if (nodes[i].isAmbient()) continue;
        // Skip insulation layer nodes for min separation calculation
        if (nodes[i].part == ThermalNodePartType::INSULATION_LAYER) continue;
        
        for (size_t j = i + 1; j < nodes.size(); j++) {
            if (nodes[j].isAmbient()) continue;
            // Skip insulation layer nodes for min separation calculation
            if (nodes[j].part == ThermalNodePartType::INSULATION_LAYER) continue;
            
            // Calculate 3D Euclidean distance between nodes
            double dx = nodes[i].physicalCoordinates.size() >= 1 && nodes[j].physicalCoordinates.size() >= 1 ? 
                        nodes[i].physicalCoordinates[0] - nodes[j].physicalCoordinates[0] : 0.0;
            double dy = nodes[i].physicalCoordinates.size() >= 2 && nodes[j].physicalCoordinates.size() >= 2 ? 
                        nodes[i].physicalCoordinates[1] - nodes[j].physicalCoordinates[1] : 0.0;
            double dz = nodes[i].physicalCoordinates.size() >= 3 && nodes[j].physicalCoordinates.size() >= 3 ? 
                        nodes[i].physicalCoordinates[2] - nodes[j].physicalCoordinates[2] : 0.0;
            double dist = std::sqrt(dx*dx + dy*dy + dz*dz);
            
            if (dist > 1e-6) {  // Avoid zero distances
                minNodeSeparation = std::min(minNodeSeparation, dist);
            }
        }
    }
    
    // Define node visualization requirements (in SVG units)
    double nodeCircleRadius = 8.0;       // Radius of node circles (base)
    double nodeQuadrantRadius = nodeCircleRadius * 1.15;  // Extended radius with quadrants
    double minClearance = 12.0;          // Minimum clearance between node edges
    
    // Calculate required SVG space between node centers
    // We need: 2 node radii (with quadrants) + minimum clearance
    double minSvgSpaceNeeded = 2 * nodeQuadrantRadius + minClearance;
    
    // Calculate scale factor automatically from minimum node separation
    // scaleFactor = SVG_pixels / physical_meters
    // For the smallest separation, we need at least minSvgSpaceNeeded pixels
    double scaleFactor = 5000.0;  // Fallback if no valid distances found
    
    if (minNodeSeparation < std::numeric_limits<double>::max() && minNodeSeparation > 1e-6) {
        // Calculate exact scale needed for minimum separation
        scaleFactor = minSvgSpaceNeeded / minNodeSeparation;
        
        // Add 150% safety margin for comfortable spacing and clear resistor display
        scaleFactor *= 2.5;
        
        // Ensure minimum practical scale
        scaleFactor = std::max(1000.0, scaleFactor);
    }
    
    // Find bounding box of all nodes in physical coordinates
    // Skip nodes with invalid coordinates (outside reasonable range of -10 to 10 meters)
    double minX = std::numeric_limits<double>::max();
    double maxX = std::numeric_limits<double>::lowest();
    double minY = std::numeric_limits<double>::max();
    double maxY = std::numeric_limits<double>::lowest();
    
    const double REASONABLE_COORD_LIMIT = 10.0;  // 10 meters is way larger than any magnetic component
    
    for (const auto& node : nodes) {
        if (!node.isAmbient() && node.physicalCoordinates.size() >= 2) {
            // Skip insulation layer nodes for bounding box calculation
            // They can be positioned far from turns and cause excessive scaling
            if (node.part == ThermalNodePartType::INSULATION_LAYER) {
                continue;
            }
            
            double x = node.physicalCoordinates[0];
            double y = node.physicalCoordinates[1];
            
            // Skip nodes with unreasonable coordinates (likely corrupted or uninitialized)
            if (std::abs(x) > REASONABLE_COORD_LIMIT || std::abs(y) > REASONABLE_COORD_LIMIT) {
                std::cerr << "Warning: Node '" << node.name << "' has invalid coordinates (" 
                          << x << ", " << y << "), skipping in schematic" << std::endl;
                continue;
            }
            
            minX = std::min(minX, x);
            maxX = std::max(maxX, x);
            minY = std::min(minY, y);
            maxY = std::max(maxY, y);
        }
    }
    
    // Calculate required SVG canvas size based on physical dimensions
    double physicalWidth = (maxX - minX) * scaleFactor;
    double physicalHeight = (maxY - minY) * scaleFactor;
    
    // Add margins
    double margin = 80;
    double schematicWidth = physicalWidth + 2 * margin;
    double schematicHeight = physicalHeight + 2 * margin;  // Removed extra space for legend
    
    // Update SVG dimensions if using magnetic coordinates
    if (schematicWidth > 100 && schematicHeight > 100) {
        _root.set_attr("width", std::to_string(static_cast<int>(schematicWidth)));
        _root.set_attr("height", std::to_string(static_cast<int>(schematicHeight)));
        _root.set_attr("viewBox", "0 0 " + std::to_string(static_cast<int>(schematicWidth)) + " " + 
                                    std::to_string(static_cast<int>(schematicHeight)));
        
        // Update background
        bg->set_attr("width", std::to_string(schematicWidth));
        bg->set_attr("height", std::to_string(schematicHeight));
        
        // Use scaled magnetic coordinates for layout
        width = schematicWidth;
        height = schematicHeight;
    }
    
    // =========================================================================
    // End of scaling calculation
    // =========================================================================
    
    // Categorize nodes by part type
    std::vector<const ThermalNetworkNode*> coreNodes;
    std::map<int, std::vector<const ThermalNetworkNode*>> coilNodesByWinding;
    
    for (const auto& node : nodes) {
        if (node.part == ThermalNodePartType::AMBIENT) {
            // Ambient node - no visualization needed
            continue;
        }
        
        // Skip nodes with invalid coordinates
        if (node.physicalCoordinates.size() >= 2) {
            double x = node.physicalCoordinates[0];
            double y = node.physicalCoordinates[1];
            if (std::abs(x) > REASONABLE_COORD_LIMIT || std::abs(y) > REASONABLE_COORD_LIMIT) {
                continue;  // Skip invalid nodes
            }
        }
        
        if (node.part == ThermalNodePartType::TURN) {
            // Extract winding index from windingIndex field or name
            int windingIdx = 0;
            if (node.windingIndex.has_value()) {
                windingIdx = node.windingIndex.value();
            }
            coilNodesByWinding[windingIdx].push_back(&node);
        } else {
            // All other parts are core nodes
            coreNodes.push_back(&node);
        }
    }
    
    // =========================================================================
    // GEOMETRIC LAYOUT: Use actual physical coordinates with calculated scaling
    // =========================================================================
    
    // Map node coordinates to SVG positions
    auto mapNodeToSvg = [&](const ThermalNetworkNode& node) -> std::pair<double, double> {
        if (node.physicalCoordinates.size() < 2) {
            // Fallback for nodes without coordinates
            return {width / 2, height / 2};
        }
        
        // Check for unreasonable coordinates
        double x = node.physicalCoordinates[0];
        double y = node.physicalCoordinates[1];
        if (std::abs(x) > REASONABLE_COORD_LIMIT || std::abs(y) > REASONABLE_COORD_LIMIT) {
            // Return a position off-screen for invalid nodes
            return {-1000, -1000};
        }
        
        // Map physical coordinates to SVG space
        // Physical: (node.physicalCoordinates[0], node.physicalCoordinates[1]) in meters
        // SVG: (margin to width-margin, margin to height-margin)
        
        double svgX = margin + (x - minX) * scaleFactor;
        double svgY = margin + (y - minY) * scaleFactor;
        
        return {svgX, svgY};
    };
    
    // Layout parameters
    double defaultNodeRadius = 8;  // Default size for core/ambient nodes
    
    // === GEOMETRIC LAYOUT ===
    // Nodes positioned based on their physical coordinates
    // Resistors drawn as connections between node positions
    // Ambient ground at bottom
    
    // Ground bus and ground symbol removed for cleaner visualization
    
    // === DRAW THERMAL RESISTANCES AS CONNECTIONS ===
    auto* resistorGroup = _root.add_child<SVG::Group>();
    resistorGroup->set_attr("id", "resistances");
    
    // Helper to get limit coordinate for a specific quadrant face from a node
    auto getQuadrantLimitCoordinate = [&](const ThermalNetworkNode& node, ThermalNodeFace face) -> std::optional<std::array<double, 3>> {
        for (const auto& quadrant : node.quadrants) {
            if (quadrant.face == face) {
                return quadrant.limitCoordinates;
            }
        }
        return std::nullopt;
    };
    
    // Helper function to draw a resistor symbol between two points
    auto drawResistor = [&](double x1, double y1, double x2, double y2, double resistance) {
        // Calculate line direction
        double dx = x2 - x1;
        double dy = y2 - y1;
        double length = std::sqrt(dx*dx + dy*dy);
        
        if (length < 1e-6) return;  // Skip zero-length resistors
        
        // Normalize
        double ux = dx / length;
        double uy = dy / length;
        
        // Perpendicular unit vector
        double px = -uy;
        double py = ux;
        
        // Resistor zigzag parameters
        double zigzagLength = 16.0;
        double zigzagWidth = 4.0;
        int numZigs = 4;
        
        // Start and end clearance from nodes
        double clearance = defaultNodeRadius + 2.0;
        
        // Calculate where zigzag should be centered between the two nodes
        double availableLength = length - 2 * clearance;
        double zigzagStartOffset = clearance + (availableLength - zigzagLength) / 2;
        
        // Zigzag start and end positions
        double zigzagStartX = x1 + ux * zigzagStartOffset;
        double zigzagStartY = y1 + uy * zigzagStartOffset;
        double zigzagEndX = zigzagStartX + ux * zigzagLength;
        double zigzagEndY = zigzagStartY + uy * zigzagLength;
        
        // Draw line from node1 to zigzag start
        auto* wire1 = resistorGroup->add_child<SVG::Line>(x1, zigzagStartX, y1, zigzagStartY);
        wire1->set_attr("stroke", "#666666");
        wire1->set_attr("stroke-width", "1");
        
        // Draw resistor zigzag
        std::stringstream pathData;
        pathData << "M " << zigzagStartX << " " << zigzagStartY;
        
        for (int i = 1; i <= numZigs; ++i) {
            double t = static_cast<double>(i) / numZigs;
            double sign = (i % 2 == 1) ? 1.0 : -1.0;
            double midX = zigzagStartX + ux * zigzagLength * t + px * zigzagWidth * sign;
            double midY = zigzagStartY + uy * zigzagLength * t + py * zigzagWidth * sign;
            pathData << " L " << midX << " " << midY;
        }
        pathData << " L " << zigzagEndX << " " << zigzagEndY;
        
        auto* zigzag = resistorGroup->add_child<SVG::Path>();
        zigzag->set_attr("d", pathData.str());
        zigzag->set_attr("stroke", "#666666");
        zigzag->set_attr("stroke-width", "1.5");
        zigzag->set_attr("fill", "none");
        
        // Draw line from zigzag end to node2
        auto* wire2 = resistorGroup->add_child<SVG::Line>(zigzagEndX, x2, zigzagEndY, y2);
        wire2->set_attr("stroke", "#666666");
        wire2->set_attr("stroke-width", "1");
        
        // Label resistance value at midpoint
        double labelX = (x1 + x2) / 2 + px * 10;
        double labelY = (y1 + y2) / 2 + py * 10;
        
        std::stringstream rStr;
        if (resistance >= 1000.0) {
            rStr << std::fixed << std::setprecision(1) << resistance / 1000.0 << "k";
        } else if (resistance >= 1.0) {
            rStr << std::fixed << std::setprecision(1) << resistance;
        } else {
            rStr << std::fixed << std::setprecision(0) << resistance * 1000.0 << "m";
        }
        rStr << "K/W";
        
        auto* rLabel = resistorGroup->add_child<SVG::Text>(labelX, labelY, escape_xml(rStr.str()));
        rLabel->set_attr("font-size", "6");
        rLabel->set_attr("fill", "#cc6600");
    };
    
    // Draw all resistances
    for (const auto& res : resistances) {
        const ThermalNetworkNode* node1 = nullptr;
        const ThermalNetworkNode* node2 = nullptr;
        if (res.nodeFromId < nodes.size()) node1 = &nodes[res.nodeFromId];
        if (res.nodeToId < nodes.size()) node2 = &nodes[res.nodeToId];
        
        if (!node1 || !node2) continue;
        if (node1->isAmbient() || node2->isAmbient()) continue;
        
        // Helper to get connection point for a node/quadrant
        auto getConnectionPoint = [&](const ThermalNetworkNode& node, ThermalNodeFace face) -> std::pair<double, double> {
            auto pos = mapNodeToSvg(node);
            
            // For nodes without specific faces, just return center position
            if (face == ThermalNodeFace::NONE) {
                return pos;
            }
            
            // Only TURN and INSULATION_LAYER nodes use limit coordinates for connection points
            bool useLimitCoords = (node.part == ThermalNodePartType::TURN || 
                                   node.part == ThermalNodePartType::INSULATION_LAYER);
            if (!useLimitCoords) {
                return pos;
            }
            
            // For turns and insulation layers, calculate offset based on face
            // For concentric: use horizontal/vertical offsets
            // For toroidal: use angled limit coordinates
            double offsetX = 0, offsetY = 0;
            
            if (isConcentricCore) {
                // Always try to use limit coordinates first (for both turns and insulation layers)
                auto limit = getQuadrantLimitCoordinate(node, face);
                if (limit && ((*limit)[0] != 0.0 || (*limit)[1] != 0.0)) {
                    double centerX = node.physicalCoordinates[0];
                    double centerY = node.physicalCoordinates[1];
                    offsetX = ((*limit)[0] - centerX) / 2.0 * scaleFactor;
                    offsetY = ((*limit)[1] - centerY) / 2.0 * scaleFactor;
                    return {pos.first + offsetX, pos.second + offsetY};
                }
                
                // Fallback: fixed horizontal/vertical offsets based on dimensions
                double nodeWidth = node.dimensions.width * scaleFactor / 2.0;
                double nodeHeight = node.dimensions.height * scaleFactor / 2.0;
                double radius = (nodeWidth + nodeHeight) / 4.0;  // Node radius in SVG coords
                
                switch (face) {
                    case ThermalNodeFace::RADIAL_INNER:   // Left (-X)
                        offsetX = -radius; offsetY = 0; break;
                    case ThermalNodeFace::RADIAL_OUTER:   // Right (+X)
                        offsetX = radius; offsetY = 0; break;
                    case ThermalNodeFace::TANGENTIAL_LEFT:  // Top (+Y)
                        offsetX = 0; offsetY = radius; break;
                    case ThermalNodeFace::TANGENTIAL_RIGHT: // Bottom (-Y)
                        offsetX = 0; offsetY = -radius; break;
                    default: break;
                }
                return {pos.first + offsetX, pos.second + offsetY};
            } else {
                // Toroidal: use angled limit coordinates from 3D geometry
                auto limit = getQuadrantLimitCoordinate(node, face);
                if (limit && ((*limit)[0] != 0.0 || (*limit)[1] != 0.0)) {
                    double centerX = node.physicalCoordinates[0];
                    double centerY = node.physicalCoordinates[1];
                    offsetX = ((*limit)[0] - centerX) / 2.0 * scaleFactor;
                    offsetY = ((*limit)[1] - centerY) / 2.0 * scaleFactor;
                    return {pos.first + offsetX, pos.second + offsetY};
                }
            }
            return pos;
        };
        
        // Get connection points
        auto [x1, y1] = getConnectionPoint(*node1, res.quadrantFrom);
        auto [x2, y2] = getConnectionPoint(*node2, res.quadrantTo);
        
        // Connection points calculated - proceed with drawing
        
        // Draw conduction as full resistor symbols
        if (res.type == HeatTransferType::CONDUCTION) {
            drawResistor(x1, y1, x2, y2, res.resistance);
        } else {
            // Use dashed line for convection/radiation
            auto* line = resistorGroup->add_child<SVG::Line>(x1, x2, y1, y2);
            if (res.type == HeatTransferType::NATURAL_CONVECTION || 
                res.type == HeatTransferType::FORCED_CONVECTION) {
                line->set_attr("stroke", "#3399ff");
                line->set_attr("stroke-dasharray", "3,2");
            } else {
                line->set_attr("stroke", "#ff6600");
                line->set_attr("stroke-dasharray", "2,1");
            }
            line->set_attr("stroke-width", "1");
            line->set_attr("opacity", "0.6");
        }
    }
    
    // === DRAW NODES ===
    auto* nodesGroup = _root.add_child<SVG::Group>();
    nodesGroup->set_attr("id", "nodes");
    
    // Draw core nodes (placeholder - will add quadrants after helper functions)
    std::vector<const ThermalNetworkNode*> coreNodesForQuadrants = coreNodes;
    
    // Helper to get surface coverage for a specific face from the node's quadrants
    auto getSurfaceCoverage = [&](const ThermalNetworkNode& node, ThermalNodeFace face) -> double {
        for (const auto& quadrant : node.quadrants) {
            if (quadrant.face == face) {
                return quadrant.surfaceCoverage;
            }
        }
        return 1.0;  // Default: fully exposed if quadrant not found
    };
    
    // Helper to check if a specific face has convection to ambient
    auto hasConvectionToAmbientOnFace = [&](size_t nodeIdx, ThermalNodeFace face, double nodeAngle) -> bool {
        const auto& node = nodes[nodeIdx];
        for (const auto& res : resistances) {
            if ((res.nodeFromId == nodeIdx || res.nodeToId == nodeIdx) &&
                (res.type == HeatTransferType::NATURAL_CONVECTION || 
                 res.type == HeatTransferType::FORCED_CONVECTION)) {
                size_t otherIdx = (res.nodeFromId == nodeIdx) ? res.nodeToId : res.nodeFromId;
                if (otherIdx < nodes.size() && nodes[otherIdx].isAmbient()) {
                    // For turn nodes: check which face connects to ambient
                    if (node.part == ThermalNodePartType::TURN) {
                        // Check which face actually has the convection connection
                        ThermalNodeFace connectedFace = (res.nodeFromId == nodeIdx) ? res.quadrantFrom : res.quadrantTo;
                        if (face == connectedFace) return true;  // Found matching face
                        // Otherwise continue checking other resistances
                    }
                    // For core nodes: check which faces connect to ambient AND have surface coverage > 0
                    else if (node.part == ThermalNodePartType::CORE_TOROIDAL_SEGMENT) {
                        // Toroidal core: only RADIAL_INNER and RADIAL_OUTER face ambient
                        // Check surface coverage - if fully covered (coverage = 0), no convection
                        if (face == ThermalNodeFace::RADIAL_INNER || face == ThermalNodeFace::RADIAL_OUTER) {
                            double coverage = getSurfaceCoverage(node, face);
                            return coverage > 0.01;  // Exposed if coverage > 1%
                        }
                        return false;  // Tangential faces don't have ambient convection
                    }
                    else if (node.part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
                             node.part == ThermalNodePartType::CORE_LATERAL_COLUMN ||
                             node.part == ThermalNodePartType::CORE_TOP_YOKE ||
                             node.part == ThermalNodePartType::CORE_BOTTOM_YOKE) {
                        return true;  // Other core types: all exposed surfaces
                    }
                    // For insulation layer nodes: only radial faces connect to ambient
                    else if (node.part == ThermalNodePartType::INSULATION_LAYER) {
                        // Check which face actually has the convection connection
                        ThermalNodeFace connectedFace = (res.nodeFromId == nodeIdx) ? res.quadrantFrom : res.quadrantTo;
                        // Only RADIAL_INNER and RADIAL_OUTER faces should show convection
                        if (face == connectedFace && 
                            (face == ThermalNodeFace::RADIAL_INNER || face == ThermalNodeFace::RADIAL_OUTER)) {
                            return true;
                        }
                        // TANGENTIAL faces should not show convection (left unconnected)
                        return false;
                    }
                }
            }
        }
        return false;
    };
    
    // Helper to check if a specific face has conduction connection
    auto hasConductionConnectionOnFace = [&](size_t nodeIdx, ThermalNodeFace face, double nodeAngle) -> bool {
        for (const auto& res : resistances) {
            if (res.type == HeatTransferType::CONDUCTION) {
                // Check if this resistance connects to the given node on the given face
                if (res.nodeFromId == nodeIdx && res.quadrantFrom == face) {
                    return true;
                }
                if (res.nodeToId == nodeIdx && res.quadrantTo == face) {
                    return true;
                }
            }
        }
        return false;
    };
    
    // Helper to draw a pie slice (ring quadrant)
    auto drawPieSlice = [&](double cx, double cy, double radius, double startAngleDeg, double endAngleDeg, 
                            const std::string& color, double opacity) {
        double startAngle = startAngleDeg * M_PI / 180.0;
        double endAngle = endAngleDeg * M_PI / 180.0;
        
        double x1 = cx + radius * std::cos(startAngle);
        double y1 = cy + radius * std::sin(startAngle);
        double x2 = cx + radius * std::cos(endAngle);
        double y2 = cy + radius * std::sin(endAngle);
        
        std::stringstream pathData;
        pathData << "M " << cx << " " << cy;
        pathData << " L " << x1 << " " << y1;
        
        int largeArc = (endAngleDeg - startAngleDeg > 180) ? 1 : 0;
        pathData << " A " << radius << " " << radius << " 0 " << largeArc << " 1 " << x2 << " " << y2;
        pathData << " Z";
        
        auto* slice = nodesGroup->add_child<SVG::Path>();
        slice->set_attr("d", pathData.str());
        slice->set_attr("fill", color);
        slice->set_attr("opacity", std::to_string(opacity));
        slice->set_attr("stroke", "#222222");
        slice->set_attr("stroke-width", "0.5");
    };
    
    // Check if insulation layers exist in the model
    bool hasInsulationLayers = false;
    for (const auto& node : nodes) {
        if (node.part == ThermalNodePartType::INSULATION_LAYER) {
            hasInsulationLayers = true;
            break;
        }
    }
    
    // Draw core nodes with quadrants
    for (const auto* node : coreNodesForQuadrants) {
        // Find node index in full nodes array
        size_t nodeIdx = 0;
        for (size_t i = 0; i < nodes.size(); i++) {
            if (&nodes[i] == node) {
                nodeIdx = i;
                break;
            }
        }
        
        auto [x, y] = mapNodeToSvg(*node);
        
        // For concentric cores, use fixed orientation:
        // RADIAL_INNER: toward central column (-X direction) -> slice at 180°
        // RADIAL_OUTER: toward lateral column (+X direction) -> slice at 0°
        // TANGENTIAL_LEFT: toward top (+Y direction) -> slice at 90°
        // TANGENTIAL_RIGHT: toward bottom (-Y direction) -> slice at 270°
        bool isConcentric = (node->part == ThermalNodePartType::CORE_CENTRAL_COLUMN ||
                            node->part == ThermalNodePartType::CORE_LATERAL_COLUMN ||
                            node->part == ThermalNodePartType::CORE_TOP_YOKE ||
                            node->part == ThermalNodePartType::CORE_BOTTOM_YOKE ||
                            node->part == ThermalNodePartType::BOBBIN_CENTRAL_COLUMN ||
                            node->part == ThermalNodePartType::BOBBIN_TOP_YOKE ||
                            node->part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE);
        
        // Node circle (base) - white with connection colors on quadrants
        auto* circle = nodesGroup->add_child<SVG::Circle>(x, y, defaultNodeRadius);
        circle->set_attr("fill", "#ffffff");
        circle->set_attr("stroke", "#333333");
        circle->set_attr("stroke-width", "1.5");
        
        // Draw 4 slices on each core node
        std::array<ThermalNodeFace, 4> quadrants = {
            ThermalNodeFace::RADIAL_OUTER,
            ThermalNodeFace::RADIAL_INNER,
            ThermalNodeFace::TANGENTIAL_LEFT,
            ThermalNodeFace::TANGENTIAL_RIGHT
        };
        
        for (int q = 0; q < 4; q++) {
            double sliceStartAngle = 0;
            
            if (isConcentric) {
                // Fixed orientation for concentric cores
                switch (quadrants[q]) {
                    case ThermalNodeFace::RADIAL_OUTER:  // Toward lateral column (+X)
                        sliceStartAngle = -45;
                        break;
                    case ThermalNodeFace::RADIAL_INNER:  // Toward central column (-X)
                        sliceStartAngle = 135;
                        break;
                    case ThermalNodeFace::TANGENTIAL_LEFT:  // Toward top (+Y)
                        sliceStartAngle = 45;
                        break;
                    case ThermalNodeFace::TANGENTIAL_RIGHT:  // Toward bottom (-Y)
                        sliceStartAngle = 225;
                        break;
                    default:
                        sliceStartAngle = q * 90 - 45;
                        break;
                }
            } else {
                // Toroidal: Orient slices based on node's angular position
                double nodeAngle = std::atan2(node->physicalCoordinates.size() >= 2 ? node->physicalCoordinates[1] : 0,
                                             node->physicalCoordinates.size() >= 1 ? node->physicalCoordinates[0] : 1);
                switch (quadrants[q]) {
                    case ThermalNodeFace::RADIAL_OUTER:
                        sliceStartAngle = nodeAngle * 180.0 / M_PI - 45;
                        break;
                    case ThermalNodeFace::RADIAL_INNER:
                        sliceStartAngle = (nodeAngle + M_PI) * 180.0 / M_PI - 45;
                        break;
                    case ThermalNodeFace::TANGENTIAL_LEFT:
                        sliceStartAngle = (nodeAngle + M_PI/2) * 180.0 / M_PI - 45;
                        break;
                    case ThermalNodeFace::TANGENTIAL_RIGHT:
                        sliceStartAngle = (nodeAngle - M_PI/2) * 180.0 / M_PI - 45;
                        break;
                    default:
                        sliceStartAngle = q * 90 - 45;
                        break;
                }
            }
            double sliceEndAngle = sliceStartAngle + 90;
            
            // Determine color based on connections and surface coverage for this specific quadrant
            std::string sliceColor;
            
            // Get surface coverage for this quadrant (if available)
            double coverage = getSurfaceCoverage(*node, quadrants[q]);
            
            if (hasConductionConnectionOnFace(nodeIdx, quadrants[q], 0)) {
                sliceColor = COLOR_CONDUCTION;  // Orange: connected via conduction (priority)
            } else if (hasConvectionToAmbientOnFace(nodeIdx, quadrants[q], 0)) {
                sliceColor = COLOR_AMBIENT;  // Green: exposed to air
            } else if (!hasInsulationLayers && coverage > 0.5) {
                // Surface coverage > 50% means mostly exposed to air
                // Only use this when insulation layers are NOT present
                sliceColor = COLOR_AMBIENT;  // Green: mostly exposed
            } else {
                // No explicit connection and mostly covered
                sliceColor = COLOR_NO_CONNECTION;  // Brown: mostly covered
            }
            
            drawPieSlice(x, y, defaultNodeRadius * 1.15, sliceStartAngle, sliceEndAngle, sliceColor, 0.6);
        }
        
        // Temperature label
        std::stringstream tStr;
        tStr << std::fixed << std::setprecision(0) << node->temperature << "°";
        auto* tLabel = nodesGroup->add_child<SVG::Text>(x, y + 3, escape_xml(tStr.str()));
        tLabel->set_attr("font-size", "7");
        tLabel->set_attr("text-anchor", "middle");
        tLabel->set_attr("fill", "#ffffff");
        tLabel->set_attr("font-weight", "bold");
        
        // Node name based on type
        std::string nodeLabel = "C";
        if (node->part == ThermalNodePartType::BOBBIN_CENTRAL_COLUMN ||
            node->part == ThermalNodePartType::BOBBIN_TOP_YOKE ||
            node->part == ThermalNodePartType::BOBBIN_BOTTOM_YOKE) {
            nodeLabel = "B";
        } else if (node->part == ThermalNodePartType::INSULATION_LAYER) {
            // Use full name for insulation layers (e.g., "IL_0_0_i")
            nodeLabel = node->name;
        }
        auto* nameLabel = nodesGroup->add_child<SVG::Text>(x, y + defaultNodeRadius + 10, escape_xml(nodeLabel));
        nameLabel->set_attr("font-size", "6");
        nameLabel->set_attr("text-anchor", "middle");
        nameLabel->set_attr("fill", "#666666");
    }
    
    // Draw insulation layer nodes with black dots at limit coordinates
    for (const auto* node : coreNodesForQuadrants) {
        if (node->part != ThermalNodePartType::INSULATION_LAYER) continue;
        
        [[maybe_unused]] auto [x, y] = mapNodeToSvg(*node);
        
        // Draw black dots at quadrant limit coordinates
        for (const auto& quadrant : node->quadrants) {
            if (quadrant.face == ThermalNodeFace::NONE) continue;
            
            // Calculate limit position in SVG coordinates
            double centerX = node->physicalCoordinates[0];
            double centerY = node->physicalCoordinates[1];
            double offsetX = quadrant.limitCoordinates[0] - centerX;
            double offsetY = quadrant.limitCoordinates[1] - centerY;
            
            // Scale to match visual node size (same as turn nodes)
            double limitX = margin + (centerX + offsetX / 2.0 - minX) * scaleFactor;
            double limitY = margin + (centerY + offsetY / 2.0 - minY) * scaleFactor;
            
            // Draw small black dot
            auto* limitDot = nodesGroup->add_child<SVG::Circle>(limitX, limitY, 2.0);
            limitDot->set_attr("fill", "#000000");
            limitDot->set_attr("stroke", "none");
        }
    }
    
    // Helper function to draw a triangle quadrant
    auto drawTriangleQuadrant = [&](double cx, double cy, double width, double height, 
                                     double angleRad, ThermalNodeFace face,
                                     const std::string& color, double opacity) {
        // For rectangular wire, draw pie-slice style quadrants
        // Each quadrant is a triangle from center to two adjacent corners
        double halfW = width / 2.0;
        double halfH = height / 2.0;
        
        // Local corner coordinates (before rotation):
        // top-left:    (-halfW, -halfH)
        // top-right:   (+halfW, -halfH)
        // bottom-right:(+halfW, +halfH)
        // bottom-left: (-halfW, +halfH)
        
        auto rotate = [&](double lx, double ly) -> std::pair<double, double> {
            double rx = cx + lx * std::cos(angleRad) - ly * std::sin(angleRad);
            double ry = cy + lx * std::sin(angleRad) + ly * std::cos(angleRad);
            return {rx, ry};
        };
        
        // Calculate all four corners in screen space
        auto tl = rotate(-halfW, -halfH);  // top-left
        auto tr = rotate(+halfW, -halfH);  // top-right
        auto br = rotate(+halfW, +halfH);  // bottom-right
        auto bl = rotate(-halfW, +halfH);  // bottom-left
        
        // For toroidal geometry, "inner" means toward the center of the toroid
        // and "outer" means away from the center. 
        // The node's angle (angleRad) points from the toroid center to the node.
        // So RADIAL_INNER is toward angleRad + PI, RADIAL_OUTER is toward angleRad.
        // We determine inner vs outer by comparing each corner's angle to the node's angle.
        
        auto cornerAngle = [&](const std::pair<double, double>& p) {
            return std::atan2(p.second - cy, p.first - cx);  // Angle from node center to corner
        };
        
        // Normalize angle to [0, 2*PI)
        auto normalize = [&](double a) {
            while (a < 0) a += 2 * M_PI;
            while (a >= 2 * M_PI) a -= 2 * M_PI;
            return a;
        };
        
        double nodeAngleNorm = normalize(angleRad);
        double innerDirection = normalize(nodeAngleNorm + M_PI);  // Toward center
        double outerDirection = normalize(nodeAngleNorm);          // Away from center
        
        // Calculate angular distance from inner/outer direction for each corner
        auto angularDist = [&](double a, double ref) {
            double d = std::abs(normalize(a - ref));
            if (d > M_PI) d = 2 * M_PI - d;
            return d;
        };
        
        struct Corner { std::pair<double, double> p; double angle; double innerDist; double outerDist; const char* name; };
        Corner corners[4] = {
            {tl, cornerAngle(tl), angularDist(cornerAngle(tl), innerDirection), angularDist(cornerAngle(tl), outerDirection), "tl"},
            {tr, cornerAngle(tr), angularDist(cornerAngle(tr), innerDirection), angularDist(cornerAngle(tr), outerDirection), "tr"},
            {br, cornerAngle(br), angularDist(cornerAngle(br), innerDirection), angularDist(cornerAngle(br), outerDirection), "br"},
            {bl, cornerAngle(bl), angularDist(cornerAngle(bl), innerDirection), angularDist(cornerAngle(bl), outerDirection), "bl"}
        };
        
        // Sort by how close each corner is to the inner direction (toward center)
        std::sort(corners, corners + 4, [](const Corner& a, const Corner& b) { return a.innerDist < b.innerDist; });
        
        // corners[0] and corners[1] are inner (closest to inner direction = toward center)
        // corners[2] and corners[3] are outer (farthest from inner direction = away from center)
        auto& inner1 = corners[0];
        auto& inner2 = corners[1];
        auto& outer1 = corners[2];
        auto& outer2 = corners[3];
        
        double x1, y1, x2, y2, x3, y3;
        
        switch (face) {
            case ThermalNodeFace::RADIAL_INNER:
                // RADIAL_INNER: the face pointing toward origin
                // Triangle: center -> inner corners
                x1 = cx; y1 = cy;
                x2 = inner1.p.first; y2 = inner1.p.second;
                x3 = inner2.p.first; y3 = inner2.p.second;
                break;
            case ThermalNodeFace::RADIAL_OUTER:
                // RADIAL_OUTER: the face pointing away from origin
                // Triangle: center -> outer corners
                x1 = cx; y1 = cy;
                x2 = outer1.p.first; y2 = outer1.p.second;
                x3 = outer2.p.first; y3 = outer2.p.second;
                break;
            case ThermalNodeFace::TANGENTIAL_LEFT:
            case ThermalNodeFace::TANGENTIAL_RIGHT:
                // For concentric cores (angleRad ≈ 0): use Y coordinates to determine top/bottom
                // For toroidal cores: use inner/outer corner sorting
                if (std::abs(angleRad) < 0.1 || std::abs(angleRad - M_PI) < 0.1 || 
                    std::abs(angleRad - 2*M_PI) < 0.1) {
                    // Concentric core: TANGENTIAL_LEFT = top, TANGENTIAL_RIGHT = bottom
                    // In SVG: top = smaller Y, bottom = larger Y
                    // tl and tr have smaller Y (top), bl and br have larger Y (bottom)
                    if (face == ThermalNodeFace::TANGENTIAL_LEFT) {
                        // Top face: use tl and tr
                        x1 = cx; y1 = cy;
                        x2 = tl.first; y2 = tl.second;
                        x3 = tr.first; y3 = tr.second;
                    } else {
                        // Bottom face: use bl and br
                        x1 = cx; y1 = cy;
                        x2 = bl.first; y2 = bl.second;
                        x3 = br.first; y3 = br.second;
                    }
                } else {
                    // Toroidal core: use inner/outer corner sorting
                    double d1 = std::sqrt(std::pow(inner1.p.first - outer1.p.first, 2) + 
                                          std::pow(inner1.p.second - outer1.p.second, 2));
                    double d2 = std::sqrt(std::pow(inner1.p.first - outer2.p.first, 2) + 
                                          std::pow(inner1.p.second - outer2.p.second, 2));
                    
                    auto& leftInner = inner1;
                    auto& rightInner = inner2;
                    auto& leftOuter = (d1 < d2) ? outer1 : outer2;
                    auto& rightOuter = (d1 < d2) ? outer2 : outer1;
                    
                    if (face == ThermalNodeFace::TANGENTIAL_LEFT) {
                        x1 = cx; y1 = cy;
                        x2 = leftInner.p.first; y2 = leftInner.p.second;
                        x3 = leftOuter.p.first; y3 = leftOuter.p.second;
                    } else {
                        x1 = cx; y1 = cy;
                        x2 = rightInner.p.first; y2 = rightInner.p.second;
                        x3 = rightOuter.p.first; y3 = rightOuter.p.second;
                    }
                }
                break;
            default:
                return;
        }
        
        // Create triangle path
        std::stringstream pathD;
        pathD << "M " << x1 << " " << y1 << " L " << x2 << " " << y2 << " L " << x3 << " " << y3 << " Z";
        
        auto* triangle = nodesGroup->add_child<SVG::Path>();
        triangle->set_attr("d", pathD.str());
        triangle->set_attr("fill", color);
        triangle->set_attr("opacity", std::to_string(opacity));
        triangle->set_attr("stroke", "#222222");
        triangle->set_attr("stroke-width", "0.5");
    };
    
    // Draw coil nodes
    for (auto& [wIdx, turnNodes] : coilNodesByWinding) {
        for (size_t nodeListIdx = 0; nodeListIdx < turnNodes.size(); nodeListIdx++) {
            const auto* node = turnNodes[nodeListIdx];
            
            // Find node index in full nodes array
            size_t nodeIdx = 0;
            for (size_t i = 0; i < nodes.size(); i++) {
                if (&nodes[i] == node) {
                    nodeIdx = i;
                    break;
                }
            }
            
            auto [x, y] = mapNodeToSvg(*node);
            
            // Calculate angular position for polar orientation
            // For concentric cores: turns are NOT angled (0 degrees), radial is purely horizontal
            double nodeAngle = 0.0;
            if (!isConcentricCore) {
                // Toroidal: calculate angle from position
                nodeAngle = std::atan2(node->physicalCoordinates.size() >= 2 ? node->physicalCoordinates[1] : 0,
                                      node->physicalCoordinates.size() >= 1 ? node->physicalCoordinates[0] : 1);
            }
            
            // Get node dimensions - scale all turns by scaleFactor/2, no clamping
            double nodeWidth = node->dimensions.width * scaleFactor / 2.0;
            double nodeHeight = node->dimensions.height * scaleFactor / 2.0;
            
            // Draw node shape based on cross-sectional shape
            if (node->crossSectionalShape == TurnCrossSectionalShape::RECTANGULAR) {
                // Draw rotated rectangle for rectangular wire using a path
                // Calculate corner points
                double halfW = nodeWidth / 2.0;
                double halfH = nodeHeight / 2.0;
                
                // Corners before rotation
                double corners[4][2] = {
                    {x - halfW, y - halfH},  // top-left
                    {x + halfW, y - halfH},  // top-right
                    {x + halfW, y + halfH},  // bottom-right
                    {x - halfW, y + halfH}   // bottom-left
                };
                
                // Rotate corners by node angle
                std::string pathD = "M ";
                for (int i = 0; i < 4; i++) {
                    double dx = corners[i][0] - x;
                    double dy = corners[i][1] - y;
                    double rx = x + dx * std::cos(nodeAngle) - dy * std::sin(nodeAngle);
                    double ry = y + dx * std::sin(nodeAngle) + dy * std::cos(nodeAngle);
                    pathD += std::to_string(rx) + " " + std::to_string(ry);
                    if (i < 3) pathD += " L ";
                }
                pathD += " Z";
                
                auto* rectPath = nodesGroup->add_child<SVG::Path>();
                rectPath->set_attr("d", pathD);
                rectPath->set_attr("fill", "#ffffff");
                rectPath->set_attr("stroke", "#333333");
                rectPath->set_attr("stroke-width", "1.5");
            } else {
                // Draw circle for round wire - use average of width and height as diameter
                double diameter = (nodeWidth + nodeHeight) / 2.0;
                auto* circle = nodesGroup->add_child<SVG::Circle>(x, y, diameter / 2.0);
                circle->set_attr("fill", "#ffffff");
                circle->set_attr("stroke", "#333333");
                circle->set_attr("stroke-width", "1.5");
            }
            
            // Draw 4 triangle quadrants
            std::array<ThermalNodeFace, 4> quadrants = {
                ThermalNodeFace::RADIAL_OUTER,
                ThermalNodeFace::RADIAL_INNER,
                ThermalNodeFace::TANGENTIAL_LEFT,
                ThermalNodeFace::TANGENTIAL_RIGHT
            };
            
            for (int q = 0; q < 4; q++) {
                // Determine color based on connections for this specific quadrant
                std::string triColor;
                if (hasConductionConnectionOnFace(nodeIdx, quadrants[q], nodeAngle)) {
                    triColor = COLOR_CONDUCTION;  // Orange: connected via conduction (priority)
                } else if (hasConvectionToAmbientOnFace(nodeIdx, quadrants[q], nodeAngle)) {
                    triColor = COLOR_AMBIENT;  // Green: exposed to air
                } else {
                    // No explicit connection - not exposed to air
                    triColor = COLOR_NO_CONNECTION;  // Brown: not connected
                }
                
                // Draw quadrant shape based on cross-sectional shape
                if (node->crossSectionalShape == TurnCrossSectionalShape::ROUND) {
                    // For round wires: use pie slices (circular sectors)
                    double sliceStartAngle = 0;
                    if (isConcentricCore) {
                        // Concentric: fixed orientation (0 degrees, radial is horizontal)
                        switch (quadrants[q]) {
                            case ThermalNodeFace::RADIAL_OUTER:  // Right (+X)
                                sliceStartAngle = -45;
                                break;
                            case ThermalNodeFace::RADIAL_INNER:  // Left (-X)
                                sliceStartAngle = 135;
                                break;
                            case ThermalNodeFace::TANGENTIAL_LEFT:  // Up (+Y)
                                sliceStartAngle = 45;
                                break;
                            case ThermalNodeFace::TANGENTIAL_RIGHT:  // Down (-Y)
                                sliceStartAngle = 225;
                                break;
                            default:
                                sliceStartAngle = q * 90 - 45;
                                break;
                        }
                    } else {
                        // Toroidal: rotate based on position
                        switch (quadrants[q]) {
                            case ThermalNodeFace::RADIAL_OUTER:
                                sliceStartAngle = nodeAngle * 180.0 / M_PI - 45;
                                break;
                            case ThermalNodeFace::RADIAL_INNER:
                                sliceStartAngle = (nodeAngle + M_PI) * 180.0 / M_PI - 45;
                                break;
                            case ThermalNodeFace::TANGENTIAL_LEFT:
                                sliceStartAngle = (nodeAngle + M_PI/2) * 180.0 / M_PI - 45;
                                break;
                            case ThermalNodeFace::TANGENTIAL_RIGHT:
                                sliceStartAngle = (nodeAngle - M_PI/2) * 180.0 / M_PI - 45;
                                break;
                            default:
                                sliceStartAngle = q * 90 - 45;
                                break;
                        }
                    }
                    double sliceEndAngle = sliceStartAngle + 90;
                    double avgSize = (nodeWidth + nodeHeight) / 2.0;
                    drawPieSlice(x, y, avgSize * 0.6, sliceStartAngle, sliceEndAngle, triColor, 0.6);
                } else {
                    // For rectangular wires: use triangles
                    drawTriangleQuadrant(x, y, nodeWidth, nodeHeight, nodeAngle, quadrants[q], triColor, 0.6);
                }
            }
            
            // Draw limit coordinates as small black dots for turn quadrants only
            // Draw limit dots (black dots) for TURN and INSULATION_LAYER nodes
            if (node->part == ThermalNodePartType::TURN || 
                node->part == ThermalNodePartType::INSULATION_LAYER) {
                for (const auto& quadrant : node->quadrants) {
                    if (quadrant.face == ThermalNodeFace::NONE) continue;
                    
                    double limitX, limitY;
                    
                    if (isConcentricCore) {
                        // For concentric: use fixed horizontal/vertical offsets in SVG coordinates
                        // For rectangular wires (planar), use actual edge positions
                        // For round wires, use radius
                        double offsetX = 0, offsetY = 0;

                        if (node->crossSectionalShape == TurnCrossSectionalShape::RECTANGULAR) {
                            // Rectangular wire: use actual dimensions (dots at edges)
                            switch (quadrant.face) {
                                case ThermalNodeFace::RADIAL_INNER:   // Left (-X)
                                    offsetX = -nodeWidth / 2.0; offsetY = 0; break;
                                case ThermalNodeFace::RADIAL_OUTER:   // Right (+X)
                                    offsetX = nodeWidth / 2.0; offsetY = 0; break;
                                case ThermalNodeFace::TANGENTIAL_LEFT: // Top (+Y in physics = -Y in SVG)
                                    offsetX = 0; offsetY = -nodeHeight / 2.0; break;
                                case ThermalNodeFace::TANGENTIAL_RIGHT: // Bottom (-Y in physics = +Y in SVG)
                                    offsetX = 0; offsetY = nodeHeight / 2.0; break;
                                default: break;
                            }
                        } else {
                            // Round wire: use averaged radius
                            double radius = (nodeWidth + nodeHeight) / 4.0;
                            switch (quadrant.face) {
                                case ThermalNodeFace::RADIAL_INNER:   // Left (-X)
                                    offsetX = -radius; offsetY = 0; break;
                                case ThermalNodeFace::RADIAL_OUTER:   // Right (+X)
                                    offsetX = radius; offsetY = 0; break;
                                case ThermalNodeFace::TANGENTIAL_LEFT: // Top (+Y in physics = -Y in SVG)
                                    offsetX = 0; offsetY = -radius; break;
                                case ThermalNodeFace::TANGENTIAL_RIGHT: // Bottom (-Y in physics = +Y in SVG)
                                    offsetX = 0; offsetY = radius; break;
                                default: break;
                            }
                        }
                        // Position directly in SVG coordinates (center is already scaled in x, y)
                        limitX = x + offsetX;
                        limitY = y + offsetY;
                    } else {
                        // For toroidal: use actual 3D limit coordinates (angled)
                        double centerX = node->physicalCoordinates[0];
                        double centerY = node->physicalCoordinates[1];
                        double offsetX = quadrant.limitCoordinates[0] - centerX;
                        double offsetY = quadrant.limitCoordinates[1] - centerY;
                        // Scale limit offset by 1/2 to match the visual node size
                        limitX = margin + (centerX + offsetX / 2.0 - minX) * scaleFactor;
                        limitY = margin + (centerY + offsetY / 2.0 - minY) * scaleFactor;
                    }
                    
                    // Draw small black dot
                    auto* limitDot = nodesGroup->add_child<SVG::Circle>(limitX, limitY, 2.0);
                    limitDot->set_attr("fill", "#000000");
                    limitDot->set_attr("stroke", "none");
                }
            }
            
            // Draw quadrant labels (initials) if enabled
            if (showQuadrantLabels && node->part == ThermalNodePartType::TURN) {
                auto getQuadrantInitial = [isConcentricCore](ThermalNodeFace face) -> std::string {
                    if (isConcentricCore) {
                        // Concentric cores: T, B, L, R mapping
                        switch (face) {
                            case ThermalNodeFace::RADIAL_INNER: return "L";      // LEFT (-X)
                            case ThermalNodeFace::RADIAL_OUTER: return "R";      // RIGHT (+X)
                            case ThermalNodeFace::TANGENTIAL_LEFT: return "T";   // TOP (+Y)
                            case ThermalNodeFace::TANGENTIAL_RIGHT: return "B";  // BOTTOM (-Y)
                            default: return "";
                        }
                    } else {
                        // Toroidal cores: RI, RO, TL, TR (note: TL and TR are swapped)
                        switch (face) {
                            case ThermalNodeFace::RADIAL_INNER: return "RI";
                            case ThermalNodeFace::RADIAL_OUTER: return "RO";
                            case ThermalNodeFace::TANGENTIAL_LEFT: return "TR";  // Swapped
                            case ThermalNodeFace::TANGENTIAL_RIGHT: return "TL"; // Swapped
                            default: return "";
                        }
                    }
                };
                
                for (const auto& quadrant : node->quadrants) {
                    if (quadrant.face == ThermalNodeFace::NONE) continue;
                    
                    std::string initial = getQuadrantInitial(quadrant.face);
                    if (initial.empty()) continue;
                    
                    double labelX, labelY;
                    
                    if (isConcentricCore) {
                        // For concentric: use fixed horizontal/vertical offsets in SVG coordinates
                        // Note: SVG Y increases downward, opposite of physics
                        double radius = (nodeWidth + nodeHeight) / 4.0;  // Node radius in SVG coordinates
                        double offsetX = 0, offsetY = 0;
                        switch (quadrant.face) {
                            case ThermalNodeFace::RADIAL_INNER:   // Left (-X)
                                offsetX = -radius; offsetY = 0; break;
                            case ThermalNodeFace::RADIAL_OUTER:   // Right (+X)
                                offsetX = radius; offsetY = 0; break;
                            case ThermalNodeFace::TANGENTIAL_LEFT: // Top (+Y in physics = -Y in SVG)
                                offsetX = 0; offsetY = -radius; break;
                            case ThermalNodeFace::TANGENTIAL_RIGHT: // Bottom (-Y in physics = +Y in SVG)
                                offsetX = 0; offsetY = radius; break;
                            default: break;
                        }
                        // Position label at 50% of the way from center to limit (inside the quadrant)
                        labelX = x + offsetX * 0.5;
                        labelY = y + offsetY * 0.5;
                    } else {
                        // For toroidal: use actual 3D limit coordinates (angled)
                        double centerX = node->physicalCoordinates[0];
                        double centerY = node->physicalCoordinates[1];
                        double offsetX = quadrant.limitCoordinates[0] - centerX;
                        double offsetY = quadrant.limitCoordinates[1] - centerY;
                        // Position label at 25% of the way from center to limit (inside the quadrant)
                        labelX = margin + (centerX + offsetX * 0.25 - minX) * scaleFactor;
                        labelY = margin + (centerY + offsetY * 0.25 - minY) * scaleFactor;
                    }
                    
                    // Draw quadrant initial
                    auto* qLabel = nodesGroup->add_child<SVG::Text>(labelX, labelY + 2, escape_xml(initial));
                    qLabel->set_attr("font-size", "4");
                    qLabel->set_attr("text-anchor", "middle");
                    qLabel->set_attr("fill", "#ffffff");
                    qLabel->set_attr("font-weight", "bold");
                }
            }
            
            // Temperature label
            std::stringstream tStr;
            tStr << std::fixed << std::setprecision(0) << node->temperature << "°";
            auto* tLabel = nodesGroup->add_child<SVG::Text>(x, y + 3, escape_xml(tStr.str()));
            tLabel->set_attr("font-size", "7");
            tLabel->set_attr("text-anchor", "middle");
            tLabel->set_attr("fill", "#ffffff");
            tLabel->set_attr("font-weight", "bold");
            
            // Turn number below with inner/outer suffix for toroidal cores
            // Format: W_i_T_j_i or W_i_T_j_o (winding index, turn index, inner/outer)
            size_t windingNum = 0;
            size_t turnNum = 0;
            if (node->windingIndex.has_value()) {
                windingNum = node->windingIndex.value();
            }
            if (node->turnIndex.has_value()) {
                turnNum = node->turnIndex.value();
            }
            
            // Check if this is an inner or outer turn node (toroidal)
            std::string turnLabel = "W" + std::to_string(windingNum) + "_T" + std::to_string(turnNum);
            std::string nameLower = node->name;
            std::transform(nameLower.begin(), nameLower.end(), nameLower.begin(), ::tolower);
            if (nameLower.find("_inner") != std::string::npos) {
                turnLabel += "_i";
            } else if (nameLower.find("_outer") != std::string::npos) {
                turnLabel += "_o";
            }
            
            double labelOffset = std::max(nodeHeight, nodeWidth) / 2.0 + 12;
            auto* numLabel = nodesGroup->add_child<SVG::Text>(x, y + labelOffset, escape_xml(turnLabel));
            numLabel->set_attr("font-size", "6");
            numLabel->set_attr("text-anchor", "middle");
            numLabel->set_attr("fill", "#666666");
        }
    }
    
    // Legend removed for cleaner visualization
    
    return export_svg();
}

void Painter::paint_waveform(Waveform waveform) {
    paint_waveform(waveform.get_data(), waveform.get_time());
}

void Painter::paint_waveform(std::vector<double> data, std::optional<std::vector<double>> time) {
    if (data.empty()) return;

    std::vector<double> x;
    if (time && !time->empty()) {
        x = time.value();
    } else {
        x.resize(data.size());
        for (size_t i = 0; i < data.size(); ++i) {
            x[i] = static_cast<double>(i);
        }
    }

    // Set image size if not set
    if (_imageWidth == 0 || _imageHeight == 0) {
        _imageWidth = 800;
        _imageHeight = 600;
        _root.set_attr("width", std::to_string(_imageWidth));
        _root.set_attr("height", std::to_string(_imageHeight));
        _root.set_attr("viewBox", "0 0 " + std::to_string(_imageWidth) + " " + std::to_string(_imageHeight));
    }

    double minX = *std::min_element(x.begin(), x.end());
    double maxX = *std::max_element(x.begin(), x.end());
    double minY = *std::min_element(data.begin(), data.end());
    double maxY = *std::max_element(data.begin(), data.end());

    double rangeX = maxX - minX;
    double rangeY = maxY - minY;
    if (rangeX <= 0) rangeX = 1;
    if (rangeY <= 0) rangeY = 1;

    // Add some padding
    double padding = 0.1;
    minY -= rangeY * padding;
    maxY += rangeY * padding;
    rangeY = maxY - minY;

    std::stringstream path;
    for (size_t i = 0; i < data.size(); ++i) {
        double px = 50 + ((x[i] - minX) / rangeX) * (_imageWidth - 100);
        double py = 50 + (1 - (data[i] - minY) / rangeY) * (_imageHeight - 100);
        if (i == 0) {
            path << "M " << px << " " << py;
        } else {
            path << " L " << px << " " << py;
        }
    }

    auto* svgPath = _root.add_child<SVG::Path>();
    svgPath->set_attr("d", path.str());
    svgPath->set_attr("stroke", "blue");
    svgPath->set_attr("fill", "none");
    svgPath->set_attr("stroke-width", "2");
}

void Painter::paint_curve(Curve2D curve2D, bool logScale) {
    // For basic painter, ignore logScale and just plot.
    // A point without a value (NaN: e.g. the core loss of a point where the core saturates, which
    // Sweeper flags and does not compute, ABT #1790) has nothing to draw; the line joins the others.
    std::vector<double> xPoints;
    std::vector<double> yPoints;
    for (size_t index = 0; index < curve2D.get_y_points().size(); ++index) {
        if (std::isfinite(curve2D.get_y_points()[index])) {
            xPoints.push_back(curve2D.get_x_points().at(index));
            yPoints.push_back(curve2D.get_y_points()[index]);
        }
    }
    paint_waveform(yPoints, std::make_optional(xPoints));
}


void Painter::paint_magnetic(Magnetic magnetic, PainterProjection projection) {
    if (projection == PainterProjection::XY) {
        // Toroids: the below-core returns go down FIRST so the core covers them, then the core,
        // then the turns, then the over-core crossings on top of it all (ABT #685).
        paint_toroidal_turn_connections(magnetic, /*below=*/true);
        paint_core(magnetic);
        paint_bobbin(magnetic);
        paint_shunts(magnetic);
        paint_coil_turns(magnetic);
        paint_toroidal_turn_connections(magnetic, /*below=*/false);
        paint_coil_connections(magnetic);
        paint_copper_overlaps(magnetic);
        paint_copper_outside_window(magnetic);
        return;
    }
    if (projection == PainterProjection::XZ) {
        return paint_xz_projection(magnetic);
    }
    paint_yz_projection(magnetic);
}

void Painter::paint_copper_overlaps(Magnetic magnetic) {
    // A copy: judging resolves the coil's bobbin and column frames.
    auto coil = magnetic.get_coil();
    const auto overlaps = coil.judge_copper_overlaps();
    if (overlaps.empty()) {
        return;
    }
    auto shapes = _root.add_child<SVG::Group>();
    for (const auto& overlap : overlaps) {
        if (overlap.region.size() < 3) {
            throw std::logic_error("The copper overlap of " + overlap.first + " and " + overlap.second +
                                   " has a region of " + std::to_string(overlap.region.size()) + " points");
        }
        std::vector<SVG::Point> points;
        for (const auto& point : overlap.region) {
            points.push_back(SVG::Point(point[0], point[1]));
        }
        auto polygon = shapes->add_child<SVG::Polygon>(scale_points(points, 0, _scale));
        polygon->set_attr("class", "copper_overlap");
        std::ostringstream label;
        // A turn is named in quotes; a lead's name already quotes its turn ("exit lead of '<turn>'").
        const bool firstIsTurn = overlap.kind == CopperOverlapKind::TURN_TURN;
        const bool secondIsTurn = overlap.kind != CopperOverlapKind::LEAD_LEAD;
        label << (firstIsTurn ? "'" + overlap.first + "'" : overlap.first) << " overlaps "
              << (secondIsTurn ? "'" + overlap.second + "'" : overlap.second) << " by "<< std::setprecision(3) << overlap.overlap * 1000 << " mm";
        polygon->add_child<SVG::Title>(escape_xml(label.str()));
    }
}

void Painter::paint_copper_outside_window(Magnetic magnetic) {
    // A copy: judging resolves the coil's bobbin.
    auto coil = magnetic.get_coil();
    const auto outside = coil.judge_turns_outside_window();
    if (outside.empty()) {
        return;
    }
    auto shapes = _root.add_child<SVG::Group>();
    for (const auto& turn : outside) {
        for (const auto& region : turn.regions) {
            if (region.size() < 3) {
                throw std::logic_error("The copper of '" + turn.turn + "' outside its winding window has a region of " +
                                       std::to_string(region.size()) + " points");
            }
            std::vector<SVG::Point> points;
            for (const auto& point : region) {
                points.push_back(SVG::Point(point[0], point[1]));
            }
            auto polygon = shapes->add_child<SVG::Polygon>(scale_points(points, 0, _scale));
            polygon->set_attr("class", "copper_outside_window");
            std::ostringstream label;
            label << "'" << turn.turn << "' lies outside the winding window by " << std::setprecision(3) << turn.overrun * 1000 << " mm";
            polygon->add_child<SVG::Title>(escape_xml(label.str()));
            // ABT #2747: ideal winding drawn whole: the turn's far crossing is its +x one reflected, so it lies outside by the same.
            if (mirrorIdealWholeSection(coil)) {
                std::vector<SVG::Point> mirrored;
                for (auto it = points.rbegin(); it != points.rend(); ++it) {
                    mirrored.push_back(SVG::Point(-it->first, it->second));
                }
                auto farPolygon = shapes->add_child<SVG::Polygon>(scale_points(mirrored, 0, _scale));
                farPolygon->set_attr("class", "copper_outside_window");
                farPolygon->add_child<SVG::Title>(escape_xml(label.str() + " (far side)"));
            }
        }
    }
}

void Painter::paint_winding_fit_problems(Magnetic magnetic) {
    auto& coil = magnetic.get_mutable_coil();
    auto bobbin = coil.resolve_bobbin();
    if (!bobbin.get_processed_description()) {
        throw InvalidInputException(ErrorCode::INVALID_BOBBIN_DATA,
                                    "paint_winding_fit_problems: the bobbin has no processed description, so there is no winding window to check the turns against");
    }
    // A copy, not a reference: get_processed_description() returns by value, and ranging over the
    // windows of that temporary reads a destroyed vector.
    const auto windingWindows = bobbin.get_processed_description()->get_winding_windows();
    // Rectangular windows only (see the header). Both frames are accepted for a turn, the
    // window's own and the window mirrored to +x: a wind that failed can stop before or after
    // lateral groups are mirrored to negative x, and a turn inside either frame is not the problem.
    std::vector<std::array<double, 4>> boxes;
    for (const auto& window : windingWindows) {
        if (!(window.get_coordinates() && window.get_width() && window.get_height())) {
            continue;
        }
        const double xCenter = (*window.get_coordinates())[0];
        const double yCenter = (*window.get_coordinates())[1];
        const double width = *window.get_width();
        const double height = *window.get_height();
        for (double x : {xCenter, std::abs(xCenter)}) {
            boxes.push_back({x - width / 2, x + width / 2, yCenter - height / 2, yCenter + height / 2});
        }
    }
    if (boxes.empty()) {
        return;
    }

    _root.style(".fit_problem_window")
        .set_attr("fill", "none")
        .set_attr("stroke", "#FF0000")
        .set_attr("stroke-width", std::to_string(0.00015 * _scale))
        .set_attr("stroke-dasharray", std::to_string(0.0006 * _scale) + "," + std::to_string(0.0004 * _scale));
    _root.style(".fit_problem_turn")
        .set_attr("fill", "#FF0000")
        .set_attr("fill-opacity", "0.25")
        .set_attr("stroke", "#FF0000")
        .set_attr("stroke-width", std::to_string(0.0002 * _scale));

    auto group = _root.add_child<SVG::Group>();
    for (const auto& window : windingWindows) {
        if (!(window.get_coordinates() && window.get_width() && window.get_height())) {
            continue;
        }
        paint_rectangle((*window.get_coordinates())[0], (*window.get_coordinates())[1],
                        *window.get_width(), *window.get_height(), "fit_problem_window", group);
    }

    if (!coil.get_turns_description()) {
        return;
    }
    const double tolerance = 1e-9;
    auto wires = coil.get_wires();
    const auto turns = coil.get_turns_description().value();  // a copy, for the same reason as the windows
    for (const auto& turn : turns) {
        auto& wire = wires[coil.get_winding_index_by_name(turn.get_winding())];
        const double halfWidth = wire.get_maximum_outer_width() / 2;
        const double halfHeight = wire.get_maximum_outer_height() / 2;
        const auto& coordinates = turn.get_coordinates();
        bool inside = false;
        for (const auto& [x0, x1, y0, y1] : boxes) {
            if (coordinates[0] - halfWidth >= x0 - tolerance && coordinates[0] + halfWidth <= x1 + tolerance &&
                coordinates[1] - halfHeight >= y0 - tolerance && coordinates[1] + halfHeight <= y1 + tolerance) {
                inside = true;
                break;
            }
        }
        if (!inside) {
            paint_circle(coordinates[0], coordinates[1], 0.65 * std::max(halfWidth, halfHeight) * 2,
                         "fit_problem_turn", group, 360, 0, {0, 0},
                         turn.get_name() + " lies outside the winding window");
        }
    }
}

// CONNECTION-FACE (YZ) projection — ABT #617 (Alf, 2026-08-10). Horizontal axis: depth z,
// vertical: axial y. Painted WITHOUT symmetry: a turn appears TWICE (its -z and +z face
// crossings), each at zPos + the DRAGBACK RIDE displacement of that space side, and every
// dragback descent is drawn as a vertical copper lane at its own displaced depth — the same
// model the 3D ConductorBuilder realizes:
//   zPos(turn)   = turnX + (bobbinColumnHalfDepth - bobbinColumnHalfWidth)   [the crossing face]
//   ride(z,side) = sum of the ride levels at or inside z on that side; one level per DISTINCT
//                  return destination depth (merged within half a wire), one OD tall each.
//   A return = consecutive same-conductor turns at different depths, EXCEPT the tangential
//   single-turn-layer continuation (intra-section, source turn alone in its layer), which
//   reserves nothing. Inter-section returns route at MKF's own drawn band row instead of a
//   plain descent, so they are drawn as stub-run-stub at the band height.
// Side convention: isolationSide PRIMARY faces -z; every other side faces +z.
void Painter::paint_yz_projection(Magnetic magnetic) {
    Core core = magnetic.get_core();
    Coil coil = magnetic.get_coil();
    if (core.get_type() != CoreType::TWO_PIECE_SET) {
        throw std::runtime_error("Painter: YZ projection is implemented for two-piece-set cores only");
    }
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Winding turns not created");
    }
    auto bobbin = coil.resolve_bobbin();
    if (bobbin.get_winding_window_shape() != WindingWindowShape::RECTANGULAR) {
        throw std::runtime_error("Painter: YZ projection is implemented for rectangular winding windows only");
    }
    auto bobbinPd = bobbin.get_processed_description().value();
    const double halfD = bobbinPd.get_column_depth();
    const double halfW = bobbinPd.get_column_width().value_or(0.0);
    if (halfD <= 0 || halfW <= 0) {
        throw std::runtime_error("Painter: YZ projection needs the bobbin column half depth and half width");
    }
    const double zoff = halfD - halfW;
    auto wirePerWinding = coil.get_wires();
    auto turns = coil.get_turns_description().value();

    // --- Ride levels, mirroring the 3D builder's pre-scan -------------------------------
    auto sideOfWinding = [&](const std::string& windingName) -> int {
        auto windingIndex = coil.get_winding_index_by_name(windingName);
        return coil.get_functional_description()[windingIndex].get_isolation_side() == IsolationSide::PRIMARY ? 0 : 1;
    };
    auto wireOdAlongDepth = [&](size_t windingIndex) {
        auto wire = wirePerWinding[windingIndex];
        const double od = wire.get_maximum_outer_width();
        if (od > 0) {
            return od;
        }
        throw std::runtime_error("Painter: YZ projection needs the wire outer width");
    };
    std::map<std::string, int> turnsInLayer;
    for (const auto& turn : turns) {
        if (turn.get_layer()) {
            turnsInLayer[turn.get_layer().value()]++;
        }
    }
    struct YzReturn {
        double srcZ, dstZ, srcY, dstY, od;
        int side;
        bool interSection;
        std::string label;
    };
    std::vector<YzReturn> yzReturns;
    std::vector<std::pair<double, double>> rideLevels[2];   // {dstZ, od} per space side
    std::map<std::pair<std::string, int64_t>, std::vector<const Turn*>> conductorTurns;
    for (const auto& turn : turns) {
        conductorTurns[{turn.get_winding(), turn.get_parallel()}].push_back(&turn);
    }
    for (auto& [key, ct] : conductorTurns) {
        const int side = sideOfWinding(key.first);
        const double od = wireOdAlongDepth(coil.get_winding_index_by_name(key.first));
        for (size_t i = 0; i + 1 < ct.size(); ++i) {
            const double srcZ = ct[i]->get_coordinates()[0] + zoff;
            const double dstZ = ct[i + 1]->get_coordinates()[0] + zoff;
            if (std::abs(dstZ - srcZ) <= 1e-12) {
                continue;
            }
            const bool interSection = ct[i]->get_section() != ct[i + 1]->get_section();
            const bool sourceAlone = ct[i]->get_layer()
                && turnsInLayer[ct[i]->get_layer().value()] == 1;
            if (!interSection && sourceAlone) {
                continue;   // tangential single-turn-layer continuation: no lane, no level
            }
            yzReturns.push_back({srcZ, dstZ, ct[i]->get_coordinates()[1],
                                 ct[i + 1]->get_coordinates()[1], od, side, interSection,
                                 ct[i]->get_name() + " return"});
            auto& levels = rideLevels[side];
            bool merged = false;
            for (auto& lv : levels) {
                if (std::abs(lv.first - dstZ) <= 0.5 * od) {
                    lv.second = std::max(lv.second, od);
                    merged = true;
                    break;
                }
            }
            if (!merged) {
                levels.push_back({dstZ, od});
            }
        }
    }
    std::sort(rideLevels[0].begin(), rideLevels[0].end());
    std::sort(rideLevels[1].begin(), rideLevels[1].end());
    auto rideFor = [&](double zPos, int side) {
        double ride = 0.0;
        for (const auto& lv : rideLevels[side]) {
            if (lv.first <= zPos + 0.5 * lv.second) {
                ride += lv.second;
            }
        }
        return ride;
    };

    // --- Core + bobbin silhouettes at the x = 0 cut -------------------------------------
    auto shapes = _root.add_child<SVG::Group>();
    const auto processedDescription = core.get_processed_description().value();
    const double coreDepth = processedDescription.get_depth();
    const double coreHeight = processedDescription.get_height();
    const auto mainColumn = core.get_columns()[0];
    const double windowHeight = mainColumn.get_height();
    const double plateThickness = (coreHeight - windowHeight) / 2;
    paint_rectangle(0, windowHeight / 2 + plateThickness / 2, coreDepth, plateThickness, "ferrite", shapes);
    paint_rectangle(0, -windowHeight / 2 - plateThickness / 2, coreDepth, plateThickness, "ferrite", shapes);
    paint_rectangle(0, 0, mainColumn.get_depth(), windowHeight, "ferrite", shapes);
    {
        const auto& windingWindow = bobbinPd.get_winding_windows()[0];
        const double windowWidth = windingWindow.get_width().value();
        const double bobbinWindowHeight = windingWindow.get_height().value();
        const double flangeHalfDepth = halfD + windowWidth;
        const double wallThickness = (windowHeight - bobbinWindowHeight) / 2;
        // The flange is an annulus around the column: at the x = 0 cut it exists only
        // OUTBOARD of the column hole — nothing is drawn in front of the ferrite column
        // (Alf, 25_psps YZ review: "the flanges are not visible in the section" there).
        const double flangeInnerZ = mainColumn.get_depth() / 2;
        const double flangeSpan = flangeHalfDepth - flangeInnerZ;
        if (wallThickness > 1e-9 && flangeSpan > 1e-9) {
            for (double sgn : {-1.0, +1.0}) {
                paint_rectangle(sgn * (flangeInnerZ + flangeSpan / 2),
                                bobbinWindowHeight / 2 + wallThickness / 2, flangeSpan,
                                wallThickness, "bobbin", shapes);
                paint_rectangle(sgn * (flangeInnerZ + flangeSpan / 2),
                                -bobbinWindowHeight / 2 - wallThickness / 2, flangeSpan,
                                wallThickness, "bobbin", shapes);
            }
        }
        const double tubeThickness = halfD - mainColumn.get_depth() / 2;
        if (tubeThickness > 1e-9) {
            paint_rectangle(+(halfD - tubeThickness / 2), 0, tubeThickness, bobbinWindowHeight,
                            "bobbin", shapes);
            paint_rectangle(-(halfD - tubeThickness / 2), 0, tubeThickness, bobbinWindowHeight,
                            "bobbin", shapes);
        }
    }

    // --- Dragback lanes and band hops -----------------------------------------------------
    // Each connection is ONE continuous stroked ribbon whose endpoints sit exactly on the
    // centres of the two crossings it joins (Alf: "some indication of how the dragback is
    // connected" — disjoint rectangles read as connecting anywhere left or right). Round
    // caps/joins make the path read as a single wire.
    auto paintWirePath = [&](const std::vector<std::pair<double, double>>& points, double od,
                             const std::string& label) {
        auto path = shapes->add_child<SVG::Path>();
        for (const auto& [px, py] : points) {
            path->line_to(px * _scale, -py * _scale);
        }
        auto copperColor = std::regex_replace(std::string(settings.get_painter_color_copper()),
                                              std::regex("0x"), "#");
        path->set_attr("stroke", copperColor);
        path->set_attr("stroke-width", od * _scale);
        path->set_attr("fill", "none");
        path->set_attr("opacity", 0.55);
        path->set_attr("stroke-linecap", "round");
        path->set_attr("stroke-linejoin", "round");
        path->add_child<SVG::Title>(escape_xml(label));
    };
    for (const auto& r : yzReturns) {
        const double sign = (r.side == 0) ? -1.0 : 1.0;
        const double srcFaceZ = sign * (r.srcZ + rideFor(r.srcZ, r.side));
        const double dstFaceZ = sign * (r.dstZ + rideFor(r.dstZ, r.side));
        if (!r.interSection) {
            // Plain descent: from the source crossing OUT to the descent lane (displaced by
            // the levels INSIDE the destination face; its own level's room is the lane
            // itself: destRide - od), down it, and IN to the destination crossing.
            const double laneZ = sign * (r.dstZ + rideFor(r.dstZ, r.side) - r.od);
            paintWirePath({{srcFaceZ, r.srcY},
                           {laneZ, r.srcY},
                           {laneZ, r.dstY},
                           {dstFaceZ, r.dstY}},
                          r.od, r.label);
        }
        else {
            // Band-routed inter-section hop: stub from the source crossing to the band row
            // (the endpoint turns' outer edge — MKF's stage-2 alternation puts them adjacent
            // to the band), run over the intervening sections, stub to the receiving crossing.
            const double bandY = (std::abs(r.srcY) > std::abs(r.dstY) ? r.srcY : r.dstY);
            paintWirePath({{srcFaceZ, r.srcY},
                           {srcFaceZ, bandY},
                           {dstFaceZ, bandY},
                           {dstFaceZ, r.dstY}},
                          r.od, r.label + " (band)");
        }
    }

    // --- Terminal leads (Alf, 2026-08-10): each winding/parallel's entrance and exit ------
    // ribbon, in the XY markers' terminal magenta so the visual language carries over. The lead
    // attaches at its connecting turn's ride-displaced crossing on the winding's face, stubs
    // to its drawn edge row when MKF drew one, and runs outward to the COMMON TIP PLANE.
    //
    // The tip plane is measured on the DISPLACED depths, exactly as the 3D builder computes
    // leadTipRadius: an attach point sitting on a deep dragback ride stack is further out
    // than MKF's 2D radial border (the drawn run's far edge), so deriving the reach from
    // that border alone made the lead run BACKWARD, inward across its own winding's turns
    // (Alf 2026-08-10 on 25_psps: the Secondary exit ran 17.31 -> 15.6 mm). This is the same
    // defect the 3D path had before maxRide entered leadTipRadius; measuring the plane from
    // the deepest displaced copper is the one rule that cannot invert.
    {
        // Terminal magenta — the SAME colour the XY view's .connection_terminal markers use
        // (yellow is the margin's, Alf 2026-08-10).
        const std::string terminalColor = "#FF00FF";
        auto paintTerminalPath = [&](const std::vector<std::pair<double, double>>& points,
                                     double od, const std::string& label) {
            auto path = shapes->add_child<SVG::Path>();
            for (const auto& [px, py] : points) {
                path->line_to(px * _scale, -py * _scale);
            }
            path->set_attr("stroke", terminalColor);
            path->set_attr("stroke-width", od * _scale);
            path->set_attr("fill", "none");
            path->set_attr("opacity", 0.8);
            path->set_attr("stroke-linecap", "round");
            path->set_attr("stroke-linejoin", "round");
            path->add_child<SVG::Title>(escape_xml(label));
        };
        auto spaces = coil.get_connection_reserved_spaces();
        double tipZ = 0.0;
        double widestOd = 0.0;
        for (const auto& turn : turns) {
            const double od = wireOdAlongDepth(coil.get_winding_index_by_name(turn.get_winding()));
            widestOd = std::max(widestOd, od);
            const double zPos = turn.get_coordinates()[0] + zoff;
            for (int probeSide : {0, 1}) {
                tipZ = std::max(tipZ, zPos + rideFor(zPos, probeSide));
            }
        }
        for (const auto& sp : spaces) {
            if (sp.isTerminal && sp.dimensions.size() >= 2 && sp.coordinates.size() >= 2
                && sp.dimensions[0] >= sp.dimensions[1]) {
                tipZ = std::max(tipZ, sp.coordinates[0] + sp.dimensions[0] / 2 + zoff);
            }
        }
        tipZ += 2 * widestOd;
        for (auto& [key, ct] : conductorTurns) {
            const int side = sideOfWinding(key.first);
            const double sign = (side == 0) ? -1.0 : 1.0;
            const double od = wireOdAlongDepth(coil.get_winding_index_by_name(key.first));
            for (bool entrance : {true, false}) {
                const Turn* attach = entrance ? ct.front() : ct.back();
                const double zAttachAbs = attach->get_coordinates()[0] + zoff;
                const double zAttach = sign * (zAttachAbs + rideFor(zAttachAbs, side));
                const double yTurn = attach->get_coordinates()[1];
                // The drawn run for this lead: the terminal marker of this conductor whose
                // radial span contains the attach turn (entrance) or starts at it (exit) —
                // horizontal (run) markers only; its y is the edge row, its far x edge the
                // border reach. Fall back to a straight-out run at the turn's own row.
                double edgeY = yTurn;
                for (const auto& sp : spaces) {
                    if (!sp.isTerminal || sp.winding != key.first || sp.parallel != key.second
                        || !sp.layer.empty()) {
                        continue;
                    }
                    if (sp.dimensions.size() < 2 || sp.coordinates.size() < 2
                        || sp.dimensions[0] < sp.dimensions[1]) {
                        continue;   // vertical stub: the path below rebuilds it from edgeY
                    }
                    const double x0 = sp.coordinates[0] - sp.dimensions[0] / 2;
                    const double x1 = sp.coordinates[0] + sp.dimensions[0] / 2;
                    const double attachX = attach->get_coordinates()[0];
                    (void)x1;
                    if (attachX < x0 - od || attachX > x1 + od) {
                        continue;
                    }
                    edgeY = sp.coordinates[1];
                }
                // A stub shorter than half a wire lies inside the run's own body (the same
                // absorption rule the 3D lead builder uses): drop it AND its row, so the run
                // stays level with the turn instead of picking up a sub-wire slope.
                std::vector<std::pair<double, double>> points;
                const bool hasStub = std::abs(edgeY - yTurn) > od / 2;
                const double runY = hasStub ? edgeY : yTurn;
                points.push_back({zAttach, yTurn});
                if (hasStub) {
                    points.push_back({zAttach, runY});
                }
                points.push_back({sign * tipZ, runY});
                paintTerminalPath(points, od,
                                  key.first + " parallel " + std::to_string(key.second) +
                                      (entrance ? " entrance" : " exit"));
            }
        }
    }

    // --- Turn crossings: BOTH faces, each with its own side's ride displacement ---------
    for (const auto& turn : turns) {
        const auto windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        const auto& wire = wirePerWinding[windingIndex];
        const double zPos = turn.get_coordinates()[0] + zoff;
        const double y = turn.get_coordinates()[1];
        const double zFrontAbs = zPos + rideFor(zPos, 0);
        const double zBackAbs = zPos + rideFor(zPos, 1);
        for (double z : {-zFrontAbs, +zBackAbs}) {
            if (wire.get_type() == WireType::ROUND) {
                paint_round_wire(z, y, wire, turn.get_name());
            }
            else if (wire.get_type() == WireType::LITZ) {
                paint_litz_wire(z, y, wire, turn.get_name());
            }
            else {
                paint_rectangular_wire(z, y, wire, 0, {0, 0}, turn.get_name());
            }
        }
    }
    _root.autoscale();
}

// TOP-DOWN (XZ) PROJECTION — ABT #685 (Alf, 2026-08-16: "the projection of the turns ...
// where we see the dragbacks and bumps ... useful for debug"). Looking ALONG the column axis:
// horizontal is x, vertical is z. This is the only view that shows the winding the way it is
// actually laid — as rings around a column, with each return occupying a lane through them and
// each ring outside a lane BULGING over it. The XY cross-section cannot show a lane at all (it
// is out of plane) and the YZ face view shows the lanes but flattens the rings, so a bump reads
// there as a depth offset rather than as what it is.
//
// Everything drawn here comes from Coil::get_connection_layout(): the routes, their kinds, and
// the ride levels. Nothing is re-derived from turn coordinates — that duplication is exactly
// what the layout exists to end.
void Painter::paint_xz_projection(Magnetic magnetic) {
    Core core = magnetic.get_core();
    Coil coil = magnetic.get_coil();
    if (core.get_type() != CoreType::TWO_PIECE_SET) {
        throw std::runtime_error("Painter: XZ projection is implemented for two-piece-set cores only");
    }
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Winding turns not created");
    }
    auto bobbin = coil.resolve_bobbin();
    if (bobbin.get_winding_window_shape() != WindingWindowShape::RECTANGULAR) {
        throw std::runtime_error("Painter: XZ projection is implemented for rectangular winding windows only");
    }
    auto bobbinPd = bobbin.get_processed_description().value();
    const double halfD = bobbinPd.get_column_depth();
    const double halfW = bobbinPd.get_column_width().value_or(0.0);
    if (halfD <= 0 || halfW <= 0) {
        throw std::runtime_error("Painter: XZ projection needs the bobbin column half depth and half width");
    }
    // The SAME mapping the 3D builder uses: a turn at winding-frame x wraps a racetrack of
    // half-width x and half-depth x + zoff, so the extra clearance a rectangular column has on
    // its z faces lands the wire deeper there than on its x faces. zoff is 0 for a round column.
    const double zoff = halfD - halfW;
    const auto shape = bobbinPd.get_column_shape();
    auto turns = coil.get_turns_description().value();
    auto wirePerWinding = coil.get_wires();
    const auto layout = coil.get_connection_layout();

    auto sideOfWinding = [&](const std::string& windingName) -> int {
        auto windingIndex = coil.get_winding_index_by_name(windingName);
        return coil.get_functional_description()[windingIndex].get_isolation_side()
                       == IsolationSide::PRIMARY ? 0 : 1;
    };
    auto odOfWinding = [&](const std::string& windingName) {
        auto windingIndex = coil.get_winding_index_by_name(windingName);
        const double od = wirePerWinding[windingIndex].get_maximum_outer_width();
        if (od <= 0) {
            throw std::runtime_error("Painter: XZ projection needs the wire outer width");
        }
        return od;
    };

    auto shapes = _root.add_child<SVG::Group>();
    auto strokedPath = [&](const std::vector<std::pair<double, double>>& points, double width,
                           const std::string& colorSetting, double opacity,
                           const std::string& label, bool closed = false) {
        if (points.size() < 2) {
            return;
        }
        auto path = shapes->add_child<SVG::Path>();
        for (const auto& [px, pz] : points) {
            path->line_to(px * _scale, -pz * _scale);
        }
        if (closed) {
            path->line_to(points.front().first * _scale, -points.front().second * _scale);
        }
        path->set_attr("stroke", std::regex_replace(colorSetting, std::regex("0x"), "#"));
        path->set_attr("stroke-width", width * _scale);
        path->set_attr("fill", "none");
        path->set_attr("opacity", opacity);
        path->set_attr("stroke-linecap", "round");
        path->set_attr("stroke-linejoin", "round");
        path->add_child<SVG::Title>(escape_xml(label));
    };
    // The ring a turn at radial position `x` follows, sampled. One helper for all three column
    // shapes: a round column gives a circle, an oblong one a stadium, a rectangular one a
    // racetrack whose corner radius is how far the wire stands off the column corner.
    auto ringPoints = [&](double x) {
        const double ax = x, az = x + zoff;
        double cornerR = ax;                        // ROUND: the circle IS the corner
        if (shape == ColumnShape::RECTANGULAR) {
            cornerR = std::max(0.0, x - halfW);
        }
        else if (shape == ColumnShape::OBLONG) {
            cornerR = std::min(ax, az);
        }
        cornerR = std::min(cornerR, std::min(ax, az));
        const double flatX = ax - cornerR, flatZ = az - cornerR;
        std::vector<std::pair<double, double>> points;
        const int perQuarter = 24;
        // four straights joined by four corner quarters, walked anticlockwise from +x
        const double cx[4] = {+flatX, -flatX, -flatX, +flatX};
        const double cz[4] = {+flatZ, +flatZ, -flatZ, -flatZ};
        for (int q = 0; q < 4; ++q) {
            for (int k = 0; k <= perQuarter; ++k) {
                const double a = (q * 90.0 + 90.0 * k / perQuarter) * std::numbers::pi / 180.0;
                points.push_back({cx[q] + cornerR * std::cos(a), cz[q] + cornerR * std::sin(a)});
            }
        }
        return points;
    };

    // --- the core, seen from above -------------------------------------------------------
    {
        const auto processedDescription = core.get_processed_description().value();
        const double coreWidth = processedDescription.get_width();
        const double coreDepth = processedDescription.get_depth();
        paint_rectangle(0, 0, coreWidth, coreDepth, "ferrite", shapes);
        // The central column the coil wraps, painted back over the plate so the winding
        // annulus reads as the free space it is.
        const auto mainColumn = core.get_columns()[0];
        if (mainColumn.get_shape() == ColumnShape::ROUND) {
            paint_circle(0, 0, mainColumn.get_width() / 2, "white", shapes);
        }
        else {
            paint_rectangle(0, 0, mainColumn.get_width(), mainColumn.get_depth(), "white", shapes);
        }
    }

    // --- the rings, each displaced by the bumps it rides over -----------------------------
    // A turn is drawn TWICE, once per face side, because the two faces genuinely differ: a
    // return laid on one side displaces only that side's copper. This is the same asymmetry the
    // YZ view paints, seen from the other axis.
    std::set<std::pair<std::string, double>> ringsDrawn;
    for (const auto& turn : turns) {
        const double x = turn.get_coordinates()[0];
        const int side = sideOfWinding(turn.get_winding());
        const double od = odOfWinding(turn.get_winding());
        const double ride = layout.ride_at(x, side);
        const auto key = std::make_pair(turn.get_winding(), std::round((x + ride) * 1e9) / 1e9);
        if (!ringsDrawn.insert(key).second) {
            continue;   // one ring per (winding, displaced radius): turns stack along y
        }
        strokedPath(ringPoints(x + ride), od,
                    std::string(settings.get_painter_color_copper()), ride > 0 ? 0.75 : 0.45,
                    turn.get_winding() + " ring at r=" + std::to_string((x + ride) * 1000) +
                        " mm" + (ride > 0 ? " (riding " + std::to_string(ride * 1000) + " mm)" : ""),
                    /*closed=*/true);
    }

    // --- the bumps themselves --------------------------------------------------------------
    // One dashed ring per ride level, at the radius where the lane sits: everything at or
    // outside it is displaced by its height.
    for (const auto& level : layout.rideLevels) {
        auto points = ringPoints(level.radius);
        auto path = shapes->add_child<SVG::Path>();
        for (const auto& [px, pz] : points) {
            path->line_to(px * _scale, -pz * _scale);
        }
        path->line_to(points.front().first * _scale, -points.front().second * _scale);
        path->set_attr("stroke", std::regex_replace(
            std::string(settings.get_painter_color_lines()), std::regex("0x"), "#"));
        path->set_attr("stroke-width", 0.15 * level.height * _scale);
        path->set_attr("stroke-dasharray", std::to_string(0.6 * level.height * _scale) + " " +
                                           std::to_string(0.6 * level.height * _scale));
        path->set_attr("fill", "none");
        path->add_child<SVG::Title>(escape_xml("bump: lane at r=" + std::to_string(level.radius * 1000) +
                                    " mm displaces everything outside it by " +
                                    std::to_string(level.height * 1000) + " mm (side " +
                                    std::to_string(level.side) + ")"));
    }

    // --- the connections, on the connection plane ------------------------------------------
    // Every route MKF drew is a radial run on the connection plane (-z for the primary side,
    // +z for the others), so in this view it is a straight line from its inner radius out. They
    // are spread along x by one wire each so siblings are legible: WHERE round the column each
    // one finally sits is still the 3D builder's fan, not MKF's — when that allocation moves
    // here (Alf: the parallels' azimuth should fall out of their pitch) this view will show the
    // real angles instead of a legend.
    std::map<std::pair<std::string, int>, int> laneIndex;
    for (const auto& route : layout.routes) {
        if (route.waypoints.size() < 2) {
            continue;
        }
        const double od = odOfWinding(route.winding);
        const double sign = (route.side == 0) ? -1.0 : 1.0;
        double rInner = route.waypoints.front()[0], rOuter = route.waypoints.front()[0];
        for (const auto& waypoint : route.waypoints) {
            rInner = std::min(rInner, waypoint[0]);
            rOuter = std::max(rOuter, waypoint[0]);
        }
        const int slot = laneIndex[{route.winding, route.side}]++;
        const double xLane = (0.5 + slot) * od;
        const bool isReturn = route.kind == ConnectionKind::Z_DRAGBACK ||
                              route.kind == ConnectionKind::EDGE_CONTINUATION;
        std::string kindName = "connection";
        switch (route.kind) {
            case ConnectionKind::Z_DRAGBACK:      kindName = "Z dragback"; break;
            case ConnectionKind::EDGE_CONTINUATION: kindName = "inter-section run"; break;
            case ConnectionKind::U_ADJACENT:      kindName = "U turnaround"; break;
            case ConnectionKind::U_TANGENTIAL:    kindName = "U tangential link"; break;
            case ConnectionKind::TERMINAL_ENTRANCE: kindName = "entrance terminal"; break;
            case ConnectionKind::TERMINAL_EXIT:   kindName = "exit terminal"; break;
            default: break;
        }
        strokedPath({{xLane, sign * (rInner + zoff)}, {xLane, sign * (rOuter + zoff)}}, od,
                    std::string(settings.get_painter_color_copper()), isReturn ? 0.9 : 0.6,
                    route.winding + " parallel " + std::to_string(route.parallel) + ": " +
                        kindName + " r=" + std::to_string(rInner * 1000) + ".." +
                        std::to_string(rOuter * 1000) + " mm");
    }
    _root.autoscale();
}

} // namespace OpenMagnetics
