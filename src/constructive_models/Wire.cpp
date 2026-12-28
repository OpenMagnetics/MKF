#include "constructive_models/Wire.h"
#include "support/SplineFit.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <vector>
#include <algorithm>
#include "support/Utils.h"
#include "spline.h"
#include "support/Exceptions.h"

namespace OpenMagnetics {

    namespace {
        // Resolve a required coating field, throwing a specific, informative
        // exception instead of std::bad_optional_access when the field is absent
        // (incomplete MAS coating data). Behaviour is identical to .value() when
        // the field is present.
        template <typename T>
        const T& require_coating_field(const std::optional<T>& field, const char* fieldName) {
            if (!field) {
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                    std::string("Wire coating is missing required field: ") + fieldName);
            }
            return field.value();
        }
    }

    WireRound Wire::convert_from_wire_to_strand(Wire wire) {
        WireRound strand;
        strand.set_type(wire.get_type());
        if (wire.get_conducting_diameter()) 
            strand.set_conducting_diameter(wire.get_conducting_diameter().value());
        if (wire.get_material()) 
            strand.set_material(wire.get_material().value());
        if (wire.get_outer_diameter()) 
            strand.set_outer_diameter(wire.get_outer_diameter().value());
        if (wire.get_coating()) 
            strand.set_coating(wire.get_coating().value());
        if (wire.get_conducting_area()) 
            strand.set_conducting_area(wire.get_conducting_area().value());
        if (wire.get_manufacturer_info()) 
            strand.set_manufacturer_info(wire.get_manufacturer_info().value());
        if (wire.get_name()) 
            strand.set_name(wire.get_name().value());
        if (wire.get_number_conductors()) 
            strand.set_number_conductors(wire.get_number_conductors().value());
        if (wire.get_standard()) 
            strand.set_standard(wire.get_standard().value());
        if (wire.get_standard_name()) 
            strand.set_standard_name(wire.get_standard_name().value());
        return strand;
    }

    std::optional<InsulationWireCoating> Wire::resolve_coating(const Wire& wire) {
        // If the coating is a string, we have to load its data from the database
        if (!wire.get_coating()) {
            return std::nullopt;
        }
        if (std::holds_alternative<std::string>(wire.get_coating().value())) {
            throw NotImplementedException("Coating database not implemented yet");
        }
        else {
            return std::get<InsulationWireCoating>(wire.get_coating().value());
        }

    }
    std::optional<InsulationWireCoating> Wire::resolve_coating() {
        // If the coating is a string, we have to load its data from the database
        if (!get_coating()) {
            return std::nullopt;
        }
        if (std::holds_alternative<std::string>(get_coating().value())) {
            throw NotImplementedException("Coating database not implemented yet");
        }
        else {
            return std::get<InsulationWireCoating>(get_coating().value());
        }

    }

    WireRound wire_to_wire_round(const Wire& wire) {
        WireRound wireRound;
        wireRound.set_type(wire.get_type());
        if (wire.get_coating())
            wireRound.set_coating(wire.get_coating().value());
        wireRound.set_conducting_diameter(wire.get_conducting_diameter().value());
        if (wire.get_manufacturer_info())
            wireRound.set_manufacturer_info(wire.get_manufacturer_info().value());
        if (wire.get_material())
            wireRound.set_material(wire.get_material().value());
        if (wire.get_name())
            wireRound.set_name(wire.get_name().value());
        if (wire.get_number_conductors())
            wireRound.set_number_conductors(wire.get_number_conductors().value());
        if (wire.get_outer_diameter())
            wireRound.set_outer_diameter(wire.get_outer_diameter().value());
        if (wire.get_standard())
            wireRound.set_standard(wire.get_standard().value());
        if (wire.get_standard_name())
            wireRound.set_standard_name(wire.get_standard_name().value());
        if (wire.get_conducting_area())
            wireRound.set_conducting_area(wire.get_conducting_area().value());

        return wireRound;
    }

    WireRound Wire::resolve_strand(const Wire& wire) {
        if (!wire.get_strand())
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Litz wire is missing strand information");

        // If the strand is a string, we have to load its data from the database
        if (std::holds_alternative<std::string>(wire.get_strand().value())) {
            auto strand = find_wire_by_name(std::get<std::string>(wire.get_strand().value()));

            return wire_to_wire_round(strand);
        }
        else {
            return std::get<WireRound>(wire.get_strand().value());
        }

    }

    WireRound Wire::resolve_strand() const {
        if (!get_strand())
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Litz wire is missing strand information");

        // If the strand is a string, we have to load its data from the database
        if (std::holds_alternative<std::string>(get_strand().value())) {
            auto strand = find_wire_by_name(std::get<std::string>(get_strand().value()));

            return wire_to_wire_round(strand);
        }
        else {
            return std::get<WireRound>(get_strand().value());
        }

    }

    WireMaterial Wire::resolve_material() const { 
        if (get_type() == WireType::LITZ) {
            auto strand = resolve_strand();
            return resolve_material(strand);
        }

        if (!get_material()) {
            // A wire that states no conductor material is copper: an accepted default (Alf,
            // 2026-10-28), replacing the ABT #114/A2 refusal.
            return find_wire_material_by_name("copper");
        }

        auto material = get_material().value();
        // If the material is a string, we have to load its data from the database
        if (std::holds_alternative<std::string>(material)) {
            auto materialData = find_wire_material_by_name(std::get<std::string>(material));

            return materialData;
        }
        else {
            return std::get<WireMaterial>(material);
        }
    }

    double Wire::get_thermal_conductivity(const WireMaterial& material, double temperature) {
        const auto table = material.get_thermal_conductivity();
        if (!table || table->empty())
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                                        "Wire material '" + material.get_name() + "' has no thermalConductivity in MAS");
        std::vector<std::pair<double, double>> points;
        for (const auto& p : *table) points.emplace_back(p.get_temperature(), p.get_value());
        std::sort(points.begin(), points.end());
        for (size_t i = 1; i < points.size(); ++i)
            if (points[i].first == points[i - 1].first)
                throw InvalidInputException(ErrorCode::INVALID_INPUT,
                                            "Wire material '" + material.get_name() + "' tabulates its thermal conductivity twice at " +
                                            std::to_string(points[i].first) + " C");
        if (temperature < points.front().first || temperature > points.back().first)
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                                        "Wire material '" + material.get_name() + "': thermal conductivity is tabulated from " +
                                        std::to_string(points.front().first) + " to " + std::to_string(points.back().first) +
                                        " C, asked at " + std::to_string(temperature) + " C");
        for (size_t i = 0; i + 1 < points.size(); ++i)
            if (temperature <= points[i + 1].first)
                return std::lerp(points[i].second, points[i + 1].second,
                                 (temperature - points[i].first) / (points[i + 1].first - points[i].first));
        return points.back().second;   // temperature == the single tabulated point
    }

    WireMaterial Wire::resolve_material(Wire wire) {
        if (wire.get_type() == WireType::LITZ) {
            auto strand = wire.resolve_strand();
            return resolve_material(strand);
        }
        if (!wire.get_material()) {
            // No stated conductor material: copper (accepted default, see resolve_material()).
            return find_wire_material_by_name("copper");
        }

        auto material = wire.get_material().value();
        // If the material is a string, we have to load its data from the database
        if (std::holds_alternative<std::string>(material)) {
            auto materialData = find_wire_material_by_name(std::get<std::string>(material));

            return materialData;
        }
        else {
            return std::get<WireMaterial>(material);
        }
    }


    WireMaterial Wire::resolve_material(WireRound wire) {
        if (!wire.get_material()) {
            // No stated conductor material: copper (accepted default, see resolve_material()).
            return find_wire_material_by_name("copper");
        }

        auto material = wire.get_material().value();
        // If the material is a string, we have to load its data from the database
        if (std::holds_alternative<std::string>(material)) {
            auto materialData = find_wire_material_by_name(std::get<std::string>(material));

            return materialData;
        }
        else {
            return std::get<WireMaterial>(material);
        }
    }

    void create_interpolators(std::optional<double> conductingDiameter,
                              std::optional<double> conductingWidth,
                              std::optional<double> conductingHeight,
                              int numberConductors,
                              std::optional<int> grade,
                              std::optional<int> numberLayers,
                              std::optional<double> thicknessLayers,
                              std::optional<InsulationWireCoatingType> insulationWireCoatingType,
                              std::optional<WireStandard> standard,
                              WireType wireType,
                              bool includeAirInCell,
                              std::string key) {
        struct InterpolatorDatum
        {
            double wireConductingDimension, wireCoatingThicknessProportion, wireFillingFactor, wirePackingFactor;
        };

        std::vector<InterpolatorDatum> interpolatorData;

        for (auto& datum : wireDatabase) {
            if (datum.second.get_type() != wireType) {
                continue;
            }
            auto coatingOption = Wire::resolve_coating(datum.second);
            if (coatingOption) {
                auto coating = coatingOption.value();
                if (standard && !datum.second.get_standard()) {
                    continue;
                }
                if (numberLayers && !coating.get_number_layers()) {
                    continue;
                }
                if (thicknessLayers && !coating.get_thickness_layers()) {
                    continue;
                }
                bool numberConductorsPortionOfAnd = true;

                if (numberConductors > 1) {

                    numberConductorsPortionOfAnd = datum.second.get_number_conductors().value() > 1;
                }


                bool gradePortionOfAnd = !grade;
                int strandGrade = 0;
                if (grade) {
                    if (wireType == WireType::LITZ) {
                        auto strandWire = Wire::resolve_strand(datum.second);
                        auto strandCoatingOption = Wire::resolve_coating(strandWire);
                        auto strandCoating = strandCoatingOption.value();
                        if (grade && !strandCoating.get_grade()) {
                            continue;
                        }
                        strandGrade = strandCoating.get_grade().value();
                        gradePortionOfAnd = strandGrade == grade.value();
                    }
                    else {
                        if (coating.get_grade()) {
                            gradePortionOfAnd = coating.get_grade().value() == grade.value();
                        }
                    }
                }

                if (gradePortionOfAnd && 
                    numberConductorsPortionOfAnd && 
                    (!numberLayers || (numberLayers && coating.get_number_layers().value() == numberLayers.value())) && 
                    (!insulationWireCoatingType || (insulationWireCoatingType && coating.get_type().value() == insulationWireCoatingType.value())) && 
                    (!thicknessLayers || (thicknessLayers && coating.get_thickness_layers().value() == thicknessLayers.value())) && 
                    (!standard || (standard && datum.second.get_standard().value() == standard.value()))) {

                    double wireOuterDimension;
                    if (conductingDiameter) {
                        wireOuterDimension = resolve_dimensional_values(datum.second.get_outer_diameter().value()); 
                    }
                    else if (conductingWidth) {
                        wireOuterDimension = resolve_dimensional_values(datum.second.get_outer_width().value()); 
                    }
                    else if (conductingHeight) {
                        wireOuterDimension = resolve_dimensional_values(datum.second.get_outer_height().value()); 
                    }
                    else {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing wire dimension");
                    }
                    double wireConductingDimension;
                    double wirePackingFactor;
                    if (wireType == WireType::LITZ) {
                        auto strandWire = Wire::resolve_strand(datum.second);
                        wireConductingDimension = resolve_dimensional_values(strandWire.get_conducting_diameter());

                        auto outerStrandDiameter = resolve_dimensional_values(strandWire.get_outer_diameter().value());
                        if (wireConductingDimension != conductingDiameter.value())
                            wirePackingFactor = 0;
                        else if (coating.get_thickness_layers())
                            wirePackingFactor = (wireOuterDimension - 2 * coating.get_number_layers().value() * coating.get_thickness_layers().value()) / (sqrt(datum.second.get_number_conductors().value()) * outerStrandDiameter);
                        else
                            wirePackingFactor = (wireOuterDimension) / (sqrt(datum.second.get_number_conductors().value()) * outerStrandDiameter);

                    }
                    else {
                        wirePackingFactor = 1;
                        if (conductingDiameter) {
                            wireConductingDimension = resolve_dimensional_values(datum.second.get_conducting_diameter().value()); 
                        }
                        else if (conductingWidth) {
                            wireConductingDimension = resolve_dimensional_values(datum.second.get_conducting_width().value()); 
                        }
                        else if (conductingHeight) {
                            wireConductingDimension = resolve_dimensional_values(datum.second.get_conducting_height().value()); 
                        }
                        else {
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing wire dimension");
                        }
                    }
                    double wireNumberConductors = datum.second.get_number_conductors().value(); 
                    double outerArea;

                    if (conductingDiameter) {
                        if (includeAirInCell) {
                            outerArea = pow(wireOuterDimension, 2);
                        } else {
                            outerArea = std::numbers::pi * pow(wireOuterDimension / 2, 2);
                        }
                    }
                    else {
                        if (datum.second.get_conducting_area())
                            outerArea = resolve_dimensional_values(datum.second.get_conducting_area().value());
                        else {
                            outerArea = resolve_dimensional_values(datum.second.get_outer_width().value()) * resolve_dimensional_values(datum.second.get_outer_height().value());
                        }
                    }
                    double conductingArea = std::numbers::pi * pow(wireConductingDimension / 2, 2) * wireNumberConductors;
                    double wireFillingFactor = conductingArea / outerArea;
                    double wireCoatingThickness = (wireOuterDimension - wireConductingDimension) / 2;
                    double wireCoatingThicknessProportion = wireCoatingThickness / wireConductingDimension;
                    InterpolatorDatum interpolatorDatum = { wireConductingDimension, wireCoatingThicknessProportion, wireFillingFactor, wirePackingFactor };

                    interpolatorData.push_back(interpolatorDatum);
                }
            }
        }
        if (interpolatorData.size() == 0) {
            // throw std::runtime_error("No wires with that specification");
            return;
        }

        size_t n = interpolatorData.size();
        std::vector<double> x, xPackingFactor, yFillingFactor, yCoatingThicknessProportion, yPackingFactor;
        std::stable_sort(interpolatorData.begin(), interpolatorData.end(), [](const InterpolatorDatum& b1, const InterpolatorDatum& b2) {
            return b1.wireConductingDimension < b2.wireConductingDimension;
        });

        minWireConductingDimensions[key] = interpolatorData[0].wireConductingDimension;
        maxWireConductingDimensions[key] = interpolatorData[n - 1].wireConductingDimension;

        for (size_t i = 0; i < n; i++) {
            if (x.size() == 0 || interpolatorData[i].wireConductingDimension != x.back()) {
                x.push_back(interpolatorData[i].wireConductingDimension);
                yFillingFactor.push_back(interpolatorData[i].wireFillingFactor);
                yCoatingThicknessProportion.push_back(interpolatorData[i].wireCoatingThicknessProportion);
                if (wireType == WireType::LITZ && interpolatorData[i].wirePackingFactor > 0) {
                    xPackingFactor.push_back(interpolatorData[i].wireConductingDimension);
                    yPackingFactor.push_back(interpolatorData[i].wirePackingFactor);
                }
            }
        }
        tk::spline interpFillingFactor = fit_spline(x, yFillingFactor, tk::spline::cspline_hermite, true);
        tk::spline interpCoatingThicknessProportion = fit_spline(x, yCoatingThicknessProportion, tk::spline::cspline_hermite, true);
        tk::spline interpPackingFactor;
        if (wireType == WireType::LITZ && xPackingFactor.size() > 0) {
            interpPackingFactor = fit_spline(xPackingFactor, yPackingFactor, tk::spline::cspline_hermite, true);
        }
        wireFillingFactorInterps[key] = interpFillingFactor;
        wireCoatingThicknessProportionInterps[key] = interpCoatingThicknessProportion;
        // if (wireType == WireType::LITZ && xPackingFactor.size() > 0) {
        //     wirePackingFactorInterps[key] = interpPackingFactor;
        // }
    }

    void create_packing_factor_interpolator(std::optional<int> grade,
                                            std::optional<int> numberLayers,
                                            std::optional<double> thicknessLayers,
                                            std::optional<InsulationWireCoatingType> insulationWireCoatingType,
                                            std::optional<WireStandard> standard,
                                            std::string key) {
        struct InterpolatorDatum
        {
            double wireNumberConductors, wirePackingFactor;
        };

        std::vector<InterpolatorDatum> interpolatorData;

        for (auto& datum : wireDatabase) {
            if (datum.second.get_type() != WireType::LITZ) {
                continue;
            }
            auto coatingOption = Wire::resolve_coating(datum.second);
            if (coatingOption) {
                auto coating = coatingOption.value();
                if (standard && !datum.second.get_standard()) {
                    continue;
                }
                if (numberLayers && !coating.get_number_layers()) {
                    continue;
                }
                if (thicknessLayers && !coating.get_thickness_layers()) {
                    continue;
                }

                bool gradePortionOfAnd = !grade;
                int strandGrade = 0;
                if (grade) {
                    auto strandWire = Wire::resolve_strand(datum.second);
                    auto strandCoatingOption = Wire::resolve_coating(strandWire);
                    auto strandCoating = strandCoatingOption.value();
                    if (grade && !strandCoating.get_grade()) {
                        continue;
                    }
                    strandGrade = strandCoating.get_grade().value();
                    gradePortionOfAnd = strandGrade == grade.value();
                }
                if (gradePortionOfAnd && 
                    (!numberLayers || (numberLayers && coating.get_number_layers().value() == numberLayers.value())) && 
                    (!insulationWireCoatingType || (insulationWireCoatingType && coating.get_type().value() == insulationWireCoatingType.value())) && 
                    (!thicknessLayers || (thicknessLayers && coating.get_thickness_layers().value() == thicknessLayers.value())) && 
                    (!standard || (standard && datum.second.get_standard().value() == standard.value()))) {

                    double wireOuterDimension = resolve_dimensional_values(datum.second.get_outer_diameter().value()); 
                    double wirePackingFactor;

                    auto strandWire = Wire::resolve_strand(datum.second);
                    double wireNumberConductors = datum.second.get_number_conductors().value(); 

                    auto outerStrandDiameter = resolve_dimensional_values(strandWire.get_outer_diameter().value());
                    if (coating.get_thickness_layers())
                        wirePackingFactor = (wireOuterDimension - 2 * coating.get_number_layers().value() * coating.get_thickness_layers().value()) / (sqrt(wireNumberConductors) * outerStrandDiameter);
                    else
                        wirePackingFactor = (wireOuterDimension) / (sqrt(wireNumberConductors) * outerStrandDiameter);

                    InterpolatorDatum interpolatorDatum = { wireNumberConductors, wirePackingFactor };
                    interpolatorData.push_back(interpolatorDatum);
                }
            }
        }
        if (interpolatorData.size() == 0) {
            // throw std::runtime_error("No wires with that specification");
            return;
        }

        size_t n = interpolatorData.size();
        std::vector<double> x, y;
        std::stable_sort(interpolatorData.begin(), interpolatorData.end(), [](const InterpolatorDatum& b1, const InterpolatorDatum& b2) {
            return b1.wireNumberConductors < b2.wireNumberConductors;
        });

        minLitzWireNumberConductors[key] = interpolatorData[0].wireNumberConductors;
        maxLitzWireNumberConductors[key] = interpolatorData[n - 1].wireNumberConductors;

        for (size_t i = 0; i < n; i++) {
            if (x.size() == 0 || interpolatorData[i].wireNumberConductors != x.back()) {
                x.push_back(interpolatorData[i].wireNumberConductors);
                y.push_back(interpolatorData[i].wirePackingFactor);
            }
        }
        tk::spline interpPackingFactor;
        if (x.size() > 0) {
            interpPackingFactor = fit_spline(x, y, tk::spline::cspline_hermite, true);
            wirePackingFactorInterps[key] = interpPackingFactor;
        }
    }

    void create_conducting_area_interpolator(std::optional<WireStandard> standard,
                                             std::string key) {
        struct InterpolatorDatum
        {
            double wireTheoreticalConductingArea, wireRealConductingArea;
        };

        std::vector<InterpolatorDatum> interpolatorData;

        for (auto& datum : wireDatabase) {
            if (datum.second.get_type() != WireType::RECTANGULAR) {
                continue;
            }
            auto coatingOption = Wire::resolve_coating(datum.second);
            if (coatingOption) {
                auto coating = coatingOption.value();
                if (standard && !datum.second.get_standard()) {
                    continue;
                }

                if (!standard || (standard && datum.second.get_standard().value() == standard.value())) {

                    double wireRealConductingArea = resolve_dimensional_values(datum.second.get_conducting_area().value()); 
                    double wireTheoreticalConductingArea = resolve_dimensional_values(datum.second.get_conducting_width().value()) * resolve_dimensional_values(datum.second.get_conducting_height().value()); 

                    InterpolatorDatum interpolatorDatum = { wireTheoreticalConductingArea, wireRealConductingArea };
                    interpolatorData.push_back(interpolatorDatum);
                }
            }
        }
        if (interpolatorData.size() == 0) {
            // throw std::runtime_error("No wires with that specification");
            return;
        }

        size_t n = interpolatorData.size();
        std::vector<double> x, y;
        std::stable_sort(interpolatorData.begin(), interpolatorData.end(), [](const InterpolatorDatum& b1, const InterpolatorDatum& b2) {
            return b1.wireTheoreticalConductingArea < b2.wireTheoreticalConductingArea;
        });

        for (size_t i = 0; i < n; i++) {
            if (x.size() == 0 || interpolatorData[i].wireTheoreticalConductingArea != x.back()) {
                x.push_back(interpolatorData[i].wireTheoreticalConductingArea);
                y.push_back(interpolatorData[i].wireRealConductingArea / interpolatorData[i].wireTheoreticalConductingArea);
            }
        }
        tk::spline interpConductingAreaProportion;
        if (x.size() > 0) {
            interpConductingAreaProportion = fit_spline(x, y, tk::spline::cspline_hermite, true);
            wireConductingAreaProportionInterps[key] = interpConductingAreaProportion;
        }
    }

    double get_filling_factor(std::optional<double> conductingDiameter,
                              std::optional<double> conductingWidth,
                              std::optional<double> conductingHeight,
                              int numberConductors,
                              std::optional<int> grade,
                              std::optional<int> numberLayers,
                              std::optional<double> thicknessLayers,
                              std::optional<InsulationWireCoatingType> insulationWireCoatingType,
                              std::optional<WireStandard> standard,
                              WireType wireType,
                              bool includeAirInCell,
                              std::string key) {
        if (wireDatabase.empty()) {
            load_wires();
        }

        if (!wireFillingFactorInterps.contains(key)) {
            create_interpolators(conductingDiameter,
                                 conductingWidth,
                                 conductingHeight,
                                 numberConductors,
                                 grade,
                                 numberLayers,
                                 thicknessLayers,
                                 insulationWireCoatingType,
                                 standard,
                                 wireType,
                                 includeAirInCell,
                                 key);
        }

        double wireConductingDimension;
        if (conductingDiameter) {
            wireConductingDimension = conductingDiameter.value();
        }
        else if (conductingWidth) {
            wireConductingDimension = conductingWidth.value();
        }
        else if (conductingHeight) {
            wireConductingDimension = conductingHeight.value();
        }
        else {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing wire dimension");
        }
        if (!wireFillingFactorInterps.contains(key)) {
            // create_interpolators returned without building this key: invoking a
            // default-constructed spline reads out of bounds (same guard as
            // get_packing_factor)
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "No wires in the database match the specification for filling factor key: " + key);
        }
        wireConductingDimension = std::max(wireConductingDimension, minWireConductingDimensions[key]);
        wireConductingDimension = std::min(wireConductingDimension, maxWireConductingDimensions[key]);
        double fillingFactor = wireFillingFactorInterps[key](wireConductingDimension);
        return fillingFactor;
    }

    double get_outer_dimension(std::optional<double> conductingDiameter,
                               std::optional<double> conductingWidth,
                               std::optional<double> conductingHeight,
                               int numberConductors,
                               std::optional<int> grade,
                               std::optional<int> numberLayers,
                               std::optional<double> thicknessLayers,
                               std::optional<InsulationWireCoatingType> insulationWireCoatingType,
                               std::optional<WireStandard> standard,
                               WireType wireType,
                               std::string key) {
        if (wireDatabase.empty()) {
            load_wires();
        }

        if (standard && (wireType == WireType::RECTANGULAR || wireType == WireType::FOIL || wireType == WireType::PLANAR)) {
            standard = std::nullopt;
        } 

        if (!wireCoatingThicknessProportionInterps.contains(key)) {
            create_interpolators(conductingDiameter,
                                 conductingWidth,
                                 conductingHeight,
                                 numberConductors,
                                 grade,
                                 numberLayers,
                                 thicknessLayers,
                                 insulationWireCoatingType,
                                 standard,
                                 wireType,
                                 false,
                                 key);
        }

        double wireConductingDimension;
        if (conductingDiameter) {
            wireConductingDimension = conductingDiameter.value();
        }
        else if (conductingWidth) {
            wireConductingDimension = conductingWidth.value();
        }
        else if (conductingHeight) {
            wireConductingDimension = conductingHeight.value();
        }
        else {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing wire dimension");
        }
        if (!wireCoatingThicknessProportionInterps.contains(key)) {
            // create_interpolators returned without building this key: invoking a
            // default-constructed spline reads out of bounds (same guard as
            // get_packing_factor)
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "No wires in the database match the specification for outer dimension key: " + key);
        }
        double wireConductingDimensionForInterpolator = wireConductingDimension;
        wireConductingDimensionForInterpolator = std::max(wireConductingDimensionForInterpolator, minWireConductingDimensions[key]);
        wireConductingDimensionForInterpolator = std::min(wireConductingDimensionForInterpolator, maxWireConductingDimensions[key]);
        double coatingThickness = wireCoatingThicknessProportionInterps[key](wireConductingDimensionForInterpolator) * wireConductingDimension;
        double outerDimension = coatingThickness * 2 + wireConductingDimension;
        return outerDimension;
    }

    double get_packing_factor(int numberConductors,
                               std::optional<int> grade,
                               std::optional<int> numberLayers,
                               std::optional<double> thicknessLayers,
                               std::optional<InsulationWireCoatingType> insulationWireCoatingType,
                               std::optional<WireStandard> standard,
                               std::string key) {
        if (wireDatabase.empty()) {
            load_wires();
        }

        if (!wirePackingFactorInterps.contains(key)) {
            create_packing_factor_interpolator(grade,
                                 numberLayers,
                                 thicknessLayers,
                                 insulationWireCoatingType,
                                 standard,
                                 key);
        }
        if (!wirePackingFactorInterps.contains(key)) {
            return 0;
        }
        else {

            auto wireNumberConductors = numberConductors;
            wireNumberConductors = std::max(wireNumberConductors, int(minLitzWireNumberConductors[key]));
            wireNumberConductors = std::min(wireNumberConductors, int(maxLitzWireNumberConductors[key]));
            double packingFactor = wirePackingFactorInterps[key](wireNumberConductors);
            return packingFactor;
        }
    }

    double get_conducting_area_rectangular_from_interpolator(double conductingWidth,
                                                             double conductingHeight,
                                                             std::optional<WireStandard> standard,
                                                             std::string key) {
        if (wireDatabase.empty()) {
            load_wires();
        }

        if (!wireConductingAreaProportionInterps.contains(key)) {
            create_conducting_area_interpolator(standard,
                                                key);
        }
        double wireTheoreticalConductingArea = conductingWidth * conductingHeight;

        if (!wireConductingAreaProportionInterps.contains(key)) {
            return wireTheoreticalConductingArea;
        }
        else {

            double wireTheoreticalConductingArea = conductingWidth * conductingHeight;
            double proportion = wireConductingAreaProportionInterps[key](wireTheoreticalConductingArea);
            double conductingArea = proportion * wireTheoreticalConductingArea;
            // Sanity check: proportion should be between 0.5 and 1.5 (enamel is ~2-5% of area, so ~0.95-0.98)
            // Bug fix: Also check for unreasonably LARGE values from spline extrapolation
            if (conductingArea <= 0 || conductingArea < wireTheoreticalConductingArea / 2 || proportion > 1.5 || proportion < 0.5) {
                return wireTheoreticalConductingArea;
            }
            return conductingArea;
        }
    }

    double get_packing_factor_from_standard(WireStandard standard, double numberConductors) {
        if (standard == WireStandard::IEC_60317) {
            // Bundle factor F in outerD = F * sqrt(N) * strandOD, from a fit of
            // OD / (sqrt(N) * strandOD) over every unserved (bare-coated) litz record in
            // MAS/data/wires.ndjson: 1.25 up to and including N = 12 (N = 2 included; the
            // two-strand records sit at 1.250, not sqrt(2)), 1.26 up to N = 16, 1.27 up to
            // N = 20 and 1.28 above. The band edges are inclusive.
            if (numberConductors <= 12) {
                return 1.25;
            }
            else if (numberConductors <= 16) {
                return 1.26;
            }
            else if (numberConductors <= 20) {
                return 1.27;
            }
            else {
                return 1.28;
            }
        }
        else {
            // According to Rubadue, page 25 of https://www.psma.com/sites/default/files/uploads/files/Litz%20Wire%20Practical%20Design%20Considerations%20for%20Todays%20HF%20Applications%20Jensen%2C%20Rubadue.pdf
            return 1.155;
        }
    }

    double Wire::get_serving_thickness_from_standard(int numberLayers, double outerDiameter) {
        if (numberLayers == 0) {
            return 0;
        }
        else if (numberLayers <= 2) {
            // According to https://rubadue.com/litz-wire-101-when-is-a-textile-serve-appropriate-for-your-application/
            return 0.0000255 * numberLayers;
            // if (outerDiameter < 0.00045)
            //     return 0.000035 * numberLayers;
            // else if (outerDiameter < 0.0006)
            //     return 0.00004 * numberLayers;
            // else if (outerDiameter < 0.001)
            //     return 0.00007 * numberLayers;
            // else
            //     return 0.00008 * numberLayers;
        }
        else {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported number of layers in litz serving");
        }

    }

    // Thought for enamelled round wires
    double Wire::get_filling_factor_round(double conductingDiameter, int grade, WireStandard standard, bool includeAirInCell) {

        auto wireType = WireType::ROUND;

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " enamelled " + std::to_string(grade) + standardString;
        return get_filling_factor(conductingDiameter,
                                  std::nullopt,
                                  std::nullopt,
                                  1,
                                  grade,
                                  std::nullopt,
                                  std::nullopt,
                                  InsulationWireCoatingType::ENAMELLED,
                                  standard,
                                  wireType,
                                  includeAirInCell,
                                  key);

    }

    // Thought for enamelled round wires
    double Wire::get_outer_diameter_round(double conductingDiameter, int grade, WireStandard standard) {
        auto wireType = WireType::ROUND;

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " enamelled " + std::to_string(grade) + standardString;
        return get_outer_dimension(conductingDiameter,
                                   std::nullopt,
                                   std::nullopt,
                                   1,
                                   grade,
                                   std::nullopt,
                                   std::nullopt,
                                   InsulationWireCoatingType::ENAMELLED,
                                   standard,
                                   wireType,
                                   key);
    }

    // Thought for insulated round wires
    double Wire::get_filling_factor_round(double conductingDiameter, int numberLayers, double thicknessLayers, WireStandard standard, bool includeAirInCell) {
        auto wireType = WireType::ROUND;
        if (numberLayers == 0 || numberLayers > 3) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported number of layers");
        }

        if (thicknessLayers != 5.08e-05 && thicknessLayers != 7.62e-05 && thicknessLayers != 3.81e-05 && thicknessLayers != 2.54e-05 && thicknessLayers != 1.27e-04) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported layer thickness: " + std::to_string(thicknessLayers));
        }

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " insulated " + std::to_string(numberLayers) + " layers " + std::to_string(thicknessLayers * 1e6) + " \xC2\xB5m " + standardString;
        return get_filling_factor(conductingDiameter,
                                  std::nullopt,
                                  std::nullopt,
                                  1,
                                  std::nullopt,
                                  numberLayers,
                                  thicknessLayers,
                                  InsulationWireCoatingType::INSULATED,
                                  standard,
                                  wireType,
                                  includeAirInCell,
                                  key);
    }

    // Thought for insulated round wires
    double Wire::get_outer_diameter_round(double conductingDiameter, int numberLayers, double thicknessLayers, WireStandard standard) {
        auto wireType = WireType::ROUND;
        if (numberLayers == 0 || numberLayers > 3) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported number of layers");
        }

        if (thicknessLayers != 5.08e-05 && thicknessLayers != 7.62e-05 && thicknessLayers != 3.81e-05 && thicknessLayers != 2.54e-05 && thicknessLayers != 1.27e-04) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported layer thickness: " + std::to_string(thicknessLayers));
        }

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " insulated " + std::to_string(numberLayers) + " layers " + std::to_string(thicknessLayers * 1e6) + " \xC2\xB5m " + standardString;
        return get_outer_dimension(conductingDiameter,
                                   std::nullopt,
                                   std::nullopt,
                                   1,
                                   std::nullopt,
                                   numberLayers,
                                   thicknessLayers,
                                   InsulationWireCoatingType::INSULATED,
                                   standard,
                                   wireType,
                                   key);
    }

    // Thought for enamelled litz wires with or without serving
    double Wire::get_filling_factor_served_litz(double conductingDiameter, int numberConductors, int grade, int numberLayers, WireStandard standard, bool includeAirInCell) {
        auto wireType = WireType::LITZ;
        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " enamelled " + std::to_string(grade) + standardString;

        return get_filling_factor(conductingDiameter,
                                  std::nullopt,
                                  std::nullopt,
                                  numberConductors,
                                  grade,
                                  numberLayers,
                                  std::nullopt,
                                  InsulationWireCoatingType::SERVED,
                                  standard,
                                  wireType,
                                  includeAirInCell,
                                  key);
    }

    double Wire::get_outer_diameter_served_litz(double conductingDiameter, int numberConductors, int grade, int numberLayers, WireStandard standard) {
        double outerDiameter = get_outer_diameter_bare_litz(conductingDiameter, numberConductors, grade, standard);

        double servingThickness = get_serving_thickness_from_standard(numberLayers, outerDiameter);

        // TODO: Use an interpolator for the serving

        outerDiameter += servingThickness * 2;

        return outerDiameter;
    }

    double Wire::get_outer_diameter_bare_litz(double conductingDiameter, int numberConductors, int grade, WireStandard standard) {
        double packingFactor = get_packing_factor_from_standard(standard, numberConductors);
        double outerStrandDiameter = get_outer_diameter_round(conductingDiameter, grade, standard);

        double outerDiameter = packingFactor * sqrt(numberConductors) * outerStrandDiameter;

        return outerDiameter;
    }
    // Thought for insulated litz wires
    double Wire::get_filling_factor_insulated_litz(double conductingDiameter, int numberConductors, int numberLayers, double thicknessLayers, int grade, WireStandard standard, bool includeAirInCell) {
        auto wireType = WireType::LITZ;

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " insulated " + std::to_string(numberLayers) + " layers " + std::to_string(thicknessLayers * 1e6) + " \xC2\xB5m " + standardString;

        return get_filling_factor(conductingDiameter,
                                  std::nullopt,
                                  std::nullopt,
                                  numberConductors,
                                  grade,
                                  numberLayers,
                                  thicknessLayers,
                                  InsulationWireCoatingType::INSULATED,
                                  standard,
                                  wireType,
                                  includeAirInCell,
                                  key);
    }

    // Thought for insulated litz wires
    double Wire::get_outer_diameter_insulated_litz(double conductingDiameter, int numberConductors, int numberLayers, double thicknessLayers, int grade, WireStandard standard) {
        auto wireType = WireType::LITZ;

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " insulated " + std::to_string(numberLayers) + " layers " + std::to_string(thicknessLayers * 1e6) + " \xC2\xB5m " + standardString;

        auto packingFactor = get_packing_factor(numberConductors,
                                                grade,
                                                numberLayers,
                                                thicknessLayers,
                                                InsulationWireCoatingType::INSULATED,
                                                standard,
                                                key);
        // packingFactor is a linear (diameter) factor: outerD = pf * sqrt(N) * strandOD,
        // so the area filling factor is 1/pf^2. The hexagonal circle-packing limit
        // (fill <= 0.9069, https://en.wikipedia.org/wiki/Circle_packing) means
        // pf >= 1/sqrt(0.9069); anything below that is physically impossible.
        if (packingFactor < 1 / sqrt(0.9069)) {
            packingFactor = get_packing_factor_from_standard(standard, numberConductors);
        }

        double outerStrandDiameter = get_outer_diameter_round(conductingDiameter, grade, standard);

        double unservedOuterDiameter = packingFactor * sqrt(numberConductors) * outerStrandDiameter;
        return unservedOuterDiameter + 2 * thicknessLayers * numberLayers;
    }

    // Thought for enamelled rectangular wires
    double Wire::get_filling_factor_rectangular(double conductingWidth, double conductingHeight, int grade, WireStandard standard) {
        double realConductingArea = get_conducting_area_rectangular(conductingWidth, conductingHeight, standard);
        double outerWidth = get_outer_width_rectangular(conductingWidth, grade, standard);
        double outerHeight = get_outer_height_rectangular(conductingHeight, grade, standard);
        double outerArea = outerWidth * outerHeight;

        return realConductingArea / outerArea;
    }

    // Thought for enamelled rectangular wires
    double Wire::get_outer_width_rectangular(double conductingWidth, int grade, WireStandard standard) {
        auto wireType = WireType::RECTANGULAR;

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " enamelled width " + std::to_string(grade) + standardString;
        return get_outer_dimension(std::nullopt,
                                   conductingWidth,
                                   std::nullopt,
                                   1,
                                   grade,
                                   std::nullopt,
                                   std::nullopt,
                                   InsulationWireCoatingType::ENAMELLED,
                                   standard,
                                   wireType,
                                   key);
    }

    // Thought for enamelled rectangular wires
    double Wire::get_outer_height_rectangular(double conductingHeight, int grade, WireStandard standard) {
        auto wireType = WireType::RECTANGULAR;

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " enamelled height " + std::to_string(grade) + standardString;
        return get_outer_dimension(std::nullopt,
                                   std::nullopt,
                                   conductingHeight,
                                   1,
                                   grade,
                                   std::nullopt,
                                   std::nullopt,
                                   InsulationWireCoatingType::ENAMELLED,
                                   standard,
                                   wireType,
                                   key);
    }

    // Thought for enamelled rectangular wires
    double Wire::get_conducting_area_rectangular(double conductingWidth, double conductingHeight, WireStandard standard) {
        auto wireType = WireType::RECTANGULAR;

        std::string standardString = " " + to_string(standard);
        std::string wireTypeString = to_string(wireType);
        std::string key = wireTypeString + " enamelled " + standardString;
        return get_conducting_area_rectangular_from_interpolator(conductingWidth, conductingHeight, standard, key);
    }

    int Wire::get_equivalent_insulation_layers(double voltageToInsulate) {
        if (!resolve_coating()) {
            return 0;
        }
        auto coating = resolve_coating().value();
        // 0.85 according to IEC 61558
        // https://www.elektrisola.com/en/Products/Fully-Insulated-Wire/Breakdown-Voltage
        auto voltageCoveredByWire = require_coating_field(coating.get_breakdown_voltage(), "breakdown voltage") * 0.85;
        int timesVoltageisCovered = floor(voltageCoveredByWire / voltageToInsulate);
        int numberLayers;
        if (coating.get_number_layers()) {
            numberLayers = coating.get_number_layers().value();
        }
        else {
            numberLayers = 1;
        }
        return std::min(numberLayers, timesVoltageisCovered);
    }

    double Wire::calculate_outer_height(Wire wire, OpenMagnetics::DimensionalValues preferredValue) {
        switch (wire.get_type()) {
            case WireType::RECTANGULAR: {
                auto coating = wire.resolve_coating();
                auto standard = WireStandard::IEC_60317;
                if (wire.get_standard()) {
                    standard = wire.get_standard().value();
                }
                if (coating) {
                    if (coating->get_type() == InsulationWireCoatingType::BARE) {
                        return resolve_dimensional_values(wire.get_conducting_height().value(), preferredValue);
                    }
                    else if (coating->get_type() == InsulationWireCoatingType::ENAMELLED) {
                        return get_outer_height_rectangular(resolve_dimensional_values(wire.get_conducting_height().value(), preferredValue), require_coating_field(coating->get_grade(), "grade"), standard);
                    }
                    else {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported coating in RECTANGULAR");
                    }
                }
                else {
                    return resolve_dimensional_values(wire.get_conducting_height().value(), preferredValue);
                }
            }
            case WireType::PLANAR:
            case WireType::FOIL:
                // The film is WIDER than the foil (the cuff) but that breadth belongs to the
                // insulation, not to the conductor: the foil's own height is what it conducts on.
                return resolve_dimensional_values(wire.get_conducting_height().value(), preferredValue);
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Cannot calculate outer height for ROUND or LITZ");
        }
    }

    double Wire::calculate_outer_height(OpenMagnetics::DimensionalValues preferredValue) {
        return calculate_outer_height(*this, preferredValue);
    }

    // THE INTERLEAVED FILM OF A FOIL WINDING (2026-09-04). A foil is wound together with an
    // insulating film -- one film per turn interval -- so its layer pitch is the foil plus that
    // film, and its parallels, which are wound N-filar, are separated by the same film (they are
    // common at the terminals but must not touch along their length, or the asymmetric coupling
    // between them circulates current: US12555713). Unlike a round wire's enamel, which wraps the
    // conductor and is therefore counted on BOTH faces, the interleaf lies between one turn and
    // the next and is counted ONCE. A declared coating gives its thickness; with none declared a
    // foil would be bare copper touching bare copper, which is not a winding, so the standard
    // polyester of Constants::foilInterlayerInsulationThickness is used and the choice is here to
    // be seen rather than hidden in a fill factor.
    double Wire::get_foil_interlayer_insulation(const Wire& wire) {
        auto coating = Wire::resolve_coating(wire);
        if (coating && coating->get_type() == InsulationWireCoatingType::BARE) {
            return 0.0;
        }
        if (coating) {
            return Wire::get_coating_thickness(coating.value());
        }
        return constants.foilInterlayerInsulationThickness;
    }

    double Wire::calculate_outer_width(Wire wire, OpenMagnetics::DimensionalValues preferredValue) {
        switch (wire.get_type()) {
            case WireType::RECTANGULAR: {
                auto coating = wire.resolve_coating();
                auto standard = WireStandard::IEC_60317;
                if (wire.get_standard()) {
                    standard = wire.get_standard().value();
                }
                if (coating) {
                    if (coating->get_type() == InsulationWireCoatingType::BARE) {
                        return resolve_dimensional_values(wire.get_conducting_width().value(), preferredValue);
                    }
                    else if (coating->get_type() == InsulationWireCoatingType::ENAMELLED) {
                        return get_outer_width_rectangular(resolve_dimensional_values(wire.get_conducting_width().value(), preferredValue), require_coating_field(coating->get_grade(), "grade"), standard);
                    }
                    else {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported coating in RECTANGULAR");
                    }
                }
                else {
                    return resolve_dimensional_values(wire.get_conducting_width().value(), preferredValue);
                }
            }
            case WireType::FOIL: {
                // ABT #1151 (Alf, 2026-10-18: "outer = conductor"): a foil's outer width is its
                // conductor, plus a coating only when the wire DECLARES one. The film an undeclared
                // foil is wound with is a separate interleaf, counted once per turn interval in the
                // wound width (get_maximum_outer_width), never in the wire's own outer size: a wire
                // that states no coating but an outer size 25 um past its conductor contradicts
                // itself (OMFEM refused it as INVALID_WIRE_DATA).
                const double conducting = resolve_dimensional_values(wire.get_conducting_width().value(), preferredValue);
                auto coating = Wire::resolve_coating(wire);
                if (coating && coating->get_type() != InsulationWireCoatingType::BARE) {
                    return conducting + Wire::get_coating_thickness(coating.value());
                }
                return conducting;
            }
            case WireType::PLANAR:
                return resolve_dimensional_values(wire.get_conducting_width().value(), preferredValue);
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Cannot calculate outer width for ROUND or LITZ");
        }
    }

    double Wire::calculate_outer_width(OpenMagnetics::DimensionalValues preferredValue) {
        return calculate_outer_width(*this, preferredValue);
    }

    double Wire::calculate_outer_diameter(Wire wire, OpenMagnetics::DimensionalValues preferredValue) {
        switch (wire.get_type()) {
            case WireType::LITZ:{
                auto coating = wire.resolve_coating();
                auto strand = wire.resolve_strand();
                auto strandCoating = resolve_coating(strand);
                // A bundle that states no standard is built to its strand's: a litz of #38 AWG (NEMA)
                // strands defaulted to IEC 60317 and its 1.28 bundle factor, 0.855 mm for 30 x #38 served
                // where New England Wire's 38-gauge served bundles give 1.19-1.24 (RDR-648's PFC choke,
                // 73 T in four layers on a PQ 26/25 former, did not wind).
                auto standard = WireStandard::IEC_60317;
                if (wire.get_standard()) {
                    standard = wire.get_standard().value();
                }
                else if (strand.get_standard()) {
                    standard = strand.get_standard().value();
                }
                int64_t numberConductors = wire.get_number_conductors().value();
                if (coating) {
                    if (coating->get_type() == InsulationWireCoatingType::BARE) {
                        return get_outer_diameter_bare_litz(resolve_dimensional_values(strand.get_conducting_diameter(), preferredValue), numberConductors, require_coating_field(strandCoating->get_grade(), "strand grade"), standard);
                    }
                    else if (coating->get_type() == InsulationWireCoatingType::SERVED) {
                        return get_outer_diameter_served_litz(resolve_dimensional_values(strand.get_conducting_diameter(), preferredValue), numberConductors, require_coating_field(strandCoating->get_grade(), "strand grade"), require_coating_field(coating->get_number_layers(), "number of layers"), standard);
                    }
                    else if (coating->get_type() == InsulationWireCoatingType::INSULATED) {
                        return get_outer_diameter_insulated_litz(resolve_dimensional_values(strand.get_conducting_diameter(), preferredValue), numberConductors, require_coating_field(coating->get_number_layers(), "number of layers"), require_coating_field(coating->get_thickness_layers(), "thickness of layers"), require_coating_field(strandCoating->get_grade(), "strand grade"), standard);
                    }
                    else {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported coating in LITZ");
                    }
                }
                else {
                    return get_outer_diameter_bare_litz(resolve_dimensional_values(strand.get_conducting_diameter(), preferredValue), numberConductors, strandCoating->get_grade().value(), standard);
                }
            }
            case WireType::ROUND: {
                auto coating = wire.resolve_coating();
                auto standard = WireStandard::IEC_60317;
                if (wire.get_standard()) {
                    standard = wire.get_standard().value();
                }
                if (coating) {
                    if (coating->get_type() == InsulationWireCoatingType::BARE) {
                        return resolve_dimensional_values(wire.get_conducting_diameter().value(), preferredValue);
                    }
                    else if (coating->get_type() == InsulationWireCoatingType::ENAMELLED) {
                        return get_outer_diameter_round(resolve_dimensional_values(wire.get_conducting_diameter().value(), preferredValue), require_coating_field(coating->get_grade(), "grade"), standard);
                    }
                    else if (coating->get_type() == InsulationWireCoatingType::INSULATED) {
                        return get_outer_diameter_round(resolve_dimensional_values(wire.get_conducting_diameter().value(), preferredValue), require_coating_field(coating->get_number_layers(), "number of layers"), require_coating_field(coating->get_thickness_layers(), "thickness of layers"), standard);
                    }
                    else {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unsupported coating in ROUND");
                    }
                }
                else  {
                    return resolve_dimensional_values(wire.get_conducting_diameter().value(), preferredValue);
                }
            }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Cannot calculate outer diameter for RECTANGULAR, FOIL, PLANAR");
        }
    }

    double Wire::calculate_outer_diameter(OpenMagnetics::DimensionalValues preferredValue) {
        return calculate_outer_diameter(*this, preferredValue);
    }

    int64_t Wire::resolve_number_conductors() const {
        if (get_number_conductors()) {
            return get_number_conductors().value();
        }
        if (get_type() == WireType::LITZ) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing number of conductors for litz wire" +
                                        (get_name() ? " " + get_name().value() : std::string()));
        }
        return 1;
    }

    double Wire::calculate_conducting_area() {
        if (!get_number_conductors()) {
            set_number_conductors(resolve_number_conductors());
        }
        switch (get_type()) {
            case WireType::LITZ:
                {
                    auto strand = resolve_strand();
                    auto conductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
                    return std::numbers::pi * pow(conductingDiameter / 2, 2) * get_number_conductors().value();
                }
            case WireType::ROUND:
                {
                    if (!get_conducting_diameter()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting diameter in round wire");
                    }
                    auto conductingDiameter = resolve_dimensional_values(get_conducting_diameter().value());
                    return std::numbers::pi * pow(conductingDiameter / 2, 2) * get_number_conductors().value();
                }
            case WireType::RECTANGULAR:
                {
                    if (!get_conducting_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in rectangular wire");
                    }
                    if (!get_conducting_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in rectangular wire");
                    }
                    auto conductingWidth = resolve_dimensional_values(get_conducting_width().value());
                    auto conductingHeight = resolve_dimensional_values(get_conducting_height().value());
                    return get_conducting_area_rectangular(conductingWidth, conductingHeight) * get_number_conductors().value();
                }
            case WireType::FOIL:
                {
                    if (!get_conducting_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in foil wire");
                    }
                    if (!get_conducting_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in foil wire");
                    }
                    auto conductingWidth = resolve_dimensional_values(get_conducting_width().value());
                    auto conductingHeight = resolve_dimensional_values(get_conducting_height().value()) * get_number_conductors().value();
                    return conductingWidth * conductingHeight;
                }
            case WireType::PLANAR:
                {
                    if (!get_conducting_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in planar wire");
                    }
                    if (!get_conducting_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in planar wire");
                    }
                    auto conductingWidth = resolve_dimensional_values(get_conducting_width().value());
                    auto conductingHeight = resolve_dimensional_values(get_conducting_height().value()) * get_number_conductors().value();
                    return conductingWidth * conductingHeight;
                }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

    double Wire::calculate_outer_area() {
        if (!get_number_conductors()) {
            set_number_conductors(resolve_number_conductors());
        }
        switch (get_type()) {
            case WireType::LITZ:
                {
                    auto strand = resolve_strand();
                    auto outerDiameter = resolve_dimensional_values(strand.get_outer_diameter().value());
                    return std::numbers::pi * pow(outerDiameter / 2, 2) * get_number_conductors().value();
                }
            case WireType::ROUND:
                {
                    if (!get_outer_diameter()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing outer diameter in round wire");
                    }
                    auto outerDiameter = resolve_dimensional_values(get_outer_diameter().value());
                    return std::numbers::pi * pow(outerDiameter / 2, 2) * get_number_conductors().value();
                }
            case WireType::RECTANGULAR:
                {
                    if (!get_outer_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing outer width in rectangular wire");
                    }
                    if (!get_outer_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing outer height in rectangular wire");
                    }
                    auto outerWidth = resolve_dimensional_values(get_outer_width().value());
                    auto outerHeight = resolve_dimensional_values(get_outer_height().value()) * get_number_conductors().value();
                    return outerWidth * outerHeight;
                }
            case WireType::FOIL:
                {
                    if (!get_outer_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing outer width in foil wire");
                    }
                    if (!get_outer_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing outer height in foil wire");
                    }
                    auto outerWidth = resolve_dimensional_values(get_outer_width().value());
                    auto outerHeight = resolve_dimensional_values(get_outer_height().value()) * get_number_conductors().value();
                    return outerWidth * outerHeight;
                }
            case WireType::PLANAR:
                {
                    if (!get_outer_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing outer width in planar wire");
                    }
                    if (!get_outer_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing outer height in planar wire");
                    }
                    auto outerWidth = resolve_dimensional_values(get_outer_width().value());
                    auto outerHeight = resolve_dimensional_values(get_outer_height().value()) * get_number_conductors().value();
                    return outerWidth * outerHeight;
                }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

    std::vector<std::vector<double>> Wire::calculate_current_density_distribution(SignalDescriptor current, double frequency, double temperature, size_t numberPoints) {
        auto material = resolve_material();
        if (!current.get_processed()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is not processed");
        }

        if (!current.get_processed()->get_rms()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is missing RMS");
        }
        auto skinDepth = WindingSkinEffectLosses::calculate_skin_depth(material, frequency, temperature);
        std::complex<double> waveNumber(1, -1);
        waveNumber /= skinDepth;

        if (get_type() == WireType::LITZ) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "For LITZ use ROUND in the strands");
        }
        if (get_type() == WireType::ROUND) {
            std::vector<double> distributionRadial;
            auto conductingRadius = get_minimum_conducting_dimension() / 2;
            auto currentRms = current.get_processed()->get_rms().value();

            for (size_t pointIndex = 0; pointIndex < numberPoints; ++pointIndex) {
                double radius = std::max(conductingRadius / 1000, conductingRadius * pointIndex / (numberPoints - 1));
                double currentDensityPoint = abs(waveNumber * currentRms / (2 * std::numbers::pi * conductingRadius) * bessel_first_kind(0, waveNumber * radius) / bessel_first_kind(1, waveNumber * conductingRadius));
                distributionRadial.push_back(currentDensityPoint);
            }

            return {distributionRadial};
        }
        if (get_type() == WireType::RECTANGULAR || get_type() == WireType::FOIL || get_type() == WireType::PLANAR) {
            std::vector<double> distributionHorizontal;
            std::vector<double> distributionVertical;
            auto conductingSemiWidth = resolve_dimensional_values(get_conducting_width().value()) / 2;
            auto conductingSemiHeight = resolve_dimensional_values(get_conducting_height().value()) / 2;
            auto currentRms = current.get_processed()->get_rms().value();

            for (size_t pointIndex = 0; pointIndex < numberPoints; ++pointIndex) {
                double horizontalRadius = std::max(conductingSemiWidth / 1000, conductingSemiWidth * pointIndex / (numberPoints - 1));
                double verticalRadius = std::max(conductingSemiHeight / 1000, conductingSemiHeight * pointIndex / (numberPoints - 1));
                double horizontalCurrentDensityPoint = abs(waveNumber * currentRms / (2 * std::numbers::pi * conductingSemiWidth) * bessel_first_kind(0, waveNumber * horizontalRadius) / bessel_first_kind(1, waveNumber * conductingSemiWidth));
                double verticalCurrentDensityPoint = abs(waveNumber * currentRms / (2 * std::numbers::pi * conductingSemiHeight) * bessel_first_kind(0, waveNumber * verticalRadius) / bessel_first_kind(1, waveNumber * conductingSemiHeight));
                distributionHorizontal.push_back(horizontalCurrentDensityPoint);
                distributionVertical.push_back(verticalCurrentDensityPoint);
            }

            return {distributionHorizontal, distributionVertical};
        }
        else {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown wire type");
        }
    }

    double Wire::calculate_effective_current_density(OperatingPointExcitation excitation, double temperature) {
        if (!excitation.get_current()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is missing");
        }
        return calculate_effective_current_density(excitation.get_current().value(), temperature);
    }

    double Wire::calculate_effective_current_density(SignalDescriptor current, double temperature) {
        if (!current.get_processed()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is not processed");
        }
        if (!current.get_processed()->get_effective_frequency()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is missing effective frequency");
        }
        if (!current.get_processed()->get_rms()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is missing RMS");
        }
        double effectiveFrequency = current.get_processed()->get_effective_frequency().value();
        double rms = current.get_processed()->get_rms().value();
        return calculate_effective_current_density(rms, effectiveFrequency, temperature);
    }

    double Wire::calculate_dc_current_density(OperatingPointExcitation excitation) {
        if (!excitation.get_current()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is missing");
        }
        return calculate_dc_current_density(excitation.get_current().value());
    }

    double Wire::calculate_dc_current_density(SignalDescriptor current) {
        if (!current.get_processed()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is not processed");
        }
        if (!current.get_processed()->get_rms()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Current is missing RMS");
        }
        double rms = current.get_processed()->get_rms().value();
        return calculate_effective_current_density(rms, 0, defaults.ambientTemperature);
    }

    double Wire::calculate_effective_conducting_area(double frequency, double temperature) {
        auto material = resolve_material();
        double conductingSmallestDimension;
        double effectiveConductingArea;
        switch (get_type()) {
            case WireType::LITZ: 
                {
                    auto strand = resolve_strand();
                    conductingSmallestDimension = resolve_dimensional_values(strand.get_conducting_diameter());
                    break;
                }
            case WireType::ROUND: 
                {
                    if (!get_conducting_diameter()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting diameter in round wire");
                    }
                    conductingSmallestDimension = resolve_dimensional_values(get_conducting_diameter().value());
                    break;
                }
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
            case WireType::FOIL:
                {
                    if (!get_conducting_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in foil wire");
                    }
                    if (!get_conducting_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in foil wire");
                    }
                    conductingSmallestDimension = std::min(resolve_dimensional_values(get_conducting_width().value()), resolve_dimensional_values(get_conducting_height().value()));
                    break;
                }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }

        auto conductingArea = calculate_conducting_area();
        if (frequency == 0) {
            return conductingArea;
        }


        auto skinDepth = WindingSkinEffectLosses::calculate_skin_depth(material,  frequency, temperature);
        if (!get_conducting_area()) {
            DimensionWithTolerance dimensionWithTolerance;
            dimensionWithTolerance.set_nominal(conductingArea);
            set_conducting_area(dimensionWithTolerance);
        }
        double nonConductingArea = 0;
        if (skinDepth < conductingSmallestDimension / 2) {
            switch (get_type()) {
                case WireType::LITZ:
                    {
                        auto strand = resolve_strand();
                        nonConductingArea = std::numbers::pi * pow(resolve_dimensional_values(strand.get_conducting_diameter()) / 2 - skinDepth, 2) * get_number_conductors().value();
                        break;
                    }
                case WireType::ROUND:
                    {
                        nonConductingArea = std::numbers::pi * pow(resolve_dimensional_values(get_conducting_diameter().value()) / 2 - skinDepth, 2) * get_number_conductors().value();
                        break;
                    }
                case WireType::PLANAR:
                case WireType::RECTANGULAR:
                case WireType::FOIL:
                    {
                        nonConductingArea = (resolve_dimensional_values(get_conducting_width().value()) - skinDepth * 2) * (resolve_dimensional_values(get_conducting_height().value()) - skinDepth * 2) * get_number_conductors().value();
                        auto scaleDueToRoundCorners = conductingArea / (resolve_dimensional_values(get_conducting_width().value()) * resolve_dimensional_values(get_conducting_height().value()));
                        nonConductingArea *= scaleDueToRoundCorners;
                        break;
                    }
                default:
                    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
            }

            effectiveConductingArea = conductingArea - nonConductingArea;
        }
        else {
            effectiveConductingArea = conductingArea;
        }

        if (effectiveConductingArea < 0) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "effectiveConductingArea cannot be negative: " + std::to_string(conductingArea) + ", " + std::to_string(nonConductingArea));
        }

        return effectiveConductingArea;
    }

    double Wire::calculate_effective_current_density(double rms, double frequency, double temperature) {
        return rms / calculate_effective_conducting_area(frequency, temperature);
    }

    int Wire::calculate_number_parallels_needed(Inputs inputs, Wire& wire, double maximumEffectiveCurrentDensity, size_t windingIndex) {
        int maximumNumberParallels = 0;
        for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex){
            double temperature = inputs.get_operating_points()[operatingPointIndex].get_conditions().get_ambient_temperature();
            auto excitation = inputs.get_winding_excitation(operatingPointIndex, windingIndex);
            auto effectiveCurrentDensity = wire.calculate_effective_current_density(excitation, temperature);
            maximumNumberParallels = std::max(maximumNumberParallels, int(ceil(effectiveCurrentDensity / maximumEffectiveCurrentDensity)));
        }

        return maximumNumberParallels;
    }

    int Wire::calculate_number_parallels_needed(double rms, double effectiveFrequency, double temperature, Wire& wire, double maximumEffectiveCurrentDensity) {
        auto effectiveCurrentDensity = wire.calculate_effective_current_density(rms, effectiveFrequency, temperature);
        int numberParallels = int(ceil(effectiveCurrentDensity / maximumEffectiveCurrentDensity));
        return numberParallels;
    }

    int Wire::calculate_number_parallels_needed(OperatingPointExcitation excitation, double temperature, Wire& wire, double maximumEffectiveCurrentDensity) {
        auto effectiveCurrentDensity = wire.calculate_effective_current_density(excitation, temperature);
        int numberParallels = int(ceil(effectiveCurrentDensity / maximumEffectiveCurrentDensity));
        return numberParallels;
    }

    int Wire::calculate_number_parallels_needed(SignalDescriptor current, double temperature, Wire& wire, double maximumEffectiveCurrentDensity) {
        auto effectiveCurrentDensity = wire.calculate_effective_current_density(current, temperature);
        int numberParallels = int(ceil(effectiveCurrentDensity / maximumEffectiveCurrentDensity));
        return numberParallels;
    }

    double Wire::get_maximum_outer_width() const {
        switch (get_type()) {
            case WireType::LITZ:
                if (_woundFootprint)
                    return _woundFootprint->first;
                if (get_outer_diameter())
                    return resolve_dimensional_values(get_outer_diameter().value());
                else
                    // NOT get_maximum_conducting_width(): for litz that returns the STRAND
                    // diameter, so the fallback made a bundle as wide as one of its strands
                    // and, worse, made outer == conducting so get_coating_thickness() derived
                    // exactly 0. No catalogue litz sets outerDiameter, so this fired every
                    // time. calculate_outer_diameter() already knows the real bundle envelope
                    // (bare/served/insulated, from strand count, grade, layers and standard).
                    return calculate_outer_diameter(*this);
            case WireType::ROUND:
                if (get_outer_diameter())
                    return resolve_dimensional_values(get_outer_diameter().value());
                else 
                    return get_maximum_conducting_width();
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
                if (get_outer_width())
                    return resolve_dimensional_values(get_outer_width().value());
                else
                    return resolve_dimensional_values(get_conducting_width().value());
            case WireType::FOIL: {
                // ABT #1151: the WOUND width of a foil -- the slot it takes in its layer -- is its
                // conductor plus the interleaved film (get_foil_interlayer_insulation), counted once
                // per turn interval. Like a litz bundle's wound footprint, it is not the wire's own
                // outerWidth, which is the conductor (+ a declared coating). A foil that DECLARES
                // its coating carries that insulation itself, so its stated outerWidth is the slot.
                // For one that declares none, an outerWidth that is neither the conductor nor the
                // conductor plus its film (the value MKF itself wrote before ABT #1151) states
                // insulation nothing accounts for, and is refused.
                if (!get_conducting_width()) {
                    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                        "Foil wire '" + get_name().value_or("<unnamed>") + "' has no conductingWidth (its thickness)");
                }
                const double conducting = resolve_dimensional_values(get_conducting_width().value());
                if (Wire::resolve_coating(*this) && get_outer_width()) {
                    return resolve_dimensional_values(get_outer_width().value());
                }
                const double film = Wire::get_foil_interlayer_insulation(*this);
                if (get_outer_width()) {
                    const double outer = resolve_dimensional_values(get_outer_width().value());
                    const double tolerance = 1e-9 + 1e-9 * conducting;
                    if (std::abs(outer - conducting) > tolerance && std::abs(outer - (conducting + film)) > tolerance) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                            "Foil wire '" + get_name().value_or("<unnamed>") + "' states outerWidth " +
                            std::to_string(outer) + " m for a conductor of " + std::to_string(conducting) +
                            " m: a foil's outer width must equal its conducting width; a foil carries no coating, its "
                            "insulation is given by insulation layers.");
                    }
                }
                return conducting + film;
            }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

    double Wire::get_maximum_outer_height() const {
        switch (get_type()) {
            case WireType::LITZ:
                if (_woundFootprint)
                    return _woundFootprint->second;
                if (get_outer_diameter())
                    return resolve_dimensional_values(get_outer_diameter().value());
                else
                    // A litz bundle is round: same envelope as the width. See the note there.
                    return calculate_outer_diameter(*this);
            case WireType::ROUND:
                if (get_outer_diameter())
                    return resolve_dimensional_values(get_outer_diameter().value());
                else 
                    return get_maximum_conducting_height();
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
            case WireType::FOIL:
                if (get_outer_height())
                    return resolve_dimensional_values(get_outer_height().value());
                else if (get_conducting_height())
                    return resolve_dimensional_values(get_conducting_height().value());
                else
                    return 0;
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }


    double Wire::minimum_litz_flattening(const Wire& wire) {
        if (wire.get_type() != WireType::LITZ) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "only a litz bundle flattens in a wound layer");
        }
        auto coating = Wire::resolve_coating(wire);
        if (!coating || !coating->get_type()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                        "litz wire '" + wire.get_name().value_or("unnamed") + "' has no coating type: served or bare decides how far it may flatten");
        }
        switch (coating->get_type().value()) {
            // Alf, 2026-10-27: the floor is what built litz windings reach, not Elektrisola's free-air
            // figures (-10 % served, -15-20 % bare). Power Integrations' published PFC chokes lay served
            // litz at 0.72-0.78 x its round OD: DER-720 56 T of 40 x #38 in 7 layers of 8 on a PQ 32/20
            // bobbin (0.78 radially), and 26 T of 200 x #42 and 30 T of 125 x #40 (published bundle OD
            // 1.23 mm) in 3 layers on the same bobbin (0.72 and 0.74 along the layer). A bare bundle
            // flattens at least as far as a served one, so it shares the floor.
            case InsulationWireCoatingType::SERVED: return 0.72;
            case InsulationWireCoatingType::BARE: return 0.72;
            default: return 1.0;   // taped or extruded insulation: no source says it flattens
        }
    }

    std::pair<double, double> Wire::flattened_litz_sides(double outerDiameter, double k) {
        if (!(outerDiameter > 0) || !(k > 0) || k > 1) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "flattened_litz_sides: needs OD > 0 and 0 < k <= 1");
        }
        // Stadium of short side h and long side w has area h (w - h) + pi h^2 / 4; equal to the
        // bundle's pi OD^2 / 4: w = h + (pi / 4) (OD^2 - h^2) / h.
        const double h = k * outerDiameter;
        const double w = h + std::numbers::pi / 4 * (outerDiameter * outerDiameter - h * h) / h;
        return {h, w};
    }

    namespace {
        // What a litz bundle's strands are, as the deformation limits read them.
        struct LitzStrands {
            double strandConducting;
            double strandOuter;
            int grade;
            int64_t numberConductors;
            WireStandard standard;
        };
        LitzStrands litz_strands_of(const Wire& wire) {
            if (wire.get_type() != WireType::LITZ) {
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "only a litz bundle has strands to deform");
            }
            auto strand = Wire::resolve_strand(wire);
            auto strandCoating = Wire::resolve_coating(strand);
            if (!strandCoating) {
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                            "litz wire '" + wire.get_name().value_or("unnamed") + "' has strands with no coating");
            }
            if (!wire.get_number_conductors()) {
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                            "litz wire '" + wire.get_name().value_or("unnamed") + "' states no number of conductors");
            }
            if (!wire.get_standard() && !strand.get_standard()) {
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                            "litz wire '" + wire.get_name().value_or("unnamed") +
                                                "' states no standard, neither for the bundle nor its strand, so its strand and serving sizes are unknown");
            }
            LitzStrands strands;
            strands.standard = wire.get_standard() ? wire.get_standard().value() : strand.get_standard().value();
            strands.strandConducting = resolve_dimensional_values(strand.get_conducting_diameter());
            strands.grade = require_coating_field(strandCoating->get_grade(), "strand grade");
            strands.numberConductors = wire.get_number_conductors().value();
            strands.strandOuter = Wire::get_outer_diameter_round(strands.strandConducting, strands.grade, strands.standard);
            return strands;
        }
    }

    double Wire::litz_serving_thickness(const Wire& wire) {
        const auto strands = litz_strands_of(wire);
        auto coating = Wire::resolve_coating(wire);
        if (!coating || !coating->get_type()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                        "litz wire '" + wire.get_name().value_or("unnamed") + "' has no coating type: served or bare decides how far it may deform");
        }
        switch (coating->get_type().value()) {
            case InsulationWireCoatingType::BARE:
                return 0;
            case InsulationWireCoatingType::SERVED: {
                const double bareBundle = get_outer_diameter_bare_litz(strands.strandConducting, strands.numberConductors, strands.grade, strands.standard);
                return get_serving_thickness_from_standard(require_coating_field(coating->get_number_layers(), "number of layers"), bareBundle);
            }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                            "litz wire '" + wire.get_name().value_or("unnamed") + "' is neither served nor bare: no source says its bundle deforms");
        }
    }

    double Wire::compressed_litz_corner_radius(double height) {
        if (!(height > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "compressed_litz_corner_radius: needs a positive height");
        }
        return height / 4;
    }

    double Wire::round_litz_outer_diameter(const Wire& wire) {
        if (wire.get_type() != WireType::LITZ) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "round_litz_outer_diameter: '" + wire.get_name().value_or("unnamed") + "' is not litz");
        }
        if (wire.get_outer_diameter()) {
            return resolve_dimensional_values(wire.get_outer_diameter().value());
        }
        return calculate_outer_diameter(wire);
    }

    double Wire::compressed_litz_corner_radius(double outerDiameter, double width, double height) {
        if (!(outerDiameter > 0) || !(width > 0) || !(height > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "compressed_litz_corner_radius: needs a positive diameter, width and height");
        }
        const double area = std::numbers::pi / 4 * outerDiameter * outerDiameter;
        const double excess = width * height - area;
        const double tolerance = 1e-9 * width * height;
        if (excess < -tolerance) {
            std::ostringstream out;
            out << "a litz bundle of outer diameter " << outerDiameter * 1e3 << " mm does not keep its area in " << width * 1e3 << " x "
                << height * 1e3 << " mm (" << width * height * 1e6 << " mm2 against " << area * 1e6 << " mm2)";
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, out.str());
        }
        const double radius = std::sqrt(std::max(0.0, excess) / (4 - std::numbers::pi));
        if (radius > std::min(width, height) / 2 * (1 + 1e-9)) {
            std::ostringstream out;
            out << "a litz bundle of outer diameter " << outerDiameter * 1e3 << " mm is narrower than " << width * 1e3 << " x "
                << height * 1e3 << " mm even fully rounded: no rounded rectangle of its area has those sides";
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, out.str());
        }
        return std::min(radius, std::min(width, height) / 2);
    }

    std::pair<double, double> Wire::compressed_litz_filling(double outerDiameter, double cellWidth, double height) {
        if (!(outerDiameter > 0) || !(cellWidth > 0) || !(height > 0) || height > outerDiameter * (1 + 1e-9)) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "compressed_litz_filling: needs 0 < height <= OD and a positive cell width");
        }
        const double area = std::numbers::pi / 4 * outerDiameter * outerDiameter;
        // The roundest shape of its area at this height is the stadium (radius h / 2); when the cell is
        // wider than that, the bundle is that stadium and the rest of the cell stays empty.
        const double stadiumWidth = area / height + (4 - std::numbers::pi) * height / 4;
        if (cellWidth >= stadiumWidth) {
            return {stadiumWidth, height / 2};
        }
        return {cellWidth, compressed_litz_corner_radius(outerDiameter, cellWidth, height)};
    }

    std::pair<double, double> Wire::compressed_litz_sides(double outerDiameter, double k) {
        if (!(outerDiameter > 0) || !(k > 0) || k > 1) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "compressed_litz_sides: needs OD > 0 and 0 < k <= 1");
        }
        // A rounded rectangle of height h, corner radius r = compressed_litz_corner_radius(h), and the
        // round bundle's area A = pi OD^2 / 4: A = w h - (4 - pi) r^2, so w = (A + (4 - pi) r^2) / h.
        const double height = k * outerDiameter;
        const double radius = compressed_litz_corner_radius(height);
        const double area = std::numbers::pi / 4 * outerDiameter * outerDiameter;
        const double width = (area + (4 - std::numbers::pi) * radius * radius) / height;
        return {width, height};
    }

    bool Wire::litz_strands_fit_compressed(const Wire& wire, double width, double height) {
        const auto strands = litz_strands_of(wire);
        const double serving = litz_serving_thickness(wire);
        const double innerWidth = width - 2 * serving;
        const double innerHeight = height - 2 * serving;
        if (!(innerHeight > 0) || !(innerWidth > 0)) {
            return false;
        }
        // Inside the serving the corners are the outer ones less the serving (square when it is thicker).
        const double innerRadius = std::max(0.0, compressed_litz_corner_radius(round_litz_outer_diameter(wire), width, height) - serving);
        const double innerArea = innerWidth * innerHeight - (4 - std::numbers::pi) * innerRadius * innerRadius;
        const double hexagonalPacking = std::numbers::pi / (2 * std::sqrt(3.0));
        const double strandsArea = double(strands.numberConductors) * std::numbers::pi / 4 * strands.strandOuter * strands.strandOuter;
        return innerArea * hexagonalPacking >= strandsArea;
    }

    void Wire::set_wound_footprint(double width, double height) {
        if (get_type() != WireType::LITZ) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "only a litz bundle takes a wound footprint");
        }
        if (!(width > 0) || !(height > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "a wound footprint needs a positive width and height");
        }
        _woundFootprint = std::make_pair(width, height);
    }

    double Wire::get_maximum_outer_dimension() {
        return std::max(get_maximum_outer_width(), get_maximum_outer_height());
    }

    std::size_t Wire::calculate_loss_factor_cache_key(const Wire& wire) {
        std::size_t seed = 0;
        auto combine = [&seed](std::size_t value) {
            seed ^= value + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
        };
        combine(std::hash<std::string>{}(wire.get_name() ? wire.get_name().value() : std::string()));
        combine(std::hash<int>{}(static_cast<int>(wire.get_type())));
        combine(std::hash<int64_t>{}(wire.get_number_conductors() ? wire.get_number_conductors().value() : 1));
        // the material as stated (a litz wire states it on its strand); no material database lookup
        std::optional<WireMaterialDataOrNameUnion> material = wire.get_material();
        if (wire.get_type() == WireType::LITZ) {
            // resolved once: the conducting dimensions of a litz wire are its strand's
            auto strand = wire.resolve_strand();
            const double strandConductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
            combine(std::hash<double>{}(strandConductingDiameter));
            if (strand.get_outer_diameter()) {
                combine(std::hash<double>{}(resolve_dimensional_values(strand.get_outer_diameter().value())));
            }
            if (!material) {
                material = strand.get_material();
            }
        }
        else {
            combine(std::hash<double>{}(wire.get_maximum_conducting_width()));
            combine(std::hash<double>{}(wire.get_maximum_conducting_height()));
        }
        if (wire.get_type() == WireType::LITZ && !wire.get_outer_diameter() && !wire.get_wound_footprint()) {
            // The bundle envelope is derived (calculate_outer_diameter) from the strand, the strand
            // count and the coating, so those are the key: deriving it on every cache lookup would
            // cost more than the lookup saves.
            const auto optionalCoating = wire.get_coating();
            if (optionalCoating) {
                const auto& coating = optionalCoating.value();
                if (std::holds_alternative<std::string>(coating)) {
                    combine(std::hash<std::string>{}(std::get<std::string>(coating)));
                }
                else {
                    // what calculate_outer_diameter reads, field by field (a json dump per lookup cost
                    // more than the cached factor saves)
                    const auto& inlineCoating = std::get<InsulationWireCoating>(coating);
                    auto combineOptional = [&combine](const auto& value) {
                        combine(value ? std::hash<double>{}(static_cast<double>(value.value())) : 0x51ed270b);
                    };
                    combineOptional(inlineCoating.get_grade());
                    combineOptional(inlineCoating.get_number_layers());
                    combineOptional(inlineCoating.get_thickness_layers());
                    combineOptional(inlineCoating.get_breakdown_voltage());
                    const auto thickness = inlineCoating.get_thickness();
                    combine(thickness ? std::hash<double>{}(resolve_dimensional_values(thickness.value())) : 0x51ed270b);
                    const auto type = inlineCoating.get_type();
                    combine(type ? std::hash<int>{}(static_cast<int>(type.value()) + 1) : 0);
                    const auto coatingMaterial = inlineCoating.get_material();
                    if (coatingMaterial) {
                        combine(std::hash<std::string>{}(std::holds_alternative<std::string>(coatingMaterial.value())
                                                             ? std::get<std::string>(coatingMaterial.value())
                                                             : std::get<MAS::InsulationMaterial>(coatingMaterial.value()).get_name()));
                    }
                }
            }
        }
        else {
            combine(std::hash<double>{}(wire.get_maximum_outer_width()));
            combine(std::hash<double>{}(wire.get_maximum_outer_height()));
        }
        if (material) {
            if (std::holds_alternative<std::string>(material.value())) {
                combine(std::hash<std::string>{}(std::get<std::string>(material.value())));
            }
            else {
                // an inline material is keyed by what the factors read from it, not by its name alone
                const auto& wireMaterial = std::get<WireMaterial>(material.value());
                combine(std::hash<std::string>{}(wireMaterial.get_name()));
                combine(std::hash<double>{}(wireMaterial.get_permeability()));
                combine(std::hash<double>{}(wireMaterial.get_resistivity().get_reference_value()));
                combine(std::hash<double>{}(wireMaterial.get_resistivity().get_reference_temperature()));
                combine(std::hash<double>{}(wireMaterial.get_resistivity().get_temperature_coefficient()));
            }
        }
        return seed;
    }

    double Wire::get_maximum_conducting_width() const {
        switch (get_type()) {
            case WireType::LITZ:
                {
                    auto strand = resolve_strand();
                    return resolve_dimensional_values(strand.get_conducting_diameter());
                }
            case WireType::ROUND:
                return resolve_dimensional_values(get_conducting_diameter().value());
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
            case WireType::FOIL:
                return resolve_dimensional_values(get_conducting_width().value());
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

    double Wire::get_maximum_conducting_height() const {
        switch (get_type()) {
            case WireType::LITZ:
                {
                    auto strand = resolve_strand();
                    return resolve_dimensional_values(strand.get_conducting_diameter());
                }
            case WireType::ROUND:
                return resolve_dimensional_values(get_conducting_diameter().value());
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
            case WireType::FOIL:
                return resolve_dimensional_values(get_conducting_height().value());
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

    double Wire::get_minimum_conducting_dimension() {
        switch (get_type()) {
            case WireType::LITZ:
                {
                    auto strand = resolve_strand();
                    return resolve_dimensional_values(strand.get_conducting_diameter());
                }
            case WireType::ROUND:
                    return resolve_dimensional_values(get_conducting_diameter().value());
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
                    return resolve_dimensional_values(get_conducting_height().value());
            case WireType::FOIL:
                    return resolve_dimensional_values(get_conducting_width().value());
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

    double Wire::get_minimum_outer_dimension() {
        if (get_type() == WireType::LITZ && _woundFootprint) {
            return std::min(_woundFootprint->first, _woundFootprint->second);
        }
        switch (get_type()) {
            case WireType::LITZ:
            case WireType::ROUND:
                    return resolve_dimensional_values(get_outer_diameter().value());
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
                    return resolve_dimensional_values(get_outer_height().value());
            case WireType::FOIL:
                    return resolve_dimensional_values(get_outer_width().value());
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

    void Wire::cut_foil_wire_to_section(Section section, double reservedPerEdge) {
        if (get_type() != WireType::FOIL) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Method only valid for Foil wire");
        }
        // A SHEET MAY NOT SPAN A LEAD'S CORRIDOR (ABT #1001, 2026-09-04). An inner winding's
        // lead-out crosses the window at one edge to reach its pin, and a foil is as tall as the
        // space it is wound in -- so unless the sheet is cut short of that corridor, the lead runs
        // straight through it. Measured on two_switch_forward_transformer_complete: the primary's
        // exit lead occupies y 12.845..13.634 mm and the sheets reached 12.968, so every one of
        // the eight was cut by it; that was the whole remaining overlap class on the design.
        // Real practice routes an inner lead-out in the MARGIN or through a notch in the foil
        // edge, never through the sheet.
        //
        // The reservation is symmetric -- the same depth taken from both edges -- so the sheet
        // stays CENTRED on its section. Reserving asymmetrically would be less copper lost, but
        // it would put the sheet off-centre, and nothing in the foil path moves a sheet off its
        // layer's centre (ABT #1004). The caller passes the deepest corridor of either edge.
        DimensionWithTolerance dimensionWithTolerance;
        dimensionWithTolerance.set_maximum(foil_cut_height(section, reservedPerEdge));
        set_conducting_height(dimensionWithTolerance);
        // The wire's outer width is its conductor (+ a declared coating, ABT #1151); the width the
        // layer occupies, foil PLUS its interleaved film, is the wound width
        // (get_maximum_outer_width). The height is the foil's own.
        DimensionWithTolerance outerWidth;
        outerWidth.set_nominal(Wire::calculate_outer_width(*this));
        set_outer_width(outerWidth);
        set_outer_height(get_conducting_height());
    }

    double Wire::foil_cut_height(const Section& section, double reservedPerEdge) const {
        const double cutHeight = section.get_dimensions()[1] * (1 - constants.foilToSectionMargin) -
                                 2.0 * std::max(0.0, reservedPerEdge);
        if (cutHeight <= 0) {
            throw InvalidInputException(
                ErrorCode::INVALID_WIRE_DATA,
                "Foil wire '" + get_name().value_or("<unnamed>") + "': the connection leads crossing"
                " section '" + section.get_name() + "' reserve " + std::to_string(reservedPerEdge) +
                " m at each edge, which leaves no height for the sheet in a section of " +
                std::to_string(section.get_dimensions()[1]) + " m");
        }
        return cutHeight;
    }

    void Wire::cut_planar_wire_to_section(Section section) {
        if (get_type() != WireType::PLANAR) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Method only valid for Planar wire");
        }
        DimensionWithTolerance dimensionWithTolerance;
        dimensionWithTolerance.set_maximum(section.get_dimensions()[0] * (1 - constants.planarToSectionMargin));
        set_conducting_width(dimensionWithTolerance);
        set_outer_width(get_conducting_width());
        set_outer_height(get_conducting_height());
        
        // Update conducting area based on new dimensions
        if (get_conducting_width() && get_conducting_height()) {
            double width = resolve_dimensional_values(get_conducting_width().value());
            double height = resolve_dimensional_values(get_conducting_height().value());
            DimensionWithTolerance area;
            area.set_nominal(width * height);
            set_conducting_area(area);
        }
    }

    double Wire::get_relative_cost() {
        double cost = 0;
        if (get_type() == WireType::LITZ) {
            cost++;
            if (get_number_conductors().value() > 100) {
                cost++;
            }
            if (get_number_conductors().value() > 500) {
                cost++;
            }
            if (get_number_conductors().value() > 1000) {
                cost++;
            }
        }
        auto coatingMaybe = resolve_coating();
        if (coatingMaybe) {
            auto coating = coatingMaybe.value();
    
            if (coating.get_type() == InsulationWireCoatingType::INSULATED) {
                cost += coating.get_number_layers().value();
    
                // Due to lead time
                if (coating.get_number_layers().value() == 1 || coating.get_number_layers().value() == 2) {
                    cost += 2;
                }
            }
    
            if (coating.get_type() == InsulationWireCoatingType::ENAMELLED) {
                cost += coating.get_grade().value();
            }
        }

        return cost;
    }

    std::string Wire::get_reference() {
        if (get_manufacturer_info()) {
            if (get_manufacturer_info()->get_reference()) {
                return get_manufacturer_info()->get_reference().value();
            }
        }
        return "";
    }

    double Wire::get_coating_thickness() {
        return get_coating_thickness(*this);
    }

    double Wire::get_coating_dielectric_strength() {
        return get_coating_dielectric_strength(*this);
    }

    double Wire::get_coating_thickness(Wire wire) {
        // LITZ: the wire's OWN coating describes the SERVING around the bundle, not the
        // insulation that separates one conductor from another. Every strand is individually
        // enamelled, and that enamel is what makes even an unserved bundle safe to wind
        // against its neighbour — so the strand's coating is the honest answer here.
        //
        // Deriving it from the envelope instead would give (bundleOuterDiameter -
        // strandDiameter) / 2, which is mostly air and neighbouring strands rather than
        // dielectric. Before the bundle diameter was wired up it was worse still: outer fell
        // back to the strand diameter, so this returned exactly 0 for every catalogue litz and
        // close-wound litz was reported as shorted turns.
        if (wire.get_type() == WireType::LITZ) {
            auto strand = resolve_strand(wire);
            auto strandCoating = resolve_coating(strand);
            if (!strandCoating) {
                return 0;  // genuinely bare strands: no insulation between conductors
            }
            if (strandCoating->get_type() &&
                strandCoating->get_type().value() == InsulationWireCoatingType::BARE) {
                return 0;
            }
            if (strandCoating->get_thickness()) {
                return resolve_dimensional_values(strandCoating->get_thickness().value());
            }
            // Grade-based enamel: take it from the standard's own table for the strand
            // diameter rather than the generic 30 um guess further down.
            auto standard = wire.get_standard().value_or(WireStandard::IEC_60317);
            auto strandConductingDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
            auto grade = require_coating_field(strandCoating->get_grade(), "strand grade");
            double strandOuterDiameter = get_outer_diameter_round(strandConductingDiameter, grade, standard);
            return (strandOuterDiameter - strandConductingDiameter) / 2;
        }

        auto coating = resolve_coating(wire);

        if (!coating) {
            // Bare wire: no coating means zero coating thickness
            return 0;
        }

        if (coating->get_thickness()) {
            return resolve_dimensional_values(coating->get_thickness().value());
        }

        if (coating->get_thickness_layers() && coating->get_number_layers()) {
            return coating->get_thickness_layers().value() * coating->get_number_layers().value();
        }

        if (coating->get_type() && coating->get_type().value() == InsulationWireCoatingType::BARE) {
            return 0;
        }

        // ABT #853: a flat wire that DECLARES a coating but carries neither a thickness nor an
        // outer dimension used to fall through to (outer - conducting) / 2 with the outer
        // dimension itself defaulted to the conducting one -- i.e. "absent" read as "equal to
        // the conductor", and a coated wire reported as bare metal. That zero then reached the
        // shorted-turns guard and declared close-wound parallels a short circuit. Enamelled
        // rectangular wire is resolved from the standard's own table for its grade, exactly as
        // the litz branch above does for the strand; anything else that cannot be resolved is
        // an incomplete wire and says so, instead of deriving 0.
        bool isFlat = wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL ||
                      wire.get_type() == WireType::PLANAR;
        bool outerDimensionAbsent = isFlat ? (!wire.get_outer_width() && !wire.get_outer_height())
                                           : !wire.get_outer_diameter();
        if (outerDimensionAbsent) {
            bool isEnamelled = !coating->get_type() ||
                               coating->get_type().value() == InsulationWireCoatingType::ENAMELLED;
            auto standard = wire.get_standard().value_or(WireStandard::IEC_60317);
            if (wire.get_type() == WireType::RECTANGULAR && isEnamelled && coating->get_grade()) {
                auto conductingWidth = resolve_dimensional_values(wire.get_conducting_width().value());
                auto conductingHeight = resolve_dimensional_values(wire.get_conducting_height().value());
                auto grade = coating->get_grade().value();
                double coatingThicknessWidth = (get_outer_width_rectangular(conductingWidth, grade, standard) - conductingWidth) / 2;
                double coatingThicknessHeight = (get_outer_height_rectangular(conductingHeight, grade, standard) - conductingHeight) / 2;
                return std::min(coatingThicknessWidth, coatingThicknessHeight);
            }
            if (wire.get_type() == WireType::ROUND && isEnamelled && coating->get_grade()) {
                auto conductingDiameter = resolve_dimensional_values(wire.get_conducting_diameter().value());
                return (get_outer_diameter_round(conductingDiameter, coating->get_grade().value(), standard) - conductingDiameter) / 2;
            }
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                "Wire " + wire.get_name().value_or("(unnamed)") + " declares a coating but gives neither its thickness"
                " (coating.thickness, or thicknessLayers x numberLayers) nor an outer dimension (outerDiameter, or"
                " outerWidth/outerHeight), and it is not an enamelled round/rectangular wire with a grade that the"
                " standard's table could resolve; the coating thickness cannot be derived (it is NOT zero -- the wire"
                " is not bare).");
        }

        auto maximumOuterWidth = wire.get_maximum_outer_width();
        auto maximumOuterHeight = wire.get_maximum_outer_height();
        auto maximumConductingWidth = wire.get_maximum_conducting_width();
        auto maximumConductingHeight = wire.get_maximum_conducting_height();

        auto coatingThicknessWidth = (maximumOuterWidth - maximumConductingWidth) / 2;
        auto coatingThicknessHeight = (maximumOuterHeight - maximumConductingHeight) / 2;

        return std::min(coatingThicknessWidth, coatingThicknessHeight);
    }

    double Wire::get_litz_bundle_film_thickness(const Wire& wire) {
        const std::string name = wire.get_name().value_or("(unnamed)");
        if (wire.get_type() != WireType::LITZ) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire " + name + " is not litz; it has no bundle film");
        }
        auto coating = resolve_coating(wire);
        if (!coating || !coating->get_type()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                "Litz " + name + " does not say whether it is served, insulated or bare; the film around its copper is unknown");
        }
        switch (coating->get_type().value()) {
            case InsulationWireCoatingType::SERVED:
            case InsulationWireCoatingType::INSULATED: {
                if (!coating->get_thickness_layers() || !coating->get_number_layers()) {
                    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                        "Litz " + name + " is served or insulated but its coating gives no thicknessLayers and numberLayers;"
                        " the film around its copper is unknown");
                }
                return coating->get_thickness_layers().value() * coating->get_number_layers().value();
            }
            case InsulationWireCoatingType::BARE: {
                auto strand = resolve_strand(wire);
                if (!strand.get_outer_diameter()) {
                    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                        "The strand of litz " + name + " has no outer diameter; its enamel, the film of an unserved bundle, is unknown");
                }
                const double film = (resolve_dimensional_values(strand.get_outer_diameter().value()) -
                                     resolve_dimensional_values(strand.get_conducting_diameter())) / 2;
                if (!(film > 0)) {
                    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                        "The strand of litz " + name + " is no wider outside than its copper; its enamel is not a film");
                }
                return film;
            }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                    "Litz " + name + " has a coating type that is neither served, insulated nor bare; its film is unknown");
        }
    }

    double Wire::get_covering_thickness(const Wire& wire) {
        const double outer = wire.get_maximum_outer_width();
        if (wire.get_type() != WireType::LITZ) {
            return (outer - wire.get_maximum_conducting_width()) / 2;
        }
        const auto strands = litz_strands_of(wire);
        return (outer - std::min(outer, get_outer_diameter_bare_litz(strands.strandConducting, strands.numberConductors, strands.grade, strands.standard))) / 2;
    }

    double Wire::get_conducting_bundle_radius(const Wire& wire) {
        if (wire.get_type() == WireType::LITZ && wire.get_wound_footprint()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                "Litz " + wire.get_name().value_or("(unnamed)") + " is pressed to a wound footprint; its copper is not a round bundle");
        }
        const double film = get_litz_bundle_film_thickness(wire);
        const double radius = wire.get_maximum_outer_width() / 2 - film;
        if (!(radius > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                "Litz " + wire.get_name().value_or("(unnamed)") + " has a film as thick as half its outer diameter; no copper is left");
        }
        return radius;
    }

    double Wire::get_coating_dielectric_strength(Wire wire) {
        auto coatingInsulationMaterial = resolve_coating_insulation_material(wire);
        auto coatingThickness = get_coating_thickness(wire);
        return coatingInsulationMaterial.get_dielectric_strength_by_thickness(coatingThickness);
    }

    double Wire::get_coating_thermal_conductivity() {
        return get_coating_thermal_conductivity(*this);
    }

    double Wire::get_coating_thermal_conductivity(Wire wire) {
        auto coatingInsulationMaterial = resolve_coating_insulation_material(wire);
        
        // If the material has thermal conductivity specified, use it
        if (coatingInsulationMaterial.get_thermal_conductivity().has_value()) {
            return coatingInsulationMaterial.get_thermal_conductivity().value();
        }
        
        // Default values based on common coating materials
        // These are typical values from literature.
        // ABT #857: read the type from the same coating the material came from, or litz
        // would resolve its material from the strand enamel and then pick its default
        // from the bundle serving -- the exact self-disagreement this ticket exists to
        // remove.
        auto coatingType = resolve_insulating_coating(wire);
        if (coatingType) {
            auto coatingTypeEnum = coatingType->get_type();
            if (coatingTypeEnum == InsulationWireCoatingType::INSULATED) {
                // Polyimide, polyurethane, etc.
                return 0.25;  // W/(m·K) - typical for polyimide
            } else if (coatingTypeEnum == InsulationWireCoatingType::ENAMELLED) {
                // The most common coating; typical polyurethane/polyesterimide enamel
                return 0.25;  // W/(m·K)
            } else if (coatingTypeEnum == InsulationWireCoatingType::BARE) {
                return 0.0;  // No coating
            } else if (coatingTypeEnum == InsulationWireCoatingType::SERVED) {
                return 0.2;  // Served/litz wire insulation
            }
        }
        
        // Fallback default
        return 0.25;  // Conservative default for wire enamel
    }

    double Wire::get_coating_thickness(const InsulationWireCoating& coating) {
        // First try to get explicit thickness
        if (coating.get_thickness().has_value()) {
            return resolve_dimensional_values(coating.get_thickness().value());
        }
        
        // Otherwise calculate from layers
        if (coating.get_thickness_layers().has_value() && coating.get_number_layers().has_value()) {
            return coating.get_thickness_layers().value() * coating.get_number_layers().value();
        }
        
        // Default thickness for insulated wires (typical enamel coating)
        return 30e-6;  // 30 micrometers
    }

    double Wire::get_coating_thermal_conductivity(const InsulationWireCoating& coating) {
        // Try to get from material specification
        auto materialOpt = coating.get_material();
        if (materialOpt.has_value()) {
            auto materialVariant = materialOpt.value();
            if (std::holds_alternative<MAS::InsulationMaterial>(materialVariant)) {
                auto material = std::get<MAS::InsulationMaterial>(materialVariant);
                if (material.get_thermal_conductivity().has_value()) {
                    return material.get_thermal_conductivity().value();
                }
            }
        }
        
        // Default values based on coating type
        auto coatingType = coating.get_type();
        if (coatingType == InsulationWireCoatingType::INSULATED) {
            return 0.25;  // Polyimide/polyurethane
        } else if (coatingType == InsulationWireCoatingType::SERVED) {
            return 0.2;
        } else if (coatingType == InsulationWireCoatingType::BARE) {
            return 0.0;  // No coating
        }
        
        return 0.25;  // Conservative default
    }

    double Wire::get_coating_relative_permittivity() {
        return get_coating_relative_permittivity(*this);
    }

    double Wire::get_coating_relative_permittivity(Wire wire) {
        auto coatingInsulationMaterial = resolve_coating_insulation_material(wire);
        if (!coatingInsulationMaterial.get_relative_permittivity())
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Coating insulation material is missing dielectric constant");
        return coatingInsulationMaterial.get_relative_permittivity().value();
    }

    InsulationMaterial Wire::resolve_coating_insulation_material(){
        return resolve_coating_insulation_material(*this);
    }

    // ABT #857: the coating that actually insulates one CONDUCTOR from another.
    //
    // For a litz wire that is the STRAND's enamel, not the wire's own coating: a litz
    // wire's own coating describes the bundle SERVING, which in every real MAS is
    // {type: served, material: null}. Asking the serving for a material therefore threw
    // "Coating is missing material information" and took the whole thermal model down --
    // measured over the production bug queue, 11 of 29 recent designs failed
    // plot_temperature_field and every one of them was litz, while every round, foil and
    // planar design succeeded. Two users reported it as temperature estimation being
    // broken or "lagy" (web bug reports #165 and #167).
    //
    // The engine already knew which coating it meant. Temperature.cpp's litz matrix
    // conductivity is documented as "the strand enamel/insulation that heat must cross
    // between conductors", and get_coating_thermal_conductivity carries a SERVED branch
    // that no call could ever reach, because this resolution threw first.
    //
    // Same reasoning as e01aeaf1, which made get_coating_thickness read the strand: one
    // definition of "what insulates this conductor", so litz cannot disagree with itself.
    std::optional<InsulationWireCoating> Wire::resolve_insulating_coating(const Wire& wire) {
        if (wire.get_type() == WireType::LITZ) {
            return resolve_coating(resolve_strand(wire));
        }
        return resolve_coating(wire);
    }

    InsulationMaterial Wire::resolve_coating_insulation_material(Wire wire) {
        auto coating = resolve_insulating_coating(wire);

        if (!coating) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire has no coating");
        }

        return resolve_coating_insulation_material(coating.value());
    }

    InsulationMaterial Wire::resolve_coating_insulation_material(WireRound wire) {
        auto coating = resolve_coating(wire);
        if (!coating) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Wire has no coating");
        }

        return resolve_coating_insulation_material(coating.value());
    }

    InsulationMaterial Wire::resolve_coating_insulation_material(InsulationWireCoating coating) {
        if (!coating.get_material())
        {
            if (coating.get_type().value() == InsulationWireCoatingType::ENAMELLED) {
                coating.set_material(defaults.defaultEnamelledInsulationMaterial);
            }
            else {
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Coating is missing material information");
            }
        }

        auto insulationMaterial = coating.get_material().value();
        // If the material is a string, we have to load its data from the database
        if (std::holds_alternative<std::string>(insulationMaterial)) {
            auto insulationMaterialData = find_insulation_material_by_name(std::get<std::string>(insulationMaterial));

            return insulationMaterialData;
        }
        else {
            return InsulationMaterial(std::get<MAS::InsulationMaterial>(insulationMaterial));
        }
    }

    std::string Wire::encode_coating_label() {
        return encode_coating_label(*this);
    }

    std::string Wire::encode_coating_label(Wire wire) {
        auto coating = resolve_coating(wire);
        if (!coating) {
            return "Bare";
        }
        std::string text = "";
        if (coating->get_type().value() == InsulationWireCoatingType::INSULATED) {
            if (!coating->get_number_layers()) {
                throw std::invalid_argument("Missing number of layers in insulated wire");
            }
            if (coating->get_number_layers().value() == 1) {
                text += "SIW";
            }
            else if (coating->get_number_layers().value() == 2) {
                text += "DIW";
            }
            else if (coating->get_number_layers().value() == 3) {
                text += "TIW";
            }

            if (coating->get_temperature_rating()) {
                std::ostringstream auxStream;
                auxStream << std::fixed << std::setprecision(0) << coating->get_temperature_rating().value();
                text += ", TR " + auxStream.str();
            }

            if (coating->get_breakdown_voltage()) {
                if (coating->get_breakdown_voltage().value() > 1000) {
                    std::ostringstream auxStream;
                    auxStream << std::fixed << std::setprecision(1) << (coating->get_breakdown_voltage().value() / 1000);
                    text += ", BV " + auxStream.str() + " kV";
                }
                else {
                    std::ostringstream auxStream;
                    auxStream << std::fixed << std::setprecision(0) << coating->get_breakdown_voltage().value();
                    text += ", BV " + auxStream.str() + " V";
                }
            }
        }
        else if (coating->get_type().value() == InsulationWireCoatingType::ENAMELLED) {
            if (!coating->get_grade()) {
                throw std::invalid_argument("Missing grade in enamelled wire");
            }
            text += "Enamel";
            WireStandard standard;
            if (wire.get_standard()) {
                standard = wire.get_standard().value();
            }
            else {
                standard = WireStandard::IEC_60317;
            }

            if (coating->get_grade().value() == 1) {
                if (standard == WireStandard::NEMA_MW_1000_C) {
                    text += " single build";
                }
                else {
                    text += " grade 1";
                }
            }
            else if (coating->get_grade().value() == 2) {
                if (standard == WireStandard::NEMA_MW_1000_C) {
                    text += " heavy build";
                }
                else {
                    text += " grade 2";
                }
            }
            else if (coating->get_grade().value() == 3) {
                if (standard == WireStandard::NEMA_MW_1000_C) {
                    text += " triple build";
                }
                else {
                    text += " grade 3";
                }
            }
            else {
                text += " FIW" + std::to_string(coating->get_grade().value());
            }
        }
        else if (coating->get_type().value() == InsulationWireCoatingType::SERVED) {
            if (!coating->get_number_layers()) {
                throw std::invalid_argument("Missing number of layers in served wire: " + wire.get_name().value());
            }
            if (coating->get_number_layers().value() == 1) {
                text += "Single served";
            }
            else if (coating->get_number_layers().value() == 2) {
                text += "Double served";
            }
        }
        else if (coating->get_type().value() == InsulationWireCoatingType::BARE) {
            if (wire.get_type() == WireType::LITZ) {
                text += "Unserved";
            }
            else {
                text += "Bare";
            }
        }
        else {
            throw std::invalid_argument("Coating type not implemented yet: " + to_string(coating->get_type().value()));
        }

        return text;
    }

    std::optional<InsulationWireCoating> Wire::decode_coating_label(std::string label) {
        InsulationWireCoating coating;
        bool matched = false;

        if ((label.find("Bare") != std::string::npos) || (label.find("Unserved") != std::string::npos)) {
            coating.set_type(InsulationWireCoatingType::BARE);
            matched = true;
        }
        if (label.find("SIW") != std::string::npos) {
            coating.set_type(InsulationWireCoatingType::INSULATED);
            coating.set_number_layers(1);
            matched = true;
        }
        if (label.find("DIW") != std::string::npos) {
            coating.set_type(InsulationWireCoatingType::INSULATED);
            coating.set_number_layers(2);
            matched = true;
        }
        if (label.find("TIW") != std::string::npos) {
            coating.set_type(InsulationWireCoatingType::INSULATED);
            coating.set_number_layers(3);
            matched = true;
        }

        if (label.find("TR 155") != std::string::npos) {
            coating.set_temperature_rating(155);
            matched = true;
        }
        if (label.find("TR 180") != std::string::npos) {
            coating.set_temperature_rating(180);
            matched = true;
        }

        if (label.find(", BV ") != std::string::npos) {
            auto aux = split(label,", BV ")[1];
            if (aux.find(" kV") != std::string::npos) {
                auto breakdownVoltage = std::stod(split(aux," kV")[0]);
                coating.set_breakdown_voltage(breakdownVoltage * 1000);
                matched = true;
            }
            if (aux.find(" V") != std::string::npos) {
                auto breakdownVoltage = std::stod(split(aux," V")[0]);
                coating.set_breakdown_voltage(breakdownVoltage);
                matched = true;
            }
        }

        if (label.find("Enamel") != std::string::npos) {
            coating.set_type(InsulationWireCoatingType::ENAMELLED);
            matched = true;
            if ((label.find("grade 1") != std::string::npos) || (label.find("single build") != std::string::npos)) {
                coating.set_grade(1);
            }
            else if ((label.find("grade 2") != std::string::npos) || (label.find("heavy build") != std::string::npos)) {
                coating.set_grade(2);
            }
            else if ((label.find("grade 3") != std::string::npos) || (label.find("triple build") != std::string::npos)) {
                coating.set_grade(3);
            }
            else {
                auto aux = split(label,"FIW")[1];
                auto grade = std::stoi(aux);
                coating.set_grade(grade);
            }
        }
        if (label.find("Single served") != std::string::npos) {
            coating.set_type(InsulationWireCoatingType::SERVED);
            coating.set_number_layers(1);
            matched = true;
        }
        if (label.find("Double served") != std::string::npos) {
            coating.set_type(InsulationWireCoatingType::SERVED);
            coating.set_number_layers(2);
            matched = true;
        }

        if (!matched) {
            return std::nullopt;
        }
        return coating;
    }
    

    // ABT #898: a synthesised wire must DECLARE the coating whose table sized it.
    //
    // The outer diameter below comes from get_outer_diameter_round(d, grade 1, IEC 60317),
    // whose key is literally "round enamelled 1 IEC 60317" -- so this wire IS a grade-1
    // enamelled round wire, and the gap between its outer and conducting diameters IS that
    // enamel. Leaving the coating unset did not make the wire coating-less, it made the
    // wire DISAGREE WITH ITSELF: Wire::get_coating_thickness() reads "no coating object"
    // as bare metal and answers 0 regardless of the outer diameter (that is deliberate --
    // ABT #395 -- because absent must not be guessed at). Every turn of the fast adviser's
    // dummy coil (CoreAdviserDataset::get_dummy_coil, the only `exact` caller) was therefore
    // reported as bare copper, and StrayCapacitance has no dielectric to work with between
    // two bare conductors: the turn-to-turn capacitance diverged and took the SPICE export
    // of every fast-advised magnetic with it.
    //
    // Note this was NOT #406's shorted-turns case and its guard was right not to fire: the
    // turns are laid one OUTER diameter apart, so the copper really was ~31 um clear. The
    // geometry was sound throughout; only the wire's own description of itself was wrong.
    //
    // This is NOT a fabricated default -- nothing here is invented. The grade and standard
    // were already chosen by the line that computes the outer diameter; they were simply
    // not recorded. Stating them makes get_coating_thickness() derive exactly
    // (outer - conducting) / 2, the dielectric the geometry already describes.
    static InsulationWireCoating enamelled_grade_1_coating() {
        InsulationWireCoating coating;
        coating.set_type(InsulationWireCoatingType::ENAMELLED);
        coating.set_grade(1);
        return coating;
    }

    Wire Wire::get_wire_for_frequency(double effectiveFrequency, double temperature, bool exact) {
        auto skinDepth = WindingSkinEffectLosses::calculate_skin_depth("copper", effectiveFrequency, temperature);
        double wireConductingDiameter = skinDepth * 2;
        if (exact) {
            Wire wire;
            wire.set_nominal_value_conducting_diameter(wireConductingDiameter);

            wire.set_nominal_value_outer_diameter(get_outer_diameter_round(wireConductingDiameter, 1, WireStandard::IEC_60317));
            wire.set_material("copper");
            wire.set_type(WireType::ROUND);
            wire.set_number_conductors(1);
            wire.set_standard(WireStandard::IEC_60317);
            wire.set_coating(enamelled_grade_1_coating());
            return wire;
        }
        else {
            Wire wire = find_wire_by_dimension(wireConductingDiameter, WireType::ROUND, WireStandard::IEC_60317, false);
            return wire;
        }
    }
    

    Wire Wire::get_wire_for_conducting_area(double conductingArea, double temperature, bool exact) {
        double wireConductingDiameter = sqrt(4 * conductingArea / std::numbers::pi);
        if (exact) {
            Wire wire;
            wire.set_nominal_value_conducting_diameter(wireConductingDiameter);
            wire.set_nominal_value_outer_diameter(get_outer_diameter_round(wireConductingDiameter, 1, WireStandard::IEC_60317));
            wire.set_material("copper");
            wire.set_type(WireType::ROUND);
            wire.set_number_conductors(1);
            // ABT #898, same reasoning as get_wire_for_frequency above.
            wire.set_standard(WireStandard::IEC_60317);
            wire.set_coating(enamelled_grade_1_coating());
            return wire;
        }
        else {
            Wire wire = find_wire_by_dimension(wireConductingDiameter, WireType::ROUND, WireStandard::IEC_60317, false);
            return wire;
        }
    }

    Wire Wire::get_wire_for_dc_resistance_per_meter(double dcResistancePerMeter, double temperature) {
        WireMaterial wireMaterial = find_wire_material_by_name(defaults.defaultConductorMaterial);;

        auto resistivityModel = ResistivityModel::factory(ResistivityModels::WIRE_MATERIAL);
        auto resistivity = (*resistivityModel).get_resistivity(wireMaterial, temperature);

        double wireConductingArea = resistivity / dcResistancePerMeter;

        return get_wire_for_conducting_area(wireConductingArea, temperature, false);
    }


    Wire Wire::get_equivalent_wire(Wire oldWire, WireType newWireType, double effectiveFrequency, double temperature) {

        WireStandard standard;
        if (oldWire.get_standard()) {
            standard = oldWire.get_standard().value();
        }
        else {
            standard = WireStandard::IEC_60317;
        }

        switch (newWireType) {
            case WireType::LITZ:
                {
                    double strandConductingDiameter = WindingSkinEffectLosses::calculate_skin_depth("copper", effectiveFrequency, temperature);
                    double strandConductingArea = std::numbers::pi * pow(strandConductingDiameter / 2, 2);
                    Wire strand;
                    size_t numberConductors;

                    switch (oldWire.get_type()) {
                        case WireType::LITZ:
                            return oldWire;
                            break;
                        default:
                            double oldConductingArea = oldWire.calculate_conducting_area();
                            // ABT #1473: strands are enamelled, never an insulated TIW.
                            strand = find_wire_by_dimension(strandConductingDiameter, WireType::ROUND, standard, true, InsulationWireCoatingType::ENAMELLED);
                            numberConductors = round(oldConductingArea / strandConductingArea);
                            break;
                    }

                    InsulationWireCoating newCoating;
                    auto oldCoating = oldWire.resolve_coating();

                    // Served coating by default
                    newCoating.set_type(InsulationWireCoatingType::SERVED);
                    newCoating.set_number_layers(1);

                    // We get the old coating only if it's insulated
                    if (oldCoating) {
                        if (oldCoating->get_type() == InsulationWireCoatingType::INSULATED) {
                            newCoating = oldCoating.value();
                        }
                    }

                    Wire newWire;
                    newWire.set_type(WireType::LITZ);
                    newWire.set_strand(convert_from_wire_to_strand(strand));
                    newWire.set_coating(newCoating);
                    newWire.set_number_conductors(numberConductors);

                    if (newCoating.get_type() == InsulationWireCoatingType::SERVED) {
                        double outerDiameter = get_outer_diameter_served_litz(strandConductingDiameter, numberConductors, 1, 1, standard);
                        newWire.set_nominal_value_outer_diameter(outerDiameter);
                    }
                    else if (newCoating.get_type() == InsulationWireCoatingType::INSULATED) {
                        if (!newCoating.get_number_layers()) {
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing number of layer in insulated wire coating");
                        }
                        if (!newCoating.get_thickness_layers()) {
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing layer thickness in insulated wire coating");
                        }
                        double outerDiameter = get_outer_diameter_insulated_litz(strandConductingDiameter, numberConductors, newCoating.get_number_layers().value(), newCoating.get_thickness_layers().value(), 1, standard);
                        newWire.set_nominal_value_outer_diameter(outerDiameter);
                    }

                    return newWire;
                }
            case WireType::ROUND:
                {
                    double conductingDiameter;

                    switch (oldWire.get_type()) {
                        case WireType::ROUND:
                            return oldWire;
                        case WireType::LITZ:
                            {
                                double oldConductingArea = oldWire.calculate_conducting_area();
                                conductingDiameter = sqrt(oldConductingArea / std::numbers::pi) * 2;
                                break;
                            }
                        case WireType::PLANAR:
                        case WireType::RECTANGULAR:
                        case WireType::FOIL:
                            conductingDiameter = oldWire.get_minimum_conducting_dimension();
                            break;
                        default:
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown wire type");
                    }
                    auto newWire = find_wire_by_dimension(conductingDiameter, WireType::ROUND, standard);
                    auto oldCoating = oldWire.resolve_coating();
                    newWire.set_type(WireType::ROUND);
                    newWire.set_coating(oldCoating);
                    return newWire;
                }
            case WireType::PLANAR:
                {
                    double conductingHeight;

                    switch (oldWire.get_type()) {
                        case WireType::PLANAR:
                            return oldWire;
                        case WireType::LITZ:
                            {
                                double oldConductingArea = oldWire.calculate_conducting_area();
                                conductingHeight = sqrt(oldConductingArea / std::numbers::pi) * 2;
                                break;
                            }
                        case WireType::RECTANGULAR:
                        case WireType::ROUND:
                        case WireType::FOIL:
                            conductingHeight = oldWire.get_minimum_conducting_dimension();
                            break;
                        default:
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown wire type");
                    }
                    auto newWire = find_wire_by_dimension(conductingHeight, WireType::PLANAR);

                    // No coating by default

                    newWire.set_type(WireType::PLANAR);
                    newWire.set_nominal_value_outer_height(resolve_dimensional_values(newWire.get_conducting_height().value()));
                    return newWire;
                }
            case WireType::RECTANGULAR:
                {
                    double conductingHeight;

                    switch (oldWire.get_type()) {
                        case WireType::RECTANGULAR:
                            return oldWire;
                        case WireType::LITZ:
                            {
                                double oldConductingArea = oldWire.calculate_conducting_area();
                                conductingHeight = sqrt(oldConductingArea / std::numbers::pi) * 2;
                                break;
                            }
                        case WireType::PLANAR:
                        case WireType::ROUND:
                        case WireType::FOIL:
                            conductingHeight = oldWire.get_minimum_conducting_dimension();
                            break;
                        default:
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown wire type");
                    }
                    auto newWire = find_wire_by_dimension(conductingHeight, WireType::RECTANGULAR);

                    InsulationWireCoating newCoating;
                    auto oldCoating = oldWire.resolve_coating();

                    // Enamelled coating by default
                    newCoating.set_type(InsulationWireCoatingType::ENAMELLED);
                    newCoating.set_grade(1);

                    // We get the old coating only if it's insulated
                    if (oldCoating) {
                        if (oldCoating->get_type() == InsulationWireCoatingType::ENAMELLED) {
                            newCoating = oldCoating.value();
                        }
                    }
                    newWire.set_coating(newCoating);
                    auto outerWidth = get_outer_width_rectangular(resolve_dimensional_values(newWire.get_conducting_width().value()), newCoating.get_grade().value());
                    auto outerHeight = get_outer_height_rectangular(resolve_dimensional_values(newWire.get_conducting_height().value()), newCoating.get_grade().value());

                    newWire.set_type(WireType::RECTANGULAR);
                    newWire.set_coating(newCoating);
                    newWire.set_nominal_value_outer_width(outerWidth);
                    newWire.set_nominal_value_outer_height(outerHeight);
                    return newWire;
                }
            case WireType::FOIL:
                {
                    double conductingWidth;

                    switch (oldWire.get_type()) {
                        case WireType::FOIL:
                            return oldWire;
                        case WireType::LITZ:
                            {
                                double oldConductingArea = oldWire.calculate_conducting_area();
                                conductingWidth = sqrt(oldConductingArea / std::numbers::pi) * 2;
                                break;
                            }
                        case WireType::ROUND:
                        case WireType::RECTANGULAR:
                            conductingWidth = oldWire.get_minimum_conducting_dimension();
                            break;
                        default:
                            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown wire type");
                    }
                    auto newWire = find_wire_by_dimension(conductingWidth, WireType::FOIL);

                    // No coating by default

                    newWire.set_type(WireType::FOIL);
                    newWire.set_nominal_value_outer_width(resolve_dimensional_values(newWire.get_conducting_width().value()));
                    return newWire;
                }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }
    }

void Wire::set_bare_coating() {

    MAS::InsulationWireCoating bareCoating;
    bareCoating.set_type(MAS::InsulationWireCoatingType::BARE);
    bareCoating.set_thickness_layers(std::nullopt);
    bareCoating.set_thickness(std::nullopt);
    set_coating(bareCoating);
    set_outer_width(get_conducting_width());
    set_outer_height(get_conducting_height());
    set_outer_diameter(get_conducting_diameter());
}

Wire Wire::create_quick_litz_wire(double conductingDiameter, int64_t numberStrands) {
    OpenMagnetics::Wire wire;

    // ABT #1473: a litz strand is an enamelled round wire. The nearest catalogue ROUND wire can be an
    // insulated TIW (e.g. "Round S38A01TX-1.5", 0.101 mm under ETFE), which has no grade, so the litz's
    // outer diameter could not be computed and simulate() threw.
    auto strand = convert_from_wire_to_strand(find_wire_by_dimension(conductingDiameter, WireType::ROUND, std::nullopt, false, InsulationWireCoatingType::ENAMELLED));

    InsulationWireCoating coating;
    coating.set_type(InsulationWireCoatingType::SERVED);
    coating.set_number_layers(1);

    double outerDiameter = get_outer_diameter_served_litz(conductingDiameter, numberStrands);
    wire.set_strand(strand);
    wire.set_nominal_value_outer_diameter(outerDiameter);
    wire.set_number_conductors(numberStrands);
    wire.set_type(WireType::LITZ);
    wire.set_coating(coating);
    // ABT #158: the quick-create contract is a standard copper wire — set the
    // material explicitly at construction (resolve_material() throws on absent
    // material since ABT #114/A2; it must not be left to a silent default).
    wire.set_material("copper");
    return wire;
}

Wire Wire::create_quick_rectangular_wire(double conductingWidth, double conductingHeight) {
    OpenMagnetics::Wire wire;

    InsulationWireCoating coating;
    coating.set_type(InsulationWireCoatingType::ENAMELLED);
    coating.set_grade(1);

    double outerWidth = get_outer_width_rectangular(conductingWidth);
    double outerHeight = get_outer_height_rectangular(conductingHeight);
    wire.set_nominal_value_conducting_width(conductingWidth);
    wire.set_nominal_value_conducting_height(conductingHeight);
    wire.set_nominal_value_outer_width(outerWidth);
    wire.set_nominal_value_outer_height(outerHeight);
    wire.set_number_conductors(1);
    wire.set_type(WireType::RECTANGULAR);
    wire.set_coating(coating);
    // ABT #158: see create_quick_litz_wire — explicit copper at construction.
    wire.set_material("copper");
    return wire;
}


} // namespace OpenMagnetics
