#include "support/Utils.h"
#include "constructive_models/Insulation.h"
#include "support/Settings.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include <cfloat>
#include <magic_enum.hpp>
#include "support/Exceptions.h"
#include <cmrc/cmrc.hpp>

CMRC_DECLARE(dfmData);   // ABT #1269: the lead-sleeve overlap is rule data (src/data/dfm_rules.json)


namespace OpenMagnetics {

double linear_table_interpolation(std::vector<std::pair<double, double>> table, double x){
    if (x > table.back().first) {
        if (table.size() < 2) return table.back().second; // FIX H-INS-2: Guard against single-element table
        double slope = (table[table.size() - 1].second - table[table.size() - 2].second) / (table[table.size() - 1].first - table[table.size() - 2].first);
        return (x - table.back().first) * slope + table.back().second;
    }
    if (x < table.front().first) {
        // ABT #108: standards distance/withstand tables are floors — below the lowest
        // tabulated stress the first row's value applies. Linear extrapolation below
        // the first row (former H-INS-1 behaviour) produced NEGATIVE clearances and
        // creepages at low voltages (e.g. IEC 60664-1 G.13 below ~41 V).
        return table.front().second;
    }


    for (size_t i = 0; i < table.size() - 1; ++i)
    {
        if (table[i].first <= x && x <= table[i + 1].first) {
            double proportion = (x - table[i].first) / (table[i + 1].first - table[i].first);
            return std::lerp(table[i].second, table[i + 1].second, proportion);
        }
    }

    return DBL_MAX;
}

// ABT #1228: a coordinator distance is only defined for a design that states an insulation
// requirement. Answering 0 for "no requirement" made a missing input indistinguishable from a
// computed "no separation needed"; callers that have no requirement must not ask.
void InsulationCoordinator::require_insulation_requirement(Inputs& inputs, const std::string& quantity) {
    if (!inputs.get_design_requirements().get_insulation()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Cannot calculate the " + quantity + ": designRequirements.insulation is missing, so no "
            "insulation standard, class, overvoltage category or pollution degree is known");
    }
    // Throws when the design names no standard (Inputs::get_standards).
    inputs.get_standards();
}

InsulationCoordination InsulationCoordinator::calculate_insulation_coordination(Inputs& inputs) {
    // ABT #1228: every distance below is a safety distance; a design without an insulation
    // requirement has none to report, so this throws (via require_insulation_requirement)
    // rather than publishing 0 mm / 0 V as if the standards had asked for nothing.
    InsulationCoordination insulationCoordinationOutput;
    insulationCoordinationOutput.set_clearance(calculate_clearance(inputs));
    insulationCoordinationOutput.set_creepage_distance(calculate_creepage_distance(inputs, true));
    insulationCoordinationOutput.set_withstand_voltage(calculate_withstand_voltage(inputs));
    insulationCoordinationOutput.set_distance_through_insulation(calculate_distance_through_insulation(inputs));

    return insulationCoordinationOutput;
}


bool InsulationCoordinator::can_fully_insulated_wire_be_used(Inputs& inputs) {
    auto standards = inputs.get_standards();
    for (auto standard : standards) {
        if (standard == InsulationStandards::IEC_603351 || standard == InsulationStandards::IEC_606641) {
            return false;
        }
    }
    return true;
}

// A wire's coating, and a litz wire's strand coating, read through std::optional::value() unchecked:
// a wire record without one threw a bare bad_optional_access that named nothing (ABT #1616).
static InsulationWireCoating coating_or_throw(Wire& wire) {
    auto coating = wire.resolve_coating();
    if (!coating) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                    "Wire " + wire.get_name().value_or("(unnamed)") + " has no coating to read its insulation from");
    }
    return coating.value();
}

static InsulationWireCoating strand_coating_or_throw(Wire& litzWire) {
    auto strand = litzWire.resolve_strand();
    auto coating = Wire::resolve_coating(strand);
    if (!coating) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                    "Litz wire " + litzWire.get_name().value_or("(unnamed)") + " has a strand with no coating");
    }
    return coating.value();
}

// How many times one wire's own insulation covers the withstand voltage, or nullopt when its coating
// states no breakdown voltage (nothing can then be credited to it). A LITZ wire whose served coating
// states none is read through its strand's coating.
std::optional<size_t> times_withstand_voltage_is_covered_by_wire(Wire wire, double withstandVoltage, bool canFullyInsulatedWireBeUsed) {
    auto coatingMaybe = wire.resolve_coating();
    if (!coatingMaybe) {
        return size_t(0);
    }
    auto coating = coatingMaybe.value();

    if (wire.get_type() == WireType::LITZ && !coating.get_breakdown_voltage()) {
        coating = strand_coating_or_throw(wire);
    }

    if (!coating.get_breakdown_voltage()) {
        return std::nullopt;
    }
    size_t times = 0;
    if (coating.get_breakdown_voltage().value() > withstandVoltage) {
        if (coating.get_number_layers()) {
            times += coating.get_number_layers().value();
        }
        else if (coating.get_grade() && canFullyInsulatedWireBeUsed) {
            if (coating.get_grade().value() > 3) {
                times += 3;
            }
            else {
                // A graded coating whose breakdown voltage covers the withstand
                // voltage counts at least once, same as an ungraded coating
                times++;
            }
        }
        else {
            times++;
        }
    }
    return times;
}

size_t times_withstand_voltage_is_covered_by_wires(Wire leftWire, Wire rightWire, double withstandVoltage, bool canFullyInsulatedWireBeUsed) {
    // A wire whose coating states no breakdown voltage voids the credit of the whole pair (the
    // behaviour this function has always had).
    auto left = times_withstand_voltage_is_covered_by_wire(leftWire, withstandVoltage, canFullyInsulatedWireBeUsed);
    if (!left) {
        return 0;
    }
    auto right = times_withstand_voltage_is_covered_by_wire(rightWire, withstandVoltage, canFullyInsulatedWireBeUsed);
    if (!right) {
        return 0;
    }
    return left.value() + right.value();
}

double insulation_distance_provided_by_wires(Wire leftWire, Wire rightWire, double withstandVoltage, bool canFullyInsulatedWireBeUsed) {
    double distance = 0;
    {
        auto coating = coating_or_throw(leftWire);

        if (leftWire.get_type() == WireType::LITZ && !coating.get_breakdown_voltage()) {
            coating = strand_coating_or_throw(leftWire);
        }

        if (!coating.get_breakdown_voltage()) {
            return 0;
            // throw std::runtime_error("Wire " + leftWire.get_name().value() + " is missing breakdown voltage");
        }

        if (coating.get_breakdown_voltage().value() > withstandVoltage) {
            if (coating.get_number_layers() || (coating.get_grade() && canFullyInsulatedWireBeUsed)) {
                if (coating.get_thickness()) {
                    distance += resolve_dimensional_values(coating.get_thickness().value());
                }
                else {
                    distance += std::min(leftWire.get_maximum_outer_width() - leftWire.get_maximum_conducting_width(), leftWire.get_maximum_outer_height() - leftWire.get_maximum_conducting_height()) / 2;
                }
            }
        }
    }
    {
        auto coating = coating_or_throw(rightWire);

        if (rightWire.get_type() == WireType::LITZ && !coating.get_breakdown_voltage()) {
            coating = strand_coating_or_throw(rightWire);
        }

        if (!coating.get_breakdown_voltage()) {
            return 0;
            // throw std::runtime_error("Wire " + rightWire.get_name().value() + " is missing breakdown voltage");
        }

        if (coating.get_breakdown_voltage().value() > withstandVoltage) {
            if (coating.get_number_layers() || (coating.get_grade() && canFullyInsulatedWireBeUsed)) {
                if (coating.get_thickness()) {
                    distance += resolve_dimensional_values(coating.get_thickness().value());
                }
                else {
                    distance += std::min(rightWire.get_maximum_outer_width() - rightWire.get_maximum_conducting_width(), rightWire.get_maximum_outer_height() - rightWire.get_maximum_conducting_height()) / 2;
                }
            }
        }
    }

    return distance;
}

std::optional<CoilSectionInterface> InsulationCoordinator::calculate_coil_section_interface_layers(Inputs& inputs, Wire leftWire, Wire rightWire, InsulationMaterial insulationMaterial) {
    auto& settings = Settings::GetInstance();
    bool allowMarginTape = settings.get_coil_allow_margin_tape();
    bool allowInsulatedWire = settings.get_coil_allow_insulated_wire();

    CoilSectionInterface coilSectionInterface;
    size_t numberInsulationLayers = 0;
    double tapeThickness = 0;
    double tapeDielectricStrength = 0;
    auto insulationType = inputs.get_insulation_type();
    auto canFullyInsulatedWireBeUsed = can_fully_insulated_wire_be_used(inputs);

    {
        auto aux = insulationMaterial.get_thicker_tape();
        tapeThickness = aux.first;
        if (tapeThickness == 0) {
            return std::nullopt;
        }
        tapeDielectricStrength = aux.second;
    }


    coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::INSULATING);
    auto insulationCoordination = calculate_insulation_coordination(inputs);
    auto withstandVoltage = insulationCoordination.get_withstand_voltage();
    auto clearanceAndCreepageDistance = insulationCoordination.get_creepage_distance();
    double minimumDistanceThroughInsulation = insulationCoordination.get_distance_through_insulation();

    if (!allowMarginTape && !allowInsulatedWire) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "One of the options {allowMarginTape, allowInsulatedWire} must be allowed");
    }

    switch (insulationType) {
        case IsolationClass::FUNCTIONAL: {
                auto timesVoltageIsCovered = times_withstand_voltage_is_covered_by_wires(leftWire, rightWire, withstandVoltage, canFullyInsulatedWireBeUsed);
                if (timesVoltageIsCovered > 0 && allowInsulatedWire) {
                    if (clearanceAndCreepageDistance > 0 && timesVoltageIsCovered >= 3) {
                        numberInsulationLayers = 1;
                        coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::MECHANICAL);
                        clearanceAndCreepageDistance = 0;
                    }
                    else if (clearanceAndCreepageDistance > 0 && timesVoltageIsCovered == 2) {
                        numberInsulationLayers = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                        coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::MECHANICAL);
                        clearanceAndCreepageDistance = 0;
                    }
                    else {
                        numberInsulationLayers = 1;
                    }
                }
                else {
                    numberInsulationLayers = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                }
                break;
            }
        case IsolationClass::BASIC: {
                auto timesVoltageIsCovered = times_withstand_voltage_is_covered_by_wires(leftWire, rightWire, withstandVoltage, canFullyInsulatedWireBeUsed);
                if (timesVoltageIsCovered > 0 && allowInsulatedWire) {
                    if (clearanceAndCreepageDistance > 0 && timesVoltageIsCovered >= 3) {
                        numberInsulationLayers = 1;
                        coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::MECHANICAL);
                        clearanceAndCreepageDistance = 0;
                    }
                    else if (clearanceAndCreepageDistance > 0 && timesVoltageIsCovered == 2) {
                        numberInsulationLayers = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                        clearanceAndCreepageDistance = 0;
                    }
                    else {
                        numberInsulationLayers = 1;
                    }
                }
                else {
                    numberInsulationLayers = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                }

                break;
            }
        case IsolationClass::SUPPLEMENTARY: {
                auto timesVoltageIsCovered = times_withstand_voltage_is_covered_by_wires(leftWire, rightWire, withstandVoltage, canFullyInsulatedWireBeUsed);
                if (timesVoltageIsCovered > 0 && allowInsulatedWire) {
                    if (clearanceAndCreepageDistance > 0 && timesVoltageIsCovered >= 3) {
                        numberInsulationLayers = 1;
                        coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::MECHANICAL);
                        clearanceAndCreepageDistance = 0;
                    }
                    else if (clearanceAndCreepageDistance > 0 && timesVoltageIsCovered == 2) {
                        numberInsulationLayers = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                        clearanceAndCreepageDistance = 0;
                    }
                    else {
                        numberInsulationLayers = 1;
                    }
                }
                else {
                    numberInsulationLayers = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                }
                break;
            }
        case IsolationClass::DOUBLE: {
                size_t numberInsulationLayersTogether;
                size_t numberInsulationLayersSeparated;

                auto timesWithstandVoltageIsCoveredByWires = times_withstand_voltage_is_covered_by_wires(leftWire, rightWire, withstandVoltage, canFullyInsulatedWireBeUsed);
                if (timesWithstandVoltageIsCoveredByWires >= 3 && allowInsulatedWire) {
                    numberInsulationLayersTogether = 1;
                    coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::MECHANICAL);
                    clearanceAndCreepageDistance = 0;
                }
                else if (clearanceAndCreepageDistance > 0 && timesWithstandVoltageIsCoveredByWires == 2 && allowInsulatedWire) {
                    numberInsulationLayersTogether = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                    clearanceAndCreepageDistance = 0;
                }
                else {
                    numberInsulationLayersTogether = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                }

                auto insulation = inputs.get_mutable_design_requirements().get_insulation().value();
                insulation.set_insulation_type(IsolationClass::BASIC);
                inputs.get_mutable_design_requirements().set_insulation(insulation);
                auto withstandVoltageBasic = calculate_withstand_voltage(inputs);
                insulation.set_insulation_type(IsolationClass::SUPPLEMENTARY);
                inputs.get_mutable_design_requirements().set_insulation(insulation);
                auto withstandVoltageSupplementary = calculate_withstand_voltage(inputs);
                // Restore the caller's insulation type (DOUBLE) so the mutation does not leak
                insulation.set_insulation_type(IsolationClass::DOUBLE);
                inputs.get_mutable_design_requirements().set_insulation(insulation);
                double withstandVoltageSeparated = std::max(withstandVoltageBasic, withstandVoltageSupplementary);
                timesWithstandVoltageIsCoveredByWires = times_withstand_voltage_is_covered_by_wires(leftWire, rightWire, withstandVoltageSeparated, canFullyInsulatedWireBeUsed);
                if (timesWithstandVoltageIsCoveredByWires >= 3 && allowInsulatedWire) {
                    numberInsulationLayersSeparated = 1;
                    coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::MECHANICAL);
                    clearanceAndCreepageDistance = 0;
                }
                else if (clearanceAndCreepageDistance > 0 && timesWithstandVoltageIsCoveredByWires == 2 && allowInsulatedWire) {
                    numberInsulationLayersSeparated = std::max(1.0, ceil(roundFloat(withstandVoltageSeparated / tapeDielectricStrength / tapeThickness, 1)));
                    clearanceAndCreepageDistance = 0;
                }
                else {
                    numberInsulationLayersSeparated = std::max(1.0, ceil(roundFloat(withstandVoltageSeparated / tapeDielectricStrength / tapeThickness, 1)));
                }

                numberInsulationLayers = std::min(numberInsulationLayersTogether, numberInsulationLayersSeparated);

                break;
            }
        case IsolationClass::REINFORCED: {
                auto timesWithstandVoltageIsCoveredByWires = times_withstand_voltage_is_covered_by_wires(leftWire, rightWire, withstandVoltage, canFullyInsulatedWireBeUsed);
                if (timesWithstandVoltageIsCoveredByWires >= 3 && allowInsulatedWire) {
                    numberInsulationLayers = 1;
                    coilSectionInterface.set_layer_purpose(CoilSectionInterface::LayerPurpose::MECHANICAL);
                    clearanceAndCreepageDistance = 0;
                }
                else {
                    numberInsulationLayers = std::max(1.0, ceil(roundFloat(withstandVoltage / tapeDielectricStrength / tapeThickness, 1)));
                }
                break;
            }
    }
    if (tapeThickness * numberInsulationLayers <= minimumDistanceThroughInsulation) {
        numberInsulationLayers = ceil(roundFloat(minimumDistanceThroughInsulation / tapeThickness, 1));
    }

    if (clearanceAndCreepageDistance > 0 && !allowMarginTape) {
        return std::nullopt;
    }

    coilSectionInterface.set_number_layers_insulation(numberInsulationLayers);
    coilSectionInterface.set_solid_insulation_thickness(tapeThickness * numberInsulationLayers);
    coilSectionInterface.set_total_margin_tape_distance(clearanceAndCreepageDistance);
    return coilSectionInterface;
}

double InsulationCoordinator::temperature_class_to_celsius(const TemperatureClassUnion& temperatureClass) {
    if (std::holds_alternative<double>(temperatureClass)) {
        return std::get<double>(temperatureClass);
    }
    switch (std::get<TemperatureClassEnum>(temperatureClass)) {
        case TemperatureClassEnum::Y: return 90;
        case TemperatureClassEnum::A: return 105;
        case TemperatureClassEnum::E: return 120;
        case TemperatureClassEnum::B: return 130;
        case TemperatureClassEnum::F: return 155;
        case TemperatureClassEnum::H: return 180;
        case TemperatureClassEnum::N: return 200;
        case TemperatureClassEnum::R: return 220;
        case TemperatureClassEnum::THE_200: return 200;
        case TemperatureClassEnum::THE_220: return 220;
        case TemperatureClassEnum::THE_250: return 250;
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT, "Unknown IEC 60085 temperature class");
}

double InsulationCoordinator::get_highest_insulation_temperature_class() {
    bool anyClass = false;
    double highest = -DBL_MAX;
    for (auto temperatureClass : magic_enum::enum_values<TemperatureClassEnum>()) {
        highest = std::max(highest, temperature_class_to_celsius(TemperatureClassUnion(temperatureClass)));
        anyClass = true;
    }
    if (insulationMaterialDatabase.empty()) {
        load_insulation_materials();
    }
    for (const auto& [name, material] : insulationMaterialDatabase) {
        if (material.get_temperature_class()) {
            highest = std::max(highest, temperature_class_to_celsius(material.get_temperature_class().value()));
            anyClass = true;
        }
    }
    if (!anyClass) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "No insulation thermal class is known: neither the IEC 60085 classes nor the insulation material database give one");
    }
    return highest;
}

double InsulationCoordinator::lead_outer_diameter(Wire& wire) {
    double outerWidth = wire.get_maximum_outer_width();
    double outerHeight = wire.get_maximum_outer_height();
    if (wire.get_type() == WireType::ROUND || wire.get_type() == WireType::LITZ) {
        return std::max(outerWidth, outerHeight);
    }
    return std::hypot(outerWidth, outerHeight);
}

double InsulationCoordinator::lead_sleeve_required_temperature(Inputs& inputs, Wire& wire) {
    bool anyTemperature = false;
    double requiredTemperature = -DBL_MAX;
    auto& designRequirements = inputs.get_design_requirements();
    if (designRequirements.get_operating_temperature()) {
        requiredTemperature = std::max(requiredTemperature,
                                       resolve_dimensional_values(designRequirements.get_operating_temperature().value(), DimensionalValues::MAXIMUM));
        anyTemperature = true;
    }
    for (auto& operatingPoint : inputs.get_operating_points()) {
        // ABT #1299: MAS::OperatingConditions leaves ambient_temperature uninitialised when an
        // operating point is built in code without conditions (it is required in MAS, minimum
        // -273.15 C). Reading it chose sleeves from stack garbage (5.4e150 C). A value outside the
        // schema's own range is refused by name; the callers must set the ambient.
        double ambientTemperature = operatingPoint.get_conditions().get_ambient_temperature();
        if (!std::isfinite(ambientTemperature) || ambientTemperature < -273.15) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Operating point '" + operatingPoint.get_name().value_or("unnamed") + "' has no valid ambient temperature (" +
                std::to_string(ambientTemperature) + " C); conditions.ambientTemperature is required to rate a lead sleeve");
        }
        requiredTemperature = std::max(requiredTemperature, ambientTemperature);
        anyTemperature = true;
    }
    auto coating = wire.resolve_coating();
    if (coating && coating->get_temperature_rating()) {
        requiredTemperature = std::max(requiredTemperature, coating->get_temperature_rating().value());
        anyTemperature = true;
    }
    if (!anyTemperature) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "A lead sleeve must be rated for the part's temperature, but the inputs carry no operating temperature, no operating point and the wire" +
            (wire.get_name() ? " '" + wire.get_name().value() + "'" : std::string()) + " states no coating temperature rating");
    }
    return requiredTemperature;
}

// ABT #1269: how far the sleeve reaches PAST the margin's inner face. Reaching the inner face is the
// creepage requirement; going past it is mechanical retention, and what retains the end is the
// winding lying over it -- so the overlap is the turn pitch the end is captured under, which for a
// terminal lead is its own outer diameter. The number of capturing turns is rule data
// (src/data/dfm_rules.json "leadSleeve"), and missing rule data throws: the flat 2 mm this replaced
// was in no standard, and a length nobody can source is not a default to fall back on.
double InsulationCoordinator::lead_sleeve_overlap_into_winding(Wire& wire) {
    static const json rules = [] {
        auto fs = cmrc::dfmData::get_filesystem();
        auto data = fs.open("src/data/dfm_rules.json");
        return json::parse(std::string(data.begin(), data.end()));
    }();
    auto number = [](const json& block, const std::string& key) {
        if (!block.contains(key)) {
            throw std::runtime_error("src/data/dfm_rules.json leadSleeve has no number '" + key + "'");
        }
        return block.at(key).get<double>();
    };
    if (!rules.contains("leadSleeve")) {
        throw std::runtime_error("src/data/dfm_rules.json has no leadSleeve block; the sleeve's overlap "
                                 "into the winding is rule data, not a constant");
    }
    const auto& block = rules.at("leadSleeve");
    const double turns = number(block, "captureTurnsIntoWinding");
    if (turns <= 0) {
        throw std::runtime_error("src/data/dfm_rules.json leadSleeve: captureTurnsIntoWinding must be "
                                 "positive; a sleeve end no turn lies over is not held down");
    }
    // The turns ride at the lead's own outer diameter, so that is the pitch its end is captured under.
    return turns * lead_outer_diameter(wire);
}

std::optional<ConnectionSleeve> InsulationCoordinator::calculate_lead_sleeve_requirements(Inputs& inputs, Wire wire, bool crossesMargin) {
    if (!inputs.has_insulation_coordination_requirements()) {
        return std::nullopt;
    }
    auto insulationType = inputs.get_insulation_type();
    size_t requiredCoverage = 0;
    switch (insulationType) {
        case IsolationClass::FUNCTIONAL:
            return std::nullopt;   // not a safety boundary
        case IsolationClass::BASIC:
        case IsolationClass::SUPPLEMENTARY:
            requiredCoverage = 2;   // calculate_coil_section_interface_layers drops the margin at 2
            break;
        case IsolationClass::DOUBLE:
        case IsolationClass::REINFORCED:
            requiredCoverage = 3;   // ... and at 3 for double / reinforced
            break;
    }
    if (!crossesMargin) {
        return std::nullopt;
    }

    double withstandVoltage = calculate_withstand_voltage(inputs);
    bool canFullyInsulatedWireBeUsed = can_fully_insulated_wire_be_used(inputs);
    if (canFullyInsulatedWireBeUsed) {
        auto coverage = times_withstand_voltage_is_covered_by_wire(wire, withstandVoltage, canFullyInsulatedWireBeUsed);
        if (coverage && coverage.value() >= requiredCoverage) {
            return std::nullopt;   // the wire's own insulation is the lead's insulation (TIW practice)
        }
    }

    // ABT #1269: the standards' distance through insulation IS the wall requirement (0.4 mm for
    // supplementary/reinforced above the ES2 limit, none for basic); the withstand check below rejects
    // a wall too thin to hold the voltage whatever the standard asks for thickness.
    double requiredWall = calculate_distance_through_insulation(inputs);
    double requiredTemperature = lead_sleeve_required_temperature(inputs, wire);

    if (insulationMaterialDatabase.empty()) {
        load_insulation_materials();
    }

    std::optional<std::string> chosenMaterial;
    double chosenWall = DBL_MAX;
    double chosenTemperature = DBL_MAX;
    size_t sleeveMaterialsSeen = 0;
    for (auto& [materialName, material] : insulationMaterialDatabase) {
        if (!material.get_form() || material.get_form().value() != Form::SLEEVE) {
            continue;
        }
        ++sleeveMaterialsSeen;
        if (!material.get_temperature_class()) {
            continue;   // an unrated sleeve cannot be shown to meet the temperature
        }
        double materialTemperature = temperature_class_to_celsius(material.get_temperature_class().value());
        if (materialTemperature < requiredTemperature) {
            continue;
        }
        for (auto& dielectricStrengthPoint : material.get_dielectric_strength()) {
            if (!dielectricStrengthPoint.get_thickness()) {
                continue;   // a strength with no wall says nothing about any wall on offer
            }
            double wall = dielectricStrengthPoint.get_thickness().value();
            if (wall < requiredWall - 1e-12) {
                continue;
            }
            if (dielectricStrengthPoint.get_value() * wall * double(leadSleeveNumberLayers) < withstandVoltage) {
                continue;
            }
            if (wall < chosenWall - 1e-12 ||
                (std::abs(wall - chosenWall) <= 1e-12 && materialTemperature < chosenTemperature)) {
                chosenWall = wall;
                chosenTemperature = materialTemperature;
                chosenMaterial = materialName;
            }
        }
    }

    if (!chosenMaterial) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "The lead of wire" + (wire.get_name() ? " '" + wire.get_name().value() + "'" : std::string()) +
            " crosses a margin and its own insulation does not cover the requirement, so it needs a sleeve with a wall of at least " +
            std::to_string(requiredWall * 1e3) + " mm withstanding " + std::to_string(withstandVoltage) + " V, rated for at least " +
            std::to_string(requiredTemperature) + " C; no insulation material with form 'sleeve' in the database offers one (" +
            std::to_string(sleeveMaterialsSeen) + " sleeve materials checked)");
    }

    ConnectionSleeve sleeve;
    sleeve.set_material(InsulationMaterialDataOrNameUnion(chosenMaterial.value()));
    sleeve.set_wall_thickness(chosenWall);
    sleeve.set_inner_diameter(lead_outer_diameter(wire) + leadSleeveInnerDiameterClearance);
    sleeve.set_overlap_into_winding(lead_sleeve_overlap_into_winding(wire));
    sleeve.set_number_layers(leadSleeveNumberLayers);
    return sleeve;
}

double InsulationCoordinator::calculate_withstand_voltage(Inputs& inputs) {
    require_insulation_requirement(inputs, "withstand voltage");
    double solidInsulation = 0;
    for (auto standard : inputs.get_standards()) {
        switch (standard) {
            case InsulationStandards::IEC_603351: {
                solidInsulation = std::max(solidInsulation, _insulationIEC60335Model->calculate_withstand_voltage(inputs));
                break;
            }
            case InsulationStandards::IEC_606641: {
                solidInsulation = std::max(solidInsulation, _insulationIEC60664Model->calculate_withstand_voltage(inputs));
                break;
            }
            case InsulationStandards::IEC_615581: {
                solidInsulation = std::max(solidInsulation, _insulationIEC61558Model->calculate_withstand_voltage(inputs));
                break;
            }
            case InsulationStandards::IEC_623681: {
                solidInsulation = std::max(solidInsulation, _insulationIEC62368Model->calculate_withstand_voltage(inputs));
                break;
            }
        }
    }
    return solidInsulation;
}

double InsulationCoordinator::calculate_clearance(Inputs& inputs) {
    require_insulation_requirement(inputs, "clearance");

    double clearance = 0;
    for (auto standard : inputs.get_standards()) {
        switch (standard) {
            case InsulationStandards::IEC_603351: {
                clearance = std::max(clearance, _insulationIEC60335Model->calculate_clearance(inputs));
                break;
            }
            case InsulationStandards::IEC_606641: {
                clearance = std::max(clearance, _insulationIEC60664Model->calculate_clearance(inputs));
                break;
            }
            case InsulationStandards::IEC_615581: {
                clearance = std::max(clearance, _insulationIEC61558Model->calculate_clearance(inputs));
                break;
            }
            case InsulationStandards::IEC_623681: {
                clearance = std::max(clearance, _insulationIEC62368Model->calculate_clearance(inputs));
                break;
            }
        }
    }
    return clearance;
}

double InsulationCoordinator::calculate_creepage_distance(Inputs& inputs, bool includeClearance) {
    require_insulation_requirement(inputs, "creepage distance");
    double creepageDistance = 0;
    for (auto standard : inputs.get_standards()) {
        switch (standard) {
            case InsulationStandards::IEC_603351: {
                creepageDistance = std::max(creepageDistance, _insulationIEC60335Model->calculate_creepage_distance(inputs, includeClearance));
                break;
            }
            case InsulationStandards::IEC_606641: {
                creepageDistance = std::max(creepageDistance, _insulationIEC60664Model->calculate_creepage_distance(inputs, includeClearance));
                break;
            }
            case InsulationStandards::IEC_615581: {
                creepageDistance = std::max(creepageDistance, _insulationIEC61558Model->calculate_creepage_distance(inputs, includeClearance));
                break;
            }
            case InsulationStandards::IEC_623681: {
                creepageDistance = std::max(creepageDistance, _insulationIEC62368Model->calculate_creepage_distance(inputs, includeClearance));
                break;
            }
        }
    }
    return creepageDistance;
}

double InsulationCoordinator::calculate_distance_through_insulation(Inputs& inputs) {
    require_insulation_requirement(inputs, "distance through insulation");
    double dti = 0;
    for (auto standard : inputs.get_standards()) {
        switch (standard) {
            case InsulationStandards::IEC_603351: {
                dti = std::max(dti, _insulationIEC60335Model->calculate_distance_through_insulation(inputs));
                break;
            }
            case InsulationStandards::IEC_606641: {
                dti = std::max(dti, _insulationIEC60664Model->calculate_distance_through_insulation(inputs));
                break;
            }
            case InsulationStandards::IEC_615581: {
                dti = std::max(dti, _insulationIEC61558Model->calculate_distance_through_insulation(inputs));
                break;
            }
            case InsulationStandards::IEC_623681: {
                dti = std::max(dti, _insulationIEC62368Model->calculate_distance_through_insulation(inputs));
                break;
            }
        }
    }
    return dti;
}

bool InsulationIEC60664Model::electric_field_strength_is_valid(double dti, double voltage) {
    if (dti == 0) {
        return false;
    }
    else if (dti < 30e-6) {
        return (voltage / dti) < 10e6;
    }
    else if (dti > 0.00075) {
        return (voltage / dti) < 2e6;
    }
    else {
        return (voltage / dti) < (0.25 / (dti * 1000) + 1.667) * 1e6;
    }
}

double InsulationIEC60664Model::calculate_distance_through_insulation_over_30kHz(double workingVoltage) {
    double dti = 0;
    while (!electric_field_strength_is_valid(dti, workingVoltage)) {
        dti += 1e-6;
    }

    return dti;
}

double InsulationIEC60664Model::get_rated_impulse_withstand_voltage(OvervoltageCategory overvoltageCategory, double ratedVoltage, IsolationClass insulationType){
    std::string overvoltageCategoryString = to_string(overvoltageCategory);
    auto aux = part1TableF1[overvoltageCategoryString];
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (ratedVoltage <= aux[voltagesIndex].first) {
            if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
                if (voltagesIndex < aux.size() - 1) {
                    return aux[voltagesIndex + 1].second;
                }
                else {
                    return aux[voltagesIndex].second * 1.6;
                }
            }
            else {
                return aux[voltagesIndex].second;
            }
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60664-1: " + std::to_string(ratedVoltage));
}

double InsulationIEC60664Model::get_clearance_table_f2(PollutionDegree pollutionDegree, double ratedImpulseWithstandVoltage){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    auto aux = part1TableF2["InhomogeneusField"][pollutionDegreeString];
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (ratedImpulseWithstandVoltage <= aux[voltagesIndex].first) {
            return aux[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60664-1: " + std::to_string(ratedImpulseWithstandVoltage));
}

double InsulationIEC60664Model::get_clearance_table_f8(double ratedImpulseWithstandVoltage){
    auto aux = part1TableF8["InhomogeneusField"];
    double ratedImpulseWithstandVoltageScaled = ratedImpulseWithstandVoltage;
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (ratedImpulseWithstandVoltageScaled <= aux[voltagesIndex].first) {
            return aux[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60664-1: " + std::to_string(ratedImpulseWithstandVoltageScaled));
}

std::optional<double> InsulationIEC60664Model::get_clearance_planar(double altitude, double ratedImpulseWithstandVoltage){
    std::vector<std::pair<double, double>> table;
    if (altitude <= lowerAltitudeLimit) {
        table = part5Table2["InhomogeneusField"];
    }
    else {
        table = part5Table3["InhomogeneusField"];
    }

    bool insideTable = false;
    for (auto& voltagePair : table) {
        if (ratedImpulseWithstandVoltage < voltagePair.first) {
            insideTable = true;
        }
    }

    if (insideTable) {
        return linear_table_interpolation(table, ratedImpulseWithstandVoltage);
    }

    // If we find to option in this table, we go back to IEC 60664-1
    return std::nullopt;
}

double InsulationIEC60664Model::get_rated_insulation_voltage(double mainSupplyVoltage){
    for (auto& voltagePair : part1TableF3) {
        if (mainSupplyVoltage < voltagePair.first) {
            return voltagePair.second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60664-1: " + std::to_string(mainSupplyVoltage));
}

double InsulationIEC60664Model::get_creepage_distance(PollutionDegree pollutionDegree, Cti cti, double voltageRms, WiringTechnology wiringType){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    std::string ctiString = to_string(cti);
    std::string wiringTypeString = to_string(wiringType);

    if (!part1TableF5.contains(wiringTypeString)) 
        throw std::invalid_argument("Unknown wiring type: " + wiringTypeString);
    if (!part1TableF5[wiringTypeString].contains(pollutionDegreeString)) 
        throw std::invalid_argument("Pollution degree " + pollutionDegreeString + " is not supported for wiring " + wiringTypeString + " in IEC 60664");
    if (!part1TableF5[wiringTypeString][pollutionDegreeString].contains(ctiString)) 
        throw std::invalid_argument("CTI " + ctiString + " is not supported for pollution degree " + pollutionDegreeString + " and wiring " + wiringTypeString + " in IEC 60664");

    auto aux = part1TableF5[wiringTypeString][pollutionDegreeString][ctiString];
    for (auto& voltagePair : aux) {
        if (voltageRms < voltagePair.first) {
            return voltagePair.second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60664-1: " + std::to_string(voltageRms));
}

double InsulationIEC60664Model::get_creepage_distance_over_30kHz(double voltageRms, double frequency){
    // IEC 60664-4 Table 2 explicitly covers frequencies up to 3 MHz only.
    // For ringing or high-order harmonics above 3 MHz the standard provides
    // no value. Rather than throwing (which prevents *any* magnetic adviser
    // result for topologies like Active-Clamp Forward whose analytical
    // harmonics extend to ~12 MHz), clamp the lookup at 3 MHz: that row is
    // the strictest tabulated, so using it is the conservative engineering
    // choice. Caller still gets a valid creepage value; warn so this is
    // visible in logs.
    if (!part4Table2.empty()) {
        double tableMaxFrequency = part4Table2.rbegin()->first;
        if (frequency > tableMaxFrequency) {
            logEntry("Frequency " + std::to_string(frequency) + " Hz exceeds IEC 60664-4 Table 2 max (" + std::to_string(tableMaxFrequency) + " Hz); clamping to table max for creepage lookup.", "InsulationIEC60664Model", 1);
            frequency = tableMaxFrequency;
        }
    }
    double previousStandardFrequency = iec60664Part1MaximumFrequency;
    std::vector<std::pair<double, double>> previousTable;
    for (auto const& [standardFrequency, voltageList] : part4Table2)
    {   
        double topValue = DBL_MAX;
        if (frequency >= previousStandardFrequency && frequency <= standardFrequency) {
            topValue = linear_table_interpolation(voltageList, voltageRms);
            if (previousTable.empty()) {
                return topValue;
            }
            else {
                auto bottomValue = linear_table_interpolation(previousTable, voltageRms);
                double proportion = (frequency - previousStandardFrequency) / (standardFrequency - previousStandardFrequency);
                return std::lerp(bottomValue, topValue, proportion);
            }
        }

        previousStandardFrequency = standardFrequency;
        previousTable = voltageList;
    }
    throw std::invalid_argument("Too much frequency for IEC 60664-4: " + std::to_string(frequency));
}

std::optional<double> InsulationIEC60664Model::get_creepage_distance_planar(PollutionDegree pollutionDegree, Cti cti, double voltageRms){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    std::string ctiString = to_string(cti);

    if (!part5Table4.contains(pollutionDegreeString)) 
        throw std::invalid_argument("Pollution degree " + pollutionDegreeString + " is not supported in IEC 60664-5");
    if (!part5Table4[pollutionDegreeString].contains(ctiString)) 
        throw std::invalid_argument("CTI " + ctiString + " is not supported for pollution degree " + pollutionDegreeString + " in IEC 60664-5");

    auto table = part5Table4[pollutionDegreeString][ctiString];

    bool insideTable = false;
    for (auto& voltagePair : table) {
        if (voltageRms < voltagePair.first) {
            insideTable = true;
        }
    }

    if (insideTable) {
        return linear_table_interpolation(table, voltageRms);
    }

    // If we find to option in this table, we go back to IEC 60664-1
    return std::nullopt;
}

double InsulationIEC60664Model::get_clearance_altitude_factor_correction(double altitude){
    return linear_table_interpolation(part1TableA2, altitude);
}

double InsulationIEC60664Model::get_clearance_over_30kHz(double ratedVoltagePeak, double frequency, double currentClearance){
    auto windingSkinEffectLossesModel = WindingSkinEffectLosses();
    auto wireCurvature = windingSkinEffectLossesModel.calculate_skin_depth("copper", frequency, 20);
    bool isHomogeneus = wireCurvature >= currentClearance * 0.2;
    if (isHomogeneus) {
        double criticalFrequencyInMHz = 0.2 / currentClearance;
        double frequencyInMHz = frequency / 1e6;
        double minimumFrequencyInMHz = 3;
        if (frequencyInMHz < criticalFrequencyInMHz) {
            return currentClearance;
        }
        else if (frequencyInMHz > minimumFrequencyInMHz) {
            return currentClearance * 1.25;
        }
        else {
            double factor = 1 + (frequencyInMHz - criticalFrequencyInMHz) / (minimumFrequencyInMHz - criticalFrequencyInMHz) * 0.25;
            return currentClearance * factor;
        }
    }
    else {
        return linear_table_interpolation(part4Table1, ratedVoltagePeak);
    }
    return currentClearance;
}

double InsulationIEC60664Model::calculate_distance_through_insulation(Inputs& inputs) {
    // ABT #1269: the voltage across the barrier, mains included; the field-strength rule below is
    // only as right as the voltage it is handed.
    double maximumVoltageRms = working_voltage_across_barrier(inputs);
    double maximumFrequency = inputs.get_maximum_frequency();
    double distanceThroughInsulation = 0;
    if (maximumFrequency > iec60664Part1MaximumFrequency) {
        distanceThroughInsulation = std::max(distanceThroughInsulation, calculate_distance_through_insulation_over_30kHz(maximumVoltageRms));
    }

    return ceilFloat(distanceThroughInsulation, 5);
}

double InsulationIEC60664Model::calculate_withstand_voltage(Inputs& inputs) {
    double maximumVoltageRms = inputs.get_maximum_voltage_rms();
    auto overvoltageCategory = inputs.get_overvoltage_category();
    auto insulationType = inputs.get_insulation_type();

    double voltageDueToTransientOvervoltages = get_rated_impulse_withstand_voltage(overvoltageCategory, maximumVoltageRms, insulationType);
    double voltageDueToTemporaryWithstandOvervoltages = maximumVoltageRms + 1200;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        voltageDueToTemporaryWithstandOvervoltages *= 2;
    }
    double F1 = 1.2;  // defined in section 6.4.6.1
    double F3 = 1.25;  // defined in section 6.4.6.1
    double F4 = 1.1;  // defined in section 6.4.6.1
    double voltageDueToRecurringPeakVoltages = F1 * F4 * sqrt(2) * maximumVoltageRms;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        voltageDueToRecurringPeakVoltages *= F3;
    }
    double voltageDueToSteadyStateVoltages = inputs.get_maximum_voltage_peak();

    return std::max(voltageDueToTransientOvervoltages, std::max(voltageDueToTemporaryWithstandOvervoltages, std::max(voltageDueToRecurringPeakVoltages, voltageDueToSteadyStateVoltages)));
}

double InsulationIEC60664Model::calculate_clearance(Inputs& inputs) {
    auto wiringTechnology = inputs.get_design_requirements().get_wiring_technology();
    auto pollutionDegree = inputs.get_pollution_degree();
    double maximumFrequency = inputs.get_maximum_frequency();
    double ratedVoltage = inputs.get_maximum_voltage_rms();
    auto overvoltageCategory = inputs.get_overvoltage_category();
    auto altitude = resolve_dimensional_values(inputs.get_altitude(), DimensionalValues::MAXIMUM);
    auto insulationType = inputs.get_insulation_type();
    double ratedImpulseWithstandVoltage = get_rated_impulse_withstand_voltage(overvoltageCategory, ratedVoltage, insulationType);
    double steadyStatePeakVoltage = inputs.get_maximum_voltage_peak();

    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        steadyStatePeakVoltage *= 1.6;
    }

    double clearanceToWithstandTransientOvervoltages;
    auto clearanceToWithstandTransientOvervoltagesPlanar = std::optional<double>{std::nullopt};
    if (wiringTechnology == WiringTechnology::PRINTED) {
        clearanceToWithstandTransientOvervoltagesPlanar = get_clearance_planar(altitude, ratedImpulseWithstandVoltage);
        if (clearanceToWithstandTransientOvervoltagesPlanar) {
            clearanceToWithstandTransientOvervoltages = clearanceToWithstandTransientOvervoltagesPlanar.value();
        }
    }
    if (wiringTechnology == WiringTechnology::WOUND || !clearanceToWithstandTransientOvervoltagesPlanar) {
        clearanceToWithstandTransientOvervoltages = get_clearance_table_f2(pollutionDegree, ratedImpulseWithstandVoltage);
    }

    double clearanceToWithstandSteadyStatePeakVoltages;
    auto clearanceToWithstandSteadyStatePeakVoltagesPlanar = std::optional<double>{std::nullopt};
    if (wiringTechnology == WiringTechnology::PRINTED) {
        clearanceToWithstandSteadyStatePeakVoltagesPlanar = get_clearance_planar(altitude, steadyStatePeakVoltage);
        if (clearanceToWithstandSteadyStatePeakVoltagesPlanar) {
            clearanceToWithstandSteadyStatePeakVoltages = clearanceToWithstandSteadyStatePeakVoltagesPlanar.value();
        }
    }
    if (wiringTechnology == WiringTechnology::WOUND || !clearanceToWithstandSteadyStatePeakVoltagesPlanar) {

        clearanceToWithstandSteadyStatePeakVoltages = get_clearance_table_f8(steadyStatePeakVoltage);
        if (maximumFrequency > iec60664Part1MaximumFrequency) {
            clearanceToWithstandSteadyStatePeakVoltages = get_clearance_over_30kHz(steadyStatePeakVoltage, maximumFrequency, clearanceToWithstandSteadyStatePeakVoltages);
        }
    }

    double clearance = std::max(clearanceToWithstandTransientOvervoltages, clearanceToWithstandSteadyStatePeakVoltages);

    if (altitude > lowerAltitudeLimit) {
        clearance *= get_clearance_altitude_factor_correction(altitude);
    }

    return clearance;
}

double InsulationIEC60664Model::calculate_creepage_distance(Inputs& inputs, bool includeClearance) {
    auto wiringTechnology = inputs.get_design_requirements().get_wiring_technology();
    auto pollutionDegree = inputs.get_pollution_degree();
    auto cti = inputs.get_cti();
    auto insulationType = inputs.get_insulation_type();
    double maximumFrequency = inputs.get_maximum_frequency();
    double maximumVoltageRms = inputs.get_maximum_voltage_rms();
    double ratedVoltage = inputs.get_maximum_voltage_rms();
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    double ratedInsulationVoltage = get_rated_insulation_voltage(mainSupplyVoltage);

    double voltageRms = std::max(maximumVoltageRms, std::max(ratedVoltage, ratedInsulationVoltage));

    double creepageDistance;
    auto creepageDistancePlanar = std::optional<double>{std::nullopt};
    if (wiringTechnology == WiringTechnology::PRINTED) {
        creepageDistancePlanar = get_creepage_distance_planar(pollutionDegree, cti, voltageRms);
        if (creepageDistancePlanar) {
            creepageDistance = creepageDistancePlanar.value();
        }
    }

    if (wiringTechnology == WiringTechnology::WOUND || !creepageDistancePlanar) {
        creepageDistance = get_creepage_distance(pollutionDegree, cti, voltageRms);
        if (maximumFrequency > iec60664Part1MaximumFrequency) {
            double maximumVoltagePeak = inputs.get_maximum_voltage_peak();
            double creepageDistanceOver30kHz = get_creepage_distance_over_30kHz(maximumVoltagePeak, maximumFrequency);
            switch (pollutionDegree) {
                case PollutionDegree::PD1:
                    break;
                case PollutionDegree::PD2:
                    creepageDistanceOver30kHz *= 1.2;  // According to table 2 of IEC 60664-4
                    break;
                case PollutionDegree::PD3:
                    creepageDistanceOver30kHz *= 1.4;  // According to table 2 of IEC 60664-4
                    break;
            }
            creepageDistance = std::max(creepageDistance, creepageDistanceOver30kHz);
        }
    }

    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        creepageDistance *= 2;
    }


    bool allowSmallerCreepageDistanceThanClearance = false;
    if (pollutionDegree == PollutionDegree::PD1 || pollutionDegree == PollutionDegree::PD2) {
        auto overvoltageCategory = inputs.get_overvoltage_category();
        auto ratedImpulseWithstandVoltage = get_rated_impulse_withstand_voltage(overvoltageCategory, ratedVoltage, insulationType);
        auto clearanceToWithstandTransientOvervoltages = get_clearance_table_f2(pollutionDegree, ratedImpulseWithstandVoltage);
        if (clearanceToWithstandTransientOvervoltages < creepageDistance) {
            allowSmallerCreepageDistanceThanClearance = true;
        }
    }

    if (!allowSmallerCreepageDistanceThanClearance && includeClearance) {
        creepageDistance = std::max(creepageDistance, calculate_clearance(inputs));
    }

    return roundFloat(creepageDistance, 5);
}

double InsulationIEC62368Model::get_working_voltage(Inputs& inputs) {
    return inputs.get_maximum_voltage_peak();
}

double InsulationIEC62368Model::get_working_voltage_rms(Inputs& inputs) {
    return inputs.get_maximum_voltage_rms();
}

double InsulationIEC62368Model::get_required_withstand_voltage(Inputs& inputs) {
    return get_working_voltage(inputs);
}

double InsulationIEC62368Model::get_voltage_due_to_temporary_overvoltages_procedure_1(double supplyVoltage){
    double voltageDueToTemporaryWithstandOvervoltages = supplyVoltage + 1200;
    if (supplyVoltage <= 250) {
        return std::max(2000.0, voltageDueToTemporaryWithstandOvervoltages);
    }
    else {
        return std::max(2500.0, voltageDueToTemporaryWithstandOvervoltages);
    }
}

double InsulationIEC62368Model::get_voltage_due_to_transient_overvoltages(double requiredWithstandVoltage, IsolationClass insulationType){
    std::vector<std::pair<double, double>> table;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        table = table25["Reinforced"];
    }
    else {
        table = table25["Basic"];
    }
    return linear_table_interpolation(table, requiredWithstandVoltage);
}

double InsulationIEC62368Model::get_voltage_due_to_recurring_peak_voltages(double workingVoltage, IsolationClass insulationType){
    std::vector<std::pair<double, double>> table;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        table = table26["Reinforced"];
    }
    else {
        table = table26["Basic"];
    }
    return linear_table_interpolation(table, workingVoltage);
}

double InsulationIEC62368Model::get_voltage_due_to_temporary_overvoltages(double supplyVoltageRms, IsolationClass insulationType){
    std::vector<std::pair<double, double>> table;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        table = table27["Reinforced"];
    }
    else {
        table = table27["Basic"];
    }
    for (auto& voltagePair : table) {
        if (supplyVoltageRms < voltagePair.first) {
            return voltagePair.second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 62368-1 in table 27: " + std::to_string(supplyVoltageRms));
}

double InsulationIEC62368Model::get_reduction_factor_per_material(std::string material, double frequency){
    double previousStandardFrequency = iec62368LowerFrequency;
    for (auto const& [standardFrequency, reductionFactor] : table22[material]) {
        if (frequency >= previousStandardFrequency && frequency <= standardFrequency) {
            return reductionFactor;
        }
        previousStandardFrequency = standardFrequency;
    }
    throw std::invalid_argument("Too much frequency for IEC 62368-1 in table 22: " + std::to_string(frequency));
}

double InsulationIEC62368Model::get_clearance_table_10(double supplyVoltagePeak, IsolationClass insulationType, PollutionDegree pollutionDegree){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    std::vector<std::pair<double, double>> table;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        table = table10["Reinforced"][pollutionDegreeString];
    }
    else {
        table = table10["Basic"][pollutionDegreeString];
    }

    double result = linear_table_interpolation(table, supplyVoltagePeak);

    if (result < 0.005) {
        return ceilFloat(result, 5);
    }
    else {
        return ceilFloat(result, 4);
    }
}

double InsulationIEC62368Model::get_clearance_table_14(double supplyVoltagePeak, IsolationClass insulationType, PollutionDegree pollutionDegree){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    std::vector<std::pair<double, double>> table;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        table = table14["Reinforced"][pollutionDegreeString];
    }
    else {
        table = table14["Basic"][pollutionDegreeString];
    }

    double result = linear_table_interpolation(table, supplyVoltagePeak);
    
    if (result < 0.005) {
        return ceilFloat(result, 5);
    }
    else {
        return ceilFloat(result, 4);
    }
}

double InsulationIEC62368Model::get_clearance_table_11(double supplyVoltagePeak, IsolationClass insulationType, PollutionDegree pollutionDegree){
    std::vector<std::pair<double, double>> table;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        table = table11["Reinforced"];
    }
    else {
        table = table11["Basic"];
    }

    double valuePollutionDegree2 = linear_table_interpolation(table, supplyVoltagePeak);
    double result;
    if (pollutionDegree == PollutionDegree::PD1) {
        result = valuePollutionDegree2 * 0.8;
    }
    else if (pollutionDegree == PollutionDegree::PD3) {
        result = valuePollutionDegree2 * 1.4;
    }
    else {
        result = valuePollutionDegree2;
    }

    if (result < 0.005) {
        return ceilFloat(result, 5);
    }
    else {
        return ceilFloat(result, 4);
    }
}

double InsulationIEC62368Model::get_distance_table_G13(double workingVoltage, IsolationClass insulationType){
    std::vector<std::pair<double, double>> table;
    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        table = tableG13["Reinforced"];
    }
    else {
        table = tableG13["Basic"];
    }

    double result = linear_table_interpolation(table, workingVoltage);
    return ceilFloat(result, 4);
}

double InsulationIEC62368Model::get_creepage_distance_table_17(double voltageRms, IsolationClass insulationType, PollutionDegree pollutionDegree, Cti cti){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    std::string ctiString = to_string(cti);
    std::vector<std::pair<double, double>> table = table17[pollutionDegreeString][ctiString];

    double valueBasic = linear_table_interpolation(table, voltageRms);

    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        return ceilFloat(valueBasic * 2, 4);
    }
    else {
        return ceilFloat(valueBasic, 4);
    }
}

double InsulationIEC62368Model::get_creepage_distance_table_18(double voltageRms, double frequency, PollutionDegree pollutionDegree, IsolationClass insulationType){
    double previousStandardFrequency = iec62368LowerFrequency;
    double valuePollutionDegree1 = DBL_MAX;
    for (auto const& [standardFrequencyString, voltageList] : table18)
    {
        double standardFrequency = standardFrequencyString;
        if ((frequency >= previousStandardFrequency && frequency <= standardFrequency) || standardFrequency == 400000) {
            valuePollutionDegree1 = linear_table_interpolation(voltageList, voltageRms);
            break;
        }
        previousStandardFrequency = standardFrequency;
    }
    if (valuePollutionDegree1 == DBL_MAX) {
        throw std::invalid_argument("Too much frequency for IEC 62368-1 in table 18: " + std::to_string(frequency));
    }

    double result;
    if (pollutionDegree == PollutionDegree::PD1) {
        result = valuePollutionDegree1;
    }
    else if (pollutionDegree == PollutionDegree::PD2) {
        result = valuePollutionDegree1 * 1.2;
    }
    else {
        result = valuePollutionDegree1 * 1.4;
    }

    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        return ceilFloat(2 * result, 5);
    }
    else {
        return ceilFloat(result, 5);
    }
}

double InsulationIEC62368Model::get_altitude_factor(double altitude){
    // Table 16 starts at 2000 m with factor 1.0; linear_table_interpolation extrapolates
    // BELOW the first row, so declaring altitude < 2000 m silently REDUCED the clearance
    // (0.72x at sea level) — the unsafe direction. The 60664/61558 siblings guard with
    // altitude > lowerAltitudeLimit; clamp to >= 1.0 here for the same effect.
    double result = std::max(1.0, linear_table_interpolation(table16, altitude));
    return ceilFloat(result, 5);
}

double InsulationIEC62368Model::get_mains_transient_voltage(double supplyVoltagePeak, OvervoltageCategory overvoltageCategory){
    std::string overvoltageCategoryString = to_string(overvoltageCategory);
    auto table = table12[overvoltageCategoryString];
    for (size_t voltagesIndex = 0; voltagesIndex < table.size(); voltagesIndex++) {
        if (supplyVoltagePeak <= table[voltagesIndex].first) {
            return table[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 62368-1 in table 12: " + std::to_string(supplyVoltagePeak));
}

double InsulationIEC62368Model::get_es2_voltage_limit(double frequency){
    if (frequency < 1) {
        return 120;
    }
    else if (frequency < 1000) {
        return 50;
    }
    else if (frequency < 100000) {
        return 50 + 0.9 * (frequency / 1000);
    }
    else {
        return 140;
    }
}

double InsulationIEC62368Model::calculate_withstand_voltage(Inputs& inputs) {
    // double maximumFrequency = inputs.get_maximum_frequency();
    double workingVoltage = get_working_voltage(inputs);
    double requiredWithstandVoltage = get_required_withstand_voltage(inputs);
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    auto insulationType = inputs.get_insulation_type();

    // For when getting the breakdown voltage of a material, we need to apply this reduction factor
    // if (maximumFrequency > iec62368LowerFrequency) {
    //     auto reductionFactor = get_reduction_factor_per_material("Other thin foil materials", maximumFrequency);
    //     if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
    //         materialBreakDownVoltage = 1.2 * 2 * materialBreakDownVoltage / reductionFactor;
    //     }
    //     else {
    //         materialBreakDownVoltage = 1.2 * materialBreakDownVoltage / reductionFactor;
    //     }
    // }

    double voltageDueToTransientOvervoltages = get_voltage_due_to_transient_overvoltages(workingVoltage, insulationType);
    double voltageDueToRecurringPeakVoltages = get_voltage_due_to_recurring_peak_voltages(requiredWithstandVoltage, insulationType);
    double voltageDueToTemporaryOvervoltages = get_voltage_due_to_temporary_overvoltages(mainSupplyVoltage, insulationType);


    return std::max(voltageDueToTransientOvervoltages, std::max(voltageDueToRecurringPeakVoltages, voltageDueToTemporaryOvervoltages));
}

double InsulationIEC62368Model::calculate_distance_through_insulation(Inputs& inputs) {
    double maximumFrequency = inputs.get_maximum_frequency();
    double es2VoltageLimit = get_es2_voltage_limit(maximumFrequency);
    // ABT #1269: THE VOLTAGE THIS INSULATION SEPARATES, not the winding's own excitation.
    // get_working_voltage_rms returns the design's maximum winding voltage; for a MAINS-SUPPLIED
    // part the safeguard being sized stands between the mains and the secondary, so the voltage
    // across it is at least the mains supply. Comparing only the winding voltage let a mains
    // flyback (250 V mains, 123.1 V rms windings at 85 kHz, ES2 limit 126.5 V there) read as an
    // ES2 source and return NO distance through insulation for REINFORCED insulation, where
    // 5.4.4.2 asks for 0,4 mm. The ES2 gate itself is right -- below ES2 there is no hazardous
    // source to separate -- it was being handed the wrong voltage.
    double workingVoltageRms = working_voltage_across_barrier(inputs);
    auto insulationType = inputs.get_insulation_type();

    if (workingVoltageRms <= es2VoltageLimit) {
        return 0;
    }
    else {
        if (insulationType == IsolationClass::FUNCTIONAL || insulationType == IsolationClass::BASIC) {
            return 0;
        }
        else {
            return 0.0004;
        }
    }
}

double InsulationIEC62368Model::calculate_clearance(Inputs& inputs) {
    auto wiringTechnology = inputs.get_design_requirements().get_wiring_technology();
    auto pollutionDegree = inputs.get_pollution_degree();
    auto overvoltageCategory = inputs.get_overvoltage_category();
    double maximumFrequency = inputs.get_maximum_frequency();
    double voltagePeak = inputs.get_maximum_voltage_peak();
    double workingVoltage = get_working_voltage(inputs);
    double requiredWithstandVoltage = get_required_withstand_voltage(inputs);
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    double voltageDueToTemporaryOvervoltages = get_voltage_due_to_temporary_overvoltages_procedure_1(mainSupplyVoltage);
    double voltageProcedure1 = std::max(voltagePeak, std::max(workingVoltage, voltageDueToTemporaryOvervoltages));
    auto altitude = resolve_dimensional_values(inputs.get_altitude(), DimensionalValues::MAXIMUM);
    auto insulationType = inputs.get_insulation_type();

    if (wiringTechnology == WiringTechnology::PRINTED) {
        return get_distance_table_G13(voltagePeak, insulationType);
    }

    double clearanceProcedure1;
    double clearanceProcedure2;
    if (maximumFrequency <= iec62368LowerFrequency) {
        clearanceProcedure1 = get_clearance_table_10(voltageProcedure1, insulationType, pollutionDegree);
    }
    else {
        clearanceProcedure1 = get_clearance_table_11(voltagePeak, insulationType, pollutionDegree);
    }
    double mainsTransientVoltage = get_mains_transient_voltage(mainSupplyVoltage, overvoltageCategory);
    clearanceProcedure2 = get_clearance_table_14(std::max(requiredWithstandVoltage, mainsTransientVoltage), insulationType, pollutionDegree);

    double altitudeFactor = get_altitude_factor(altitude);

    return ceilFloat(altitudeFactor * std::max(clearanceProcedure1, clearanceProcedure2), 5);
    // TODO: remove distance if FIW complies with conditions in table G.4
}

double InsulationIEC62368Model::calculate_creepage_distance(Inputs& inputs, bool includeClearance) {
    auto wiringTechnology = inputs.get_design_requirements().get_wiring_technology();
    double voltagePeak = inputs.get_maximum_voltage_peak();
    double workingVoltageRms = get_working_voltage_rms(inputs);
    auto cti = inputs.get_cti();
    auto pollutionDegree = inputs.get_pollution_degree();
    double maximumFrequency = inputs.get_maximum_frequency();
    auto insulationType = inputs.get_insulation_type();

    if (wiringTechnology == WiringTechnology::PRINTED) {
        return get_distance_table_G13(voltagePeak, insulationType);
    }

    double creepageDistance = DBL_MAX;

    if (maximumFrequency <= iec62368LowerFrequency) {
        creepageDistance = get_creepage_distance_table_17(workingVoltageRms, insulationType, pollutionDegree, cti);
    }
    else {
        creepageDistance = std::max(get_creepage_distance_table_17(workingVoltageRms, insulationType, pollutionDegree, cti),
                        get_creepage_distance_table_18(workingVoltageRms, maximumFrequency, pollutionDegree, insulationType));
    }

    if (includeClearance) {
        creepageDistance = std::max(creepageDistance, calculate_clearance(inputs));
    }

    return creepageDistance;

    // TODO: remove distance if FIW complies with conditions in table G.4
}

double InsulationIEC61558Model::get_working_voltage_peak(Inputs& inputs) {
    return inputs.get_maximum_voltage_peak();
}

double InsulationIEC61558Model::get_working_voltage_rms(Inputs& inputs) {
    return inputs.get_maximum_voltage_rms();
}

double InsulationIEC61558Model::get_withstand_voltage_table_14(OvervoltageCategory overvoltageCategory, IsolationClass insulationType, double workingVoltage){
    std::string overvoltageCategoryString = to_string(overvoltageCategory);
    std::string insulationTypeString = to_string(insulationType);
    std::vector<std::pair<double, double>> table = table14[overvoltageCategoryString][insulationTypeString];

    return linear_table_interpolation(table, workingVoltage);
}

double InsulationIEC61558Model::get_clearance_table_20(OvervoltageCategory overvoltageCategory, PollutionDegree pollutionDegree, IsolationClass insulationType, double workingVoltage){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    std::string overvoltageCategoryString = to_string(overvoltageCategory);
    std::string insulationTypeString = to_string(insulationType);
    std::vector<std::pair<double, double>> table = table20[overvoltageCategoryString][insulationTypeString][pollutionDegreeString];

    if (workingVoltage < iec61558MinimumWorkingVoltage || pollutionDegree == PollutionDegree::PD1 || insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }

    for (size_t voltagesIndex = 0; voltagesIndex < table.size(); voltagesIndex++) {
        if (workingVoltage <= table[voltagesIndex].first) {
            return table[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 61558-1: " + std::to_string(workingVoltage));
}

double InsulationIEC61558Model::get_creepage_distance_table_21(Cti cti, PollutionDegree pollutionDegree, IsolationClass insulationType, double workingVoltage){
    std::string pollutionDegreeString = to_string(pollutionDegree);
    std::string ctiString = to_string(cti);
    std::string insulationTypeString = to_string(insulationType);
    std::vector<std::pair<double, double>> table = table21[ctiString][insulationTypeString][pollutionDegreeString];

    if (workingVoltage < iec61558MinimumWorkingVoltage || insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }

    double creepageDistance = linear_table_interpolation(table, workingVoltage);

    return creepageDistance;
}

double InsulationIEC61558Model::get_distance_through_insulation_table_22(IsolationClass insulationType, double workingVoltage, bool usingThinLayers){
    std::string insulationTypeString = to_string(insulationType);
    std::vector<std::pair<double, double>> table;
    if (workingVoltage < iec61558MinimumWorkingVoltage || insulationType == IsolationClass::FUNCTIONAL || insulationType == IsolationClass::BASIC) {
        return 0;
    }
    if (usingThinLayers) {
        table = table22[insulationTypeString]["ThinLayers"];
    }
    else {
        table = table22[insulationTypeString]["Solid"];
    }

    double dti = linear_table_interpolation(table, workingVoltage);
    return dti;
}

bool InsulationIEC61558Model::electric_field_strength_is_valid(double dti, double voltage) {
    if (dti == 0) {
        return false;
    }
    else if (dti < 30e-6) {
        return (voltage / dti) < 10e6;
    }
    else if (dti > 0.00075) {
        return (voltage / dti) < 2e6;
    }
    else {
        return (voltage / dti) < (0.25 / (dti * 1000) + 1.667) * 1e6;
    }
}

double InsulationIEC61558Model::calculate_distance_through_insulation_over_30kHz(double workingVoltage) {
    double dti = 0;
    while (!electric_field_strength_is_valid(dti, workingVoltage)) {
        dti += 1e-6;
    }

    return dti;
}

double InsulationIEC61558Model::calculate_clearance_over_30kHz(IsolationClass insulationType, double workingVoltage) {
    std::string insulationTypeString = to_string(insulationType);

    if (workingVoltage < iec61558MinimumWorkingVoltage || insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }

    double clearance = DBL_MAX;

    {
        std::vector<std::pair<double, double>> table;
        if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
            table = table103["Reinforced"];
        }
        else {
            table = table103["Basic"];
        }
        for (size_t voltagesIndex = 0; voltagesIndex < table.size(); voltagesIndex++) {
            if (workingVoltage <= table[voltagesIndex].first) {
                clearance = table[voltagesIndex].second;
                break;
            }
        }
    }
    {
        std::vector<std::pair<double, double>> table;
        if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
            table = table104["Reinforced"];
        }
        else {
            table = table104["Basic"];
        }
        for (size_t voltagesIndex = 0; voltagesIndex < table.size(); voltagesIndex++) {
            if (workingVoltage <= table[voltagesIndex].first) {
                clearance = std::max(clearance, table[voltagesIndex].second);
                break;
            } 
        }
    }

    if (clearance != DBL_MAX) {
        return clearance;
    }
    else {
        throw std::invalid_argument("Too much voltage for IEC 61558-1: " + std::to_string(workingVoltage));
    }
}

double InsulationIEC61558Model::calculate_creepage_distance_over_30kHz(IsolationClass insulationType, PollutionDegree pollutionDegree, double frequency, double workingVoltage) {
    std::map<double, std::vector<std::pair<double, double>>> table;

    if (workingVoltage < iec61558MinimumWorkingVoltage || insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }

    if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        switch (pollutionDegree) {
            case PollutionDegree::PD1:
                table = table108;
                break;
            case PollutionDegree::PD2:
                table = table109;
                break;
            case PollutionDegree::PD3:
                table = table110;
                break;
        }
    }
    else {
        switch (pollutionDegree) {
            case PollutionDegree::PD1:
                table = table105;
                break;
            case PollutionDegree::PD2:
                table = table106;
                break;
            case PollutionDegree::PD3:
                table = table107;
                break;
        }
    }

    // IEC 61558-1 high-frequency tables (105-110) cover up to ~3 MHz.
    // Above that, the standard provides no guidance. Clamp at the table's
    // top frequency (which corresponds to the strictest creepage value)
    // rather than throwing, so the magnetic adviser remains usable for
    // topologies whose harmonics extend above 3 MHz.
    if (!table.empty()) {
        double tableMaxFrequency = table.rbegin()->first;
        if (frequency > tableMaxFrequency) {
            logEntry("Frequency " + std::to_string(frequency) + " Hz exceeds IEC 61558-1 high-f table max (" + std::to_string(tableMaxFrequency) + " Hz); clamping to table max for creepage lookup.", "InsulationIEC61558Model", 1);
            frequency = tableMaxFrequency;
        }
    }

    double previousStandardFrequency = iec61558MaximumStandardFrequency;
    std::vector<std::pair<double, double>> previousTable;
    for (auto const& [standardFrequency, voltageList] : table)
    {
        double topValue = DBL_MAX;
        if (frequency >= previousStandardFrequency && frequency <= standardFrequency) {
            topValue = linear_table_interpolation(voltageList, workingVoltage);
            if (previousTable.empty()) {
                return topValue;
            }
            else {
                auto bottomValue = linear_table_interpolation(previousTable, workingVoltage);
                double proportion = (frequency - previousStandardFrequency) / (standardFrequency - previousStandardFrequency);
                return std::lerp(bottomValue, topValue, proportion);
            }
        }
        previousStandardFrequency = standardFrequency;
        previousTable = voltageList;
    }
    throw std::invalid_argument("Too much frequency for IEC 60664-4: " + std::to_string(frequency));
}

double InsulationIEC61558Model::calculate_distance_through_insulation(Inputs& inputs, bool usingThinLayers) {
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    if (mainSupplyVoltage > iec61558MaximumSupplyVoltage) {
        throw std::invalid_argument("Too much supply voltage for IEC 61558-1: " + std::to_string(mainSupplyVoltage));
    }
    double workingVoltage = working_voltage_across_barrier(inputs);   // ABT #1269: mains included
    auto insulationType = inputs.get_insulation_type();

    if (insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }
    double maximumFrequency = inputs.get_maximum_frequency();
    auto distanceThroughInsulation = get_distance_through_insulation_table_22(insulationType, workingVoltage, usingThinLayers);
    if (maximumFrequency > iec61558MaximumStandardFrequency) {
        distanceThroughInsulation = std::max(distanceThroughInsulation, calculate_distance_through_insulation_over_30kHz(workingVoltage));
    }

    return ceilFloat(distanceThroughInsulation, 5);
}

double InsulationIEC61558Model::calculate_withstand_voltage(Inputs& inputs) {
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    if (mainSupplyVoltage > iec61558MaximumSupplyVoltage) {
        throw std::invalid_argument("Too much supply voltage for IEC 61558-1: " + std::to_string(mainSupplyVoltage));
    }
    auto overvoltageCategory = inputs.get_overvoltage_category();
    double workingVoltage = get_working_voltage_rms(inputs);
    auto insulationType = inputs.get_insulation_type();
    double maximumFrequency = inputs.get_maximum_frequency();

    auto withstandVoltage = get_withstand_voltage_table_14(overvoltageCategory, insulationType, workingVoltage);

    if (maximumFrequency > iec61558MaximumStandardFrequency) {
        withstandVoltage = std::max(withstandVoltage, workingVoltage + 500);
    }

    return withstandVoltage;
}

double InsulationIEC61558Model::calculate_clearance(Inputs& inputs) {
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    if (mainSupplyVoltage > iec61558MaximumSupplyVoltage) {
        throw std::invalid_argument("Too much supply voltage for IEC 61558-1: " + std::to_string(mainSupplyVoltage));
    }
    auto wiringTechnology = inputs.get_design_requirements().get_wiring_technology();
    auto overvoltageCategory = inputs.get_overvoltage_category();
    double workingVoltagePeak = get_working_voltage_peak(inputs);
    double workingVoltage = get_working_voltage_rms(inputs);
    auto altitude = resolve_dimensional_values(inputs.get_altitude(), DimensionalValues::MAXIMUM);
    auto pollutionDegree = inputs.get_pollution_degree();
    auto insulationType = inputs.get_insulation_type();
    double maximumFrequency = inputs.get_maximum_frequency();
    if (insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }

    if (wiringTechnology == WiringTechnology::PRINTED) {
        pollutionDegree = PollutionDegree::PD1;
    }

    auto clearance = get_clearance_table_20(overvoltageCategory, pollutionDegree, insulationType, workingVoltage);

    if (altitude > lowerAltitudeLimit) {
        if (_data.empty()) {
            auto insulationIEC60664Model = InsulationIEC60664Model();
            return insulationIEC60664Model.calculate_clearance(inputs);
        }
        else {
            auto insulationIEC60664Model = InsulationIEC60664Model(_data);
            return insulationIEC60664Model.calculate_clearance(inputs);
        }
    }

    if (maximumFrequency > iec61558MaximumStandardFrequency) {
        clearance = std::max(clearance, calculate_clearance_over_30kHz(insulationType, workingVoltagePeak));
    }

    return ceilFloat(clearance, 5);
}

double InsulationIEC61558Model::calculate_creepage_distance(Inputs& inputs, bool includeClearance) {
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    if (mainSupplyVoltage > iec61558MaximumSupplyVoltage) {
        throw std::invalid_argument("Too much supply voltage for IEC 61558-1: " + std::to_string(mainSupplyVoltage));
    }

    auto wiringTechnology = inputs.get_design_requirements().get_wiring_technology();
    double workingVoltage = get_working_voltage_rms(inputs);
    double workingVoltagePeak = get_working_voltage_peak(inputs);
    auto cti = inputs.get_cti();
    auto pollutionDegree = inputs.get_pollution_degree();
    auto insulationType = inputs.get_insulation_type();
    double maximumFrequency = inputs.get_maximum_frequency();
    if (insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }

    if (wiringTechnology == WiringTechnology::PRINTED) {
        pollutionDegree = PollutionDegree::PD1;
    }

    double creepageDistance = get_creepage_distance_table_21(cti, pollutionDegree, insulationType, workingVoltage);

    if (maximumFrequency > iec61558MaximumStandardFrequency) {
        creepageDistance = std::max(creepageDistance, calculate_creepage_distance_over_30kHz(insulationType, pollutionDegree, maximumFrequency, workingVoltagePeak));
    }

    if (includeClearance) {
        creepageDistance = std::max(creepageDistance, calculate_clearance(inputs));
    }

    return ceilFloat(creepageDistance, 5);
}

double InsulationIEC60335Model::get_rated_impulse_withstand_voltage(OvervoltageCategory overvoltageCategory, double ratedVoltage){
    std::string overvoltageCategoryString = to_string(overvoltageCategory);
    auto aux = table15[overvoltageCategoryString];
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (ratedVoltage <= aux[voltagesIndex].first) {
            return aux[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60335-1: " + std::to_string(ratedVoltage));
}

double InsulationIEC60335Model::get_clearance_table_16(PollutionDegree pollutionDegree, std::optional<WiringTechnology> wiringType, IsolationClass insulationType, double ratedImpulseWithstandVoltage){
    for (size_t voltagesIndex = 0; voltagesIndex < table16.size(); voltagesIndex++) {
        if (ratedImpulseWithstandVoltage <= table16[voltagesIndex].first) {
            double result = DBL_MAX;
            if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
                if (voltagesIndex < table16.size() - 1) {
                    result =  table16[voltagesIndex + 1].second;
                }
                else {
                    result =  table16[voltagesIndex].second;
                }
            }
            else {
                result =  table16[voltagesIndex].second;
            }

            if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
                if (ratedImpulseWithstandVoltage <= 800 && pollutionDegree == PollutionDegree::PD3) {
                    result = 0.0008;
                }
                if (ratedImpulseWithstandVoltage <= 500 && (pollutionDegree == PollutionDegree::PD1 || pollutionDegree == PollutionDegree::PD2) && wiringType == WiringTechnology::PRINTED){
                    result = 0.0002;
                }
            }
            else {
                if (ratedImpulseWithstandVoltage <= 1500 && pollutionDegree == PollutionDegree::PD3) {
                    result = 0.0008;
                }
                if (ratedImpulseWithstandVoltage <= 800 && (pollutionDegree == PollutionDegree::PD1 || pollutionDegree == PollutionDegree::PD2) && wiringType == WiringTechnology::PRINTED){
                    result = 0.0002;
                }
            }
            return result;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60335-1: " + std::to_string(ratedImpulseWithstandVoltage));
}

double InsulationIEC60335Model::get_distance_through_insulation_table_19(OvervoltageCategory overvoltageCategory, double ratedVoltage){
    std::string overvoltageCategoryString = to_string(overvoltageCategory);
    auto aux = table19[overvoltageCategoryString];
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (ratedVoltage <= aux[voltagesIndex].first) {
            return aux[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60335-1: " + std::to_string(ratedVoltage));
}

double InsulationIEC60335Model::get_withstand_voltage_table_7(IsolationClass insulationType, double ratedVoltage){
    // The bundled IEC_60335-1.json keys Table 7 with TitleCase ("Basic", "Supplementary",
    // "Reinforced", "Double") while to_string(IsolationClass) yields lowercase — the old
    // map[] lookup inserted an empty vector, so EVERY class always fell through to the
    // "Too much voltage" throw. Map the enum explicitly like the IEC 62368 lookups do.
    std::string insulationTypeString;
    switch (insulationType) {
        case IsolationClass::BASIC: insulationTypeString = "Basic"; break;
        case IsolationClass::SUPPLEMENTARY: insulationTypeString = "Supplementary"; break;
        case IsolationClass::REINFORCED: insulationTypeString = "Reinforced"; break;
        case IsolationClass::DOUBLE: insulationTypeString = "Double"; break;
        default:
            throw std::invalid_argument("IEC 60335-1 Table 7 does not cover insulation class: " + to_string(insulationType));
    }
    if (!table7.contains(insulationTypeString)) {
        throw std::runtime_error("IEC 60335-1 Table 7 data is missing insulation class: " + insulationTypeString);
    }
    auto aux = table7.at(insulationTypeString);
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (ratedVoltage <= aux[voltagesIndex].first) {
            return aux[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60335-1: " + std::to_string(ratedVoltage));
}

double InsulationIEC60335Model::get_withstand_voltage_formula_table_7(IsolationClass insulationType, double workingVoltage){
    if (insulationType == IsolationClass::BASIC) {
        return 1.2 * workingVoltage + 950;
    }
    else if (insulationType == IsolationClass::SUPPLEMENTARY) {
        return 1.2 * workingVoltage + 1450;
    }
    else if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
        return 2.4 * workingVoltage + 2400;
    }
    return 0;
}


double InsulationIEC60335Model::get_creepage_distance_table_17(Cti cti, PollutionDegree pollutionDegree, double workingVoltage){
    std::string ctiString = to_string(cti);
    std::string pollutionDegreeString = to_string(pollutionDegree);
    auto aux = table17[pollutionDegreeString][ctiString];
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (workingVoltage <= aux[voltagesIndex].first) {
            return aux[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60335-1 Table 17: " + std::to_string(workingVoltage));
}

double InsulationIEC60335Model::get_creepage_distance_table_18(Cti cti, PollutionDegree pollutionDegree, double workingVoltage){
    std::string ctiString = to_string(cti);
    std::string pollutionDegreeString = to_string(pollutionDegree);
    auto aux = table18[pollutionDegreeString][ctiString];
    for (size_t voltagesIndex = 0; voltagesIndex < aux.size(); voltagesIndex++) {
        if (workingVoltage <= aux[voltagesIndex].first) {
            return aux[voltagesIndex].second;
        }
    }
    throw std::invalid_argument("Too much voltage for IEC 60335-1 Table 18: " + std::to_string(workingVoltage));
}


double InsulationIEC60335Model::calculate_distance_through_insulation(Inputs& inputs) {
    auto insulationType = inputs.get_insulation_type();
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    double maximumPrimaryVoltageRms = inputs.get_maximum_voltage_rms(0);
    auto ratedVoltage = std::max(mainSupplyVoltage, maximumPrimaryVoltageRms);
    auto overvoltageCategory = inputs.get_overvoltage_category();

    if (overvoltageCategory == OvervoltageCategory::IV) {
        throw std::invalid_argument("Overvoltage Category IV not supported in standard IEC 60335-1");
    }

    double dti = 0;
    if (insulationType == IsolationClass::REINFORCED) {
        dti = std::max(0.002, get_distance_through_insulation_table_19(overvoltageCategory, ratedVoltage));
    }
    else if (insulationType == IsolationClass::SUPPLEMENTARY || insulationType == IsolationClass::DOUBLE) {
        dti = 0.001;
    }
 
    return dti;
}

double InsulationIEC60335Model::calculate_withstand_voltage(Inputs& inputs) {
    auto insulationType = inputs.get_insulation_type();
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    double maximumPrimaryVoltageRms = inputs.get_maximum_voltage_rms(0);
    double maximumVoltagePeak = inputs.get_maximum_voltage_peak();
    auto ratedVoltage = std::max(mainSupplyVoltage, maximumPrimaryVoltageRms);

    if (insulationType == IsolationClass::FUNCTIONAL) {
        return 0;
    }
    else {
        double withstandVoltage = get_withstand_voltage_table_7(insulationType, ratedVoltage);
        withstandVoltage = std::max(withstandVoltage, get_withstand_voltage_formula_table_7(insulationType, maximumVoltagePeak));
        return withstandVoltage;
    }
}

double InsulationIEC60335Model::calculate_clearance(Inputs& inputs) {
    // Keep the optional: siblings (60664/61558/62368) compare it directly; .value()
    // here crashed with bad_optional_access when wiringTechnology was null.
    auto wiringTechnology = inputs.get_design_requirements().get_wiring_technology();
    auto pollutionDegree = inputs.get_pollution_degree();
    double mainSupplyVoltage = resolve_dimensional_values(inputs.get_main_supply_voltage());
    double maximumPrimaryVoltageRms = inputs.get_maximum_voltage_rms(0);
    double maximumVoltageRms = inputs.get_maximum_voltage_rms();
    double maximumFrequency = inputs.get_maximum_frequency();
    auto altitude = resolve_dimensional_values(inputs.get_altitude(), DimensionalValues::MAXIMUM);
    auto ratedVoltage = std::max(mainSupplyVoltage, maximumPrimaryVoltageRms);
    auto overvoltageCategory = inputs.get_overvoltage_category();
    auto insulationType = inputs.get_insulation_type();

    if (overvoltageCategory == OvervoltageCategory::IV) {
        throw std::invalid_argument("Overvoltage Category IV not supported in standard IEC 60335-1");
    }

    double ratedImpulseWithstandVoltage = get_rated_impulse_withstand_voltage(overvoltageCategory, ratedVoltage);

    double clearance = get_clearance_table_16(pollutionDegree, wiringTechnology, insulationType, ratedImpulseWithstandVoltage);

    if (maximumVoltageRms > maximumPrimaryVoltageRms || // Boost case
        altitude > lowerAltitudeLimit ||
        maximumFrequency > ieC60335MaximumStandardFrequency) {
        double clearanceIEC60664 = DBL_MAX;
        if (_data.empty()) {
            auto insulationIEC60664Model = InsulationIEC60664Model();
            clearanceIEC60664 = insulationIEC60664Model.calculate_clearance(inputs);
        }
        else {
            auto insulationIEC60664Model = InsulationIEC60664Model(_data);
            clearanceIEC60664 = insulationIEC60664Model.calculate_clearance(inputs);
        }
        clearance = std::max(clearance, clearanceIEC60664);
    }

    return clearance;
}

double InsulationIEC60335Model::calculate_creepage_distance(Inputs& inputs, bool includeClearance) {
    auto pollutionDegree = inputs.get_pollution_degree();
    double maximumPrimaryVoltagePeak = inputs.get_maximum_voltage_peak(0);
    double maximumFrequency = inputs.get_maximum_frequency();
    auto cti = inputs.get_cti();
    auto insulationType = inputs.get_insulation_type();

    double creepageDistance = DBL_MAX;

    if (maximumFrequency <= ieC60335MaximumStandardFrequency) {
        if (insulationType == IsolationClass::FUNCTIONAL) {
            creepageDistance = get_creepage_distance_table_18(cti, pollutionDegree, maximumPrimaryVoltagePeak);
        }
        else {
            creepageDistance = get_creepage_distance_table_17(cti, pollutionDegree, maximumPrimaryVoltagePeak);
            if (insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE) {
                creepageDistance *= 2;
            }
        }
    }
    else {
        double creepageDistanceIEC60664 = DBL_MAX;
        if (_data.empty()) {
            auto insulationIEC60664Model = InsulationIEC60664Model();
            creepageDistanceIEC60664 = insulationIEC60664Model.calculate_creepage_distance(inputs);
        }
        else {
            auto insulationIEC60664Model = InsulationIEC60664Model(_data);
            creepageDistanceIEC60664 = insulationIEC60664Model.calculate_creepage_distance(inputs);
        }
        creepageDistance = creepageDistanceIEC60664;
    }

    if (includeClearance) {
        creepageDistance = std::max(creepageDistance, calculate_clearance(inputs));
    }

    return roundFloat(creepageDistance, 5);
}

IsolationClass InsulationCoordinator::insulation_class_for_margin(Inputs& inputs) {
    if (!inputs.get_design_requirements().get_insulation()) {
        return IsolationClass::FUNCTIONAL;
    }
    return inputs.get_insulation_type();
}

bool InsulationCoordinator::needs_margin(std::vector<WireSolidInsulationRequirements> combinationSolidInsulationRequirementsForWires, std::vector<size_t> pattern, size_t repetitions, IsolationClass insulationClass) {
    for(size_t index = 0; index < pattern.size(); ++index) {
        size_t leftIndex = pattern[index];
        size_t rightIndex;
        if (index == pattern.size() - 1) {
            if (repetitions == 0) {
                break;
            }
            else {
                rightIndex = pattern[0];
            }
        }
        else {
            rightIndex = pattern[index + 1];
        }
        int64_t numberLayers = 0;
        int64_t numberGrades = 0;
        if (combinationSolidInsulationRequirementsForWires[leftIndex].get_minimum_grade()) {
            numberGrades += combinationSolidInsulationRequirementsForWires[leftIndex].get_minimum_grade().value();
        }
        if (combinationSolidInsulationRequirementsForWires[leftIndex].get_minimum_number_layers()) {
            numberLayers += combinationSolidInsulationRequirementsForWires[leftIndex].get_minimum_number_layers().value();
        }
        if (combinationSolidInsulationRequirementsForWires[rightIndex].get_minimum_grade()) {
            numberGrades += combinationSolidInsulationRequirementsForWires[rightIndex].get_minimum_grade().value();
        }
        if (combinationSolidInsulationRequirementsForWires[rightIndex].get_minimum_number_layers()) {
            numberLayers += combinationSolidInsulationRequirementsForWires[rightIndex].get_minimum_number_layers().value();
        }

        if (numberLayers >= 3 || numberGrades >= 4) {
            // Reinforced-level solid insulation between these two windings.
            continue;
        }

        // A wire whose requirement carries a breakdown voltage was asked to hold the withstand
        // voltage in its own insulation (get_requirements_for_basic / _for_reinforced; the
        // functional requirement asks for none). get_solid_insulation_requirements_for_wires
        // builds, for BASIC and SUPPLEMENTARY insulation, one combination per isolation side in
        // which only the OTHER side's wires carry it: that one rated wire IS the insulation,
        // which is the point of those combinations. Judged only by the reinforced rule above,
        // they always "needed" margin tape as well, so on a small bobbin (EQ 26/19/7 at 400 V
        // mains, basic: 2.8 mm of margin at each end of a 5.65 mm window) every combination
        // lost its whole section height and the coil adviser found no coil at all.
        const bool leftRated = combinationSolidInsulationRequirementsForWires[leftIndex].get_minimum_breakdown_voltage() > 0;
        const bool rightRated = combinationSolidInsulationRequirementsForWires[rightIndex].get_minimum_breakdown_voltage() > 0;
        if ((insulationClass == IsolationClass::BASIC || insulationClass == IsolationClass::SUPPLEMENTARY) && (leftRated || rightRated)) {
            continue;
        }
        // DOUBLE is basic plus supplementary: two rated wires, one of each part.
        if (insulationClass == IsolationClass::DOUBLE && leftRated && rightRated) {
            continue;
        }
        return true;
    }
    return false;
}

WireSolidInsulationRequirements get_requirements_for_functional() {
    WireSolidInsulationRequirements wireSolidInsulationRequirements;
    wireSolidInsulationRequirements.set_minimum_grade(1);
    wireSolidInsulationRequirements.set_minimum_number_layers(1);
    wireSolidInsulationRequirements.set_minimum_breakdown_voltage(0);
    return wireSolidInsulationRequirements;
}

WireSolidInsulationRequirements get_requirements_for_basic(double withstandVoltage, bool canFullyInsulatedWireBeUsed) {
    WireSolidInsulationRequirements wireSolidInsulationRequirements;
    if (canFullyInsulatedWireBeUsed) {
        wireSolidInsulationRequirements.set_minimum_grade(3);
    }
    wireSolidInsulationRequirements.set_minimum_number_layers(1);
    wireSolidInsulationRequirements.set_minimum_breakdown_voltage(withstandVoltage);
    return wireSolidInsulationRequirements;
}

WireSolidInsulationRequirements get_requirements_for_reinforced(double withstandVoltage, bool canFullyInsulatedWireBeUsed) {
    WireSolidInsulationRequirements wireSolidInsulationRequirements;
    if (canFullyInsulatedWireBeUsed) {
        wireSolidInsulationRequirements.set_minimum_grade(3);
    }
    wireSolidInsulationRequirements.set_minimum_number_layers(3);
    wireSolidInsulationRequirements.set_minimum_breakdown_voltage(withstandVoltage);
    return wireSolidInsulationRequirements;
}

std::vector<std::vector<WireSolidInsulationRequirements>> remove_combination_that_need_margin(std::vector<std::vector<WireSolidInsulationRequirements>> combinationsSolidInsulationRequirementsForWires, std::vector<size_t> pattern, size_t repetitions, IsolationClass insulationClass) {
    std::vector<std::vector<WireSolidInsulationRequirements>> combinationsSolidInsulationRequirementsForWiresWithoutMargin;
    for (auto combinationSolidInsulationRequirementsForWires : combinationsSolidInsulationRequirementsForWires) {
        bool needsMargin = InsulationCoordinator::needs_margin(combinationSolidInsulationRequirementsForWires, pattern, repetitions, insulationClass);
        if (!needsMargin) {
            combinationsSolidInsulationRequirementsForWiresWithoutMargin.push_back(combinationSolidInsulationRequirementsForWires);
        }
    }
    return combinationsSolidInsulationRequirementsForWiresWithoutMargin;
}

std::vector<std::vector<WireSolidInsulationRequirements>> InsulationCoordinator::get_solid_insulation_requirements_for_wires(Inputs& inputs, std::vector<size_t> pattern, size_t repetitions) {

    auto isolationSidesRequired = inputs.get_isolation_sides_used();
    size_t numberWindings = inputs.get_design_requirements().get_turns_ratios().size() + 1;
    std::vector<std::vector<WireSolidInsulationRequirements>> combinationsSolidInsulationRequirementsForWires;

    if (!inputs.has_insulation_coordination_requirements()) {
        std::vector<WireSolidInsulationRequirements> solidInsulationForWires;
        for(size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            solidInsulationForWires.push_back(get_requirements_for_functional());
        }
        combinationsSolidInsulationRequirementsForWires.push_back(solidInsulationForWires);
    }
    else {
        auto withstandVoltage = InsulationCoordinator().calculate_withstand_voltage(inputs);
        auto insulationType = inputs.get_insulation_type();
        bool canFullyInsulatedWireBeUsed = InsulationCoordinator::can_fully_insulated_wire_be_used(inputs);
        auto isolationSidePerWinding = inputs.get_design_requirements().get_isolation_sides().value();
        bool allowMarginTape = settings.get_coil_allow_margin_tape();

        // If we don't want margin tape we have to increase to insulation type to DOUBLE:
        if ((insulationType == IsolationClass::BASIC || insulationType == IsolationClass::SUPPLEMENTARY)) {
            if (!allowMarginTape) {
                insulationType = IsolationClass::DOUBLE;
            }
        }

        // Unless we cannot use margin tape, we always add the option of the wires not complying with anything
        if (allowMarginTape) {
            std::vector<WireSolidInsulationRequirements> solidInsulationForWires;
            for(size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                solidInsulationForWires.push_back(get_requirements_for_functional());
            }
            combinationsSolidInsulationRequirementsForWires.push_back(solidInsulationForWires);
        }

        if (insulationType != IsolationClass::FUNCTIONAL) {

            if ((insulationType == IsolationClass::REINFORCED || insulationType == IsolationClass::DOUBLE)) {
                // Reinforced or single winding inductors must have all the isolation needed in one later or coating
                for (auto isolationSideToRemoveInsulation : isolationSidesRequired) {
                    std::vector<WireSolidInsulationRequirements> solidInsulationForWires;
                    for (auto isolationSidePerWinding : isolationSidePerWinding) {
                        if (isolationSidePerWinding == isolationSideToRemoveInsulation) {
                            solidInsulationForWires.push_back(get_requirements_for_functional());
                        }
                        else {
                            solidInsulationForWires.push_back(get_requirements_for_reinforced(withstandVoltage, canFullyInsulatedWireBeUsed));
                        }
                    }
                    combinationsSolidInsulationRequirementsForWires.push_back(solidInsulationForWires);
                }
            }

            if (insulationType != IsolationClass::REINFORCED) {
                // If insulation is Double, we need to get the withstand voltage for basic, not double
                if (insulationType == IsolationClass::DOUBLE) {
                    auto insulation = inputs.get_mutable_design_requirements().get_insulation().value();
                    insulation.set_insulation_type(IsolationClass::BASIC);
                    inputs.get_mutable_design_requirements().set_insulation(insulation);
                    withstandVoltage = InsulationCoordinator().calculate_withstand_voltage(inputs);
                    // Restore the caller's insulation type (DOUBLE) so the mutation does not leak
                    insulation.set_insulation_type(IsolationClass::DOUBLE);
                    inputs.get_mutable_design_requirements().set_insulation(insulation);
                }

                if (insulationType == IsolationClass::DOUBLE || isolationSidesRequired.size() == 1) {
                    // Additionally, Double can be composed of several steps or parts, as long as each reachs Basic and Supplementary insulation.

                    std::vector<WireSolidInsulationRequirements> solidInsulationForWires;
                    for (size_t i = 0; i < isolationSidePerWinding.size(); ++i) {
                        solidInsulationForWires.push_back(get_requirements_for_basic(withstandVoltage, canFullyInsulatedWireBeUsed));
                    }
                    combinationsSolidInsulationRequirementsForWires.push_back(solidInsulationForWires);
                }

                if (isolationSidesRequired.size() > 1) {
                    for (auto isolationSideToRemoveInsulation : isolationSidesRequired) {
                        std::vector<WireSolidInsulationRequirements> solidInsulationForWires;
                        for (auto isolationSidePerWinding : isolationSidePerWinding) {
                            if (isolationSidePerWinding == isolationSideToRemoveInsulation) {
                                solidInsulationForWires.push_back(get_requirements_for_functional());
                            }
                            else {
                                solidInsulationForWires.push_back(get_requirements_for_basic(withstandVoltage, canFullyInsulatedWireBeUsed));
                            }
                        }
                        combinationsSolidInsulationRequirementsForWires.push_back(solidInsulationForWires);
                    }
                }
            }
        } 

        if (!allowMarginTape) {
            // insulationType here is the class the combinations were generated for (BASIC and
            // SUPPLEMENTARY were raised to DOUBLE above when margin tape is not allowed).
            combinationsSolidInsulationRequirementsForWires = remove_combination_that_need_margin(combinationsSolidInsulationRequirementsForWires, pattern, repetitions, insulationType);
        }
    }

    return combinationsSolidInsulationRequirementsForWires;
}


} // namespace OpenMagnetics
