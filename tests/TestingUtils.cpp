#include "support/Settings.h"
#include "TestingUtils.h"
#include "physical_models/MagnetizingInductance.h"
#include "constructive_models/Bobbin.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <numbers>

using namespace MAS;
using namespace OpenMagnetics;

bool verboseTests = false;


namespace OpenMagneticsTesting {


OpenMagnetics::Coil get_quick_coil(std::vector<int64_t> numberTurns,
                                                std::vector<int64_t> numberParallels,
                                                std::string shapeName,
                                                uint8_t interleavingLevel,
                                                WindingOrientation windingOrientation,
                                                WindingOrientation layersOrientation,
                                                CoilAlignment turnsAlignment,
                                                CoilAlignment sectionsAlignment,
                                                std::vector<OpenMagnetics::Wire> wires,
                                                bool useBobbin,
                                                int numberStacks){
    json coilJson;
    coilJson["functionalDescription"] = json::array();

    auto core = get_quick_core(shapeName, json::parse("[]"), numberStacks, "Dummy");
    bool auxUseBobbin = useBobbin;
    if (core.get_shape_family() == CoreShapeFamily::T) {
        auxUseBobbin = false;
    }
    auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, !auxUseBobbin);
    json bobbinJson;
    to_json(bobbinJson, bobbin);

    coilJson["bobbin"] = bobbinJson;

    for (size_t i = 0; i < numberTurns.size(); ++i){
        json isolationSideJson;
        to_json(isolationSideJson, get_isolation_side_from_index(i));
        json individualcoilJson;
        individualcoilJson["name"] = "winding " + std::to_string(i);
        individualcoilJson["numberTurns"] = numberTurns[i];
        individualcoilJson["numberParallels"] = numberParallels[i];
        individualcoilJson["isolationSide"] = isolationSideJson;
        if (i < wires.size()) {
            individualcoilJson["wire"] = wires[i];
        }
        else {
            individualcoilJson["wire"] = "Round 0.475 - Grade 1";
        }
        coilJson["functionalDescription"].push_back(individualcoilJson);
    }

    OpenMagnetics::Coil coil(coilJson, interleavingLevel, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
    return coil;
}

OpenMagnetics::Coil get_quick_coil(std::vector<int64_t> numberTurns,
                                                std::vector<int64_t> numberParallels,
                                                double bobbinHeight,
                                                double bobbinWidth,
                                                std::vector<double> bobbinCenterCoodinates,
                                                uint8_t interleavingLevel,
                                                WindingOrientation windingOrientation,
                                                WindingOrientation layersOrientation,
                                                CoilAlignment turnsAlignment,
                                                CoilAlignment sectionsAlignment,
                                                std::vector<OpenMagnetics::Wire> wires){
    json coilJson;
    coilJson["functionalDescription"] = json::array();

    coilJson["bobbin"] = json();
    coilJson["bobbin"]["processedDescription"] = json();
    coilJson["bobbin"]["processedDescription"]["wallThickness"] = 0.001;
    coilJson["bobbin"]["processedDescription"]["columnThickness"] = 0.001;
    coilJson["bobbin"]["processedDescription"]["columnShape"] = ColumnShape::ROUND;
    coilJson["bobbin"]["processedDescription"]["columnDepth"] = bobbinCenterCoodinates[0] - bobbinWidth / 2;
    coilJson["bobbin"]["processedDescription"]["windingWindows"] = json::array();

    json windingWindow;
    windingWindow["height"] = bobbinHeight;
    windingWindow["width"] = bobbinWidth;
    windingWindow["coordinates"] = json::array();
    for (auto& coord : bobbinCenterCoodinates) {
        windingWindow["coordinates"].push_back(coord);
    }
    coilJson["bobbin"]["processedDescription"]["windingWindows"].push_back(windingWindow);

    for (size_t i = 0; i < numberTurns.size(); ++i){
        json isolationSideJson;
        to_json(isolationSideJson, get_isolation_side_from_index(i));
        json individualcoilJson;
        individualcoilJson["name"] = "winding " + std::to_string(i);
        individualcoilJson["numberTurns"] = numberTurns[i];
        individualcoilJson["numberParallels"] = numberParallels[i];
        individualcoilJson["isolationSide"] = isolationSideJson;
        if (i < wires.size()) {
            individualcoilJson["wire"] = wires[i];
        }
        else {
            individualcoilJson["wire"] = "Round 0.475 - Grade 1";
        }
        coilJson["functionalDescription"].push_back(individualcoilJson);
    }

    OpenMagnetics::Coil coil(coilJson, interleavingLevel, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
    return coil;
}

OpenMagnetics::Coil get_quick_coil_no_compact(std::vector<int64_t> numberTurns,
                                                           std::vector<int64_t> numberParallels,
                                                           double bobbinHeight,
                                                           double bobbinWidth,
                                                           std::vector<double> bobbinCenterCoodinates,
                                                           uint8_t interleavingLevel,
                                                           WindingOrientation windingOrientation,
                                                           WindingOrientation layersOrientation,
                                                           CoilAlignment turnsAlignment,
                                                           CoilAlignment sectionsAlignment,
                                                           std::vector<OpenMagnetics::Wire> wires){
    json coilJson;
    coilJson["functionalDescription"] = json::array();

    coilJson["bobbin"] = json();
    coilJson["bobbin"]["processedDescription"] = json();
    coilJson["bobbin"]["processedDescription"]["wallThickness"] = 0.001;
    coilJson["bobbin"]["processedDescription"]["columnThickness"] = 0.001;
    coilJson["bobbin"]["processedDescription"]["columnShape"] = ColumnShape::ROUND;
    coilJson["bobbin"]["processedDescription"]["columnDepth"] = bobbinCenterCoodinates[0] - bobbinWidth / 2;
    coilJson["bobbin"]["processedDescription"]["windingWindows"] = json::array();

    json windingWindow;
    windingWindow["height"] = bobbinHeight;
    windingWindow["width"] = bobbinWidth;
    windingWindow["shape"] = WindingWindowShape::RECTANGULAR;
    windingWindow["coordinates"] = json::array();
    for (auto& coord : bobbinCenterCoodinates) {
        windingWindow["coordinates"].push_back(coord);
    }
    coilJson["bobbin"]["processedDescription"]["windingWindows"].push_back(windingWindow);

    for (size_t i = 0; i < numberTurns.size(); ++i){
        json isolationSideJson;
        to_json(isolationSideJson, get_isolation_side_from_index(i));
        json individualcoilJson;
        individualcoilJson["name"] = "winding " + std::to_string(i);
        individualcoilJson["numberTurns"] = numberTurns[i];
        individualcoilJson["numberParallels"] = numberParallels[i];
        individualcoilJson["isolationSide"] = "primary";
        if (i < wires.size()) {
            individualcoilJson["wire"] = wires[i];
        }
        else {
            individualcoilJson["wire"] = "Round 0.475 - Grade 1";
        }
        coilJson["functionalDescription"].push_back(individualcoilJson);
    }

    // Build without delimit-and-compact (that is what "no_compact" means), but restore the
    // global setting afterwards: leaving it flipped leaked into every later test in the run.
    bool previousDelimitAndCompact = settings.get_coil_delimit_and_compact();
    settings.set_coil_delimit_and_compact(false);

    OpenMagnetics::Coil coil(coilJson, interleavingLevel, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
    settings.set_coil_delimit_and_compact(previousDelimitAndCompact);
    return coil;
}

OpenMagnetics::Coil get_quick_toroidal_coil_no_compact(std::vector<int64_t> numberTurns,
                                                              std::vector<int64_t> numberParallels,
                                                              double bobbinRadialHeight,
                                                              double bobbinAngle,
                                                              double columnDepth,
                                                              uint8_t interleavingLevel,
                                                              WindingOrientation windingOrientation,
                                                              WindingOrientation layersOrientation,
                                                              CoilAlignment turnsAlignment,
                                                              CoilAlignment sectionsAlignment,
                                                              std::vector<OpenMagnetics::Wire> wires){
    json coilJson;
    coilJson["functionalDescription"] = json::array();

    coilJson["bobbin"] = json();
    coilJson["bobbin"]["processedDescription"] = json();
    coilJson["bobbin"]["processedDescription"]["wallThickness"] = 0.0;
    coilJson["bobbin"]["processedDescription"]["columnThickness"] = 0.0;
    coilJson["bobbin"]["processedDescription"]["columnShape"] = ColumnShape::ROUND;
    coilJson["bobbin"]["processedDescription"]["columnDepth"] = columnDepth;
    coilJson["bobbin"]["processedDescription"]["windingWindows"] = json::array();

    json windingWindow;
    windingWindow["radialHeight"] = bobbinRadialHeight;
    windingWindow["angle"] = bobbinAngle;
    windingWindow["shape"] = WindingWindowShape::ROUND;
    windingWindow["coordinates"] = json::array({0, 0, 0});
    coilJson["bobbin"]["processedDescription"]["windingWindows"].push_back(windingWindow);

    for (size_t i = 0; i < numberTurns.size(); ++i){
        json isolationSideJson;
        to_json(isolationSideJson, get_isolation_side_from_index(i));
        json individualcoilJson;
        individualcoilJson["name"] = "winding " + std::to_string(i);
        individualcoilJson["numberTurns"] = numberTurns[i];
        individualcoilJson["numberParallels"] = numberParallels[i];
        individualcoilJson["isolationSide"] = isolationSideJson;
        if (i < wires.size()) {
            individualcoilJson["wire"] = wires[i];
        }
        else {
            individualcoilJson["wire"] = "Round 0.475 - Grade 1";
        }
        coilJson["functionalDescription"].push_back(individualcoilJson);
    }

    // Build without delimit-and-compact (that is what "no_compact" means), but restore the
    // global setting afterwards: leaving it flipped leaked into every later test in the run.
    bool previousDelimitAndCompact = settings.get_coil_delimit_and_compact();
    settings.set_coil_delimit_and_compact(false);

    OpenMagnetics::Coil coil(coilJson, interleavingLevel, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
    settings.set_coil_delimit_and_compact(previousDelimitAndCompact);
    return coil;
}

Core get_quick_core(std::string shapeName,
                                          json basicGapping,
                                          int numberStacks,
                                          std::string materialName) {
    auto coreJson = json();

    // The core type comes from MKF's one family rule (core_type_for_shape_family, ABT #2372), the
    // same rule Core enforces: a type guessed from the shape name would contradict it and throw.
    auto shape = find_core_shape_by_name(shapeName);
    json coreTypeJson;
    to_json(coreTypeJson, core_type_for_shape_family(shape.get_family()));
    std::string coreType = coreTypeJson.get<std::string>();

    coreJson["functionalDescription"] = json();
    coreJson["functionalDescription"]["name"] = "GapReluctanceTest";
    coreJson["functionalDescription"]["type"] = coreType;
    coreJson["functionalDescription"]["material"] = materialName;
    coreJson["functionalDescription"]["shape"] = shapeName;
    coreJson["functionalDescription"]["gapping"] = basicGapping;
    coreJson["functionalDescription"]["numberStacks"] = numberStacks;

    Core core(coreJson);

    return core;
}

OpenMagnetics::Magnetic get_quick_magnetic(std::string shapeName,
                                                  json basicGapping,
                                                  std::vector<int64_t> numberTurns,
                                                  int numberStacks,
                                                  std::string materialName) {
    auto coreJson = json();

    // Same family rule as get_quick_core (ABT #2372).
    auto shape = find_core_shape_by_name(shapeName);
    json coreTypeJson;
    to_json(coreTypeJson, core_type_for_shape_family(shape.get_family()));
    std::string coreType = coreTypeJson.get<std::string>();

    coreJson["functionalDescription"] = json();
    coreJson["functionalDescription"]["name"] = "GapReluctanceTest";
    coreJson["functionalDescription"]["type"] = coreType;
    coreJson["functionalDescription"]["material"] = materialName;
    coreJson["functionalDescription"]["shape"] = shapeName;
    coreJson["functionalDescription"]["gapping"] = basicGapping;
    coreJson["functionalDescription"]["numberStacks"] = numberStacks;

    Core core(coreJson);
    OpenMagnetics::Coil coil = get_quick_coil(numberTurns,
                                                     std::vector<int64_t>(numberTurns.size(), 1),
                                                     shapeName,
                                                     1);

    coil.set_sections_description(std::nullopt);
    coil.set_layers_description(std::nullopt);
    coil.set_turns_description(std::nullopt);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    return magnetic;
}

OpenMagnetics::Inputs get_quick_insulation_inputs(DimensionWithTolerance altitude,
                                                         Cti cti,
                                                         IsolationClass insulationType,
                                                         DimensionWithTolerance mainSupplyVoltage,
                                                         OvervoltageCategory overvoltageCategory,
                                                         PollutionDegree pollutionDegree,
                                                         std::vector<InsulationStandards> standards,
                                                         double maximumVoltageRms,
                                                         double maximumVoltagePeak,
                                                         double frequency,
                                                         WiringTechnology wiringTechnology){
    OpenMagnetics::Inputs inputs;
    DesignRequirements designRequirements;
    InsulationRequirements insulationRequirements;
    OperatingPoint operatingPoint;
    OperatingPointExcitation excitation;
    SignalDescriptor voltage;
    ProcessedWaveform processedVoltage;

    // ABT #1762: label and offset are required plain members of the generated ProcessedWaveform;
    // unset they carry whatever the heap held. Only rms and peak are specified here, so CUSTOM
    // with no DC offset.
    processedVoltage.set_label(WaveformLabel::CUSTOM);
    processedVoltage.set_offset(0);
    processedVoltage.set_rms(maximumVoltageRms);
    processedVoltage.set_peak(maximumVoltagePeak);
    voltage.set_processed(processedVoltage);
    excitation.set_frequency(frequency);
    excitation.set_voltage(voltage);
    operatingPoint.get_mutable_excitations_per_winding().push_back(excitation);
    // ABT #1299: conditions.ambientTemperature is required by MAS; left unset, the generated
    // struct carries an uninitialised double that lead-sleeve selection read as 5.4e150 C.
    OperatingConditions conditions;
    conditions.set_ambient_temperature(25);
    operatingPoint.set_conditions(conditions);
    inputs.get_mutable_operating_points().push_back(operatingPoint);
    insulationRequirements.set_altitude(altitude);
    insulationRequirements.set_cti(cti);
    insulationRequirements.set_insulation_type(insulationType);
    insulationRequirements.set_main_supply_voltage(mainSupplyVoltage);
    insulationRequirements.set_overvoltage_category(overvoltageCategory);
    insulationRequirements.set_pollution_degree(pollutionDegree);
    insulationRequirements.set_standards(standards);
    designRequirements.set_insulation(insulationRequirements);
    designRequirements.set_wiring_technology(wiringTechnology);
    inputs.set_design_requirements(designRequirements);
    return inputs;
}


InsulationRequirements get_quick_insulation_requirements(DimensionWithTolerance altitude,
                                                                        Cti cti,
                                                                        IsolationClass insulationType,
                                                                        DimensionWithTolerance mainSupplyVoltage,
                                                                        OvervoltageCategory overvoltageCategory,
                                                                        PollutionDegree pollutionDegree,
                                                                        std::vector<InsulationStandards> standards){
    InsulationRequirements insulationRequirements;

    insulationRequirements.set_altitude(altitude);
    insulationRequirements.set_cti(cti);
    insulationRequirements.set_insulation_type(insulationType);
    insulationRequirements.set_main_supply_voltage(mainSupplyVoltage);
    insulationRequirements.set_overvoltage_category(overvoltageCategory);
    insulationRequirements.set_pollution_degree(pollutionDegree);
    insulationRequirements.set_standards(standards);
    return insulationRequirements;
}

json get_ground_gap(double gapLength) {
    auto constants = Constants();
    auto basicGapping = json::array();
    auto basicCentralGap = json();
    basicCentralGap["type"] = "subtractive";
    basicCentralGap["length"] = gapLength;
    auto basicLateralGap = json();
    basicLateralGap["type"] = "residual";
    basicLateralGap["length"] = constants.residualGap;
    basicGapping.push_back(basicCentralGap);
    basicGapping.push_back(basicLateralGap);
    basicGapping.push_back(basicLateralGap);

    return basicGapping;
}

json get_distributed_gap(double gapLength, int numberGaps) {
    auto constants = Constants();
    auto basicGapping = json::array();
    auto basicCentralGap = json();
    basicCentralGap["type"] = "subtractive";
    basicCentralGap["length"] = gapLength;
    auto basicLateralGap = json();
    basicLateralGap["type"] = "residual";
    basicLateralGap["length"] = constants.residualGap;
    for (int i = 0; i < numberGaps; ++i) {
        basicGapping.push_back(basicCentralGap);
    }
    basicGapping.push_back(basicLateralGap);
    basicGapping.push_back(basicLateralGap);

    return basicGapping;
}

json get_spacer_gap(double gapLength) {
    auto basicGapping = json::array();
    auto basicSpacerGap = json();
    basicSpacerGap["type"] = "additive";
    basicSpacerGap["length"] = gapLength;
    basicGapping.push_back(basicSpacerGap);
    basicGapping.push_back(basicSpacerGap);
    basicGapping.push_back(basicSpacerGap);

    return basicGapping;
}

json get_residual_gap() {
    auto constants = Constants();
    auto basicGapping = json::array();
    auto basicCentralGap = json();
    basicCentralGap["type"] = "residual";
    basicCentralGap["length"] = constants.residualGap;
    auto basicLateralGap = json();
    basicLateralGap["type"] = "residual";
    basicLateralGap["length"] = constants.residualGap;
    basicGapping.push_back(basicCentralGap);
    basicGapping.push_back(basicLateralGap);
    basicGapping.push_back(basicLateralGap);

    return basicGapping;
}

void print(std::vector<double> data) {
    for (auto i : data) {
        std::cout << i << ' ';
    }
    std::cout << std::endl;
}
void print(std::vector<std::vector<double>> data) {
    for (auto i : data) {
        print(i);
    }
}

void print(std::vector<int64_t> data) {
    for (auto i : data) {
        std::cout << i << ' ';
    }
    std::cout << std::endl;
}

void print(std::vector<uint64_t> data) {
    for (auto i : data) {
        std::cout << i << ' ';
    }
    std::cout << std::endl;
}

void print(std::vector<std::string> data) {
    for (auto i : data) {
        std::cout << i << ' ';
    }
    std::cout << std::endl;
}

void print(double data) {
    std::cout << data << std::endl;
}
void print(std::string data) {
    std::cout << data << std::endl;
}
void print_json(json data) {
    std::cout << data << std::endl;
}

void check_sections_description(OpenMagnetics::Coil coil,
                                std::vector<int64_t> numberTurns,
                                std::vector<int64_t> numberParallels,
                                uint8_t interleavingLevel,
                                WindingOrientation windingOrientation) {

    auto bobbin = std::get<OpenMagnetics::Bobbin>(coil.get_bobbin());
    auto windingWindow = bobbin.get_processed_description().value().get_winding_windows()[0];
    auto bobbinArea = windingWindow.get_width().value() * windingWindow.get_height().value();
    auto sectionsDescription = coil.get_sections_description().value();
    std::vector<double> numberAssignedParallels(numberTurns.size(), 0);
    std::vector<int64_t> numberAssignedPhysicalTurns(numberTurns.size(), 0);
    std::map<std::string, std::vector<double>> dimensionsByName;
    std::map<std::string, std::vector<double>> coordinatesByName;
    double sectionsArea = 0;
    size_t numberInsulationSections = 0;

    for (auto& section : sectionsDescription){
        if(section.get_type() == ElectricalType::INSULATION) {
            numberInsulationSections++;
            sectionsArea += section.get_dimensions()[0] * section.get_dimensions()[1];
        }
        else {
            for (auto& partialWinding : section.get_partial_windings()) {
                auto currentIndividualWindingIndex = coil.get_winding_index_by_name(partialWinding.get_winding());
                auto currentIndividualWinding = coil.get_winding_by_name(partialWinding.get_winding());
                sectionsArea += section.get_dimensions()[0] * section.get_dimensions()[1];
                dimensionsByName[section.get_name()] = section.get_dimensions();
                coordinatesByName[section.get_name()] = section.get_coordinates();
                CHECK(roundFloat(section.get_coordinates()[0] - section.get_dimensions()[0] / 2, 6) >= roundFloat(windingWindow.get_coordinates().value()[0] - windingWindow.get_width().value() / 2, 6));
                CHECK(roundFloat(section.get_coordinates()[0] + section.get_dimensions()[0] / 2, 6) <= roundFloat(windingWindow.get_coordinates().value()[0] + windingWindow.get_width().value() / 2, 6));
                CHECK(roundFloat(section.get_coordinates()[1] - section.get_dimensions()[1] / 2, 6) >= roundFloat(windingWindow.get_coordinates().value()[1] - windingWindow.get_height().value() / 2, 6));
                CHECK(roundFloat(section.get_coordinates()[1] + section.get_dimensions()[1] / 2, 6) <= roundFloat(windingWindow.get_coordinates().value()[1] + windingWindow.get_height().value() / 2, 6));

                for (auto& parallelProportion : partialWinding.get_parallels_proportion()) {
                    numberAssignedParallels[currentIndividualWindingIndex] += parallelProportion;
                    numberAssignedPhysicalTurns[currentIndividualWindingIndex] += static_cast<int64_t>(round(parallelProportion * currentIndividualWinding.get_number_turns()));
                }
            }
            CHECK(section.get_filling_factor().value() > 0);
        }
    }
    for (size_t i = 0; i < sectionsDescription.size() - 1; ++i){
        if(sectionsDescription[i].get_type() == ElectricalType::INSULATION) {
        }
        else {
            if (windingOrientation == WindingOrientation::OVERLAPPING) {
                CHECK(sectionsDescription[i].get_coordinates()[0] < sectionsDescription[i + 1].get_coordinates()[0]);
                CHECK(sectionsDescription[i].get_coordinates()[1] == sectionsDescription[i + 1].get_coordinates()[1]);
            } 
            else if (windingOrientation == WindingOrientation::CONTIGUOUS) {
                CHECK(sectionsDescription[i].get_coordinates()[1] > sectionsDescription[i + 1].get_coordinates()[1]);
                CHECK(sectionsDescription[i].get_coordinates()[0] == sectionsDescription[i + 1].get_coordinates()[0]);
            }
        }
    }

    CHECK(roundFloat(bobbinArea, 6) == roundFloat(sectionsArea, 6));
    // Per-element check: the old `- 1` bound was a copy-paste from the adjacent-pair loop
    // above and silently skipped the LAST winding (for single-winding coils it skipped the
    // check entirely, so parallels/physical-turns consistency was never validated).
    for (size_t i = 0; i < numberAssignedParallels.size(); ++i){
        CHECK(round(numberAssignedParallels[i]) == round(numberParallels[i]));
        CHECK(round(numberAssignedPhysicalTurns[i]) == round(numberTurns[i] * numberParallels[i]));
    }
    CHECK(sectionsDescription.size() - numberInsulationSections == (interleavingLevel * numberTurns.size()));
    CHECK(!check_collisions(dimensionsByName, coordinatesByName));
}

void check_layers_description(OpenMagnetics::Coil coil,
                              WindingOrientation layersOrientation) {
    if (!coil.get_layers_description()) {
        return;
    }
    auto sections = coil.get_sections_description().value();
    std::map<std::string, std::vector<double>> dimensionsByName;
    std::map<std::string, std::vector<double>> coordinatesByName;

    for (auto& section : sections){
        auto layers = coil.get_layers_by_section(section.get_name());
        if(section.get_type() == ElectricalType::INSULATION) {
        }
        else {
            auto sectionParallelsProportionExpected = section.get_partial_windings()[0].get_parallels_proportion();
            std::vector<double> sectionParallelsProportion(sectionParallelsProportionExpected.size(), 0);
            for (auto& layer : layers){
                for (size_t i = 0; i < sectionParallelsProportion.size(); ++i){
                    sectionParallelsProportion[i] += layer.get_partial_windings()[0].get_parallels_proportion()[i];
                }
                CHECK(layer.get_filling_factor().value() > 0);

                dimensionsByName[layer.get_name()] = layer.get_dimensions();
                coordinatesByName[layer.get_name()] = layer.get_coordinates();
            }
            for (size_t i = 0; i < sectionParallelsProportion.size(); ++i){
                CHECK(roundFloat(sectionParallelsProportion[i], 9) == roundFloat(sectionParallelsProportionExpected[i], 9));
            }
            for (size_t i = 0; i + 1 < layers.size(); ++i){
                if (layersOrientation == WindingOrientation::OVERLAPPING) {
                    CHECK(layers[i].get_coordinates()[0] < layers[i + 1].get_coordinates()[0]);
                    CHECK(layers[i].get_coordinates()[1] == layers[i + 1].get_coordinates()[1]);
                    CHECK(layers[i].get_coordinates()[2] == layers[i + 1].get_coordinates()[2]);
                } 
                else if (layersOrientation == WindingOrientation::CONTIGUOUS) {
                    CHECK(layers[i].get_coordinates()[1] > layers[i + 1].get_coordinates()[1]);
                    CHECK(layers[i].get_coordinates()[0] == layers[i + 1].get_coordinates()[0]);
                    CHECK(layers[i].get_coordinates()[2] == layers[i + 1].get_coordinates()[2]);
                }
            }
        }

    }

    CHECK(!check_collisions(dimensionsByName, coordinatesByName));
}


bool check_turns_description(OpenMagnetics::Coil coil) {
    if (!coil.get_turns_description()) {
        return true;
    }

    std::vector<std::vector<double>> parallelProportion;
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        parallelProportion.push_back(std::vector<double>(coil.get_number_parallels(windingIndex), 0));
    }

    auto wires = coil.get_wires();

    auto turns = coil.get_turns_description().value();
    std::map<std::string, std::vector<double>> dimensionsByName;
    std::map<std::string, std::vector<double>> coordinatesByName;
    std::map<std::string, std::vector<double>> additionalCoordinatesByName;

    auto bobbin = coil.resolve_bobbin();
    auto bobbinWindingWindowShape = bobbin.get_winding_window_shape();
    auto bobbinProcessedDescription = bobbin.get_processed_description().value();
    auto windingWindows = bobbinProcessedDescription.get_winding_windows();
    if (bobbinWindingWindowShape == WindingWindowShape::ROUND) {
        coil.convert_turns_to_cartesian_coordinates();
    }


    int turnsIn0 = 0;
    for (auto& turn : turns){
        auto windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        if (windingIndex == 0 && turn.get_parallel() == 0) {
            turnsIn0++;
        }
        parallelProportion[windingIndex][turn.get_parallel()] += 1.0 / coil.get_number_turns(windingIndex);

        if (bobbinWindingWindowShape != WindingWindowShape::ROUND || wires[windingIndex].get_type() != WireType::RECTANGULAR) {
            dimensionsByName[turn.get_name()] = turn.get_dimensions().value();
        }
        if (bobbinWindingWindowShape == WindingWindowShape::RECTANGULAR) {
            coordinatesByName[turn.get_name()] = turn.get_coordinates();
        }
        else {
            double xCoordinate = turn.get_coordinates()[0];
            double yCoordinate = turn.get_coordinates()[1];
            if (wires[windingIndex].get_type() != WireType::RECTANGULAR) {
                coordinatesByName[turn.get_name()] = {xCoordinate, yCoordinate};
            }
            if (turn.get_additional_coordinates()) {
                auto additionalCoordinates = turn.get_additional_coordinates().value();

                for (auto additionalCoordinate : additionalCoordinates){
                    double xAdditionalCoordinate = additionalCoordinate[0];
                    double yAdditionalCoordinate = additionalCoordinate[1];
                    additionalCoordinatesByName[turn.get_name()] = {xAdditionalCoordinate, yAdditionalCoordinate};
                }
            }
        }
    }

    bool equalToOne = true;
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        for (size_t parallelIndex = 0; parallelIndex < coil.get_number_parallels(windingIndex); ++parallelIndex) {
            equalToOne &= roundFloat(parallelProportion[windingIndex][parallelIndex], 9) == 1;
        }
    }

    CHECK(equalToOne);
    bool collides = check_collisions(dimensionsByName, coordinatesByName, bobbinWindingWindowShape == WindingWindowShape::ROUND);
    CHECK(!collides);
    if (additionalCoordinatesByName.size() > 0) {
        // Only the turns that HAVE an outer crossing take part: under real winding the last
        // station of each conductor has none (ABT #685), and check_collisions looks every
        // dimensioned name up in the coordinates map -- a missing one read an empty vector
        // (segfault on the first real-winding toroid checked here, ABT #1734).
        std::map<std::string, std::vector<double>> additionalDimensionsByName;
        for (const auto& [name, dimensions] : dimensionsByName) {
            if (additionalCoordinatesByName.count(name)) {
                additionalDimensionsByName[name] = dimensions;
            }
        }
        collides |= check_collisions(additionalDimensionsByName, additionalCoordinatesByName, bobbinWindingWindowShape == WindingWindowShape::ROUND);
    }
    CHECK(!collides);
    return !collides && equalToOne;
}

bool check_toroidal_sections_keep_their_sectors(OpenMagnetics::Coil coil) {
    REQUIRE(coil.get_turns_description());
    coil.convert_turns_to_cartesian_coordinates();
    const auto turns = coil.get_turns_description().value();
    auto azimuthOf = [](const Turn& turn) {
        double a = std::atan2(turn.get_coordinates()[1], turn.get_coordinates()[0]) * 180.0 / std::numbers::pi;
        return a < 0 ? a + 360.0 : a;
    };
    // Keyed by SECTION: an interleaved winding owns one sector per section.
    std::map<std::string, std::vector<double>> azimuthsPerSection;
    for (const auto& turn : turns) {
        REQUIRE(turn.get_section());
        azimuthsPerSection[turn.get_section().value()].push_back(azimuthOf(turn));
    }
    REQUIRE(azimuthsPerSection.size() >= 2);
    bool allKept = true;
    for (auto& [sectionName, azimuths] : azimuthsPerSection) {
        std::sort(azimuths.begin(), azimuths.end());
        double largestGap = 360.0 - (azimuths.back() - azimuths.front());
        double arcStart = azimuths.front();
        for (size_t i = 1; i < azimuths.size(); ++i) {
            if (azimuths[i] - azimuths[i - 1] > largestGap) {
                largestGap = azimuths[i] - azimuths[i - 1];
                arcStart = azimuths[i];
            }
        }
        const double arcSpan = 360.0 - largestGap;
        size_t foreignInside = 0;
        for (const auto& turn : turns) {
            if (turn.get_section().value() == sectionName) {
                continue;
            }
            double fromStart = std::fmod(azimuthOf(turn) - arcStart + 360.0, 360.0);
            if (fromStart > 1e-6 && fromStart < arcSpan - 1e-6) {
                if (foreignInside < 5) {
                    INFO("turn '" << turn.get_name() << "' at " << azimuthOf(turn) << " deg lies inside section '"
                         << sectionName << "' arc " << arcStart << " deg + " << arcSpan << " deg");
                    CHECK(false);
                }
                ++foreignInside;
            }
        }
        INFO("section '" << sectionName << "' occupies " << arcStart << " deg + " << arcSpan << " deg; "
             << foreignInside << " foreign turn(s) inside it");
        CHECK(foreignInside == 0);
        allKept = allKept && foreignInside == 0;
    }
    return allKept;
}

void check_turns_clear_toroidal_bars(OpenMagnetics::Coil coil) {
    REQUIRE(coil.get_turns_description());
    coil.convert_turns_to_cartesian_coordinates();
    auto sections = coil.get_sections_description().value();
    std::vector<std::pair<double, double>> planes;
    for (const auto& section : sections) {
        if (section.get_type() != ElectricalType::CONDUCTION) {
            continue;
        }
        auto barAngles = coil.toroidal_section_margin_angles(section);
        double start = section.get_coordinates()[1] - section.get_dimensions()[1] / 2 - barAngles.first;
        double end = section.get_coordinates()[1] + section.get_dimensions()[1] / 2 + barAngles.second;
        planes.push_back({start, end});
        auto margins = OpenMagnetics::Coil::resolve_margin(section);
        auto windingIndex = coil.get_winding_index_by_name(section.get_partial_windings()[0].get_winding());
        double wireRadius = coil.resolve_wire(windingIndex).get_maximum_outer_width() / 2;
        for (const auto& turn : coil.get_turns_by_section(section.get_name())) {
            double x = turn.get_coordinates()[0];
            double y = turn.get_coordinates()[1];
            for (size_t side = 0; side < 2; ++side) {
                if (margins[side] == 0) {
                    continue;
                }
                double plane = (side == 0 ? start : end) * std::numbers::pi / 180;
                // Distance to the half-line from the axis at angle `plane`, on the section's side.
                double distance = side == 0 ? -x * sin(plane) + y * cos(plane) : x * sin(plane) - y * cos(plane);
                INFO(turn.get_name() << " side " << side << ": " << distance * 1e3 << " mm from the bar plane, needs "
                     << (margins[side] + wireRadius) * 1e3 << " mm");
                CHECK(distance >= margins[side] + wireRadius - 1e-9);
            }
        }
    }
    REQUIRE(planes.size() >= 2);
    std::sort(planes.begin(), planes.end());
    for (size_t index = 0; index < planes.size(); ++index) {
        const auto& current = planes[index];
        const auto& next = planes[(index + 1) % planes.size()];
        INFO("bar after the section ending at " << current.second << " deg, next section starting at " << next.first << " deg");
        CHECK(std::remainder(next.first - current.second, 360.0) >= -1e-6);
    }
}

bool check_wire_standards(OpenMagnetics::Coil coil) {
    auto wires = coil.get_wires();
    std::optional<WireStandard> firstWireStandard = std::nullopt;
    for (auto wire : wires) {
        if (wire.get_standard()) {
            if (!firstWireStandard) {
                firstWireStandard = wire.get_standard().value();
            }
            else {
                CHECK(firstWireStandard.value() == wire.get_standard().value());
                if (firstWireStandard.value() != wire.get_standard().value()) {
                    return false;
                }
            }
        }
    }
    return true;
}

void check_winding_losses(OpenMagnetics::Mas mas) {
    for (size_t operatingPointIndex = 0; operatingPointIndex < mas.get_outputs().size(); ++operatingPointIndex) {
        auto output = mas.get_outputs()[operatingPointIndex];
        auto windingLosses = output.get_winding_losses().value();
        double totalWindingLosses = windingLosses.get_winding_losses();
        double totalWindingLossesByTurn = 0;
        double totalWindingLossesByLayer = 0;
        double totalWindingLossesBySection = 0;
        double totalWindingLossesByWinding = 0;

        auto windingLossesPerTurn = windingLosses.get_winding_losses_per_turn().value();
        auto windingLossesPerLayer = windingLosses.get_winding_losses_per_layer().value();
        auto windingLossesPerSection = windingLosses.get_winding_losses_per_section().value();
        auto windingLossesPerWinding = windingLosses.get_winding_losses_per_winding().value();

        {
            double ohmicLossesPerTurn = 0;
            double ohmicLossesPerLayer = 0;
            double ohmicLossesPerSection = 0;
            double ohmicLossesPerWinding = 0;
            for (auto lossesElement : windingLossesPerTurn) {
                ohmicLossesPerTurn += lossesElement.get_ohmic_losses()->get_losses();
            }
            for (auto lossesElement : windingLossesPerLayer) {
                ohmicLossesPerLayer += lossesElement.get_ohmic_losses()->get_losses();
            }
            for (auto lossesElement : windingLossesPerSection) {
                ohmicLossesPerSection += lossesElement.get_ohmic_losses()->get_losses();
            }
            for (auto lossesElement : windingLossesPerWinding) {
                ohmicLossesPerWinding += lossesElement.get_ohmic_losses()->get_losses();
            }
            REQUIRE_THAT(ohmicLossesPerTurn, Catch::Matchers::WithinAbs(ohmicLossesPerLayer, ohmicLossesPerTurn * 0.001));
            REQUIRE_THAT(ohmicLossesPerTurn, Catch::Matchers::WithinAbs(ohmicLossesPerSection, ohmicLossesPerTurn * 0.001));
            REQUIRE_THAT(ohmicLossesPerTurn, Catch::Matchers::WithinAbs(ohmicLossesPerWinding, ohmicLossesPerTurn * 0.001));
            totalWindingLossesByTurn += ohmicLossesPerTurn;
            totalWindingLossesByLayer += ohmicLossesPerLayer;
            totalWindingLossesBySection += ohmicLossesPerSection;
            totalWindingLossesByWinding += ohmicLossesPerWinding;
        }


        {
            double skinLossesPerTurn = 0;
            double skinLossesPerLayer = 0;
            double skinLossesPerSection = 0;
            double skinLossesPerWinding = 0;
            for (auto lossesElement : windingLossesPerTurn) {
                auto harmonicLosses = lossesElement.get_skin_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    skinLossesPerTurn += harmonicLoss;
                }
            }
            for (auto lossesElement : windingLossesPerLayer) {
                auto harmonicLosses = lossesElement.get_skin_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    skinLossesPerLayer += harmonicLoss;
                }
            }
            for (auto lossesElement : windingLossesPerSection) {
                auto harmonicLosses = lossesElement.get_skin_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    skinLossesPerSection += harmonicLoss;
                }
            }
            for (auto lossesElement : windingLossesPerWinding) {
                auto harmonicLosses = lossesElement.get_skin_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    skinLossesPerWinding += harmonicLoss;
                }
            }
            REQUIRE_THAT(skinLossesPerTurn, Catch::Matchers::WithinAbs(skinLossesPerLayer, skinLossesPerTurn * 0.001));
            REQUIRE_THAT(skinLossesPerTurn, Catch::Matchers::WithinAbs(skinLossesPerSection, skinLossesPerTurn * 0.001));
            REQUIRE_THAT(skinLossesPerTurn, Catch::Matchers::WithinAbs(skinLossesPerWinding, skinLossesPerTurn * 0.001));
            totalWindingLossesByTurn += skinLossesPerTurn;
            totalWindingLossesByLayer += skinLossesPerLayer;
            totalWindingLossesBySection += skinLossesPerSection;
            totalWindingLossesByWinding += skinLossesPerWinding;
        }


        {
            double proximityLossesPerTurn = 0;
            double proximityLossesPerLayer = 0;
            double proximityLossesPerSection = 0;
            double proximityLossesPerWinding = 0;
            for (auto lossesElement : windingLossesPerTurn) {
                auto harmonicLosses = lossesElement.get_proximity_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    proximityLossesPerTurn += harmonicLoss;
                }
            }
            for (auto lossesElement : windingLossesPerLayer) {
                auto harmonicLosses = lossesElement.get_proximity_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    proximityLossesPerLayer += harmonicLoss;
                }
            }
            for (auto lossesElement : windingLossesPerSection) {
                auto harmonicLosses = lossesElement.get_proximity_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    proximityLossesPerSection += harmonicLoss;
                }
            }
            for (auto lossesElement : windingLossesPerWinding) {
                auto harmonicLosses = lossesElement.get_proximity_effect_losses()->get_losses_per_harmonic();
                for(auto harmonicLoss : harmonicLosses) {
                    proximityLossesPerWinding += harmonicLoss;
                }
            }
            REQUIRE_THAT(proximityLossesPerTurn, Catch::Matchers::WithinAbs(proximityLossesPerLayer, proximityLossesPerTurn * 0.001));
            REQUIRE_THAT(proximityLossesPerTurn, Catch::Matchers::WithinAbs(proximityLossesPerSection, proximityLossesPerTurn * 0.001));
            REQUIRE_THAT(proximityLossesPerTurn, Catch::Matchers::WithinAbs(proximityLossesPerWinding, proximityLossesPerTurn * 0.001));
            totalWindingLossesByTurn += proximityLossesPerTurn;
            totalWindingLossesByLayer += proximityLossesPerLayer;
            totalWindingLossesBySection += proximityLossesPerSection;
            totalWindingLossesByWinding += proximityLossesPerWinding;
        }

        REQUIRE_THAT(totalWindingLosses, Catch::Matchers::WithinAbs(totalWindingLossesByTurn, totalWindingLosses * 0.001));
        REQUIRE_THAT(totalWindingLosses, Catch::Matchers::WithinAbs(totalWindingLossesByLayer, totalWindingLosses * 0.001));
        REQUIRE_THAT(totalWindingLosses, Catch::Matchers::WithinAbs(totalWindingLossesBySection, totalWindingLosses * 0.001));
        REQUIRE_THAT(totalWindingLosses, Catch::Matchers::WithinAbs(totalWindingLossesByWinding, totalWindingLosses * 0.001));
    }
}

void check_svg(const std::filesystem::path& svgPath) {
    INFO("SVG file: " << svgPath.string());
    REQUIRE(std::filesystem::exists(svgPath));
    REQUIRE(std::filesystem::file_size(svgPath) > 0);
    std::ifstream svgFile(svgPath);
    std::string content((std::istreambuf_iterator<char>(svgFile)), std::istreambuf_iterator<char>());
    CHECK(content.find("<svg") != std::string::npos);
    bool hasDrawnElement = content.find("<path") != std::string::npos ||
                           content.find("<circle") != std::string::npos ||
                           content.find("<rect") != std::string::npos ||
                           content.find("<line") != std::string::npos ||
                           content.find("<polygon") != std::string::npos ||
                           content.find("<polyline") != std::string::npos ||
                           content.find("<ellipse") != std::string::npos;
    CHECK(hasDrawnElement);
}

OpenMagnetics::Mas mas_loader(const std::filesystem::path& path) {
    std::ifstream f(path);
    std::string data((std::istreambuf_iterator<char>(f)),
                     std::istreambuf_iterator<char>());

    // Fix ill-formed UTF-8: standalone 0xB5 (Latin-1 µ) -> 0xC2 0xB5 (UTF-8 µ)
    for (size_t i = 0; i < data.size(); ++i) {
        if (static_cast<unsigned char>(data[i]) == 0xB5 &&
            (i == 0 || static_cast<unsigned char>(data[i-1]) != 0xC2)) {
            data.insert(i, 1, static_cast<char>(0xC2));
            ++i; // skip past the inserted byte
        }
    }

    auto masJson = json::parse(data);
    OpenMagnetics::compat::migrate_pre_1_0(masJson);
    auto inputsJson = masJson["inputs"];
    auto magneticJson = masJson["magnetic"];
    auto outputsJson = masJson["outputs"];

    auto magnetic = OpenMagnetics::Magnetic(magneticJson);
    if (magneticJson["coil"]["bobbin"] == "basic") {
        auto bobbinData = OpenMagnetics::Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), false);
        to_json(magneticJson["coil"]["bobbin"], bobbinData);
    }
    // No coil is built here on its own: the Magnetic above built (and, where needed, wound) its
    // coil after giving it the core. A coil wound here without its core could not follow the core
    // column, and was never used (same as Mas::from_file).
    std::vector<OpenMagnetics::Outputs> outputs;
    if (outputsJson != nullptr) {
        outputs = outputsJson.get<std::vector<OpenMagnetics::Outputs>>();
    }
    OpenMagnetics::Inputs inputs;
    std::vector<double> magnetizingInductancePerPoint;
    for (auto output : outputs) {
        if (output.get_inductance()) {
            auto magnetizingInductance = resolve_dimensional_values(output.get_inductance()->get_magnetizing_inductance().get_magnetizing_inductance());
            magnetizingInductancePerPoint.push_back(magnetizingInductance);
        }
    }

    if (magnetizingInductancePerPoint.size() > 0) {
        inputs = OpenMagnetics::Inputs(inputsJson, true, magnetizingInductancePerPoint);
    }
    else {
        // Three-tier inductance recovery, documented loudly:
        //  1. If outputs already carry a per-OP magnetizing inductance, use that (handled above).
        //  2. Otherwise, try to compute it from turns + gapping at load time.
        //  3. If the geometry can't yield an inductance (e.g. degapped/dummy
        //     core, missing turns), fall back to default-construct Inputs but
        //     log the path and exception so downstream test failures have a
        //     breadcrumb. The previous (void)e suppression silently produced
        //     an unconfigured Inputs that propagated as "mysterious" failures
        //     several tests downstream.
        try {
            MagnetizingInductance magnetizingInductanceModel;
            // ABT #278: slim MAS files carry the core functionally (shape/material possibly by
            // name, no processed description) and the physics models take Core BY VALUE, so heal a
            // THROWAWAY copy here — the returned MAS keeps the file's raw (unprocessed) core, which
            // Test_Expand_Magnetic documents as the loader contract (autocomplete does the rest).
            auto coreForInductance = magnetic.get_core();
            if (!coreForInductance.get_processed_description()) {
                coreForInductance.process_data();
                coreForInductance.process_gap();
            }
            double magnetizingInductance = magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(coreForInductance, magnetic.get_coil()).get_magnetizing_inductance().get_nominal().value();
            inputs = OpenMagnetics::Inputs(inputsJson, true, magnetizingInductance);
        }
        catch (const std::exception& e)
        {
            std::cerr << "[mas_loader] " << path.string()
                      << ": couldn't recover magnetizing inductance from "
                         "turns+gapping (" << e.what()
                      << ") — falling back to default-construct Inputs. "
                         "If downstream tests using this fixture fail or "
                         "produce unexpected values, this is the cause.\n";
            inputs = OpenMagnetics::Inputs(inputsJson, true);
        }
    }

    OpenMagnetics::Mas mas;
    mas.set_inputs(inputs);
    mas.set_magnetic(magnetic);
    mas.set_outputs(outputs);
    return mas;
}

std::pair<OpenMagnetics::Core, OpenMagnetics::Coil> prepare_core_and_coil_from_json(
    const std::string& coreJsonStr,
    const std::string& coilJsonStr) {
    
    json coreJson = json::parse(coreJsonStr);
    json coilJson = json::parse(coilJsonStr);
    
    auto core = OpenMagnetics::Core(coreJson);
    auto coil = OpenMagnetics::Coil(coilJson);
    
    core.process_data();
    core.process_gap();
    coil.set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(core));
    coil.wind();
    
    return {core, coil};
}

OpenMagnetics::Magnetic prepare_magnetic_from_json(
    const std::string& coreJsonStr,
    const std::string& coilJsonStr) {

    auto [core, coil] = prepare_core_and_coil_from_json(coreJsonStr, coilJsonStr);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    return magnetic;
}

std::pair<OpenMagnetics::Magnetic, OpenMagnetics::Inputs> prepare_painter_test(const PainterTestConfig& config) {
    std::vector<double> turnsRatios;
    if (config.numberTurns.size() > 1) {
        turnsRatios.push_back(double(config.numberTurns[0]) / config.numberTurns[1]);
    }
    
    auto gapping = get_ground_gap(config.gapLength);
    
    // Determine which wires to use
    std::vector<OpenMagnetics::Wire> wires;
    if (!config.customWires.empty()) {
        wires = config.customWires;
    } else if (!config.wireNames.empty()) {
        for (const auto& wireName : config.wireNames) {
            wires.push_back(find_wire_by_name(wireName));
        }
    }
    
    OpenMagnetics::Coil coil;
    if (wires.empty()) {
        coil = get_quick_coil(config.numberTurns, 
                              config.numberParallels, 
                              config.coreShape, 
                              config.interleavingLevel, 
                              config.sectionOrientation, 
                              config.layersOrientation, 
                              config.turnsAlignment, 
                              config.sectionsAlignment);
    } else {
        coil = get_quick_coil(config.numberTurns, 
                              config.numberParallels, 
                              config.coreShape, 
                              config.interleavingLevel, 
                              config.sectionOrientation, 
                              config.layersOrientation, 
                              config.turnsAlignment, 
                              config.sectionsAlignment,
                              wires);
    }
    
    auto core = get_quick_core(config.coreShape, gapping, config.numberStacks, config.coreMaterial);
    
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(
        config.frequency, 
        config.magnetizingInductance, 
        config.temperature, 
        config.waveformLabel, 
        config.voltagePeakToPeak, 
        config.dutyCycle, 
        config.offset, 
        turnsRatios);
    
    if (config.compactCoil) {
        coil.delimit_and_compact();
    }
    
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    
    return {magnetic, inputs};
}

OpenMagnetics::Coil prepare_coil_from_json(const std::string& coilJsonStr) {
    json coilJson = json::parse(coilJsonStr);
    std::vector<OpenMagnetics::Winding> coilFunctionalDescription;
    for (const auto& elem : coilJson["functionalDescription"]) {
        coilFunctionalDescription.push_back(OpenMagnetics::Winding(elem));
    }

    OpenMagnetics::Coil coil;
    
    if (coilJson.contains("_interleavingLevel")) {
        coil.set_interleaving_level(coilJson["_interleavingLevel"]);
    }
    if (coilJson.contains("_windingOrientation")) {
        coil.set_winding_orientation(coilJson["_windingOrientation"]);
    }
    if (coilJson.contains("_layersOrientation")) {
        coil.set_layers_orientation(coilJson["_layersOrientation"]);
    }
    if (coilJson.contains("_turnsAlignment")) {
        coil.set_turns_alignment(coilJson["_turnsAlignment"]);
    }
    if (coilJson.contains("_sectionAlignment")) {
        coil.set_section_alignment(coilJson["_sectionAlignment"]);
    }
    
    coil.set_bobbin(coilJson["bobbin"]);
    coil.set_functional_description(coilFunctionalDescription);
    
    return coil;
}

OpenMagnetics::Coil prepare_and_wind_coil(const CoilWindingConfig& config) {
    json coilJson = json::parse(config.coilJsonStr);
    
    std::vector<OpenMagnetics::Winding> coilFunctionalDescription;
    for (const auto& elem : coilJson["functionalDescription"]) {
        coilFunctionalDescription.push_back(OpenMagnetics::Winding(elem));
    }
    
    OpenMagnetics::Coil coil;
    coil.set_bobbin(coilJson["bobbin"]);
    coil.set_functional_description(coilFunctionalDescription);
    
    if (!config.marginPairs.empty()) {
        coil.preload_margins(config.marginPairs);
    }
    
    // Handle _layersOrientation: can be object, array, or single value
    if (coilJson.contains("_layersOrientation")) {
        if (coilJson["_layersOrientation"].is_object()) {
            std::map<std::string, WindingOrientation> layersOrientationPerSection;
            for (const auto& [key, value] : coilJson["_layersOrientation"].items()) {
                layersOrientationPerSection[key] = value;
            }
            for (const auto& [sectionName, layerOrientation] : layersOrientationPerSection) {
                coil.set_layers_orientation(layerOrientation, sectionName);
            }
        }
        else if (coilJson["_layersOrientation"].is_array()) {
            if (!config.pattern.empty() && config.repetitions > 0) {
                coil.wind_by_sections(config.proportionPerWinding, config.pattern, config.repetitions);
            }
            if (coil.get_sections_description()) {
                auto sections = coil.get_sections_description_conduction();
                std::vector<WindingOrientation> layersOrientationPerSection;
                for (const auto& elem : coilJson["_layersOrientation"]) {
                    layersOrientationPerSection.push_back(WindingOrientation(elem));
                }
                for (size_t sectionIndex = 0; sectionIndex < sections.size(); ++sectionIndex) {
                    if (sectionIndex < layersOrientationPerSection.size()) {
                        coil.set_layers_orientation(layersOrientationPerSection[sectionIndex], sections[sectionIndex].get_name());
                    }
                }
            }
        }
        else {
            WindingOrientation layerOrientation(coilJson["_layersOrientation"]);
            coil.set_layers_orientation(layerOrientation);
        }
    }
    
    // Handle _turnsAlignment: can be object, array, or single value
    if (coilJson.contains("_turnsAlignment")) {
        if (coilJson["_turnsAlignment"].is_object()) {
            std::map<std::string, CoilAlignment> turnsAlignmentPerSection;
            for (const auto& [key, value] : coilJson["_turnsAlignment"].items()) {
                turnsAlignmentPerSection[key] = value;
            }
            for (const auto& [sectionName, turnsAlignment] : turnsAlignmentPerSection) {
                coil.set_turns_alignment(turnsAlignment, sectionName);
            }
        }
        else if (coilJson["_turnsAlignment"].is_array()) {
            if (!config.pattern.empty() && config.repetitions > 0) {
                coil.wind_by_sections(config.proportionPerWinding, config.pattern, config.repetitions);
            }
            if (coil.get_sections_description()) {
                auto sections = coil.get_sections_description_conduction();
                std::vector<CoilAlignment> turnsAlignmentPerSection;
                for (const auto& elem : coilJson["_turnsAlignment"]) {
                    turnsAlignmentPerSection.push_back(CoilAlignment(elem));
                }
                for (size_t sectionIndex = 0; sectionIndex < sections.size(); ++sectionIndex) {
                    if (sectionIndex < turnsAlignmentPerSection.size()) {
                        coil.set_turns_alignment(turnsAlignmentPerSection[sectionIndex], sections[sectionIndex].get_name());
                    }
                }
            }
        }
        else {
            CoilAlignment turnsAlignment(coilJson["_turnsAlignment"]);
            coil.set_turns_alignment(turnsAlignment);
        }
    }
    
    // Handle _sectionsAlignment
    if (coilJson.contains("_sectionsAlignment")) {
        if (!coilJson["_sectionsAlignment"].is_object() && !coilJson["_sectionsAlignment"].is_array()) {
            CoilAlignment sectionsAlignment(coilJson["_sectionsAlignment"]);
            coil.set_section_alignment(sectionsAlignment);
        }
    }
    
    // Re-set bobbin and functional description after wind_by_sections calls
    coil.set_bobbin(coilJson["bobbin"]);
    coil.set_functional_description(coilFunctionalDescription);
    
    // Wind the coil with appropriate parameters
    if (config.windCoil) {
        if (config.proportionPerWinding.size() == coilFunctionalDescription.size()) {
            if (!config.pattern.empty() && config.repetitions > 0) {
                coil.wind(config.proportionPerWinding, config.pattern, config.repetitions);
            }
            else if (config.repetitions > 0) {
                coil.wind(config.repetitions);
            }
            else {
                coil.wind();
            }
        }
        else {
            if (!config.pattern.empty() && config.repetitions > 0) {
                coil.wind(config.pattern, config.repetitions);
            }
            else if (config.repetitions > 0) {
                coil.wind(config.repetitions);
            }
            else {
                coil.wind();
            }
        }
    }
    
    return coil;
}

OpenMagnetics::Inputs create_quick_test_inputs(const QuickInputsConfig& config) {
    return OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        config.frequency,
        config.magnetizingInductance,
        config.temperature,
        config.label,
        config.peakToPeak,
        config.dutyCycle,
        config.offset);
}

OpenMagnetics::Magnetic create_quick_test_magnetic(const QuickMagneticConfig& config) {
    std::vector<OpenMagnetics::Wire> wires;
    if (config.wireNames.empty()) {
        // Default to "Round 2.00 - Grade 1" for each winding
        auto wire = find_wire_by_name("Round 2.00 - Grade 1");
        for (size_t i = 0; i < config.numberTurns.size(); ++i) {
            wires.push_back(wire);
        }
    } else {
        for (const auto& wireName : config.wireNames) {
            wires.push_back(find_wire_by_name(wireName));
        }
    }
    
    auto coil = OpenMagnetics::Coil::create_quick_coil(config.coreShapeName, config.numberTurns, config.numberParallels, wires);
    
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagnetics::Core::create_quick_core(config.coreShapeName, config.coreMaterialName, gapping, config.numberStacks);
    
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    
    return magnetic;
}


OpenMagnetics::Inputs scale_current(OpenMagnetics::Inputs inputs, double factor) {
    auto operatingPoints = inputs.get_operating_points();
    for (auto& operatingPoint : operatingPoints) {
        auto excitations = operatingPoint.get_excitations_per_winding();
        for (auto& excitation : excitations) {
            auto current = excitation.get_current().value();
            auto waveform = current.get_waveform().value();
            auto data = waveform.get_data();
            for (auto& datum : data) datum *= factor;
            waveform.set_data(data);
            SignalDescriptor scaled;
            scaled.set_waveform(waveform);
            excitation.set_current(scaled);
        }
        operatingPoint.set_excitations_per_winding(excitations);
    }
    inputs.set_operating_points(operatingPoints);
    return inputs;
}

} // namespace OpenMagneticsTesting
