#include "support/Painter.h"
#include "support/CciCoordinatesData.h"
#include "support/Utils.h"
#include "json.hpp"
#include "TestingUtils.h"
#include "Fixtures.h"
#include "physical_models/WindingLosses.h"
#include "physical_models/StrayCapacitance.h"
#include "physical_models/LeakageInductance.h"
#include "physical_models/MagneticField.h"
#include "physical_models/CoreMagneticFluxDensity.h"
#include "physical_models/CoreLosses.h"
#include <magic_enum.hpp>
#include "constructive_models/Bobbin.h"
#include "support/CoilMesher.h"
#include <source_location>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <fstream>
#include <limits>
#include <numbers>
#include <regex>
#include <string>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <chrono>
#include <thread>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>

using namespace MAS;
using namespace OpenMagnetics;

namespace { 
    const auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");

    TEST_CASE("Test_Painter_Contour_Many_Turns", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        OpenMagneticsTesting::PainterTestConfig config;
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_Many_Turns.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        // painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_Many_Turns_Logarithmic_Scale", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        OpenMagneticsTesting::PainterTestConfig config;
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_Many_Turns_Logarithmic_Scale.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(true);
        settings.set_painter_include_fringing(true);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_Many_Turns_No_Fringing", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        OpenMagneticsTesting::PainterTestConfig config;
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);
 
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_Many_Turns_No_Fringing.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_Many_Turns_Limit_Scale", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        OpenMagneticsTesting::PainterTestConfig config;
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_Many_Turns_Limit_Scale.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);
        settings.set_painter_maximum_value_colorbar(25500);
        settings.set_painter_minimum_value_colorbar(0);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_One_Turn", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        OpenMagneticsTesting::PainterTestConfig config;
        config.numberTurns = {1};
        config.numberParallels = {1};
        config.interleavingLevel = 1;
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_One_Turn.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(true);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_One_Turn_Rectangular", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        OpenMagneticsTesting::PainterTestConfig config;
        config.numberTurns = {1};
        config.numberParallels = {1};
        config.interleavingLevel = 1;
        config.wireNames = {"Rectangular 2.36x1.12 - Grade 1"};
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_One_Turn_Rectangular.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_Many_Turns_Rectangular", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        OpenMagneticsTesting::PainterTestConfig config;
        config.numberTurns = {10};
        config.numberParallels = {1};
        config.interleavingLevel = 1;
        config.turnsAlignment = CoilAlignment::SPREAD;
        config.wireNames = {"Rectangular 4.50x0.90 - Grade 1"};
        config.compactCoil = false;
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_Many_Turns_Rectangular.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_One_Turn_Foil", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {1};
        std::vector<int64_t> numberParallels = {1};
        // std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        // auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        OpenMagnetics::Wire wire = find_wire_by_name("Foil 0.15");
        DimensionWithTolerance dimensionWithTolerance;
        dimensionWithTolerance.set_nominal(0.010);
        wire.set_conducting_height(dimensionWithTolerance);
        wire.set_outer_width(wire.get_conducting_width().value());
        wire.set_outer_height(dimensionWithTolerance);
        auto wires = std::vector<OpenMagnetics::Wire>({wire});
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_One_Turn_Foil.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Contour_Many_Turns_Foil", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {10};
        std::vector<int64_t> numberParallels = {1};
        // std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        // auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        OpenMagnetics::Wire wire = find_wire_by_name("Foil 0.15");
        DimensionWithTolerance dimensionWithToleranceHeight;
        dimensionWithToleranceHeight.set_nominal(0.010);
        wire.set_conducting_height(dimensionWithToleranceHeight);
        DimensionWithTolerance dimensionWithToleranceWidth;
        dimensionWithToleranceWidth.set_nominal(0.15e-3);
        wire.set_outer_width(dimensionWithToleranceWidth);
        wire.set_outer_height(dimensionWithToleranceHeight);
        auto wires = std::vector<OpenMagnetics::Wire>({wire});
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Contour_Many_Turns_Foil.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Text_Color", "[support][painter][magnetic-field-painter][rectangular-winding-window][smoke-test]") {
        std::vector<int64_t> numberTurns = {10};
        std::vector<int64_t> numberParallels = {1};
        // std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        // auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        OpenMagnetics::Wire wire = find_wire_by_name("Foil 0.15");
        DimensionWithTolerance dimensionWithToleranceHeight;
        dimensionWithToleranceHeight.set_nominal(0.010);
        wire.set_conducting_height(dimensionWithToleranceHeight);
        DimensionWithTolerance dimensionWithToleranceWidth;
        dimensionWithToleranceWidth.set_nominal(0.15e-3);
        wire.set_outer_width(dimensionWithToleranceWidth);
        wire.set_outer_height(dimensionWithToleranceHeight);
        auto wires = std::vector<OpenMagnetics::Wire>({wire});
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Text_Color.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        settings.set_painter_color_text("0xFF0000");
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Coil_Magnetic_Field_Painter_Web_0", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        clear_databases();

        auto json_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_magnetic_field_painter_web_0.json");
        std::ifstream json_file(json_path);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file));
        auto json_path_609 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_magnetic_field_painter_web_0_609.json");
        std::ifstream json_file_609(json_path_609);
        MAS::OperatingPoint operatingPoint(json::parse(json_file_609));
        // settings.set_painter_simple_litz(false);
        // settings.set_painter_advanced_litz(false);

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Magnetic_Field_Painter_Web_0.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            painter.paint_magnetic_field(operatingPoint, magnetic);
            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Magnetic_Field_Basic_Painter", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {14, 16};
        std::vector<int64_t> numberParallels = {1, 1};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Magnetic_Field_Basic_Painter.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            settings.set_painter_include_fringing(true);
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Magnetic_Field_Basic_Painter_Planar", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "leakage_inductance_planar.json");
        OpenMagnetics::Mas mas;
        OpenMagnetics::from_file(path, mas);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Magnetic_Field_Basic_Painter_Planar.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            settings.set_painter_include_fringing(false);
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Electric_Field_Basic_Painter", "[support][painter][electric-field-painter][rectangular-winding-window][smoke-test]") {
        std::vector<int64_t> numberTurns = {14, 16};
        std::vector<int64_t> numberParallels = {1, 1};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Electric_Field_Basic_Painter.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            settings.set_painter_include_fringing(false);
                        painter.paint_electric_field(inputs.get_operating_point(0), magnetic);
            
            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Electric_Field_Basic_Painter_Planar", "[support][painter][electric-field-painter][rectangular-winding-window]") {

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "leakage_inductance_planar.json");
        OpenMagnetics::Mas mas;
        OpenMagnetics::from_file(path, mas);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Electric_Field_Basic_Painter_Planar.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            settings.set_painter_include_fringing(false);
                        painter.paint_electric_field(inputs.get_operating_point(0), magnetic);
            
            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Wire_Losses_Basic_Painter", "[support][painter][wire-losses-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {14, 16};
        std::vector<int64_t> numberParallels = {1, 1};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Wire_Losses_Basic_Painter.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.paint_wire_losses(magnetic, std::nullopt, inputs.get_operating_point(0));
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }


    TEST_CASE("Test_Coil_Wire_Losses_Basic_Painter_Planar", "[support][painter][wire-losses-painter][rectangular-winding-window]") {

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "leakage_inductance_planar.json");
        OpenMagnetics::Mas mas;
        OpenMagnetics::from_file(path, mas);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Wire_Losses_Basic_Painter_Planar.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.paint_wire_losses(magnetic, std::nullopt, inputs.get_operating_point(0));
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Wire_Losses_NaN_MAS", "[support][painter][wire-losses-painter][nan-detection][diagnostic]" "[smoke-test]") {
        // Load the problematic MAS file that has NaN values in winding losses
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_nan_losses_per_turn.json");
        
        // Use mas_loader to load the MAS file
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        SECTION("Paint wire losses and check for NaN values") {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Wire_Losses_NaN_MAS.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            // NOTE: Don't call paint_coil_turns here because paint_wire_losses
            // will draw the turns with loss colors. Calling paint_coil_turns first
            // would draw copper-colored turns that cover the loss colors.
            
            // This paints the wire losses - turns are drawn with colors from 
            // blue (low loss) to red (high loss)
            painter.paint_wire_losses(magnetic, std::nullopt, inputs.get_operating_point(0));
            
            painter.export_svg();

            std::cout << "\n=== Checking turns in coil ===" << std::endl;
            if (magnetic.get_coil().get_turns_description()) {
                auto turns = magnetic.get_coil().get_turns_description().value();
                std::cout << "Total turns in coil: " << turns.size() << std::endl;
                
                int primaryCount = 0;
                int secondaryCount = 0;
                int validShape = 0;
                int invalidShape = 0;
                int hasCoords = 0;
                int noCoords = 0;
                int hasDims = 0;
                int noDims = 0;
                
                for (size_t i = 0; i < turns.size(); ++i) {
                    std::string name = turns[i].get_name();
                    if (name.find("Primary") != std::string::npos) {
                        primaryCount++;
                        // Check shape
                        if (turns[i].get_cross_sectional_shape().has_value()) {
                            validShape++;
                        } else {
                            invalidShape++;
                        }
                        // Check coordinates
                        if (turns[i].get_coordinates().size() >= 2) {
                            hasCoords++;
                        } else {
                            noCoords++;
                        }
                        // Check dimensions
                        if (turns[i].get_dimensions().has_value() && turns[i].get_dimensions().value().size() > 0) {
                            hasDims++;
                        } else {
                            noDims++;
                        }
                    } else if (name.find("Secondary") != std::string::npos) {
                        secondaryCount++;
                    }
                }
                std::cout << "Primary turns: " << primaryCount << std::endl;
                std::cout << "  Valid shape: " << validShape << std::endl;
                std::cout << "  Has coordinates: " << hasCoords << std::endl;
                std::cout << "  Has dimensions: " << hasDims << std::endl;
                std::cout << "Secondary turns: " << secondaryCount << std::endl;
            }

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
            
            // Check if mas has outputs with winding losses (outputs are on Mas, not Magnetic)
            std::cout << "\n=== Checking turn name matching between coil and losses ===" << std::endl;
            // Check if turn names in coil match turn names in losses
            if (magnetic.get_coil().get_turns_description() && mas.get_outputs().size() > 0) {
                auto turns = magnetic.get_coil().get_turns_description().value();
                auto outputs = mas.get_outputs()[0];
                
                if (outputs.get_winding_losses().has_value() && outputs.get_winding_losses()->get_winding_losses_per_turn().has_value()) {
                    auto lossesPerTurn = outputs.get_winding_losses()->get_winding_losses_per_turn().value();
                    
                    std::map<std::string, bool> lossNames;
                    for (const auto& loss : lossesPerTurn) {
                        if (loss.get_name().has_value()) {
                            lossNames[loss.get_name().value()] = true;
                        }
                    }
                    
                    int matched = 0;
                    int notMatched = 0;
                    std::vector<std::string> unmatchedNames;
                    
                    for (size_t i = 0; i < turns.size() && i < 10; ++i) {
                        std::string turnName = turns[i].get_name();
                        bool found = lossNames.find(turnName) != lossNames.end();
                        if (found) {
                            matched++;
                        } else {
                            notMatched++;
                            if (unmatchedNames.size() < 5) {
                                unmatchedNames.push_back(turnName);
                            }
                        }
                    }
                    
                    std::cout << "Turn name matching (first 10): " << matched << " matched, " << notMatched << " not matched" << std::endl;
                    if (!unmatchedNames.empty()) {
                        std::cout << "Unmatched turn names:" << std::endl;
                        for (const auto& name : unmatchedNames) {
                            std::cout << "  " << name << std::endl;
                        }
                    }
                }
            }
            
            std::cout << "\n=== Checking PRE-CALCULATED losses from MAS file ===" << std::endl;
            if (mas.get_outputs().size() > 0) {
                auto outputs = mas.get_outputs()[0];
                if (outputs.get_winding_losses().has_value()) {
                    auto windingLosses = outputs.get_winding_losses().value();
                    
                    std::cout << "Pre-calculated total winding losses: " << windingLosses.get_winding_losses() << std::endl;
                    
                    if (windingLosses.get_winding_losses_per_turn().has_value()) {
                        auto lossesPerTurn = windingLosses.get_winding_losses_per_turn().value();
                        
                        bool foundNaN = false;
                        std::vector<std::string> nanTurnNames;
                        int nanCount = 0;
                        
                        for (size_t i = 0; i < lossesPerTurn.size() && i < 10; ++i) {
                            double totalLoss = WindingLosses::get_total_winding_losses(lossesPerTurn[i]);
                            std::string turnName = lossesPerTurn[i].get_name().value_or("Turn_" + std::to_string(i));
                            
                            std::cout << "  " << turnName << ": " << totalLoss;
                            if (std::isnan(totalLoss)) {
                                std::cout << " [NaN]";
                                foundNaN = true;
                                nanTurnNames.push_back(turnName);
                                nanCount++;
                                
                                // Debug: Check which component is NaN
                                if (lossesPerTurn[i].get_skin_effect_losses()) {
                                    auto skinLosses = lossesPerTurn[i].get_skin_effect_losses()->get_losses_per_harmonic();
                                    std::cout << "\n    Skin effect (" << skinLosses.size() << " harmonics):";
                                    for (size_t h = 0; h < skinLosses.size(); ++h) {
                                        std::cout << " " << skinLosses[h];
                                        if (std::isnan(skinLosses[h])) {
                                            std::cout << "[NaN-h" << h << "]";
                                        }
                                    }
                                }
                            }
                            std::cout << std::endl;
                        }
                        
                        std::cout << "\nPre-calculated: Found " << nanCount << " turns with NaN" << std::endl;
                        
                        // Now re-calculate losses to compare
                        std::cout << "\n=== Re-calculating losses from magnetic and inputs ===" << std::endl;
                        WindingLosses recalc;
                        auto op = inputs.get_operating_point(0);
                        double temp = op.get_conditions().get_ambient_temperature();
                        auto newLosses = recalc.calculate_losses(magnetic, op, temp);
                        
                        std::cout << "Re-calculated total winding losses: " << newLosses.get_winding_losses() << std::endl;
                        
                        if (newLosses.get_winding_losses_per_turn().has_value()) {
                            auto newLossesPerTurn = newLosses.get_winding_losses_per_turn().value();
                            int newNanCount = 0;
                            
                            for (size_t i = 0; i < newLossesPerTurn.size() && i < 10; ++i) {
                                double totalLoss = WindingLosses::get_total_winding_losses(newLossesPerTurn[i]);
                                if (std::isnan(totalLoss)) {
                                    newNanCount++;
                                }
                            }
                            std::cout << "Re-calculated: Found " << newNanCount << " turns with NaN" << std::endl;
                        }
                        
                        CHECK_FALSE(foundNaN);
                    }
                }
            }
            
            // Check turn names in coil vs losses
            std::cout << "\n=== Checking turn name matching ===" << std::endl;
            if (magnetic.get_coil().get_turns_description()) {
                auto turns = magnetic.get_coil().get_turns_description().value();
                std::cout << "Total turns in coil: " << turns.size() << std::endl;
                std::cout << "First 10 turn names in coil:" << std::endl;
                for (size_t i = 0; i < turns.size() && i < 10; ++i) {
                    std::cout << "  Turn " << i << ": " << turns[i].get_name() << std::endl;
                }
            }
        }
        
        SECTION("Debug loss values") {
            // Calculate losses to see what values we get
            WindingLosses windingLossesCalc;
            
            std::cout << "\n=== DEBUG: Current waveform harmonics ===" << std::endl;
            auto excitation = inputs.get_operating_point(0).get_excitations_per_winding()[0];
            if (excitation.get_current()->get_harmonics()) {
                auto harmonics = excitation.get_current()->get_harmonics().value();
                std::cout << "Number of harmonics: " << harmonics.get_amplitudes().size() << std::endl;
                for (size_t i = 0; i < harmonics.get_amplitudes().size(); ++i) {
                    std::cout << "  Harmonic " << i << ": freq=" << harmonics.get_frequencies()[i] 
                              << ", amp=" << harmonics.get_amplitudes()[i];
                    if (std::isnan(harmonics.get_amplitudes()[i])) {
                        std::cout << " [NaN]";
                    }
                    std::cout << std::endl;
                }
            }
            
            auto losses = windingLossesCalc.calculate_losses(magnetic, inputs.get_operating_point(0), 
                                                           inputs.get_operating_point(0).get_conditions().get_ambient_temperature());
            
            std::cout << "\n=== DEBUG: Calculated winding losses ===" << std::endl;
            std::cout << "Total winding losses: " << losses.get_winding_losses() << std::endl;
            
            if (losses.get_winding_losses_per_turn().has_value()) {
                auto lossesPerTurn = losses.get_winding_losses_per_turn().value();
                
                std::cout << "\nLosses per turn (" << lossesPerTurn.size() << " turns):" << std::endl;
                int zeroCount = 0;
                int nanCount = 0;
                int negativeCount = 0;
                int validCount = 0;
                
                // Show ALL turns, not just first 10
                for (size_t i = 0; i < lossesPerTurn.size(); ++i) {
                    double totalLoss = WindingLosses::get_total_winding_losses(lossesPerTurn[i]);
                    std::string turnName = lossesPerTurn[i].get_name().value_or("Turn_" + std::to_string(i));
                    
                    std::cout << "  " << turnName << ": " << totalLoss;
                    
                    if (std::isnan(totalLoss)) {
                        std::cout << " [NaN]";
                        nanCount++;
                    } else if (totalLoss < 0) {
                        std::cout << " [NEGATIVE]";
                        negativeCount++;
                    } else if (totalLoss == 0) {
                        std::cout << " [ZERO]";
                        zeroCount++;
                    } else {
                        std::cout << " [VALID]";
                        validCount++;
                    }
                    std::cout << std::endl;
                    
                    // Check individual loss components
                    if (lossesPerTurn[i].get_ohmic_losses()) {
                        std::cout << "    Ohmic: " << lossesPerTurn[i].get_ohmic_losses()->get_losses() << std::endl;
                    }
                    if (lossesPerTurn[i].get_skin_effect_losses()) {
                        auto skin = lossesPerTurn[i].get_skin_effect_losses()->get_losses_per_harmonic();
                        std::cout << "    Skin effect (" << skin.size() << " harmonics):";
                        for (auto s : skin) std::cout << " " << s;
                        std::cout << std::endl;
                    }
                    if (lossesPerTurn[i].get_proximity_effect_losses()) {
                        auto prox = lossesPerTurn[i].get_proximity_effect_losses()->get_losses_per_harmonic();
                        std::cout << "    Proximity effect (" << prox.size() << " harmonics):";
                        for (auto p : prox) std::cout << " " << p;
                        std::cout << std::endl;
                    }
                }
                
                std::cout << "\nSummary: " << validCount << " valid, " << zeroCount << " zero, " 
                          << negativeCount << " negative, " << nanCount << " NaN" << std::endl;
            }
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_T_Core", "[support][painter][magnetic-painter][round-winding-window]") { 
        clear_databases();
        settings.set_coil_try_rewind(false);
        std::vector<int64_t> numberTurns = {12, 12};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "T 80/20/50";
        std::string coreMaterial = "3C97"; 
        settings.set_coil_delimit_and_compact(false);
        auto emptyGapping = json::array();

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel,
                                                        WindingOrientation::OVERLAPPING,
                                                        WindingOrientation::OVERLAPPING,
                                                        CoilAlignment::SPREAD,
                                                        CoilAlignment::SPREAD
                                                        );
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, emptyGapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_T_Core.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        // painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_T_Core_Overlapping", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();
        std::vector<int64_t> numberTurns = {2, 2};
        std::vector<int64_t> numberParallels = {1, 1};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "T 80/20/50";
        std::string coreMaterial = "3C97"; 
        settings.set_coil_delimit_and_compact(false);
        auto emptyGapping = json::array();

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, WindingOrientation::OVERLAPPING);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, emptyGapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_T_Core_Overlapping.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_T_Core_Contiguous", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();
        std::vector<int64_t> numberTurns = {72, 72};
        std::vector<int64_t> numberParallels = {1, 1};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "T 80/20/50";
        std::string coreMaterial = "3C97";
        // settings.set_coil_delimit_and_compact(false);
        auto emptyGapping = json::array();

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, WindingOrientation::CONTIGUOUS);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, emptyGapping, numberStacks, coreMaterial);

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_T_Core_Contiguous_turns.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);

            painter.paint_core(magnetic);
            // painter.paint_coil_sections(magnetic);
            // painter.paint_coil_layers(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

        }
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_T_Core_Contiguous_layers.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);

            painter.paint_core(magnetic);
            // painter.paint_coil_sections(magnetic);
            painter.paint_coil_layers(magnetic);
            // painter.paint_coil_turns(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
            settings.reset();
        }
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_T_Core_Contiguous_sections.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);

            painter.paint_core(magnetic);
            painter.paint_coil_sections(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
            settings.reset();
        }
    }

    TEST_CASE("Test_Painter_T_Core_Contiguous_Sections_With_Margin", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();
        std::vector<int64_t> numberTurns = {2, 2};
        std::vector<int64_t> numberParallels = {1, 1};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "T 80/20/50";
        std::string coreMaterial = "3C97"; 
        settings.set_coil_delimit_and_compact(false);
        settings.set_painter_draw_spacer(false);
        auto emptyGapping = json::array();

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, WindingOrientation::CONTIGUOUS);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, emptyGapping, numberStacks, coreMaterial);

        double margin = 0.005;
        coil.add_margin_to_section_by_index(0, std::vector<double>{margin, margin});
        coil.add_margin_to_section_by_index(1, std::vector<double>{margin * 1.5, margin * 0.5});
        coil.add_margin_to_section_by_index(2, std::vector<double>{margin * 0.5, margin * 3.5});
        coil.add_margin_to_section_by_index(3, std::vector<double>{margin * 3.5, margin * 3.5});

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_T_Core_Contiguous_Sections_With_Margin.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_coil_sections(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_T_Core_Contiguous_Sections_With_Spacer", "[support][painter][magnetic-painter][round-winding-window][smoke-test]") {
        clear_databases();
        std::vector<int64_t> numberTurns = {2, 2};
        std::vector<int64_t> numberParallels = {1, 1};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "T 80/20/50";
        std::string coreMaterial = "3C97"; 
        settings.set_coil_delimit_and_compact(false);
        settings.set_painter_draw_spacer(true);
        auto emptyGapping = json::array();

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, WindingOrientation::CONTIGUOUS);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, emptyGapping, numberStacks, coreMaterial);

        double margin = 0.001;
        coil.add_margin_to_section_by_index(0, std::vector<double>{margin, margin});
        coil.add_margin_to_section_by_index(1, std::vector<double>{margin * 1.5, margin * 0.5});
        coil.add_margin_to_section_by_index(2, std::vector<double>{margin * 0.5, margin * 3.5});
        coil.add_margin_to_section_by_index(3, std::vector<double>{margin * 3.5, margin * 3.5});

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_T_Core_Contiguous_Sections_With_Spacer.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_coil_sections(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_0", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();

        OpenMagnetics::Magnetic magnetic(OpenMagneticsTesting::fixtures::get_json("test-coil-painter-web-0-magnetic"));
        // settings.set_painter_simple_litz(false);
        // settings.set_painter_advanced_litz(false);

        {
            auto outFile = outputFilePath;
            outFile.append("Test_Coil_Painter_Web_0.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_1", "[support][painter][magnetic-painter][round-winding-window][smoke-test]") {
        clear_databases();

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_1.svg");
        std::filesystem::remove(outFile);
        auto json_path_1429 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_painter_web_1_1429.json");
        std::ifstream json_file_1429(json_path_1429);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_1429));

        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_2", "[support][painter][magnetic-painter][round-winding-window][smoke-test]") {
        clear_databases();
        // settings.set_coil_delimit_and_compact(false);

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_2.svg");
        std::filesystem::remove(outFile);
        auto json_path_1446 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_painter_web_2_1446.json");
        std::ifstream json_file_1446(json_path_1446);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_1446));

        magnetic.get_mutable_coil().set_layers_orientation(WindingOrientation::OVERLAPPING, "Primary section 0");
        magnetic.get_mutable_coil().set_layers_orientation(WindingOrientation::CONTIGUOUS, "Secondary section 0");
        magnetic.get_mutable_coil().set_turns_alignment(CoilAlignment::INNER_OR_TOP, "Primary section 0");
        magnetic.get_mutable_coil().set_turns_alignment(CoilAlignment::OUTER_OR_BOTTOM, "Secondary section 0");

        magnetic.get_mutable_coil().clear();
        magnetic.get_mutable_coil().wind();
        // magnetic.get_mutable_coil().delimit_and_compact();

        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_3", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();
        // settings.set_coil_delimit_and_compact(false);

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_3.svg");
        std::filesystem::remove(outFile);
        auto json_path_1473 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_painter_web_3_1473.json");
        std::ifstream json_file_1473(json_path_1473);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_1473));
        OperatingPoint operatingPoint(json::parse(R"({"name": "Operating Point No. 1", "conditions": {"ambientTemperature": 42}, "excitationsPerWinding": [{"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular", "acEffectiveFrequency": 110746.40291779551, "effectiveFrequency": 110746.40291779551, "peak": 5, "rms": 2.8874560332150576, "thd": 0.12151487440704967}, "harmonics": {"amplitudes": [1.1608769501236793e-14, 4.05366124583194, 1.787369544444173e-15, 0.4511310569983995, 9.749053004706756e-16, 0.16293015292554872, 4.036157626725542e-16, 0.08352979924600704, 3.4998295008010614e-16, 0.0508569581336163, 3.1489164048780735e-16, 0.034320410449418075, 3.142469873118059e-16, 0.024811988673843106, 2.3653352035940994e-16, 0.018849001010678823, 2.9306524147249266e-16, 0.014866633059596499, 1.796485796132569e-16, 0.012077180559557785, 1.6247782523152451e-16, 0.010049063750920609, 1.5324769149805092e-16, 0.008529750975091871, 1.0558579733068502e-16, 0.007363501410705499, 7.513269775674661e-17, 0.006450045785294609, 5.871414177162291e-17, 0.005722473794997712, 9.294731722001391e-17, 0.005134763398167541, 1.194820309200107e-16, 0.004654430423785411, 8.2422739080512e-17, 0.004258029771397032, 9.5067306351894e-17, 0.0039283108282380024, 1.7540347128474968e-16, 0.0036523670873925395, 9.623794010508822e-17, 0.0034204021424253787, 1.4083470894369491e-16, 0.0032248884817922927, 1.4749333016985644e-16, 0.0030599828465501895, 1.0448590642474364e-16, 0.002921112944200383, 7.575487373767413e-18, 0.002804680975178716, 7.419510610361002e-17, 0.0027078483284668376, 3.924741709073613e-17, 0.0026283777262804953, 2.2684279102637236e-17, 0.0025645167846443107, 8.997077625295079e-17, 0.0025149120164513483, 7.131074184849219e-17, 0.0024785457043284276, 9.354417496250849e-17, 0.0024546904085875065, 1.2488589642405877e-16, 0.0024428775264784264], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular", "acEffectiveFrequency": 591485.5360118389, "effectiveFrequency": 553357.3374711702, "peak": 70.5, "rms": 51.572309672924284, "thd": 0.4833151484524849}, "harmonics": {"amplitudes": [24.2890625, 57.92076613061847, 1.421875, 19.27588907896988, 1.421875, 11.528257939603122, 1.421875, 8.194467538528329, 1.421875, 6.331896912839248, 1.421875, 5.137996046859012, 1.421875, 4.304077056139349, 1.421875, 3.6860723299088454, 1.421875, 3.207698601961777, 1.421875, 2.8247804703632298, 1.421875, 2.509960393415185, 1.421875, 2.2453859950684323, 1.421875, 2.01890737840567, 1.421875, 1.8219644341144872, 1.421875, 1.6483482744897402, 1.421875, 1.4934420157473332, 1.421875, 1.3537375367153817, 1.421875, 1.2265178099275544, 1.421875, 1.1096421410704556, 1.421875, 1.0013973584174929, 1.421875, 0.9003924136274832, 1.421875, 0.8054822382572133, 1.421875, 0.7157117294021269, 1.421875, 0.6302738400635857, 1.421875, 0.5484777114167545, 1.421875, 0.46972405216147894, 1.421875, 0.3934858059809043, 1.421875, 0.31929270856030145, 1.421875, 0.24671871675852053, 1.421875, 0.17537155450693565, 1.421875, 0.10488380107099537, 1.421875, 0.034905072061178544], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"ancillaryLabel": null, "data": [-5, 5, -5], "numberPeriods": null, "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular", "acEffectiveFrequency": 110746.40291779551, "effectiveFrequency": 110746.40291779551, "peak": 5, "rms": 2.8874560332150576, "thd": 0.12151487440704967}, "harmonics": {"amplitudes": [1.1608769501236793e-14, 4.05366124583194, 1.787369544444173e-15, 0.4511310569983995, 9.749053004706756e-16, 0.16293015292554872, 4.036157626725542e-16, 0.08352979924600704, 3.4998295008010614e-16, 0.0508569581336163, 3.1489164048780735e-16, 0.034320410449418075, 3.142469873118059e-16, 0.024811988673843106, 2.3653352035940994e-16, 0.018849001010678823, 2.9306524147249266e-16, 0.014866633059596499, 1.796485796132569e-16, 0.012077180559557785, 1.6247782523152451e-16, 0.010049063750920609, 1.5324769149805092e-16, 0.008529750975091871, 1.0558579733068502e-16, 0.007363501410705499, 7.513269775674661e-17, 0.006450045785294609, 5.871414177162291e-17, 0.005722473794997712, 9.294731722001391e-17, 0.005134763398167541, 1.194820309200107e-16, 0.004654430423785411, 8.2422739080512e-17, 0.004258029771397032, 9.5067306351894e-17, 0.0039283108282380024, 1.7540347128474968e-16, 0.0036523670873925395, 9.623794010508822e-17, 0.0034204021424253787, 1.4083470894369491e-16, 0.0032248884817922927, 1.4749333016985644e-16, 0.0030599828465501895, 1.0448590642474364e-16, 0.002921112944200383, 7.575487373767413e-18, 0.002804680975178716, 7.419510610361002e-17, 0.0027078483284668376, 3.924741709073613e-17, 0.0026283777262804953, 2.2684279102637236e-17, 0.0025645167846443107, 8.997077625295079e-17, 0.0025149120164513483, 7.131074184849219e-17, 0.0024785457043284276, 9.354417496250849e-17, 0.0024546904085875065, 1.2488589642405877e-16, 0.0024428775264784264], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}, "voltage": {"waveform": {"ancillaryLabel": null, "data": [-50, 50, 50, -50, -50], "numberPeriods": null, "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular", "acEffectiveFrequency": 591485.536011839, "effectiveFrequency": 591449.4202715514, "peak": 50, "rms": 50, "thd": 0.48331514845248497}, "harmonics": {"amplitudes": [0.78125, 63.64919355013018, 1.5625, 21.18229569117569, 1.5625, 12.668415318245188, 1.5625, 9.004909382998164, 1.5625, 6.958128475647527, 1.5625, 5.646149502042871, 1.5625, 4.729755006746538, 1.5625, 4.050628933965765, 1.5625, 3.524943518639316, 1.5625, 3.104154363036517, 1.5625, 2.7581982345221827, 1.5625, 2.467457137437843, 1.5625, 2.2185795367095267, 1.5625, 2.0021587188071255, 1.5625, 1.8113717302085082, 1.5625, 1.6411450722498175, 1.5625, 1.487623666720196, 1.5625, 1.3478217691511587, 1.5625, 1.2193869682092893, 1.5625, 1.100436657601639, 1.5625, 0.9894422127774558, 1.5625, 0.8851453167661671, 1.5625, 0.7864964059364037, 1.5625, 0.6926086154544899, 1.5625, 0.60272275979863, 1.5625, 0.5161802771005264, 1.5625, 0.43240198459440116, 1.5625, 0.3508711083080249, 1.5625, 0.27111946896540395, 1.5625, 0.192715993963664, 1.5625, 0.11525692425384548, 1.5625, 0.03835722204524927], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}]})"));

        Painter painter(outFile);
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    // ABT #1759 (Alf 2026-10-11): with the default winding-loss model set per core type, leakage and the Painter's field
    // plot MUST work for every core type. One transformer per family, single parallel and (single-window families)
    // paralleled windings: leakage gives a positive value and the field paints. Counter-check: give the Painter the global
    // field/fringing pair with MMF_BOUNDARY as default and the toroid / multi-window rows throw; give leakage the global
    // fringing model and it throws once that model is MMF_BOUNDARY.
    namespace {
        struct DesignUnderTest {
            std::string name;
            OpenMagnetics::Magnetic magnetic;
            OperatingPoint operatingPoint;
        };

        OperatingPoint transformer_operating_point() {
            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 0.001, 25, WaveformLabel::TRIANGULAR, 100, 0.5, 0, {2.0});
            return inputs.get_operating_point(0);
        }

        DesignUnderTest quick_transformer(std::string shapeName, json gapping, std::vector<int64_t> numberParallels) {
            auto coil = OpenMagneticsTesting::get_quick_coil({20, 10}, numberParallels, shapeName, 1, WindingOrientation::OVERLAPPING,
                                                             WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED, CoilAlignment::INNER_OR_TOP);
            auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, "3C97");
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            return {shapeName + " x" + std::to_string(numberParallels[0]) + "/" + std::to_string(numberParallels[1]), magnetic, transformer_operating_point()};
        }

        // E 42/21/20 with one winding window per column: primary on the central column, secondary on a lateral one
        // (MultiColumnWinding_ECore_PrimaryCentral_SecondaryLateral). The central turns carry additionalCoordinates.
        DesignUnderTest multi_window_transformer(std::vector<int64_t> numberParallels) {
            settings.set_core_per_column_winding_windows(true);
            auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_ground_gap(0.0005), 1, "3C97");
            auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
            json coilJson;
            json bobbinJson;
            to_json(bobbinJson, bobbin);
            coilJson["bobbin"] = bobbinJson;
            coilJson["functionalDescription"] = json::array();
            coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 20}, {"numberParallels", numberParallels[0]},
                                                             {"isolationSide", "primary"}, {"wire", "Round 0.475 - Grade 1"}});
            coilJson["functionalDescription"].push_back(json{{"name", "Secondary"}, {"numberTurns", 10}, {"numberParallels", numberParallels[1]},
                                                             {"isolationSide", "secondary"}, {"wire", "Round 0.475 - Grade 1"}});
            OpenMagnetics::Coil coil(coilJson, false);
            coil.get_mutable_functional_description()[1].set_winding_window(2);
            coil.set_core_columns(core.get_processed_description()->get_columns());
            REQUIRE(coil.wind());
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            return {"E 42/21/20 multi-window x" + std::to_string(numberParallels[0]) + "/" + std::to_string(numberParallels[1]), magnetic,
                    transformer_operating_point()};
        }

        void check_leakage_and_field_paint(DesignUnderTest& design) {
            INFO(design.name);
            double leakage = 0;
            REQUIRE_NOTHROW(leakage = LeakageInductance().calculate_leakage_inductance(design.magnetic, 100000).get_leakage_inductance_per_winding()[0].get_nominal().value());
            CHECK(leakage > 0);
            double windingLosses = 0;
            REQUIRE_NOTHROW(windingLosses = WindingLosses().calculate_losses(design.magnetic, design.operatingPoint, 25).get_winding_losses());
            CHECK(windingLosses > 0);
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_Leakage_And_Field_Work_For_Every_Core_Type.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            settings.set_painter_number_points_x(20);
            settings.set_painter_number_points_y(20);
            REQUIRE_NOTHROW(painter.paint_magnetic_field(design.operatingPoint, design.magnetic));
            painter.paint_core(design.magnetic);
            painter.export_svg();
            REQUIRE(std::filesystem::exists(outFile));
        }
    }

    TEST_CASE("Test_Painter_Leakage_And_Field_Work_For_Every_Core_Type", "[support][painter][magnetic-field-painter][leakage-inductance][model-sets]") {
        auto gap = OpenMagneticsTesting::get_ground_gap(0.0005);
        std::vector<std::pair<std::string, json>> singleWindowFamilies = {
            {"E 42/21/20", gap}, {"ETD 34/17/11", gap}, {"PQ 26/25", gap}, {"RM 10", gap}, {"EP 17", gap}};
        for (auto& [shapeName, gapping] : singleWindowFamilies) {
            for (auto parallels : std::vector<std::vector<int64_t>>{{1, 1}, {2, 2}}) {
                settings.reset();
                clear_databases();
                auto design = quick_transformer(shapeName, gapping, parallels);
                check_leakage_and_field_paint(design);
            }
        }
        // ABT #1759: toroids and multi-window cores split their parallels by the explicit RESISTIVE model (no neutral
        // window frame); with parallels on either winding, winding losses, leakage and the field paint must all work.
        for (auto parallels : std::vector<std::vector<int64_t>>{{1, 1}, {2, 1}, {1, 2}, {2, 2}}) {
            settings.reset();
            clear_databases();
            auto toroid = quick_transformer("T 40/24/16", json::array(), parallels);
            check_leakage_and_field_paint(toroid);
            settings.reset();
            clear_databases();
            auto multiWindow = multi_window_transformer(parallels);
            check_leakage_and_field_paint(multiWindow);
        }
        {
            settings.reset();
            clear_databases();
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "leakage_inductance_planar.json");
            OpenMagnetics::Mas mas;
            OpenMagnetics::from_file(path, mas);
            auto planarInputs = mas.get_inputs();
            DesignUnderTest design{"planar (leakage_inductance_planar.json)", mas.get_magnetic(), planarInputs.get_operating_point(0)};
            check_leakage_and_field_paint(design);
        }
        settings.reset();
    }

    // ABT #1759 probe (hidden): which consumers throw NotImplemented for paralleled windings where the parallel current
    // split has no frame (855cd23e): toroid and multi-window, through winding losses, leakage and the field paint.
    TEST_CASE("Debug_Abt1759_Parallel_Split_Throw_Probe", "[.][abt1759-probe]") {
        auto probe = [](DesignUnderTest design) {
            auto run = [&](const std::string& consumer, auto&& call) {
                try {
                    call();
                    std::cout << "PROBE " << design.name << " " << consumer << " OK" << std::endl;
                }
                catch (const std::exception& e) {
                    std::cout << "PROBE " << design.name << " " << consumer << " THROWS " << e.what() << std::endl;
                }
            };
            run("winding-losses", [&]() { WindingLosses().calculate_losses(design.magnetic, design.operatingPoint, 25); });
            run("leakage", [&]() { LeakageInductance().calculate_leakage_inductance(design.magnetic, 100000); });
            run("field-paint", [&]() {
                auto outFile = outputFilePath;
                outFile.append("Debug_Abt1759_Parallel_Split_Throw_Probe.svg");
                Painter painter(outFile);
                settings.set_painter_number_points_x(20);
                settings.set_painter_number_points_y(20);
                painter.paint_magnetic_field(design.operatingPoint, design.magnetic);
            });
        };
        for (auto parallels : std::vector<std::vector<int64_t>>{{1, 1}, {2, 1}, {1, 2}}) {
            settings.reset();
            clear_databases();
            probe(quick_transformer("T 40/24/16", json::array(), parallels));
            settings.reset();
            clear_databases();
            probe(multi_window_transformer(parallels));
        }
        settings.reset();
    }

    // ABT #1759: the Painter plots the winding-loss model's own H. On a single-window core with nothing configured that
    // is the default set's pair, BINNS_LAWRENSON + MMF_BOUNDARY, point for point. Counter-check: build the Painter's
    // MagneticField from the global settings again (Painter.cpp) and this fails.
    TEST_CASE("Test_Painter_Field_Is_The_Default_Winding_Loss_Field", "[support][painter][magnetic-field-painter][model-sets]") {
        struct FieldProbe : public Painter {
            using Painter::Painter;
            ComplexField field(OperatingPoint operatingPoint, OpenMagnetics::Magnetic magnetic) { return calculate_magnetic_field(operatingPoint, magnetic, 1); }
        };
        settings.reset();
        clear_databases();
        auto design = quick_transformer("E 42/21/20", OpenMagneticsTesting::get_ground_gap(0.0005), {1, 1});
        settings.set_painter_number_points_x(20);
        settings.set_painter_number_points_y(20);
        settings.set_painter_include_fringing(true);
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Field_Is_The_Default_Winding_Loss_Field.svg");
        FieldProbe probe(outFile);
        auto painted = probe.field(design.operatingPoint, design.magnetic);

        auto frequency = design.operatingPoint.get_excitations_per_winding()[0].get_current()->get_harmonics()->get_frequencies()[1];
        Field inducedField = CoilMesher::generate_mesh_induced_grid(design.magnetic, frequency, 20, 20, true, true, true).first;
        settings.set_magnetic_field_include_fringing(true);
        settings.set_magnetic_field_mirroring_dimension(settings.get_painter_mirroring_dimension());
        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
        auto expected = magneticField.calculate_magnetic_field_strength_field(design.operatingPoint, design.magnetic, inducedField).get_field_per_frequency()[0];
        REQUIRE(painted.get_data().size() == expected.get_data().size());
        REQUIRE(painted.get_data().size() > 0);
        for (size_t index = 0; index < painted.get_data().size(); ++index) {
            CHECK(painted.get_data()[index].get_real() == expected.get_data()[index].get_real());
            CHECK(painted.get_data()[index].get_imaginary() == expected.get_data()[index].get_imaginary());
        }
        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_4", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();
        // settings.set_coil_delimit_and_compact(false);

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_4.svg");
        std::filesystem::remove(outFile);
        auto json_path_1493 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_painter_web_4_1493.json");
        std::ifstream json_file_1493(json_path_1493);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_1493));
        auto json_path_1494 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_painter_web_4_1494.json");
        std::ifstream json_file_1494(json_path_1494);
        OperatingPoint operatingPoint(json::parse(json_file_1494));

        Painter painter(outFile);
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_5", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();
        // settings.set_coil_delimit_and_compact(false);

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_5.svg");
        std::filesystem::remove(outFile);
        std::string file_path_1513 = std::source_location::current().file_name();
        auto json_path_1513 = file_path_1513.substr(0, file_path_1513.rfind("/")).append("/testData/test_coil_painter_web_5_1513.json");
        std::ifstream json_file_1513(json_path_1513);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_1513));

        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_6", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();
        // settings.set_coil_delimit_and_compact(false);

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_6.svg");
        std::filesystem::remove(outFile);
        auto json_path_1530 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_painter_web_6_1530.json");
        std::ifstream json_file_1530(json_path_1530);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_1530));
        OperatingPoint operatingPoint(json::parse(R"({"conditions": {"ambientTemperature": 25}, "excitationsPerWinding": [{"frequency": 132000.0, "current": {"processed": {"label": "triangular", "rms": 1.8989304812834227, "peakToPeak": 6.578088147248217, "offset": 0, "dutyCycle": 0.5}, "waveform": {"ancillaryLabel": null, "data": [-3.2890440736241087, 3.2890440736241087, -3.2890440736241087], "numberPeriods": null, "time": [0.0, 3.787878787878788e-06, 7.575757575757576e-06]}}, "voltage": {"harmonics": {"amplitudes": [62.952303569165444, 5128.785093504464, 125.90460713833089, 1706.847115062678, 125.90460713833089, 1020.8075863736791, 125.90460713833089, 725.6061300368981, 125.90460713833089, 560.6786765724385, 125.90460713833089, 454.9607903353537, 125.90460713833089, 381.1186854303848, 125.90460713833089, 326.39542054023394, 125.90460713833089, 284.0362424954169, 125.90460713833089, 250.12949476790286, 125.90460713833089, 222.25271368137805, 125.90460713833089, 198.82510177266022, 125.90460713833089, 178.77080638371407, 125.90460713833089, 161.331844428797, 125.90460713833089, 145.95842948696347, 125.90460713833089, 132.2417443703173, 125.90460713833089, 119.87115092997756, 125.90460713833089, 108.60606101597877, 125.90460713833089, 98.25691979647422, 125.90460713833089, 88.67202883580953, 125.90460713833089, 79.72821317492881, 125.90460713833089, 71.32407895537791, 125.90460713833089, 63.37505344328454, 125.90460713833089, 55.809674002829496, 125.90460713833089, 48.56676626289743, 125.90460713833089, 41.5932640005737, 125.90460713833089, 34.84249727756338, 125.90460713833089, 28.27282499053598, 125.90460713833089, 21.84652174569095, 125.90460713833089, 15.528852165931653, 125.90460713833089, 9.2872817716177, 125.90460713833089, 3.0907846224163222], "frequencies": [0.0, 132000.0, 264000.0, 396000.0, 528000.0, 660000.0, 792000.0, 924000.0, 1056000.0, 1188000.0, 1320000.0, 1452000.0, 1584000.0, 1716000.0, 1848000.0, 1980000.0, 2112000.0, 2244000.0, 2376000.0, 2508000.0, 2640000.0, 2772000.0, 2904000.0, 3036000.0, 3168000.0, 3300000.0, 3432000.0, 3564000.0, 3696000.0, 3828000.0, 3960000.0, 4092000.0, 4224000.0, 4356000.0, 4488000.0, 4620000.0, 4752000.0, 4884000.0, 5016000.0, 5148000.0, 5280000.0, 5412000.0, 5544000.0, 5676000.0, 5808000.0, 5940000.0, 6072000.0, 6204000.0, 6336000.0, 6468000.0, 6600000.0, 6732000.0, 6864000.0, 6996000.0, 7128000.0, 7260000.0, 7392000.0, 7524000.0, 7656000.0, 7788000.0, 7920000.0, 8052000.0, 8184000.0, 8316000.0]}, "processed": {"acEffectiveFrequency": 780760.9075356274, "average": 62.952303569165224, "dutyCycle": 0.51, "effectiveFrequency": 780713.2347584474, "label": "custom", "offset": 0.0, "peak": 4028.9474284265884, "peakToPeak": 8057.894856853177, "phase": null, "rms": 4028.947428426593, "thd": 0.4833151484524849}, "waveform": {"ancillaryLabel": null, "data": [4028.9474284265884, 4028.9474284265884, -4028.9474284265884, -4028.9474284265884, 4028.947428426589], "numberPeriods": null, "time": [0.0, 3.787878787878788e-06, 3.787878787878788e-06, 7.575757575757576e-06, 7.575757575757576e-06]}}}, {"frequency": 132000.0, "current": {"processed": {"label": "triangular", "rms": 1.9251336898395721, "peakToPeak": 6.668858724329366, "offset": 0, "dutyCycle": 0.5}, "waveform": {"ancillaryLabel": null, "data": [-3.334429362164683, 3.334429362164683, -3.334429362164683], "numberPeriods": null, "time": [0.0, 3.787878787878788e-06, 7.575757575757576e-06]}}, "voltage": {"harmonics": {"amplitudes": [63.82097799183204, 5199.556839373717, 127.64195598366408, 1730.399778717443, 127.64195598366408, 1034.893638677906, 127.64195598366408, 735.6187181449823, 127.64195598366408, 568.4154423150599, 127.64195598366408, 461.2387623788434, 127.64195598366408, 386.37771544618, 127.64195598366408, 330.8993280610653, 127.64195598366408, 287.9556386886795, 127.64195598366408, 253.58101412685173, 127.64195598366408, 225.31956329286425, 127.64195598366408, 201.56867541018784, 127.64195598366408, 181.23765220539858, 127.64195598366408, 163.55805123730477, 127.64195598366408, 147.97249962068966, 127.64195598366408, 134.0665389279477, 127.64195598366408, 121.52524453616411, 127.64195598366408, 110.10470843636273, 127.64195598366408, 99.61276014286315, 127.64195598366408, 89.89560794393546, 127.64195598366408, 80.82837719790015, 127.64195598366408, 72.30827491956077, 127.64195598366408, 64.24956136182033, 127.64195598366408, 56.579787780958924, 127.64195598366408, 49.23693566500447, 127.64195598366408, 42.167206533952594, 127.64195598366408, 35.32328645430246, 127.64195598366408, 28.66295972005929, 127.64195598366408, 22.147980367358002, 127.64195598366408, 15.743133708069479, 127.64195598366408, 9.415436321549691, 127.64195598366408, 3.1334341426909305], "frequencies": [0.0, 132000.0, 264000.0, 396000.0, 528000.0, 660000.0, 792000.0, 924000.0, 1056000.0, 1188000.0, 1320000.0, 1452000.0, 1584000.0, 1716000.0, 1848000.0, 1980000.0, 2112000.0, 2244000.0, 2376000.0, 2508000.0, 2640000.0, 2772000.0, 2904000.0, 3036000.0, 3168000.0, 3300000.0, 3432000.0, 3564000.0, 3696000.0, 3828000.0, 3960000.0, 4092000.0, 4224000.0, 4356000.0, 4488000.0, 4620000.0, 4752000.0, 4884000.0, 5016000.0, 5148000.0, 5280000.0, 5412000.0, 5544000.0, 5676000.0, 5808000.0, 5940000.0, 6072000.0, 6204000.0, 6336000.0, 6468000.0, 6600000.0, 6732000.0, 6864000.0, 6996000.0, 7128000.0, 7260000.0, 7392000.0, 7524000.0, 7656000.0, 7788000.0, 7920000.0, 8052000.0, 8184000.0, 8316000.0]}, "processed": {"acEffectiveFrequency": 780760.9075356275, "average": 63.820977991832244, "dutyCycle": 0.51, "effectiveFrequency": 780713.2347584475, "label": "custom", "offset": 0.0, "peak": 4084.5425914772504, "peakToPeak": 8169.085182954501, "phase": null, "rms": 4084.5425914772554, "thd": 0.48331514845248497}, "waveform": {"ancillaryLabel": null, "data": [4084.5425914772504, 4084.5425914772504, -4084.5425914772504, -4084.5425914772504, 4084.542591477251], "numberPeriods": null, "time": [0.0, 3.787878787878788e-06, 3.787878787878788e-06, 7.575757575757576e-06, 7.575757575757576e-06]}}}, {"frequency": 132000.0, "current": {"processed": {"label": "triangular", "rms": 0.358288770053476, "peakToPeak": 1.2411487070279656, "offset": 0, "dutyCycle": 0.5}, "waveform": {"ancillaryLabel": null, "data": [-0.6205743535139828, 0.6205743535139828, -0.6205743535139828], "numberPeriods": null, "time": [0.0, 3.787878787878788e-06, 7.575757575757576e-06]}}, "voltage": {"harmonics": {"amplitudes": [11.87779312625763, 967.6953006612196, 23.75558625251526, 322.04662548352417, 23.75558625251526, 192.60520497616582, 23.75558625251526, 136.906816988094, 23.75558625251526, 105.7884295419695, 23.75558625251526, 85.84165855384032, 23.75558625251526, 71.90918593026129, 23.75558625251526, 61.58404161136487, 23.75558625251526, 53.59174386705979, 23.75558625251526, 47.194244295830735, 23.75558625251526, 41.93447427950528, 23.75558625251526, 37.51417014578499, 23.75558625251526, 33.73034082711585, 23.75558625251526, 30.439970646942818, 23.75558625251526, 27.539326318295032, 23.75558625251526, 24.951272522701416, 23.75558625251526, 22.61719828867497, 23.75558625251526, 20.491709625656366, 23.75558625251526, 18.5390414710329, 23.75558625251526, 16.730571478454657, 23.75558625251526, 15.043059089609208, 23.75558625251526, 13.45737338780712, 23.75558625251526, 11.957557253449902, 23.75558625251526, 10.530127170345182, 23.75558625251526, 9.163540804320238, 23.75558625251526, 7.847785660485627, 23.75558625251526, 6.574056090106289, 23.75558625251526, 5.334495281233224, 23.75558625251526, 4.12198523503605, 23.75558625251526, 2.9299721067795446, 23.75558625251526, 1.7523173153996083, 23.75558625251526, 0.583166909889826], "frequencies": [0.0, 132000.0, 264000.0, 396000.0, 528000.0, 660000.0, 792000.0, 924000.0, 1056000.0, 1188000.0, 1320000.0, 1452000.0, 1584000.0, 1716000.0, 1848000.0, 1980000.0, 2112000.0, 2244000.0, 2376000.0, 2508000.0, 2640000.0, 2772000.0, 2904000.0, 3036000.0, 3168000.0, 3300000.0, 3432000.0, 3564000.0, 3696000.0, 3828000.0, 3960000.0, 4092000.0, 4224000.0, 4356000.0, 4488000.0, 4620000.0, 4752000.0, 4884000.0, 5016000.0, 5148000.0, 5280000.0, 5412000.0, 5544000.0, 5676000.0, 5808000.0, 5940000.0, 6072000.0, 6204000.0, 6336000.0, 6468000.0, 6600000.0, 6732000.0, 6864000.0, 6996000.0, 7128000.0, 7260000.0, 7392000.0, 7524000.0, 7656000.0, 7788000.0, 7920000.0, 8052000.0, 8184000.0, 8316000.0]}, "processed": {"acEffectiveFrequency": 780760.9075356274, "average": 11.877793126257593, "dutyCycle": 0.51, "effectiveFrequency": 780713.2347584474, "label": "custom", "offset": 0.0, "peak": 760.1787600804884, "peakToPeak": 1520.3575201609767, "phase": null, "rms": 760.1787600804879, "thd": 0.48331514845248497}, "waveform": {"ancillaryLabel": null, "data": [760.1787600804884, 760.1787600804884, -760.1787600804884, -760.1787600804884, 760.1787600804885], "numberPeriods": null, "time": [0.0, 3.787878787878788e-06, 3.787878787878788e-06, 7.575757575757576e-06, 7.575757575757576e-06]}}}]})"));

        Painter painter(outFile);
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_7", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "error_C_shape.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_7.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    TEST_CASE("Test_Coil_Painter_Web_8", "[support][painter][magnetic-painter][round-winding-window]") {
        clear_databases();

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "error_paint_field.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        auto outFile = outputFilePath;
        outFile.append("Test_Coil_Painter_Web_8.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        OpenMagneticsTesting::check_svg(outFile);

        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Distributed_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42};
        std::vector<int64_t> numberParallels = {3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Distributed_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Distributed_Gap_Many", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42};
        std::vector<int64_t> numberParallels = {3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.001, 9);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Distributed_Gap_Many.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Grinded_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42};
        std::vector<int64_t> numberParallels = {3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Grinded_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_U_Core_Distributed_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42};
        std::vector<int64_t> numberParallels = {3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "U 10/8/3";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.001, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_U_Core_Distributed_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_U_Core_Grinded_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42};
        std::vector<int64_t> numberParallels = {3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "U 10/8/3";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.003);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_U_Core_Grinded_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Bobbin", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42};
        std::vector<int64_t> numberParallels = {3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Bobbin.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));

        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Section", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42};
        std::vector<int64_t> numberParallels = {3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Sections.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_coil_sections(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Bobbin_And_Section", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {54};
        std::vector<int64_t> numberParallels = {2};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);


        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Bobbin_And_Section.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Bobbin_And_Two_Sections", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Bobbin_And_Sections.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Epx_Core_Grinded_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "EPX 9/9";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Epx_Core_Grinded_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Epx_Core_Spacer_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "EPX 9/9";
        std::string coreMaterial = "3C97";
        auto gapping = json::array();
        auto basicSpacerGap = json();
        basicSpacerGap["type"] = "additive";
        basicSpacerGap["length"] = 0.0003;
        gapping.push_back(basicSpacerGap);
        gapping.push_back(basicSpacerGap);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Epx_Core_Spacer_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        // painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_P_Core_Grinded_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "P 3.3/2.6";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_P_Core_Grinded_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_U80_Core_Grinded_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "U 80/65/32";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_U80_Core_Grinded_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    using FerritePolygons = std::vector<std::vector<std::pair<double, double>>>;

    // The polygons of a painted SVG with a CSS class, in painter units (metres * coilPainterScale, y pointing down).
    FerritePolygons get_polygons(const std::string& svg, const std::string& cssClass) {
        auto numbersIn = [](const std::string& text) {
            std::vector<double> values;
            std::regex numberRegex(R"re(-?[0-9]+(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?)re");
            for (auto it = std::sregex_iterator(text.begin(), text.end(), numberRegex); it != std::sregex_iterator(); ++it) {
                values.push_back(std::stod(it->str()));
            }
            return values;
        };

        FerritePolygons ferritePolygons;
        std::regex polygonRegex(R"re(<polygon[^>]*>)re");
        for (auto it = std::sregex_iterator(svg.begin(), svg.end(), polygonRegex); it != std::sregex_iterator(); ++it) {
            std::string tag = it->str();
            if (tag.find(cssClass) == std::string::npos) {
                continue;
            }
            std::smatch pointsMatch;
            REQUIRE(std::regex_search(tag, pointsMatch, std::regex(R"re(points="([^"]+)")re")));
            auto values = numbersIn(pointsMatch[1].str());
            REQUIRE(values.size() % 2 == 0);
            std::vector<std::pair<double, double>> polygon;
            for (size_t i = 0; i < values.size(); i += 2) {
                polygon.push_back({values[i], values[i + 1]});
            }
            ferritePolygons.push_back(polygon);
        }
        return ferritePolygons;
    }

    FerritePolygons get_ferrite_polygons(const std::string& svg) {
        return get_polygons(svg, "ferrite");
    }

    bool is_inside_ferrite(const FerritePolygons& ferritePolygons, double x, double y) {
        for (auto& polygon : ferritePolygons) {
            bool isInside = false;
            for (size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++) {
                if ((polygon[i].second > y) != (polygon[j].second > y) &&
                    x < (polygon[j].first - polygon[i].first) * (y - polygon[i].second) / (polygon[j].second - polygon[i].second) + polygon[i].first) {
                    isInside = !isInside;
                }
            }
            if (isInside) {
                return true;
            }
        }
        return false;
    }

    // The whole U-type core is on the drawing, at its true place: it spans the core's width from the main
    // leg's left face, the far leg is ferrite on its own axis, and the window between the legs is air.
    void check_whole_core_drawn(const std::string& svg, Core& core) {
        auto ferritePolygons = get_ferrite_polygons(svg);
        REQUIRE(!ferritePolygons.empty());
        auto processedDescription = core.get_processed_description().value();
        auto columns = processedDescription.get_columns();
        REQUIRE(columns.size() == 2);
        auto mainColumn = columns[core.get_main_column_index()];
        auto farColumn = columns[1 - core.get_main_column_index()];
        const double scale = Constants().coilPainterScale;
        // Coordinates are printed with one decimal.
        const double printTolerance = 0.2;

        double minimumX = std::numeric_limits<double>::max();
        double maximumX = std::numeric_limits<double>::lowest();
        for (auto& polygon : ferritePolygons) {
            for (auto& [x, y] : polygon) {
                minimumX = std::min(minimumX, x);
                maximumX = std::max(maximumX, x);
            }
        }
        CHECK_THAT(minimumX, Catch::Matchers::WithinAbs(-mainColumn.get_width() / 2 * scale, printTolerance));
        CHECK_THAT(maximumX - minimumX, Catch::Matchers::WithinAbs(processedDescription.get_width() * scale, printTolerance));

        double windowCentreX = (mainColumn.get_coordinates()[0] + mainColumn.get_width() / 2 +
                                farColumn.get_coordinates()[0] - farColumn.get_width() / 2) / 2;
        double windowQuarterHeight = processedDescription.get_winding_windows()[0].get_height().value() / 4;
        CHECK(!is_inside_ferrite(ferritePolygons, windowCentreX * scale, windowQuarterHeight * scale));
        CHECK(!is_inside_ferrite(ferritePolygons, windowCentreX * scale, -windowQuarterHeight * scale));
        CHECK(is_inside_ferrite(ferritePolygons, farColumn.get_coordinates()[0] * scale, windowQuarterHeight * scale));
        CHECK(is_inside_ferrite(ferritePolygons, mainColumn.get_coordinates()[0] * scale, windowQuarterHeight * scale));
    }

    // A UI core is a U piece closed by an I bar, so it is drawn like a U: the whole core, with the
    // main leg shown in full and the far leg at its true place. The painter listed C, U, UR and UT as
    // the asymmetric families and drew every other family as its +x half, so a UI core came out as a
    // half drawing that covered the left side, with the window gone and the turns drawn over ferrite.
    TEST_CASE("Test_Painter_UI_Core_Is_Drawn_Whole", "[support][painter][magnetic-painter][ui-core][smoke-test]") {
        settings.reset();
        auto core = OpenMagneticsTesting::get_quick_core("UI 93/76/16", json::parse("[]"), 1, "3C97");
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);

        Painter painter("");
        painter.paint_core(magnetic);
        check_whole_core_drawn(painter.export_svg(), core);
        settings.reset();
    }

    TEST_CASE("Test_Painter_UI_Core_With_A_Coil_On_Each_Leg_Is_Drawn_Whole", "[support][painter][magnetic-painter][ui-core][smoke-test]") {
        settings.reset();
        settings.set_core_per_column_winding_windows(true);
        auto core = OpenMagneticsTesting::get_quick_core("UI 93/76/16", json::parse("[]"), 1, "3C97");
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        auto columns = core.get_processed_description()->get_columns();
        REQUIRE(core.get_processed_description()->get_winding_windows().size() == 2);

        json bobbinJson;
        to_json(bobbinJson, bobbin);
        json coilJson;
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 6}, {"numberParallels", 1},
                                                         {"isolationSide", "primary"}, {"wire", "Round 0.475 - Grade 1"}});
        coilJson["functionalDescription"].push_back(json{{"name", "Secondary"}, {"numberTurns", 6}, {"numberParallels", 1},
                                                         {"isolationSide", "secondary"}, {"wire", "Round 0.475 - Grade 1"}});
        OpenMagnetics::Coil coil(coilJson, false);
        // One coil on each leg: the primary on the main leg's window, the secondary on the far leg's.
        coil.get_mutable_functional_description()[1].set_winding_window(1);
        coil.set_core_columns(columns);
        REQUIRE(coil.wind());

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        Painter painter("");
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        std::string svg = painter.export_svg();
        check_whole_core_drawn(svg, core);

        // No turn is drawn over ferrite.
        auto ferritePolygons = get_ferrite_polygons(svg);
        size_t turnsChecked = 0;
        std::regex circleRegex(R"re(<circle[^>]*\bcx="([^"]+)"[^>]*\bcy="([^"]+)")re");
        for (auto it = std::sregex_iterator(svg.begin(), svg.end(), circleRegex); it != std::sregex_iterator(); ++it) {
            double x = std::stod((*it)[1].str());
            double y = std::stod((*it)[2].str());
            INFO("Turn at x = " << x << ", y = " << y);
            CHECK(!is_inside_ferrite(ferritePolygons, x, y));
            ++turnsChecked;
        }
        CHECK(turnsChecked >= 12);
        settings.reset();
    }

    // With one coil on each leg the two bobbins share the core's winding window, and each is drawn
    // as the mirror of the other about the CORE window's midline: halfway between the main leg's face
    // and the far leg's facing face. The painter took the midpoint of the main bobbin's OWN window
    // instead, which is the core window's midline only when that window runs the whole way to the far
    // leg. When the main bobbin's window is cut at the midline, as an exporter cuts it, and the bore is
    // larger than the leg, the main flanges were clipped short of the midline and the far leg's bobbin
    // was drawn about the wrong axis, off its leg.
    TEST_CASE("Test_Painter_UI_Core_Bobbin_Window_Cut_At_The_Midline_Mirrors_About_It", "[support][painter][magnetic-painter][ui-core][smoke-test]") {
        settings.reset();
        settings.set_core_per_column_winding_windows(true);
        auto core = OpenMagneticsTesting::get_quick_core("UI 93/76/16", json::parse("[]"), 1, "3C97");
        auto columns = core.get_processed_description()->get_columns();
        REQUIRE(columns.size() == 2);
        auto mainColumn = columns[core.get_main_column_index()];
        auto farColumn = columns[1 - core.get_main_column_index()];
        double mainFace = mainColumn.get_coordinates()[0] + mainColumn.get_width() / 2;
        double farFace = farColumn.get_coordinates()[0] - farColumn.get_width() / 2;
        double midline = (mainFace + farFace) / 2;

        // The bore is 2.5 mm larger than the leg on each side, and the tube is 1 mm thick.
        const double boreGap = 0.0025;
        const double tubeThickness = 0.001;
        double tubeInnerFace = mainFace + boreGap;
        double windowStart = tubeInnerFace + tubeThickness;
        double windowWidth = midline - windowStart;
        double windowHeight = core.get_processed_description()->get_winding_windows()[0].get_height().value();

        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        json bobbinJson;
        to_json(bobbinJson, bobbin);
        auto& processedJson = bobbinJson["processedDescription"];
        processedJson["columnWidth"] = windowStart;
        processedJson["columnThickness"] = tubeThickness;
        // Window 0 is the main leg's half of the shared window, cut at the midline; window 1 is the far
        // leg's half, its mirror.
        for (size_t windowIndex = 0; windowIndex < 2; ++windowIndex) {
            auto& windowJson = processedJson["windingWindows"][windowIndex];
            windowJson["width"] = windowWidth;
            windowJson["height"] = windowHeight;
            windowJson["area"] = windowWidth * windowHeight;
            windowJson["coordinates"][0] = windowIndex == 0 ? windowStart + windowWidth / 2 : 2 * midline - windowStart - windowWidth / 2;
        }

        json coilJson;
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 6}, {"numberParallels", 1},
                                                         {"isolationSide", "primary"}, {"wire", "Round 0.475 - Grade 1"}});
        coilJson["functionalDescription"].push_back(json{{"name", "Secondary"}, {"numberTurns", 6}, {"numberParallels", 1},
                                                         {"isolationSide", "secondary"}, {"wire", "Round 0.475 - Grade 1"}});
        OpenMagnetics::Coil coil(coilJson, false);
        coil.get_mutable_functional_description()[1].set_winding_window(1);
        coil.set_core_columns(columns);
        REQUIRE(coil.wind());

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        Painter painter("");
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        std::string svg = painter.export_svg();

        // The main bobbin's two halves, then the far leg's: the inner half in the window and the outer
        // half beyond its leg.
        auto bobbinPolygons = get_polygons(svg, "bobbin");
        REQUIRE(bobbinPolygons.size() == 4);
        std::vector<std::pair<double, double>> spans;
        for (auto& polygon : bobbinPolygons) {
            double minimumX = std::numeric_limits<double>::max();
            double maximumX = std::numeric_limits<double>::lowest();
            for (auto& [x, y] : polygon) {
                minimumX = std::min(minimumX, x);
                maximumX = std::max(maximumX, x);
            }
            spans.push_back({minimumX, maximumX});
        }
        std::sort(spans.begin(), spans.end());
        auto mainLeftSpan = spans[0];
        auto mainSpan = spans[1];
        auto farInnerSpan = spans[2];
        auto farOuterSpan = spans[3];

        const double scale = Constants().coilPainterScale;
        // Coordinates are printed with one decimal.
        const double printTolerance = 0.2;
        // The main bobbin is drawn from its tube, 2.5 mm off the leg, to the midline.
        CHECK_THAT(mainSpan.first, Catch::Matchers::WithinAbs(tubeInnerFace * scale, printTolerance));
        CHECK_THAT(mainLeftSpan.second, Catch::Matchers::WithinAbs(-tubeInnerFace * scale, printTolerance));
        // Its flanges reach the midline, and neither bobbin crosses it.
        CHECK_THAT(mainSpan.second, Catch::Matchers::WithinAbs(midline * scale, printTolerance));
        CHECK_THAT(farInnerSpan.first, Catch::Matchers::WithinAbs(midline * scale, printTolerance));
        // The far leg's bobbin is the main one reflected about the midline, its tube 2.5 mm off its leg.
        CHECK_THAT(farInnerSpan.second, Catch::Matchers::WithinAbs((2 * midline - tubeInnerFace) * scale, printTolerance));
        CHECK_THAT(farInnerSpan.second, Catch::Matchers::WithinAbs((farFace - boreGap) * scale, printTolerance));
        // Its outer half is the inner half reflected about the far leg's axis.
        double farAxis = farColumn.get_coordinates()[0];
        CHECK_THAT(farOuterSpan.first, Catch::Matchers::WithinAbs((2 * farAxis - (2 * midline - tubeInnerFace)) * scale, printTolerance));
        CHECK_THAT(farOuterSpan.second, Catch::Matchers::WithinAbs((2 * farAxis - midline) * scale, printTolerance));
        settings.reset();
    }

    TEST_CASE("Test_Painter_E_Core_Bobbin_List_Draws_The_Lateral_Former_On_Its_Leg", "[support][painter][magnetic-painter]") {
        // A bobbin list on a shell core: the quick bobbin of an E 42/21/20 split into a centre element (window 0) and a
        // lateral element (the left lateral window), as in MultiColumnWinding_PerColumnBobbinArray_MergesWindsAndRoundTrips.
        // The coil plot draws the centre former's two halves about the centre leg and the lateral former's two halves
        // about the lateral leg. The lateral element's window starts at the lateral leg's face, not at its column width
        // from that leg's axis, so its tube sits on the leg: its bore on the leg's inner face and its outer face one
        // tube thickness out. Where both legs are wound, every former's flanges stop at the core window's midline.
        settings.reset();
        settings.set_core_per_column_winding_windows(true);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::parse("[]"), 1, "Dummy");
        auto quickBobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        auto columns = core.get_processed_description()->get_columns();
        auto quickWindows = quickBobbin.get_processed_description()->get_winding_windows();
        REQUIRE(quickWindows.size() == 3);

        auto centerBobbin = quickBobbin;
        auto centerRecord = centerBobbin.get_processed_description().value();
        centerRecord.set_winding_windows({quickWindows[0]});
        centerBobbin.set_processed_description(centerRecord);
        auto lateralBobbin = quickBobbin;
        auto lateralRecord = lateralBobbin.get_processed_description().value();
        lateralRecord.set_winding_windows({quickWindows[2]});
        lateralBobbin.set_processed_description(lateralRecord);
        const size_t lateralColumnIndex = static_cast<size_t>(quickWindows[2].get_column().value());
        REQUIRE(columns[lateralColumnIndex].get_type() == ColumnType::LATERAL);

        json centerJson;
        json lateralJson;
        to_json(centerJson, centerBobbin);
        to_json(lateralJson, lateralBobbin);
        json coilJson;
        coilJson["bobbin"] = json::array({centerJson, lateralJson});
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 20}, {"numberParallels", 1},
                                                         {"isolationSide", "primary"}, {"wire", "Round 0.475 - Grade 1"}});
        coilJson["functionalDescription"].push_back(json{{"name", "Secondary"}, {"numberTurns", 10}, {"numberParallels", 1},
                                                         {"isolationSide", "secondary"}, {"wire", "Round 0.475 - Grade 1"}});
        OpenMagnetics::Coil coil(coilJson, false);
        coil.get_mutable_functional_description()[1].set_winding_window(1);
        coil.set_core_columns(columns);
        REQUIRE(coil.wind());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        Painter painter("");
        painter.paint_bobbin(magnetic);
        const double scale = Constants().coilPainterScale;
        std::vector<std::vector<std::array<double, 2>>> drawn;
        for (auto& polygon : get_polygons(painter.export_svg(), "bobbin")) {
            std::vector<std::array<double, 2>> corners;
            for (auto& [x, y] : polygon) corners.push_back({x / scale, -y / scale});
            drawn.push_back(corners);
        }

        // The expected corners, from the core's columns and the two records.
        const auto& mainColumn = columns[core.get_main_column_index()];
        const auto& lateralColumn = columns[lateralColumnIndex];
        const double mainAxis = mainColumn.get_coordinates()[0];
        const double lateralAxis = lateralColumn.get_coordinates()[0];
        REQUIRE(lateralAxis < mainAxis);
        const double lateralInnerFace = lateralAxis + lateralColumn.get_width() / 2;   // the face toward the centre leg
        const double midline = (mainAxis - mainColumn.get_width() / 2 + lateralInnerFace) / 2;
        // A half former: its tube from `bore` to `outerFace`, and a flange `flange` thick at each end of the window
        // [bottomY, topY], reaching `reach`.
        auto formerHalf = [](double bore, double outerFace, double reach, double bottomY, double topY, double flange) {
            return std::vector<std::array<double, 2>>{{bore, topY + flange},   {reach, topY + flange},   {reach, topY},
                                                      {outerFace, topY},       {outerFace, bottomY},     {reach, bottomY},
                                                      {reach, bottomY - flange}, {bore, bottomY - flange}};
        };
        auto reflected = [](std::vector<std::array<double, 2>> corners, double axisX) {
            for (auto& corner : corners) corner[0] = 2 * axisX - corner[0];
            return corners;
        };
        std::vector<std::vector<std::array<double, 2>>> expected;
        {
            // The centre former, as the main polygon draws it: its tube from the record's column width less the tube
            // to that width, its flanges reaching the window's width past the tube, cut at the midline.
            const auto record = centerBobbin.get_processed_description().value();
            const auto& window = record.get_winding_windows()[0];
            const double outerFace = mainAxis + record.get_column_width().value();
            const double reach = std::min(outerFace + window.get_width().value(), 2 * mainAxis - midline);
            const double centreY = window.get_coordinates().value()[1];
            auto right = formerHalf(outerFace - record.get_column_thickness(), outerFace, reach, centreY - window.get_height().value() / 2,
                                    centreY + window.get_height().value() / 2, record.get_wall_thickness());
            expected.push_back(right);
            expected.push_back(reflected(right, mainAxis));
        }
        {
            // The lateral former: the record's window does not start at its column width from the lateral axis, so
            // the tube sits on the leg, its bore on the leg's inner face and its outer face one tube thickness into
            // the window. Its flanges stop at the midline; the outside half is its mirror across the leg's axis.
            const auto record = lateralBobbin.get_processed_description().value();
            const auto& window = record.get_winding_windows()[0];
            REQUIRE(std::abs(std::abs(window.get_coordinates().value()[0] - lateralAxis) - window.get_width().value() / 2 -
                             record.get_column_width().value()) > 1e-6);
            const double centreY = window.get_coordinates().value()[1];
            auto inner = formerHalf(lateralInnerFace, lateralInnerFace + record.get_column_thickness(), midline,
                                    centreY - window.get_height().value() / 2, centreY + window.get_height().value() / 2,
                                    record.get_wall_thickness());
            expected.push_back(inner);
            expected.push_back(reflected(inner, lateralAxis));
        }

        const double tolerance = 5e-6;   // m: the SVG keeps one decimal of its 30000 units per metre
        auto leftEdge = [](const std::vector<std::array<double, 2>>& corners) {
            double x = std::numeric_limits<double>::max();
            for (const auto& corner : corners) x = std::min(x, corner[0]);
            return x;
        };
        auto byLeftEdge = [&](const auto& a, const auto& b) { return leftEdge(a) < leftEdge(b); };
        REQUIRE(drawn.size() == expected.size());
        std::sort(drawn.begin(), drawn.end(), byLeftEdge);
        std::sort(expected.begin(), expected.end(), byLeftEdge);
        for (size_t k = 0; k < drawn.size(); ++k) {
            CAPTURE(k);
            auto drawnCorners = drawn[k];
            auto expectedCorners = expected[k];
            std::sort(drawnCorners.begin(), drawnCorners.end());
            std::sort(expectedCorners.begin(), expectedCorners.end());
            REQUIRE(drawnCorners.size() == expectedCorners.size());
            for (size_t c = 0; c < drawnCorners.size(); ++c) {
                CAPTURE(c, expectedCorners[c][0], expectedCorners[c][1]);
                CHECK_THAT(drawnCorners[c][0], Catch::Matchers::WithinAbs(expectedCorners[c][0], tolerance));
                CHECK_THAT(drawnCorners[c][1], Catch::Matchers::WithinAbs(expectedCorners[c][1], tolerance));
            }
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_Ep_Core_Grinded_Gap", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "EP 10";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Ep_Core_Grinded_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_All_Cores", "[support][painter][magnetic-painter][rectangular-winding-window]") {

        for (std::string& shapeName : get_core_shape_names()){
            if (shapeName.contains("PQI") || shapeName.contains("R ") || shapeName.contains("T ") || shapeName.contains("UI ")) {
                continue;
            }
            std::vector<int64_t> numberTurns = {42, 42};
            std::vector<int64_t> numberParallels = {3, 3};
            uint8_t interleavingLevel = 2;
            int64_t numberStacks = 1;
            std::string coreShape = shapeName;
            std::string coreMaterial = "3C97";
            // drumRing (shielded drum, ABT #366) and drumSemishielded (ABT #362, #1442) reject user
            // gapping: their clearance gaps are structural, derived from the geometry. Paint them with
            // no user gaps and let process_gap derive them; every other family keeps the ground gap.
            std::vector<CoreGap> gapping;
            auto family = OpenMagnetics::find_core_shape_by_name(coreShape).get_family();
            if (family != CoreShapeFamily::DRUM_RING && family != CoreShapeFamily::DRUM_SEMISHIELDED) {
                gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
            }

            auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

            // The winding is sized to the shape (Alf, 2026-10-31): 42 turns x 3 parallels per winding is the design
            // wherever it fits, and a shape whose winding window cannot hold it gets the turns and parallels its
            // window area holds, at half fill of the quick coil's Round 0.475 - Grade 1 square-packed, so that every
            // shape is painted. Each winding keeps at least one turn per section of the interleaving. A window that
            // cannot hold one turn of Round 0.475 per winding (EI 3.02/1.95/1.35/4.87/1/2.5/2.3: 0.2 mm2) is wound
            // with the thinnest round wire of the catalogue that holds one, so that every shape is painted wound.
            std::vector<OpenMagnetics::Wire> wires;
            {
                auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core);
                auto windingWindow = bobbin.get_processed_description()->get_winding_windows()[0];
                double windowArea;
                if (windingWindow.get_width() && windingWindow.get_height()) {
                    windowArea = windingWindow.get_width().value() * windingWindow.get_height().value();
                }
                else {
                    REQUIRE(windingWindow.get_area());
                    windowArea = windingWindow.get_area().value();
                }
                auto wiresHeld = [&](double wireOuterDiameter) {
                    return int64_t(std::floor(0.5 * windowArea / (wireOuterDiameter * wireOuterDiameter) / numberTurns.size()));
                };
                auto wire = OpenMagnetics::find_wire_by_name("Round 0.475 - Grade 1");
                auto wiresPerWinding = wiresHeld(wire.get_maximum_outer_width());
                if (wiresPerWinding < 1) {
                    std::optional<OpenMagnetics::Wire> thinnest;
                    for (auto& candidate : OpenMagnetics::get_wires(WireType::ROUND)) {
                        double outerDiameter = candidate.get_maximum_outer_width();
                        if (wiresHeld(outerDiameter) >= 1 &&
                            (!thinnest || outerDiameter < thinnest->get_maximum_outer_width())) {
                            thinnest = candidate;
                        }
                    }
                    REQUIRE(thinnest);
                    wire = thinnest.value();
                    wiresPerWinding = wiresHeld(wire.get_maximum_outer_width());
                    std::cout << "Test_Painter_All_Cores: " << coreShape << " winding window " << windowArea * 1e6
                              << " mm2 holds no turn of Round 0.475 per winding: wound with "
                              << wire.get_name().value() << std::endl;
                    wires = {wire, wire};
                }
                if (wiresPerWinding < numberTurns[0] * numberParallels[0]) {
                    int64_t parallels = std::clamp<int64_t>(wiresPerWinding / interleavingLevel, 1, numberParallels[0]);
                    int64_t turns = std::max<int64_t>(wiresPerWinding / parallels, interleavingLevel);
                    std::cout << "Test_Painter_All_Cores: " << coreShape << " winding window " << windowArea * 1e6
                              << " mm2 holds " << wiresPerWinding << " wires per winding: painted with " << turns << " x "
                              << parallels << std::endl;
                    numberTurns = {turns, turns};
                    numberParallels = {parallels, parallels};
                }
            }
            auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel,
                                                             MAS::WindingOrientation::OVERLAPPING, MAS::WindingOrientation::OVERLAPPING,
                                                             MAS::CoilAlignment::CENTERED, MAS::CoilAlignment::CENTERED, wires);
            // A window that cannot take the two windings interleaved (no sections created at interleaving 2)
            // is wound without interleaving, and still painted (Alf, 2026-10-31).
            if (!coil.get_sections_description()) {
                std::cout << "Test_Painter_All_Cores: " << coreShape << " cannot be wound at interleaving "
                          << int(interleavingLevel) << ": wound without interleaving" << std::endl;
                coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, 1,
                                                            MAS::WindingOrientation::OVERLAPPING, MAS::WindingOrientation::OVERLAPPING,
                                                            MAS::CoilAlignment::CENTERED, MAS::CoilAlignment::CENTERED, wires);
            }
            // A piece-and-plate window (E + I) is half the height of the mirrored E + E. One that still cannot be
            // wound is wound with the thickest round wire of the catalogue that fits across its narrower side, same
            // turns and parallels (Alf, 2026-11-13).
            if (!coil.get_sections_description() && core.get_functional_description().get_type() == MAS::CoreType::PIECE_AND_PLATE) {
                auto windingWindow = OpenMagnetics::Bobbin::create_quick_bobbin(core).get_processed_description()->get_winding_windows()[0];
                REQUIRE(windingWindow.get_width());
                REQUIRE(windingWindow.get_height());
                double side = std::min(windingWindow.get_width().value(), windingWindow.get_height().value());
                std::optional<OpenMagnetics::Wire> thickest;
                for (auto& candidate : OpenMagnetics::get_wires(WireType::ROUND)) {
                    double outerDiameter = candidate.get_maximum_outer_width();
                    if (outerDiameter <= side && (!thickest || outerDiameter > thickest->get_maximum_outer_width())) {
                        thickest = candidate;
                    }
                }
                REQUIRE(thickest);
                wires = {thickest.value(), thickest.value()};
                std::cout << "Test_Painter_All_Cores: " << coreShape << " piece-and-plate winding window is " << side * 1e3
                          << " mm across: wound with " << thickest->get_name().value() << std::endl;
                coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel,
                                                            MAS::WindingOrientation::OVERLAPPING, MAS::WindingOrientation::OVERLAPPING,
                                                            MAS::CoilAlignment::CENTERED, MAS::CoilAlignment::CENTERED, wires);
            }

            std::replace( shapeName.begin(), shapeName.end(), '.', '_');
            std::replace( shapeName.begin(), shapeName.end(), '/', '_');
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_Core_" + shapeName + ".svg");
        std::filesystem::remove(outFile);
            Painter painter(outFile);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);

            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_sections(magnetic);

            painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Grinded_Gap_Layers_No_Interleaving", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {1, 1};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Grinded_Gap_Layers_No_Interleaving.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Grinded_Gap_Turns_No_Interleaving", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Grinded_Gap_Turns_No_Interleaving.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving_Top_Alignment", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment turnsAlignment = CoilAlignment::INNER_OR_TOP;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving_Top_Alignment.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving_Bottom_Alignment", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment turnsAlignment = CoilAlignment::OUTER_OR_BOTTOM;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving_Bottom_Alignment.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving_Spread_Alignment", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Grinded_Gap_Turns_Interleaving_Spread_Alignment.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Vertical_Sections", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {1, 1};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Vertical_Sections.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Vertical_Sections_Vectical_Layers", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {3, 3};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Vertical_Sections_Vectical_Layers.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Vertical_Sections_Horizontal_Layers", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {1, 1};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::CONTIGUOUS;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Vertical_Sections_Horizontal_Layers.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Vertical_Sections_Horizontal_Layers_Spread_Turns", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::CONTIGUOUS;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Vertical_Sections_Horizontal_Layers_Spread_Turns.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Vertical_Sections_Horizontal_Layers_Inner_Turns", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::CONTIGUOUS;
        CoilAlignment turnsAlignment = CoilAlignment::INNER_OR_TOP;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Vertical_Sections_Horizontal_Layers_Inner_Turns.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Vertical_Sections_Horizontal_Layers_Outer_Turns", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::CONTIGUOUS;
        CoilAlignment turnsAlignment = CoilAlignment::OUTER_OR_BOTTOM;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Vertical_Sections_Horizontal_Layers_Outer_Turns.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Vertical_Sections_Horizontal_Layers_Centered_Turns", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {35, 35};
        std::vector<int64_t> numberParallels = {4, 4};
        uint8_t interleavingLevel = 3;
        int64_t numberStacks = 1;
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::CONTIGUOUS;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
        std::string coreShape = "PQ 35/30";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Vertical_Sections_Horizontal_Layers_Centered_Turns.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Foil_Centered", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {4};
        std::vector<int64_t> numberParallels = {1};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        OpenMagnetics::Wire wire;
        wire.set_nominal_value_outer_height(0.014);
        wire.set_nominal_value_outer_width(0.0002);
        wire.set_nominal_value_conducting_height(0.014);
        wire.set_nominal_value_conducting_width(0.0002);
        wire.set_type(WireType::FOIL);
        auto wires = std::vector<OpenMagnetics::Wire>({wire});

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Foil_Centered.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Foil_Top", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {4};
        std::vector<int64_t> numberParallels = {1};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::INNER_OR_TOP;

        OpenMagnetics::Wire wire;
        wire.set_nominal_value_outer_height(0.014);
        wire.set_nominal_value_outer_width(0.0002);
        wire.set_nominal_value_conducting_height(0.014);
        wire.set_nominal_value_conducting_width(0.0002);
        wire.set_type(WireType::FOIL);
        auto wires = std::vector<OpenMagnetics::Wire>({wire});


        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Foil_Top.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Litz", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {4};
        std::vector<int64_t> numberParallels = {1};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::INNER_OR_TOP;

        auto wire = find_wire_by_name("Litz TXXL07/28FXXX-2(MWXX)");
        auto wires = std::vector<OpenMagnetics::Wire>({wire});

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Litz.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Foil_With_Insulation_Centered", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {4};
        std::vector<int64_t> numberParallels = {1};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        OpenMagnetics::Wire wire;
        wire.set_nominal_value_outer_height(0.014);
        wire.set_nominal_value_outer_width(0.0002);
        wire.set_nominal_value_conducting_height(0.0139);
        wire.set_nominal_value_conducting_width(0.0001);
        wire.set_type(WireType::FOIL);
        auto wires = std::vector<OpenMagnetics::Wire>({wire});

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Foil_With_Insulation_Centered.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Horizontal_Centered", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::INNER_OR_TOP;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Horizontal_Centered.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Vertical_Centered", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Vertical_Centered.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Horizontal_Horizontal_Centered", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::CONTIGUOUS;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Horizontal_Horizontal_Centered.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Vertical_Top", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Vertical_Top.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Horizontal_Inner", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Horizontal_Inner.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Horizontal_Outer", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::OUTER_OR_BOTTOM;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Horizontal_Outer.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Vertical_Bottom", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::OUTER_OR_BOTTOM;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Vertical_Bottom.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Vertical_Spread", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Vertical_Spread.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Vertical_Spread_Two_Sections", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Vertical_Spread_Two_Sections.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Vertical_Spread_One_Section", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23};
        std::vector<int64_t> numberParallels = {2};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Vertical_Spread_One_Section.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Horizontal_Spread", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Horizontal_Spread.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Horizontal_Spread_Two_Sections", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23, 23};
        std::vector<int64_t> numberParallels = {2, 2};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Horizontal_Spread_Two_Sections.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Delimit_Coil_Sections_Horizontal_Spread_One_Section", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {23};
        std::vector<int64_t> numberParallels = {2};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Delimit_Coil_Sections_Horizontal_Spread_One_Section.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);
        // painter.paint_coil_layers(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Bobbin_Vertical_Sections_And_Insulation", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);
        WindingOrientation sectionOrientation = WindingOrientation::CONTIGUOUS;
        WindingOrientation layersOrientation = WindingOrientation::CONTIGUOUS;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        double voltagePeakToPeak = 20000;
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::SINUSOIDAL, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.set_inputs(inputs);
        coil.wind();
        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Bobbin_Vertical_Sections_And_Insulation.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Bobbin_Horizontal_Sections_And_Insulation", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        double voltagePeakToPeak = 20000;
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::SINUSOIDAL, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.set_inputs(inputs);
        coil.wind();
        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Bobbin_Horizontal_Sections_And_Insulation.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_sections(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Bobbin_Layers_And_Insulation", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        double voltagePeakToPeak = 20000;
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::SINUSOIDAL, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.set_inputs(inputs);
        coil.wind();
        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Bobbin_Layers_And_Insulation.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_layers(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Pq_Core_Bobbin_Turns_And_Insulation", "[support][painter][magnetic-painter][rectangular-winding-window]") {
        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {3, 3};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_distributed_gap(0.003, 3);

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        double voltagePeakToPeak = 20000;
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::SINUSOIDAL, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.set_inputs(inputs);
        coil.wind();
        coil.delimit_and_compact();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Pq_Core_Bobbin_Turns_And_Insulation.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Turns_Not_Fitting", "[support][painter][magnetic-painter][rectangular-winding-window]") {

        settings.set_coil_try_rewind(false);

        std::vector<int64_t> numberTurns = {42, 42};
        std::vector<int64_t> numberParallels = {6, 6};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        std::string coreShape = "PQ 40/40";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        OpenMagnetics::Wire wire;
        wire.set_nominal_value_outer_diameter(0.0015);
        wire.set_type(WireType::ROUND);
        auto wires = std::vector<OpenMagnetics::Wire>({wire, wire});

        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);

        auto outFile = outputFilePath;
        outFile.append("Test_Turns_Not_Fitting.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        // Turns that do not fit the window must make paint_coil_turns throw.
        REQUIRE_THROWS_AS(painter.paint_coil_turns(magnetic), std::exception);
        settings.reset();
    }

    TEST_CASE("Test_Field_Painter_Web_0", "[support][painter][magnetic-field-painter][rectangular-winding-window]" "[smoke-test]") {
        clear_databases();
        settings.set_painter_color_bobbin("0x7F539796");

        auto outFile = outputFilePath;
        outFile.append("Test_Field_Painter_Web_0.svg");
        auto json_path_3410 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_field_painter_web_0_3410.json");
        std::ifstream json_file_3410(json_path_3410);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_3410));
        OperatingPoint operatingPoint(json::parse(R"({"name": "Operating Point No. 1", "conditions": {"ambientTemperature": 42}, "excitationsPerWinding": [{"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"ancillaryLabel": null, "data": [-0.5, 0.5, -0.5], "numberPeriods": null, "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 1, "offset": 0, "label": "triangular", "acEffectiveFrequency": 110746.40291779555, "effectiveFrequency": 110746.40291779555, "peak": 0.5, "rms": 0.28874560332150573, "thd": 0.12151487440704967}, "harmonics": {"amplitudes": [1.1639994523804376e-15, 0.405366124583194, 1.7625133133414615e-16, 0.04511310569983995, 9.794112399879062e-17, 0.016293015292554884, 4.7988858344639954e-17, 0.008352979924600703, 4.095487581202406e-17, 0.005085695813361643, 3.44883176864717e-17, 0.003432041044941819, 3.006242608568973e-17, 0.002481198867384312, 2.7043620343491673e-17, 0.001884900101067885, 2.3307495124652547e-17, 0.001486663305959666, 2.2626256707089782e-17, 0.0012077180559557953, 1.7697356001223085e-17, 0.0010049063750920616, 2.036097837850594e-17, 0.0008529750975091948, 1.2438706838922496e-17, 0.0007363501410705534, 1.422708446941111e-17, 0.0006450045785294559, 1.022638379745176e-17, 0.0005722473794997664, 8.850209619122964e-18, 0.0005134763398167083, 1.2327526502681126e-17, 0.00046544304237854605, 6.116630655891947e-18, 0.0004258029771397049, 1.0990156230869393e-17, 0.0003928310828238053, 1.5090528294941328e-17, 0.00036523670873923176, 1.1048170322215263e-17, 0.0003420402142425299, 1.2778884268149239e-17, 0.00032248884817922554, 1.1578435604880218e-17, 0.000305998284655021, 8.597983809652515e-18, 0.0002921112944200549, 2.4395966302795302e-18, 0.00028046809751785943, 1.0171613695358528e-17, 0.00027078483284668445, 5.9415411850148865e-18, 0.0002628377726280502, 4.740823506837856e-18, 0.0002564516784644257, 1.0500990956496667e-17, 0.00025149120164513414, 7.790761372538887e-18, 0.00024785457043285074, 1.1991920621603288e-17, 0.00024546904085874163, 1.0014371763736106e-17, 0.0002442877526479259], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}, "voltage": {"waveform": {"ancillaryLabel": null, "data": [-500, 500, 500, -500, -500], "numberPeriods": null, "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 1000, "offset": 0, "label": "rectangular", "acEffectiveFrequency": 591485.5360118389, "effectiveFrequency": 591449.4202715511, "peak": 500, "rms": 500, "thd": 0.4833151484524849}, "harmonics": {"amplitudes": [7.8125, 636.4919355013018, 15.625, 211.8229569117569, 15.625, 126.68415318245187, 15.625, 90.04909382998163, 15.625, 69.58128475647527, 15.625, 56.461495020428714, 15.625, 47.29755006746536, 15.625, 40.50628933965767, 15.625, 35.249435186393164, 15.625, 31.04154363036516, 15.625, 27.581982345221817, 15.625, 24.674571374378406, 15.625, 22.18579536709526, 15.625, 20.021587188071276, 15.625, 18.11371730208506, 15.625, 16.411450722498188, 15.625, 14.876236667201972, 15.625, 13.4782176915116, 15.625, 12.19386968209292, 15.625, 11.004366576016427, 15.625, 9.894422127774538, 15.625, 8.85145316766167, 15.625, 7.864964059364016, 15.625, 6.926086154544901, 15.625, 6.0272275979863, 15.625, 5.1618027710052665, 15.625, 4.324019845944026, 15.625, 3.50871108308025, 15.625, 2.7111946896540857, 15.625, 1.9271599396366668, 15.625, 1.1525692425384477, 15.625, 0.3835722204524359], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"ancillaryLabel": null, "data": [-5, 5, -5], "numberPeriods": null, "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular", "acEffectiveFrequency": 110746.40291779551, "effectiveFrequency": 110746.40291779551, "peak": 5, "rms": 2.8874560332150576, "thd": 0.12151487440704967}, "harmonics": {"amplitudes": [1.1608769501236793e-14, 4.05366124583194, 1.787369544444173e-15, 0.4511310569983995, 9.749053004706756e-16, 0.16293015292554872, 4.036157626725542e-16, 0.08352979924600704, 3.4998295008010614e-16, 0.0508569581336163, 3.1489164048780735e-16, 0.034320410449418075, 3.142469873118059e-16, 0.024811988673843106, 2.3653352035940994e-16, 0.018849001010678823, 2.9306524147249266e-16, 0.014866633059596499, 1.796485796132569e-16, 0.012077180559557785, 1.6247782523152451e-16, 0.010049063750920609, 1.5324769149805092e-16, 0.008529750975091871, 1.0558579733068502e-16, 0.007363501410705499, 7.513269775674661e-17, 0.006450045785294609, 5.871414177162291e-17, 0.005722473794997712, 9.294731722001391e-17, 0.005134763398167541, 1.194820309200107e-16, 0.004654430423785411, 8.2422739080512e-17, 0.004258029771397032, 9.5067306351894e-17, 0.0039283108282380024, 1.7540347128474968e-16, 0.0036523670873925395, 9.623794010508822e-17, 0.0034204021424253787, 1.4083470894369491e-16, 0.0032248884817922927, 1.4749333016985644e-16, 0.0030599828465501895, 1.0448590642474364e-16, 0.002921112944200383, 7.575487373767413e-18, 0.002804680975178716, 7.419510610361002e-17, 0.0027078483284668376, 3.924741709073613e-17, 0.0026283777262804953, 2.2684279102637236e-17, 0.0025645167846443107, 8.997077625295079e-17, 0.0025149120164513483, 7.131074184849219e-17, 0.0024785457043284276, 9.354417496250849e-17, 0.0024546904085875065, 1.2488589642405877e-16, 0.0024428775264784264], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}, "voltage": {"waveform": {"ancillaryLabel": null, "data": [-50, 50, 50, -50, -50], "numberPeriods": null, "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular", "acEffectiveFrequency": 591485.536011839, "effectiveFrequency": 591449.4202715514, "peak": 50, "rms": 50, "thd": 0.48331514845248497}, "harmonics": {"amplitudes": [0.78125, 63.64919355013018, 1.5625, 21.18229569117569, 1.5625, 12.668415318245188, 1.5625, 9.004909382998164, 1.5625, 6.958128475647527, 1.5625, 5.646149502042871, 1.5625, 4.729755006746538, 1.5625, 4.050628933965765, 1.5625, 3.524943518639316, 1.5625, 3.104154363036517, 1.5625, 2.7581982345221827, 1.5625, 2.467457137437843, 1.5625, 2.2185795367095267, 1.5625, 2.0021587188071255, 1.5625, 1.8113717302085082, 1.5625, 1.6411450722498175, 1.5625, 1.487623666720196, 1.5625, 1.3478217691511587, 1.5625, 1.2193869682092893, 1.5625, 1.100436657601639, 1.5625, 0.9894422127774558, 1.5625, 0.8851453167661671, 1.5625, 0.7864964059364037, 1.5625, 0.6926086154544899, 1.5625, 0.60272275979863, 1.5625, 0.5161802771005264, 1.5625, 0.43240198459440116, 1.5625, 0.3508711083080249, 1.5625, 0.27111946896540395, 1.5625, 0.192715993963664, 1.5625, 0.11525692425384548, 1.5625, 0.03835722204524927], "frequencies": [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1100000, 1200000, 1300000, 1400000, 1500000, 1600000, 1700000, 1800000, 1900000, 2000000, 2100000, 2200000, 2300000, 2400000, 2500000, 2600000, 2700000, 2800000, 2900000, 3000000, 3100000, 3200000, 3300000, 3400000, 3500000, 3600000, 3700000, 3800000, 3900000, 4000000, 4100000, 4200000, 4300000, 4400000, 4500000, 4600000, 4700000, 4800000, 4900000, 5000000, 5100000, 5200000, 5300000, 5400000, 5500000, 5600000, 5700000, 5800000, 5900000, 6000000, 6100000, 6200000, 6300000]}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}, {"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}]})"));

        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Field_Painter_Web_2", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        clear_databases();

        auto outFile = outputFilePath;
        outFile.append("Test_Field_Painter_Web_2.svg");

        OpenMagnetics::Magnetic magnetic(json::parse(R"({"coil": {"bobbin": {"distributorsInfo": null, "functionalDescription": null, "manufacturerInfo": null, "name": null, "processedDescription": {"columnDepth": 0.0015375000000000002, "columnShape": "round", "columnThickness": 0.0006750000000000003, "columnWidth": 0.0015375000000000002, "coordinates": [0, 0, 0], "pins": null, "wallThickness": 0.0006328382137062499, "windingWindows": [{"angle": null, "area": 2.115668411496562e-06, "coordinates": [0.0018750000000000001, 0, 0], "height": 0.0031343235725874996, "radialHeight": null, "sectionsAlignment": "innerOrTop", "sectionsOrientation": "overlapping", "shape": "rectangular", "width": 0.0006749999999999998}]}}, "functionalDescription": [{"connections": null, "isolationSide": "primary", "name": "Primary", "numberParallels": 1, "numberTurns": 10, "wire": {"coating": {"breakdownVoltage": 4500, "grade": null, "material": "ETFE", "numberLayers": 3, "temperatureRating": 155, "thickness": null, "thicknessLayers": 2.54e-05, "type": "insulated"}, "conductingArea": null, "conductingDiameter": {"excludeMaximum": null, "excludeMinimum": null, "maximum": null, "minimum": null, "nominal": 0.00224}, "conductingHeight": null, "conductingWidth": null, "edgeRadius": null, "manufacturerInfo": null, "material": "copper", "name": "Round 2.24 - Grade 1", "numberConductors": 1, "outerDiameter": {"excludeMaximum": null, "excludeMinimum": null, "maximum": null, "minimum": null, "nominal": 0.002316}, "outerHeight": null, "outerWidth": null, "standard": "IEC 60317", "standardName": "2.24 mm", "strand": null, "type": "round"}}], "layersDescription": [{"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.0026955000000000017, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 0", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.005011500000000002, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 1", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.0073275000000000015, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 2", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.009643500000000001, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 3", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.011959500000000001, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 4", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.014275500000000002, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 5", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.016591500000000002, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 6", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.0189075, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 7", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.0212235, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 8", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}, {"additionalCoordinates": null, "coordinateSystem": "cartesian", "coordinates": [0.023539500000000005, 0], "dimensions": [0.002316, 0.002316], "fillingFactor": 0.738915413920732, "insulationMaterial": null, "name": "Primary section 0 layer 9", "orientation": "overlapping", "partialWindings": [{"connections": null, "parallelsProportion": [0.1], "winding": "Primary"}], "section": "Primary section 0", "turnsAlignment": "spread", "type": "conduction", "windingStyle": "windByConsecutiveTurns"}], "sectionsDescription": [{"coordinateSystem": "cartesian", "coordinates": [0.0131175, 0], "dimensions": [0.02316, 0.002316], "fillingFactor": 25.35300886874689, "layersAlignment": null, "layersOrientation": "overlapping", "margin": [0, 0], "name": "Primary section 0", "partialWindings": [{"connections": null, "parallelsProportion": [1], "winding": "Primary"}], "type": "conduction", "windingStyle": "windByConsecutiveTurns"}], "turnsDescription": [{"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.0026955000000000017, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 0", "length": 0.016936325995502585, "name": "Primary parallel 0 turn 0", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.005011500000000002, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 1", "length": 0.03148818316693051, "name": "Primary parallel 0 turn 1", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.0073275000000000015, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 2", "length": 0.04604004033835843, "name": "Primary parallel 0 turn 2", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.009643500000000001, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 3", "length": 0.060591897509786344, "name": "Primary parallel 0 turn 3", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.011959500000000001, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 4", "length": 0.07514375468121427, "name": "Primary parallel 0 turn 4", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.014275500000000002, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 5", "length": 0.08969561185264219, "name": "Primary parallel 0 turn 5", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.016591500000000002, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 6", "length": 0.10424746902407012, "name": "Primary parallel 0 turn 6", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.0189075, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 7", "length": 0.11879932619549803, "name": "Primary parallel 0 turn 7", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.0212235, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 8", "length": 0.13335118336692595, "name": "Primary parallel 0 turn 8", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}, {"additionalCoordinates": null, "angle": null, "coordinateSystem": "cartesian", "coordinates": [0.023539500000000005, 0], "dimensions": [0.002316, 0.002316], "layer": "Primary section 0 layer 9", "length": 0.1479030405383539, "name": "Primary parallel 0 turn 9", "orientation": "clockwise", "parallel": 0, "rotation": 0, "section": "Primary section 0", "winding": "Primary"}]}, "core": {"distributorsInfo": null, "functionalDescription": {"coating": null, "gapping": [{"area": 3e-06, "coordinates": [0, 0, 0], "distanceClosestNormalSurface": 0.0021975000000000002, "distanceClosestParallelSurface": 0.00135, "length": 5e-06, "sectionDimensions": [0.001725, 0.001725], "shape": "round", "type": "residual"}, {"area": 1.9e-05, "coordinates": [0, 0, -0.002545], "distanceClosestNormalSurface": 0.0021975000000000002, "distanceClosestParallelSurface": 0.00135, "length": 5e-06, "sectionDimensions": [0.028658, 0.000663], "shape": "irregular", "type": "residual"}], "material": "44", "numberStacks": 1, "shape": {"aliases": [], "dimensions": {"A": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00615, "minimum": 0.00585, "nominal": null}, "B": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00305, "minimum": 0.00295, "nominal": null}, "C": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0039, "minimum": 0.00365, "nominal": null}, "D": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0023, "minimum": 0.0021, "nominal": null}, "E": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00455, "minimum": 0.0043, "nominal": null}, "F": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0018, "minimum": 0.00165, "nominal": null}, "K": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0009, "minimum": null, "nominal": null}}, "family": "ep", "familySubtype": null, "magneticCircuit": "open", "name": "EP 6", "type": "standard"}, "type": "twoPieceSet"}, "geometricalDescription": [{"coordinates": [0, 0, 0], "dimensions": null, "insulationMaterial": null, "machining": null, "material": "44", "rotation": [3.141592653589793, 3.141592653589793, 0], "shape": {"aliases": [], "dimensions": {"A": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00615, "minimum": 0.00585, "nominal": null}, "B": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00305, "minimum": 0.00295, "nominal": null}, "C": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0039, "minimum": 0.00365, "nominal": null}, "D": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0023, "minimum": 0.0021, "nominal": null}, "E": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00455, "minimum": 0.0043, "nominal": null}, "F": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0018, "minimum": 0.00165, "nominal": null}, "K": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0009, "minimum": null, "nominal": null}}, "family": "ep", "familySubtype": null, "magneticCircuit": "open", "name": "EP 6", "type": "standard"}, "type": "halfSet"}, {"coordinates": [0, 0, 0], "dimensions": null, "insulationMaterial": null, "machining": null, "material": "44", "rotation": [0, 0, 0], "shape": {"aliases": [], "dimensions": {"A": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00615, "minimum": 0.00585, "nominal": null}, "B": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00305, "minimum": 0.00295, "nominal": null}, "C": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0039, "minimum": 0.00365, "nominal": null}, "D": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0023, "minimum": 0.0021, "nominal": null}, "E": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00455, "minimum": 0.0043, "nominal": null}, "F": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0018, "minimum": 0.00165, "nominal": null}, "K": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0009, "minimum": null, "nominal": null}}, "family": "ep", "familySubtype": null, "magneticCircuit": "open", "name": "EP 6", "type": "standard"}, "type": "halfSet"}], "manufacturerInfo": null, "name": "custom", "processedDescription": {"columns": [{"area": 3e-06, "coordinates": [0, 0, 0], "depth": 0.001725, "height": 0.0044, "minimumDepth": null, "minimumWidth": null, "shape": "round", "type": "central", "width": 0.001725}, {"area": 1.9e-05, "coordinates": [0, 0, -0.002545], "depth": 0.000663, "height": 0.0044, "minimumDepth": null, "minimumWidth": 0.000788, "shape": "irregular", "type": "lateral", "width": 0.028658}], "depth": 0.0037749999999999997, "effectiveParameters": {"effectiveArea": 3.148296314833282e-06, "effectiveLength": 0.010354750378339139, "effectiveVolume": 3.2599822457143645e-08, "minimumArea": 2.401737909959532e-06}, "height": 0.006, "width": 0.006, "windingWindows": [{"angle": null, "area": 5.94e-06, "coordinates": [0.0008625, 0], "height": 0.004399999999999999, "radialHeight": null, "sectionsAlignment": null, "sectionsOrientation": null, "shape": null, "width": 0.00135}]}}, "manufacturerInfo": {"name": "OpenMagnetics", "reference": "My custom magnetic"}})"));
        OperatingPoint operatingPoint(json::parse(R"({"name": "Operating Point No. 1", "conditions": {"ambientTemperature": 42}, "excitationsPerWinding": [{"name": "Primary winding excitation", "frequency": 100000, "current": {"waveform": {"data": [-5, 5, -5], "time": [0, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular"}}, "voltage": {"waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 5e-06, 5e-06, 1e-05]}, "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular"}}}]})"));

        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Field_Painter_Web_3", "[support][painter][magnetic-field-painter][rectangular-winding-window]") {
        clear_databases();

        auto outFile = outputFilePath;
        outFile.append("Test_Field_Painter_Web_3.svg");

        auto json_path_3469 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_field_painter_web_3_3469.json");
        std::ifstream json_file_3469(json_path_3469);
        OpenMagnetics::Magnetic magnetic(json::parse(json_file_3469));

        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Round_Enamelled_Grade_1", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Round 0.335 - Grade 1");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Round_Enamelled_Grade_1.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Round_Enamelled_Grade_2", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Round 0.335 - Grade 2");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Round_Enamelled_Grade_2.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Round_Enamelled_Grade_9", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Round 0.071 - FIW 9");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Round_Enamelled_Grade_9.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Round_TIW_PFA", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Round T17A01PXXX-1.5");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Round_TIW_PFA.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Round_DIW_ETFE", "[support][painter][wire-painter][smoke-test]") {
        clear_databases();

        auto wire = find_wire_by_name("Round D32A01TXX-3");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Round_DIW_ETFE.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Round_SIW_PEF", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Round S24A01FX-2");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Round_SIW_PEF.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Round_SIW_TCA", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Round TCA1 31 AWG");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Round_SIW_TCA.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Rectangular_Enamelled_Grade_1", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Rectangular 2x0.80 - Grade 1");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Rectangular_Enamelled_Grade_1.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Rectangular_Enamelled_Grade_2", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Rectangular 2x0.80 - Grade 2");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Rectangular_Enamelled_Grade_2.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Foil_Bare", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Foil 0.7");
        DimensionWithTolerance dimensionWithTolerance;
        dimensionWithTolerance.set_nominal(0.010);
        wire.set_conducting_height(dimensionWithTolerance);
        wire.set_outer_width(wire.get_conducting_width().value());
        wire.set_outer_height(dimensionWithTolerance);

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Foil_Bare.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Litz_Simple_TIW", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Litz TXXL07/28FXXX-2(MWXX)");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Litz_Simple_Insulation.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    // ABT #2005: a painted wire's SVG frame is the wire's own canvas, centred on it: the drawn
    // wire with a margin of 10 % of its larger side on every side, so a wide wire covers 1/1.2 of
    // the width, with equal space left/right and top/bottom, and nothing drawn outside the frame.
    // Before, the frame came from the svg library's autoscale, whose width |x1| + |x2| left an
    // empty band right of a wire drawn at x > 0.
    TEST_CASE("Test_Wire_Painter_Frame_Is_Centred_Wire_Canvas", "[support][painter][wire-painter][abt-2005]") {
        clear_databases();
        // The same painter settings as the web's plot_wire.
        settings.set_painter_simple_litz(false);
        settings.set_painter_advanced_litz(true);

        auto numbersIn = [](const std::string& text) {
            std::vector<double> values;
            std::regex numberRegex(R"re(-?[0-9]+(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?)re");
            for (auto it = std::sregex_iterator(text.begin(), text.end(), numberRegex); it != std::sregex_iterator(); ++it) {
                values.push_back(std::stod(it->str()));
            }
            return values;
        };

        for (const auto& wireName : {std::string("Rectangular 10x2.50 - Grade 1"),
                                     std::string("Rectangular 2x0.80 - Grade 1"),
                                     std::string("Round 0.80 - Grade 3"),
                                     std::string("Litz TXXL07/28FXXX-2(MWXX)")}) {
            INFO("Wire: " << wireName);
            auto wire = find_wire_by_name(wireName);
            Painter painter("");
            painter.paint_wire(wire);
            std::string svg = painter.export_svg();

            double minX = std::numeric_limits<double>::max();
            double maxX = std::numeric_limits<double>::lowest();
            double minY = std::numeric_limits<double>::max();
            double maxY = std::numeric_limits<double>::lowest();
            size_t drawnElements = 0;

            std::regex circleRegex(R"re(<circle[^>]*\bcx="([^"]+)"[^>]*\bcy="([^"]+)"[^>]*\br="([^"]+)")re");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), circleRegex); it != std::sregex_iterator(); ++it) {
                double cx = std::stod((*it)[1].str());
                double cy = std::stod((*it)[2].str());
                double r = std::stod((*it)[3].str());
                minX = std::min(minX, cx - r);
                maxX = std::max(maxX, cx + r);
                minY = std::min(minY, cy - r);
                maxY = std::max(maxY, cy + r);
                ++drawnElements;
            }
            std::regex polygonRegex(R"re(<polygon[^>]*\bpoints="([^"]+)")re");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), polygonRegex); it != std::sregex_iterator(); ++it) {
                auto values = numbersIn((*it)[1].str());
                REQUIRE(values.size() % 2 == 0);
                for (size_t i = 0; i < values.size(); i += 2) {
                    minX = std::min(minX, values[i]);
                    maxX = std::max(maxX, values[i]);
                    minY = std::min(minY, values[i + 1]);
                    maxY = std::max(maxY, values[i + 1]);
                }
                ++drawnElements;
            }
            REQUIRE(drawnElements > 0);
            // Every drawn shape is a circle or a polygon; anything else would escape this check.
            CHECK(svg.find("<path") == std::string::npos);
            CHECK(svg.find("<rect") == std::string::npos);
            CHECK(svg.find("<line") == std::string::npos);

            double maximumStrokeWidth = 0;
            std::regex strokeRegex(R"re(stroke-width:\s*([0-9.eE+-]+))re");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), strokeRegex); it != std::sregex_iterator(); ++it) {
                maximumStrokeWidth = std::max(maximumStrokeWidth, std::stod((*it)[1].str()));
            }

            std::smatch viewBoxMatch;
            REQUIRE(std::regex_search(svg, viewBoxMatch, std::regex(R"re(viewBox="([^"]+)")re")));
            auto viewBox = numbersIn(viewBoxMatch[1].str());
            REQUIRE(viewBox.size() == 4);

            double leftMargin = minX - viewBox[0];
            double rightMargin = viewBox[0] + viewBox[2] - maxX;
            double topMargin = minY - viewBox[1];
            double bottomMargin = viewBox[1] + viewBox[3] - maxY;
            double contentWidth = maxX - minX;
            double contentHeight = maxY - minY;
            double expectedMargin = 0.1 * std::max(contentWidth, contentHeight);
            // Coordinates are printed with one decimal.
            const double printTolerance = 0.16;

            // Nothing drawn outside the frame, strokes included.
            CHECK(leftMargin > maximumStrokeWidth / 2);
            CHECK(rightMargin > maximumStrokeWidth / 2);
            CHECK(topMargin > maximumStrokeWidth / 2);
            CHECK(bottomMargin > maximumStrokeWidth / 2);
            // Centred, with the canvas margin on every side.
            CHECK_THAT(leftMargin, Catch::Matchers::WithinAbs(rightMargin, printTolerance));
            CHECK_THAT(topMargin, Catch::Matchers::WithinAbs(bottomMargin, printTolerance));
            CHECK_THAT(leftMargin, Catch::Matchers::WithinAbs(expectedMargin, printTolerance));
            CHECK_THAT(topMargin, Catch::Matchers::WithinAbs(expectedMargin, printTolerance));
            // The width and height attributes are the frame's, so the drawing keeps its scale.
            std::smatch sizeMatch;
            REQUIRE(std::regex_search(svg, sizeMatch, std::regex(R"re(<svg[^>]*\bheight="([^"]+)"[^>]*\bwidth="([^"]+)")re")));
            CHECK_THAT(std::stod(sizeMatch[1].str()), Catch::Matchers::WithinAbs(viewBox[3], printTolerance));
            CHECK_THAT(std::stod(sizeMatch[2].str()), Catch::Matchers::WithinAbs(viewBox[2], printTolerance));
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Litz_Simple_Bare", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Litz 75x0.3 - Grade 1 - Unserved");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Litz_Simple_Bare.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Litz_Simple_Single_Served", "[support][painter][wire-painter]") {
        clear_databases();

        auto wire = find_wire_by_name("Litz 75x0.3 - Grade 1 - Single Served");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Litz_Simple_Single_Served.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Litz_Simple_Double_Served", "[support][painter][wire-painter]") {
        clear_databases(); 
        settings.set_painter_simple_litz(false);
        settings.set_painter_advanced_litz(true);

        auto wire = find_wire_by_name("Litz 270x0.02 - Grade 1 - Single Served");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Litz_Simple_Double_Served.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Litz_Simple_Insulated", "[support][painter][wire-painter]") {
        clear_databases(); 
        settings.set_painter_simple_litz(false);
        settings.set_painter_advanced_litz(true);

        auto wire = find_wire_by_name("Litz DXXL550/44TXX-3(MWXX)");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Litz_Simple_Insulated.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Litz_Few_Strands", "[support][painter][wire-painter][smoke-test]") {
        clear_databases(); 
        settings.set_painter_simple_litz(false);
        settings.set_painter_advanced_litz(true);

        auto wire = find_wire_by_name("Litz 4x0.071 - Grade 2 - Double Served");

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Litz_Few_Strands.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Web_0", "[support][painter][wire-painter]") {
        clear_databases(); 
        settings.set_painter_simple_litz(false);
        settings.set_painter_advanced_litz(true);

        OpenMagnetics::Wire wire(json::parse(R"({"standard": "IEC 60317", "type": "litz", "strand": "Round 0.2 - Grade 1", "numberConductors": 17, "coating": {"breakdownVoltage": null, "grade": null, "material": null, "numberLayers": 1, "temperatureRating": null, "thickness": null, "thicknessLayers": null, "type": "served"}})"));

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Litz_Few_Strands.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Wire_Painter_Rectangular_Wire_Tiny", "[support][painter][wire-painter]") {
        clear_databases();


        {
            OpenMagnetics::Wire wire;


            DimensionWithTolerance dimensionWithTolerance;
            wire.set_type(WireType::RECTANGULAR);
            wire.set_nominal_value_conducting_height(2e-6);
            wire.set_nominal_value_conducting_width(4e-6);
            wire.set_nominal_value_outer_height(OpenMagnetics::Wire::get_outer_height_rectangular(2e-6, 2, WireStandard::IEC_60317));
            wire.set_nominal_value_outer_width(OpenMagnetics::Wire::get_outer_height_rectangular(4e-6, 2, WireStandard::IEC_60317));
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Rectangular_Wire_Tiny.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();

        }

        {
            OpenMagnetics::Wire wire;


            DimensionWithTolerance dimensionWithTolerance;
            wire.set_type(WireType::RECTANGULAR);
            wire.set_nominal_value_conducting_height(2e-6);
            wire.set_nominal_value_conducting_width(5e-6);
            wire.set_nominal_value_outer_height(OpenMagnetics::Wire::get_outer_height_rectangular(2e-6, 2, WireStandard::IEC_60317));
            wire.set_nominal_value_outer_width(OpenMagnetics::Wire::get_outer_height_rectangular(5e-6, 2, WireStandard::IEC_60317));
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Wire_Painter_Rectangular_Wire_Tiny2.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_Albach_2D_Field_With_Gap", "[support][painter][magnetic-field-painter][albach-2d]") {
        // Test case to visualize the magnetic field using the Albach 2D boundary value solver
        // Uses a PQ core with a center leg gap
        clear_databases();
        
        std::vector<int64_t> numberTurns = {8};
        std::vector<int64_t> numberParallels = {1};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        
        // Create a gap of 1mm in the center leg
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::SPREAD;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Albach_2D_Field_With_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);  // Use Painter
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);  // Enable fringing to show gap effects
        settings.set_painter_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Albach_2D_Transformer_With_Gap", "[support][painter][magnetic-field-painter][albach-2d]") {
        // Test case with a transformer (two windings) and center leg gap
        clear_databases();
        
        std::vector<int64_t> numberTurns = {12, 6};
        std::vector<int64_t> numberParallels = {1, 2};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 1500;
        std::string coreShape = "E 42/21/15";
        std::string coreMaterial = "3C95";
        
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0005);
        
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
        
        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 2")});
        wires.push_back({find_wire_by_name("Round 1.00 - Grade 2")});
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(150000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Albach_2D_Transformer_With_Gap.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);
        settings.set_painter_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Albach_2D_Planar_Transformer", "[support][painter][magnetic-field-painter][albach-2d]") {
        // Test case with planar transformer and gap
        clear_databases();
        settings.set_coil_wind_even_if_not_fit(false);
        settings.set_coil_try_rewind(false);

        std::vector<int64_t> numberTurns = {16, 4};
        std::vector<int64_t> numberParallels = {2, 2};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        double voltagePeakToPeak = 1000;
        std::vector<IsolationSide> isolationSides = {IsolationSide::PRIMARY, IsolationSide::SECONDARY};
        std::vector<size_t> stackUp = {0, 1, 0, 1, 0, 1, 0, 1};
        
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0003);
        auto core = OpenMagneticsTesting::get_quick_core("ELP 32/6/20", gapping, 1, "3C95");
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, true);

        std::vector<OpenMagnetics::Wire> wires;
        OpenMagnetics::Wire wire;
        wire.set_nominal_value_conducting_width(0.0006);
        wire.set_nominal_value_conducting_height(0.000070);
        wire.set_number_conductors(1);
        wire.set_material("copper");
        wire.set_type(WireType::RECTANGULAR);
        wires.push_back(wire);
        wire.set_nominal_value_conducting_width(0.0024);
        wire.set_nominal_value_conducting_height(0.000070);
        wires.push_back(wire);

        OpenMagnetics::Coil coil;
        for (size_t windingIndex = 0; windingIndex < numberTurns.size(); ++windingIndex) {
            OpenMagnetics::Winding coilFunctionalDescription; 
            coilFunctionalDescription.set_number_turns(numberTurns[windingIndex]);
            coilFunctionalDescription.set_number_parallels(numberParallels[windingIndex]);
            coilFunctionalDescription.set_name(OpenMagnetics::to_string(isolationSides[windingIndex]));
            coilFunctionalDescription.set_isolation_side(isolationSides[windingIndex]);
            coilFunctionalDescription.set_wire(wires[windingIndex]);
            coil.get_mutable_functional_description().push_back(coilFunctionalDescription);
        }
        coil.set_bobbin(bobbin);
        coil.set_strict(false);

        coil.wind_by_planar_sections(stackUp, {{{0, 1}, 0.0001}}, 0.0001);
        coil.wind_by_planar_layers();
        coil.wind_by_planar_turns(0.0002, {{0, 0.0002}, {1, 0.0002}});
        coil.delimit_and_compact();

        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(200000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Albach_2D_Planar_Transformer.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);
        settings.set_painter_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Albach_2D_RM_Core_Inductor", "[support][painter][magnetic-field-painter][albach-2d]" "[smoke-test]") {
        // Test case with RM core (pot-like shape) and larger gap
        clear_databases();
        
        std::vector<int64_t> numberTurns = {24};
        std::vector<int64_t> numberParallels = {1};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 800;
        std::string coreShape = "RM 10";
        std::string coreMaterial = "3C90";
        
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.002);
        
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(75000, 0.002, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Albach_2D_RM_Core_Inductor.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);
        settings.set_painter_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_RM_Core_Single_Gap_Single_Turn", "[support][painter][magnetic-painter][pot-core][single-gap][albach-2d]") {
        // Simplified test: RM core with 1 gap and 1 turn to debug ALBACH
        // Expected H_gap = N*I / l_gap = 1 * 50 / 0.001 = 50,000 A/m
        clear_databases();
        
        std::vector<int64_t> numberTurns = {1};
        std::vector<int64_t> numberParallels = {1};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        std::string coreShape = "RM 10";
        std::string coreMaterial = "3C90";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);  // 1mm single gap

        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        // High current: 50A peak, 0A DC
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(75000, 50.0, 25.0, WaveformLabel::SINUSOIDAL, 0.5, 0.0, 0.0, turnsRatios);
        coil.delimit_and_compact();

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_RM_Core_Single_Gap_Single_Turn.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);
        settings.set_painter_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);

        painter.export_svg();

        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Albach_2D_Litz_Wire_Transformer", "[support][painter][magnetic-field-painter][albach-2d]") {
        // Test case with Litz wire transformer
        clear_databases();;
        
        std::vector<int64_t> numberTurns = {10, 5};
        std::vector<int64_t> numberParallels = {1, 1};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 500;
        std::string coreShape = "ETD 29/16/10";
        std::string coreMaterial = "3C95";
        
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0008);
        
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
        
        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back({find_wire_by_name("Litz 75x0.3 - Grade 1 - Single Served")});
        wires.push_back({find_wire_by_name("Litz 270x0.02 - Grade 1 - Single Served")});
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(500000, 0.0005, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Albach_2D_Litz_Wire_Transformer.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);
        settings.set_painter_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Painter_Albach_2D_Rectangular_Wire", "[support][painter][magnetic-field-painter][albach-2d][rectangular]") {
        // Test case to visualize the magnetic field using ALBACH with rectangular wire
        // Uses filamentary subdivision for rectangular conductor representation
        clear_databases();
        
        std::vector<int64_t> numberTurns = {1};
        std::vector<int64_t> numberParallels = {1};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 500;
        std::string coreShape = "P 14/8";
        std::string coreMaterial = "3C97";
        
        // Create a small gap
        auto gapping = OpenMagneticsTesting::get_ground_gap(0);
        
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        
        // Create rectangular wire
        std::vector<OpenMagnetics::Wire> wires;
        OpenMagnetics::Wire wire;
        wire.set_nominal_value_conducting_width(0.001);
        wire.set_nominal_value_conducting_height(0.0003);
        wire.set_nominal_value_outer_height(0.00031);
        wire.set_nominal_value_outer_width(0.00104);
        wire.set_number_conductors(1);
        wire.set_material("copper");
        wire.set_type(WireType::RECTANGULAR);
        wires.push_back(wire);
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, 
                                                          sectionOrientation, layersOrientation, turnsAlignment, 
                                                          sectionsAlignment, wires, false);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 0.001, 25, WaveformLabel::SINUSOIDAL, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Albach_2D_Rectangular_Wire.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(true);
        settings.set_painter_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }

    TEST_CASE("Test_Electric_Field_Compare_Both_Methods", "[support][painter][electric-field-painter][comparison][!benchmark]") {
        std::vector<int64_t> numberTurns = {10, 10};
        std::vector<int64_t> numberParallels = {1, 1};
        std::vector<double> turnsRatios = {double(numberTurns[0]) / numberTurns[1]};
        uint8_t interleavingLevel = 2;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 2000;
        std::string coreShape = "PQ 26/25";
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});
        wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();

        // Diagnostic: Print capacitance calculation details and compare methods
        {
            std::cout << "\n=== Diagnostic: Capacitance Calculation Details ===" << std::endl;
            StrayCapacitance strayCapacitance(settings.get_stray_capacitance_model());
            auto capacitanceOutput = strayCapacitance.calculate_capacitance(coil);
            
            // Print energy and voltage between some turn pairs
            auto energyMap = capacitanceOutput.get_electric_energy_among_turns();
            auto voltageMap = capacitanceOutput.get_voltage_drop_among_turns();
            auto capacitanceMap = capacitanceOutput.get_capacitance_among_turns();
            
            if (energyMap && voltageMap && capacitanceMap) {
                int pairsShown = 0;
                for (auto& [turn1Name, aux] : energyMap.value()) {
                    for (auto& [turn2Name, energy] : aux) {
                        if (energy > 0 && pairsShown < 3) {
                            double voltage = voltageMap.value()[turn1Name][turn2Name];
                            double capacitance = capacitanceMap.value()[turn1Name][turn2Name];
                            std::cout << "  " << turn1Name << " <-> " << turn2Name << ":" << std::endl;
                            std::cout << "    Capacitance: " << capacitance * 1e12 << " pF" << std::endl;
                            std::cout << "    Voltage drop: " << voltage << " V" << std::endl;
                            std::cout << "    Energy (0.5*C*V²): " << energy << " J = " << energy * 1e12 << " pJ" << std::endl;
                            
                            // Calculate area between turns
                            auto turn1 = coil.get_turn_by_name(turn1Name);
                            auto turn2 = coil.get_turn_by_name(turn2Name);
                            double area = StrayCapacitance::calculate_area_between_two_turns(turn1, turn2);
                            std::cout << "    Area between turns: " << area * 1e6 << " mm²" << std::endl;
                            
                            // Surface energy density
                            double surfaceEnergyDensity = energy / area;
                            std::cout << "    Surface energy density: " << surfaceEnergyDensity << " J/m²" << std::endl;
                            
                            // Estimate gap distance between turns
                            double dx = turn1.get_coordinates()[0] - turn2.get_coordinates()[0];
                            double dy = turn1.get_coordinates()[1] - turn2.get_coordinates()[1];
                            double centerDist = std::sqrt(dx*dx + dy*dy);
                            auto dims1 = turn1.get_dimensions().value();
                            auto dims2 = turn2.get_dimensions().value();
                            double r1 = dims1[0] / 2.0;
                            double r2 = dims2[0] / 2.0;
                            double gap = centerDist - r1 - r2;
                            if (gap < 0) gap = 0;
                            std::cout << "    Center distance: " << centerDist*1000 << " mm" << std::endl;
                            std::cout << "    Gap: " << gap*1000 << " mm" << std::endl;
                            
                            // SDF method estimate
                            if (gap > 1e-9) {
                                double E_field = voltage / gap;
                                double epsilon0 = 8.854e-12;
                                double volEnergyDensitySDF = 0.5 * epsilon0 * E_field * E_field;
                                std::cout << "    SDF E-field: " << E_field/1000 << " kV/m" << std::endl;
                                std::cout << "    SDF energy density: " << volEnergyDensitySDF << " J/m³" << std::endl;
                                std::cout << "    Ratio (SDF/LEGACY area-based): " << volEnergyDensitySDF / surfaceEnergyDensity << std::endl;
                            }
                            pairsShown++;
                        }
                    }
                }
            }
            
            // Print pixel dimensions (will calculate after magnetic is created)
            std::cout << "\n  Settings: 50x100 grid points" << std::endl;
        }

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        // Print pixel dimensions now that magnetic is available
        {
            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            auto [pixelX, pixelY] = Painter::get_pixel_dimensions(magnetic);
            std::cout << "\n  Pixel dimensions: " << pixelX*1000 << " mm x " << pixelY*1000 << " mm" << std::endl;
            std::cout << "  Pixel area: " << pixelX*pixelY*1e6 << " mm²" << std::endl;
            std::cout << "  Pixel volume: " << pixelX*pixelY << " m³ (with 1m depth)" << std::endl;
            std::cout << "  1/Volume: " << 1.0/(pixelX*pixelY) << " 1/m³" << std::endl;
        }

        // === Test LEGACY method ===
        {
            auto startLegacy = std::chrono::high_resolution_clock::now();
            
            auto outFile = outputFilePath;
            outFile.append("Test_Electric_Field_Compare_Both_Methods_Legacy.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            settings.set_painter_include_fringing(false);
            settings.set_painter_logarithmic_scale(false);
            
            // LEGACY method: Use VIRIDIS palette (Purple -> Blue -> Green -> Yellow)
            painter.paint_electric_field(inputs.get_operating_point(0), magnetic, 1, std::nullopt, ElectricFieldVisualizationModel::LEGACY, ColorPalette::VIRIDIS);

            painter.paint_core(magnetic);
            // painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            auto endLegacy = std::chrono::high_resolution_clock::now();
            auto durationLegacy = std::chrono::duration_cast<std::chrono::milliseconds>(endLegacy - startLegacy);
            
            std::cout << "\n=== Electric Field Visualization Benchmark ===" << std::endl;
            std::cout << "LEGACY method: " << durationLegacy.count() << " ms" << std::endl;
            
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();

        // === Test SDF_PHYSICS method ===
        {
            auto startSdf = std::chrono::high_resolution_clock::now();
            
            auto outFile = outputFilePath;
            outFile.append("Test_Electric_Field_Compare_Both_Methods_SDF_Physics.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);

            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            settings.set_painter_include_fringing(false);
            settings.set_painter_logarithmic_scale(false);
            // settings.set_electric_field_output_unit(ElectricFieldOutputUnit::VOLTS_PER_METER);
            
            // SDF_PHYSICS method: Use PLASMA palette (Dark Purple -> Magenta -> Yellow/White)
            painter.paint_electric_field(inputs.get_operating_point(0), magnetic, 1, std::nullopt, ElectricFieldVisualizationModel::SDF_PHYSICS, ColorPalette::PLASMA);

            painter.paint_core(magnetic);
            // painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            auto endSdf = std::chrono::high_resolution_clock::now();
            auto durationSdf = std::chrono::duration_cast<std::chrono::milliseconds>(endSdf - startSdf);
            
            std::cout << "SDF_PHYSICS method: " << durationSdf.count() << " ms" << std::endl;
            
            REQUIRE(std::filesystem::exists(outFile));
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_Toroid_Magnetic_Field_Painter", "[support][painter][magnetic-field-painter][round-winding-window][toroidal][basicpainter]" "[smoke-test]") {
        clear_databases();
        
        double temperature = 20;
        std::vector<int64_t> numberTurns({50});
        std::vector<int64_t> numberParallels({1});
        std::vector<double> turnsRatios({});

        auto label = WaveformLabel::SINUSOIDAL;
        double offset = 0;
        double peakToPeak = 2 * 1.73205;
        double dutyCycle = 0.5;
        double frequency = 100000;
        double magnetizingInductance = 1e-3;
        std::string shapeName = "T 20/10/7";

        ProcessedWaveform processed;
        processed.set_label(label);
        processed.set_offset(offset);
        processed.set_peak_to_peak(peakToPeak);
        processed.set_duty_cycle(dutyCycle);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                         magnetizingInductance,
                                                                                         temperature,
                                                                                         label,
                                                                                         peakToPeak,
                                                                                         dutyCycle,
                                                                                         offset,
                                                                                         turnsRatios);

        uint8_t interleavingLevel = 1;
        auto windingOrientation = WindingOrientation::OVERLAPPING;
        auto layersOrientation = WindingOrientation::OVERLAPPING;
        auto turnsAlignment = CoilAlignment::INNER_OR_TOP;
        auto sectionsAlignment = CoilAlignment::INNER_OR_TOP;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                         numberParallels,
                                                         shapeName,
                                                         interleavingLevel,
                                                         windingOrientation,
                                                         layersOrientation,
                                                         turnsAlignment,
                                                         sectionsAlignment);

        int64_t numberStacks = 1;
        std::string coreMaterial = "3C97";
        auto gapping = json::array();
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
        
        // Ensure coil is processed (wound) to generate turn coordinates and additionalCoordinates
        coil.wind();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto outputFilePath = std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("..").append("output");
        
        // Test magnetic field with Painter
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_Toroid_Magnetic_Field_Painter.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            
            settings.set_painter_mode(PainterModes::QUIVER);
            settings.set_painter_logarithmic_scale(false);
            settings.set_painter_include_fringing(true);
            // Increased grid points for toroidal cores to better resolve the circular field pattern
            settings.set_painter_number_points_x(60);
            settings.set_painter_number_points_y(60);
            settings.set_painter_maximum_value_colorbar(std::nullopt);
            settings.set_painter_minimum_value_colorbar(std::nullopt);
            
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            REQUIRE(std::filesystem::exists(outFile));
            
            // Verify the SVG file has content (field was actually painted)
            auto fileSize = std::filesystem::file_size(outFile);
            REQUIRE(fileSize > 1000);  // Should be at least 1KB if field was painted
            
            std::cout << "Toroidal magnetic field SVG size: " << fileSize << " bytes" << std::endl;
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_Toroid_Electric_Field_Painter", "[support][painter][electric-field-painter][round-winding-window][toroidal][basicpainter]") {
        clear_databases();
        
        std::vector<int64_t> numberTurns = {58};
        std::vector<int64_t> numberParallels = {1};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 1000;
        std::string coreShape = "T 20/10/7";
        std::string coreMaterial = "3C97";

        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, 
                                                         interleavingLevel, sectionOrientation, layersOrientation, 
                                                         turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, json::array(), numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 0.001, 25, 
                                                                           WaveformLabel::SINUSOIDAL, 
                                                                           voltagePeakToPeak, 0.5, 0, turnsRatios);
        
        // Ensure coil is processed (wound) to generate turn coordinates and additionalCoordinates
        coil.wind();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        
        auto outputFilePath = std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("..").append("output");
        
        // Test electric field with Painter using SDF_PHYSICS model
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_Toroid_Electric_Field_Painter.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            
            // Increased grid points for toroidal cores to better resolve the circular field pattern
            settings.set_painter_number_points_x(300);
            settings.set_painter_number_points_y(300);
            settings.set_painter_include_fringing(false);
            settings.set_painter_logarithmic_scale(false);
            
            painter.paint_electric_field(inputs.get_operating_point(0), magnetic, 1, std::nullopt,
                                         ElectricFieldVisualizationModel::SDF_PHYSICS, ColorPalette::VIRIDIS);

            painter.paint_core(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            REQUIRE(std::filesystem::exists(outFile));
            
            // Verify the SVG file has content (field was actually painted)
            auto fileSize = std::filesystem::file_size(outFile);
            REQUIRE(fileSize > 1000);  // Should be at least 1KB if field was painted
            
            std::cout << "Toroidal electric field SVG size: " << fileSize << " bytes" << std::endl;
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_Bug_Rectangular_Toroidal_Core", "[support][painter][toroidal][rectangular-wire][bug]" "[smoke-test]") {
        // Test case for investigating rectangular wire orientation in toroidal cores
        // The shorter side of rectangular wire should point toward the center of the toroid
        auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_rectangular_toroidal_core.json");
        
        // Load the MAS data and run autocomplete to regenerate turns with correct rotation
        auto mas = OpenMagneticsTesting::mas_loader(jsonPath);
        auto magnetic = OpenMagnetics::magnetic_autocomplete(mas.get_magnetic());
        
        // Verify that turns have been generated with correct rotation
        REQUIRE(magnetic.get_coil().get_turns_description().has_value());
        auto turns = magnetic.get_coil().get_turns_description().value();
        REQUIRE(turns.size() > 0);
        
        // Verify rectangular turns exist
        int rectangularTurnCount = 0;
        for (const auto& turn : turns) {
            if (turn.get_cross_sectional_shape() == TurnCrossSectionalShape::RECTANGULAR) {
                rectangularTurnCount++;
                REQUIRE(turn.get_rotation().has_value());
            }
        }
        
        REQUIRE(rectangularTurnCount > 0);
        std::cout << "Found " << rectangularTurnCount << " rectangular wire turns" << std::endl;
        
        auto inputs = mas.get_inputs();
        
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Bug_Rectangular_Toroidal_Core.svg");
        std::filesystem::remove(outFile);
        
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        
        REQUIRE(std::filesystem::exists(outFile));
        
        // Log file size for debugging
        auto fileSize = std::filesystem::file_size(outFile);
        std::cout << "Bug rectangular toroidal core SVG size: " << fileSize << " bytes" << std::endl;
        
        // Check that the file was created and has content
        REQUIRE(fileSize > 0);
    }

    TEST_CASE("Test_Painter_Coil_Only_No_Core", "[support][painter][coil-only][chip-bead]") {
        // A Magnetic may legitimately have no core (a chip bead, or a coil drawn
        // in isolation). Painting the coil must derive its geometry from the
        // bobbin winding window instead of throwing on the missing core (it threw
        // before the core/coil were made optional). Verified for both two-piece
        // and toroidal layouts: painting only the coil with vs without a core
        // draws the same elements, so the output sizes track closely.
        clear_databases();

        std::vector<std::string> shapeNames = {"PQ 26/25", "T 20/10/7"};

        for (const auto& shapeName : shapeNames) {
            std::vector<int64_t> numberTurns({20});
            std::vector<int64_t> numberParallels({1});
            uint8_t interleavingLevel = 1;
            auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                             numberParallels,
                                                             shapeName,
                                                             interleavingLevel,
                                                             WindingOrientation::OVERLAPPING,
                                                             WindingOrientation::OVERLAPPING,
                                                             CoilAlignment::INNER_OR_TOP,
                                                             CoilAlignment::INNER_OR_TOP);
            auto gapping = json::array();
            auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, "3C97");
            coil.wind();

            OpenMagnetics::Magnetic withCore;
            withCore.set_core(core);
            withCore.set_coil(coil);
            REQUIRE(withCore.has_core());

            OpenMagnetics::Magnetic coilOnly;
            coilOnly.set_coil(coil);
            REQUIRE_FALSE(coilOnly.has_core());

            auto paintCoil = [&](OpenMagnetics::Magnetic magnetic, const std::string& suffix) -> uintmax_t {
                auto outFile = outputFilePath;
                outFile.append("Test_Painter_Coil_Only_" + suffix + ".svg");
                std::filesystem::remove(outFile);
                Painter painter(outFile);
                painter.paint_coil_sections(magnetic);
                painter.paint_coil_turns(magnetic);
                painter.export_svg();
                REQUIRE(std::filesystem::exists(outFile));
                return std::filesystem::file_size(outFile);
            };

            std::string safeSuffix = std::regex_replace(shapeName, std::regex("[ /]"), "_");
            auto referenceSize = paintCoil(withCore, safeSuffix + "_with_core");
            auto coilOnlySize = paintCoil(coilOnly, safeSuffix + "_coil_only");

            // Coil-only must actually render the coil (this would have thrown before).
            REQUIRE(coilOnlySize > 1000);
            // Same coil, drawn the same way: the bobbin-derived geometry matches
            // the core-derived geometry, so the two renders track within tolerance.
            REQUIRE(std::abs(double(coilOnlySize) - double(referenceSize)) / double(referenceSize) < 0.25);
        }
    }

    TEST_CASE("Test_Painter_Bug_Toroidal_One_Turn_H_Field", "[support][painter][magnetic-field-painter][toroidal][h-field][bug]") {
        // Test case for plotting H field in a toroidal inductor with one turn
        // This test loads a MAS file and plots the magnetic field strength (H field)
        auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_toroidal_several_turns_e_field.json");
        
        // Load the MAS data
        auto mas = OpenMagneticsTesting::mas_loader(jsonPath);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        
        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Bug_Toroidal_One_Turn_H_Field.svg");
        std::filesystem::remove(outFile);
        
        Painter painter(outFile);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        settings.set_painter_number_points_x(200);
        settings.set_painter_number_points_y(200);
        
        // Plot the electric field using SDF_PHYSICS model
        // painter.paint_electric_field(inputs.get_operating_point(0), magnetic, 1, std::nullopt, ElectricFieldVisualizationModel::SDF_PHYSICS, ColorPalette::VIRIDIS);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        
        REQUIRE(std::filesystem::exists(outFile));
        
        // Log file size for debugging
        auto fileSize = std::filesystem::file_size(outFile);
        std::cout << "Bug toroidal one turn H field SVG size: " << fileSize << " bytes" << std::endl;
        
        // Check that the file was created and has content
        REQUIRE(fileSize > 0);
        
        settings.reset();
    }

    TEST_CASE("Test_Painter_Toroidal_Electric_Field_Multiple_Turns", "[support][painter][electric-field-painter][toroidal][bug]") {
        // Test electric field visualization for toroidal cores with multiple turns
        // to verify energy is plotted correctly on both inner and outer parts of turns
        clear_databases();
        
        std::vector<int64_t> numberTurns = {10};
        std::vector<int64_t> numberParallels = {1};
        std::vector<double> turnsRatios = {};
        uint8_t interleavingLevel = 1;
        int64_t numberStacks = 1;
        double voltagePeakToPeak = 1000;
        std::string coreShape = "T 20/10/7";
        std::string coreMaterial = "3C97";

        WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
        WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
        CoilAlignment turnsAlignment = CoilAlignment::SPREAD;
        CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, 
                                                         interleavingLevel, sectionOrientation, layersOrientation, 
                                                         turnsAlignment, sectionsAlignment);
        auto core = OpenMagneticsTesting::get_quick_core(coreShape, json::array(), numberStacks, coreMaterial);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 0.001, 25, 
                                                                           WaveformLabel::SINUSOIDAL, 
                                                                           voltagePeakToPeak, 0.5, 0, turnsRatios);
        
        // Ensure coil is processed (wound) to generate turn coordinates and additionalCoordinates
        coil.wind();
        
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        
        auto outputFilePath = std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("..").append("output");
        
        // Test electric field with Painter using SDF_PHYSICS model
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_Toroidal_Electric_Field_Multiple_Turns.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            
            // High resolution grid to see both inner and outer turn energy
            settings.set_painter_number_points_x(200);
            settings.set_painter_number_points_y(200);
            settings.set_painter_include_fringing(false);
            settings.set_painter_logarithmic_scale(false);
            
            painter.paint_electric_field(inputs.get_operating_point(0), magnetic, 1, std::nullopt,
                                         ElectricFieldVisualizationModel::SDF_PHYSICS, ColorPalette::VIRIDIS);

            painter.paint_core(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();

            REQUIRE(std::filesystem::exists(outFile));
            
            // Verify the SVG file has content (field was actually painted)
            auto fileSize = std::filesystem::file_size(outFile);
            REQUIRE(fileSize > 1000);  // Should be at least 1KB if field was painted
            
            std::cout << "Toroidal electric field (multiple turns) SVG size: " << fileSize << " bytes" << std::endl;
        }
        settings.reset();
    }

    // -------------------------------------------------------------------------
    // CCI embedded coordinates tests
    // -------------------------------------------------------------------------

    TEST_CASE("Test_CCI_Embedded_Data_Small_N_Returns_Data", "[support][painter][cci]") {
        // Verify that a well-known small N returns the correct number of coordinate pairs.
        for (size_t n : {1u, 7u, 17u, 100u, 1000u}) {
            auto* coords = OpenMagnetics::get_cci_coordinates(n);
            REQUIRE(coords != nullptr);
            REQUIRE(coords->size() == n);
        }
    }

    TEST_CASE("Test_CCI_Embedded_Data_Large_N_Returns_Nullptr", "[support][painter][cci]") {
        // N > 1000 is not embedded; the painter falls back to the spiral algorithm.
        auto* coords = OpenMagnetics::get_cci_coordinates(1001);
        REQUIRE(coords == nullptr);

        auto* coords2 = OpenMagnetics::get_cci_coordinates(5000);
        REQUIRE(coords2 == nullptr);
    }

    TEST_CASE("Test_CCI_Embedded_Data_Coordinates_Normalized", "[support][painter][cci]") {
        // Coordinates are normalized to [-1, 1]; the centroid should be near 0.
        auto* coords = OpenMagnetics::get_cci_coordinates(7);
        REQUIRE(coords != nullptr);

        double sumX = 0, sumY = 0;
        for (auto& [x, y] : *coords) {
            REQUIRE(std::abs(x) <= 1.01f);
            REQUIRE(std::abs(y) <= 1.01f);
            sumX += x;
            sumY += y;
        }
        // Centroid should be close to origin for a well-packed arrangement.
        REQUIRE(std::abs(sumX / coords->size()) < 0.05);
        REQUIRE(std::abs(sumY / coords->size()) < 0.05);
    }

    TEST_CASE("Test_Litz_Wire_Painter_Uses_Embedded_CCI_No_Path_Needed", "[support][painter][cci][wire-painter]") {
        // Painting a litz wire must succeed without setting a CCI coordinates path,
        // proving the embedded data is used instead of file I/O.
        clear_databases();
        settings.set_painter_simple_litz(false);
        settings.set_painter_advanced_litz(false);
        // Deliberately do NOT call set_painter_cci_coordinates_path().

        OpenMagnetics::Wire wire(json::parse(R"({
            "standard": "IEC 60317",
            "type": "litz",
            "strand": "Round 0.1 - Grade 1",
            "numberConductors": 17,
            "coating": {
                "breakdownVoltage": null, "grade": null, "material": null,
                "numberLayers": 1, "temperatureRating": null, "thickness": null,
                "thicknessLayers": null, "type": "served"
            }
        })"));

        auto outFile = outputFilePath;
        outFile.append("Test_Litz_Wire_Embedded_CCI.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_wire(wire);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        REQUIRE(std::filesystem::file_size(outFile) > 500);
        settings.reset();
    }

    TEST_CASE("Test_Litz_Wire_Painter_Large_N_Fallback_Spiral", "[support][painter][cci][wire-painter]") {
        // N=1500 has no embedded data; painter must fall back to the spiral algorithm
        // and still produce a valid SVG without throwing.
        clear_databases();
        settings.set_painter_simple_litz(false);
        settings.set_painter_advanced_litz(false);

        OpenMagnetics::Wire wire(json::parse(R"({
            "standard": "IEC 60317",
            "type": "litz",
            "strand": "Round 0.1 - Grade 1",
            "numberConductors": 1500,
            "coating": {
                "breakdownVoltage": null, "grade": null, "material": null,
                "numberLayers": 1, "temperatureRating": null, "thickness": null,
                "thicknessLayers": null, "type": "served"
            }
        })"));

        auto outFile = outputFilePath;
        outFile.append("Test_Litz_Wire_Spiral_Fallback.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_wire(wire);
        painter.export_svg();

        REQUIRE(std::filesystem::exists(outFile));
        REQUIRE(std::filesystem::file_size(outFile) > 500);
        settings.reset();
    }

    // ABT #646 — paint the design whose real winding cannot be routed, in BOTH projections,
    // so the conflict can be seen rather than only read in an exception. paint_magnetic is
    // the only entry point that draws the CONNECTIONS (inter-layer links, dragbacks and the
    // terminal leads): XY adds paint_coil_connections on top of core+bobbin+turns, YZ is the
    // connection-face projection where the leads are seen end-on.
    //
    // Painted with real-winding blocking ON, because that is the layout that collides: MKF
    // reserves the lead and dragback corridors only when the flag is set, so painting without
    // it would draw a different coil from the one MVB++ refuses to route.
    TEST_CASE("Test_Painter_ABT646_Lead_Dragback_Collision_XY_YZ",
              "[support][painter][abt646]") {
        std::ifstream json_file(std::filesystem::path{std::source_location::current().file_name()}
                                    .parent_path()
                                    .append("testData")
                                    .append("abt646_e16_litz_2layer_leadcollision.json")
                                    .string());
        REQUIRE(json_file.good());
        auto masJson = json::parse(json_file);

        settings.set_coil_use_real_winding_geometry(true);
        auto magnetic = OpenMagnetics::magnetic_autocomplete(
            OpenMagnetics::Magnetic(masJson["magnetic"]), json{});

        for (auto [projection, suffix] : {std::pair{PainterProjection::XY, std::string("XY")},
                                          std::pair{PainterProjection::YZ, std::string("YZ")}}) {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_ABT646_leadcollision_" + suffix + ".svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic(magnetic, projection);
            painter.export_svg();
            REQUIRE(std::filesystem::exists(outFile));
            REQUIRE(std::filesystem::file_size(outFile) > 1000);
        }
        settings.reset();
    }

    // ABT #685: the TOP-DOWN view, on a design that actually has returns and bumps. This is the
    // projection Alf asked for to debug the 3D — rings around the column, the lanes through them,
    // and the ring displacement each lane causes — and it is drawn entirely from
    // Coil::get_connection_layout(), so it also pins that the layout classifies and rides.
    TEST_CASE("Test_Painter_XZ_Top_View_Dragbacks_And_Bumps", "[support][painter][abt685]" "[smoke-test]") {
        // XZ_MAS=<path> points the view at any MAS file, so a design being debugged in 3D can be
        // looked at from above without a fixture round-trip (same affordance as ABT646_UNWOUND
        // below). Unset, it draws the pinned two-layer design that has a return and a bump.
        const char* masOverride = std::getenv("XZ_MAS");
        std::ifstream json_file(
            masOverride ? std::filesystem::path(masOverride)
                        : std::filesystem::path{std::source_location::current().file_name()}
                              .parent_path()
                              .append("testData")
                              .append("abt646_e16_litz_2layer_leadcollision.json"));
        REQUIRE(json_file.good());
        auto masJson = json::parse(json_file);
        // Re-wind from scratch. A MAS that already carries a turnsDescription is painted AS
        // STORED otherwise, so the view would show whatever wound it last -- not this build.
        if (masJson.contains("magnetic") && masJson["magnetic"].contains("coil")) {
            for (const char* derived : {"turnsDescription", "layersDescription",
                                        "sectionsDescription", "groupsDescription"}) {
                masJson["magnetic"]["coil"].erase(derived);
            }
        }

        settings.set_coil_use_real_winding_geometry(true);
        // The over-full example designs only wind WITH blocking applied when the fit is allowed
        // to absorb the coating squish -- without it the wind declines, the whole real-winding
        // path is skipped, and the view would show an ideal layout while claiming to show a real
        // one. Same opt-in MVB++ takes for these fixtures.
        settings.set_coil_allow_coating_squish(true);
        settings.set_coil_allow_horizontal_overflow(true);
        auto magnetic = OpenMagnetics::magnetic_autocomplete(
            OpenMagnetics::Magnetic(masJson["magnetic"]), json{});

        auto coil = magnetic.get_mutable_coil();
        REQUIRE(coil.is_real_winding_blocking_applied());
        {
            // ABT #685 (Alf, 2026-08-17). Two rules, pinned on the pushpull, whose Secondary 1
            // winds 4 turns over 3 layers as 2 + 1 + 1.
            //
            // 1. Every station is named for the turn BEGINNING there, and the station closing a
            //    layer is "<last turn>_ending". Layer 0 therefore reads turn 0, turn 1,
            //    turn 1_ending -- two turns, three circles.
            // 2. A layer holding a SINGLE turn connects to both neighbours as U whatever the
            //    section's order: there is nothing to drag back along, so the wire steps radially
            //    to the next layer and spends the whole pitch in one revolution.
            const auto wound = coil.get_turns_description().value();
            std::vector<std::string> secondaryOne;
            for (const auto& turn : wound) {
                if (turn.get_winding() == "Secondary 1" && turn.get_parallel() == 0) {
                    secondaryOne.push_back(turn.get_name());
                }
            }
            const std::string prefix = "Secondary 1 parallel 0 ";
            // The named expectation is the pushpull's; other fixtures only get the general rules.
            if (!secondaryOne.empty())
            CHECK(secondaryOne == std::vector<std::string>{
                prefix + "turn 0", prefix + "turn 1", prefix + "turn 1_ending",
                prefix + "turn 2", prefix + "turn 2_ending",
                prefix + "turn 3", prefix + "turn 3_ending"});
            // No station may be named for a turn the winding does not have.
            for (const auto& winding : coil.get_functional_description()) {
                for (const auto& turn : wound) {
                    if (turn.get_winding() != winding.get_name()) continue;
                    const auto at = turn.get_name().rfind(" turn ");
                    REQUIRE(at != std::string::npos);
                    std::string index = turn.get_name().substr(at + 6);
                    const auto suffix = index.find("_ending");
                    if (suffix != std::string::npos) index = index.substr(0, suffix);
                    INFO(turn.get_name());
                    CHECK(std::stoll(index) < winding.get_number_turns());
                }
            }
            for (const auto& route : coil.get_connection_layout().routes) {
                if (secondaryOne.empty()) break;
                if (route.winding != "Secondary 1" || route.parallel != 0) continue;
                if (route.kind == OpenMagnetics::ConnectionKind::TERMINAL_ENTRANCE ||
                    route.kind == OpenMagnetics::ConnectionKind::TERMINAL_EXIT) continue;
                INFO(route.fromTurn << " -> " << route.toTurn << " kind " << int(route.kind));
                CHECK((route.kind == OpenMagnetics::ConnectionKind::U_ADJACENT ||
                       route.kind == OpenMagnetics::ConnectionKind::U_TANGENTIAL));
            }
        }
        auto layout = coil.get_connection_layout();
        // Every route carries a kind and a drawn polyline: nothing downstream may have to guess.
        REQUIRE_FALSE(layout.routes.empty());
        for (const auto& route : layout.routes) {
            INFO("route " << route.winding << " parallel " << route.parallel << " kind "
                          << int(route.kind));
            CHECK(route.waypoints.size() >= 2);
            CHECK(route.routedLength > 0);
        }
        // ride_at is monotone outward: a lane displaces everything at or outside it, never less
        // further out.
        double previous = 0;
        for (double r = 0; r < 0.05; r += 0.0005) {
            const double ride = layout.ride_at(r, 0);
            CHECK(ride >= previous - 1e-12);
            previous = ride;
        }

        // Paint every projection: the cross-section is what a reviewer reads first, the top view
        // is where the lanes and bumps live.
        const std::string tag = std::getenv("XZ_NAME") ? std::string("_") + std::getenv("XZ_NAME") : "";
        for (auto [projection, suffix] : {std::pair{PainterProjection::XY, std::string("_XY")},
                                          std::pair{PainterProjection::YZ, std::string("_YZ")},
                                          std::pair{PainterProjection::XZ, std::string("_XZ")}}) {
            auto outFile = outputFilePath;
            outFile.append("Test_Painter" + tag + suffix + ".svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic(magnetic, projection);
            painter.export_svg();
            REQUIRE(std::filesystem::exists(outFile));
            REQUIRE(std::filesystem::file_size(outFile) > 1000);
        }
        settings.reset();
    }

    // ABT #646 diagnosis: the reserved rectangles the input/terminal connections claim, next to
    // where the turns actually landed. If a turn overlaps a rectangle its own winding reserved,
    // the layer did not respect the blocked corridor — which is exactly what makes the entrance
    // lead and a dragback share a line downstream in MVB++.
    TEST_CASE("Test_Painter_ABT646_Reserved_Space_Audit", "[support][painter][abt646][audit]") {
        std::ifstream json_file(std::filesystem::path{std::source_location::current().file_name()}
                                    .parent_path()
                                    .append("testData")
                                    .append(std::getenv("ABT646_UNWOUND")
                                                ? "abt646_e16_litz_2layer_leadcollision_unwound.json"
                                                : "abt646_e16_litz_2layer_leadcollision.json")
                                    .string());
        REQUIRE(json_file.good());
        auto masJson = json::parse(json_file);

        settings.set_coil_use_real_winding_geometry(true);
        auto magnetic = OpenMagnetics::magnetic_autocomplete(
            OpenMagnetics::Magnetic(masJson["magnetic"]), json{});
        auto coil = magnetic.get_mutable_coil();

        auto reserved = coil.get_connection_reserved_spaces();
        std::cout << "\n=== reserved spaces (" << reserved.size() << ") ===\n";
        for (const auto& r : reserved) {
            std::cout << "  section='" << r.section << "' layer='" << r.layer << "' winding='"
                      << r.winding << "' parallel=" << r.parallel
                      << "  centre=(" << r.coordinates[0] << ", " << r.coordinates[1] << ")"
                      << "  dims=(" << r.dimensions[0] << " x " << r.dimensions[1] << ")"
                      << "  x:[" << (r.coordinates[0] - r.dimensions[0] / 2) << ", "
                      << (r.coordinates[0] + r.dimensions[0] / 2) << "]"
                      << "  y:[" << (r.coordinates[1] - r.dimensions[1] / 2) << ", "
                      << (r.coordinates[1] + r.dimensions[1] / 2) << "]\n";
        }

        auto layers = coil.get_layers_description().value();
        std::cout << "\n=== conduction layers ===\n";
        for (const auto& l : layers) {
            if (l.get_type() != MAS::ElectricalType::CONDUCTION) continue;
            auto c = l.get_coordinates();
            auto d = l.get_dimensions();
            std::cout << "  '" << l.get_name() << "'  centre=(" << c[0] << ", " << c[1] << ")"
                      << "  dims=(" << d[0] << " x " << d[1] << ")"
                      << "  y:[" << (c[1] - d[1] / 2) << ", " << (c[1] + d[1] / 2) << "]\n";
        }

        auto turns = coil.get_turns_description().value();
        std::cout << "\n=== turns vs reserved ===\n";
        size_t violations = 0;
        for (const auto& t : turns) {
            auto c = t.get_coordinates();
            auto d = t.get_dimensions().value();
            for (const auto& r : reserved) {
                const double dx = std::abs(c[0] - r.coordinates[0]) - (d[0] + r.dimensions[0]) / 2;
                const double dy = std::abs(c[1] - r.coordinates[1]) - (d[1] + r.dimensions[1]) / 2;
                if (dx < 0 && dy < 0) {
                    ++violations;
                    std::cout << "  OVERLAP: turn '" << t.get_name() << "' layer='"
                              << t.get_layer().value_or("?") << "' centre=(" << c[0] << ", " << c[1]
                              << ") dims=(" << d[0] << " x " << d[1] << ")  vs reserved layer='"
                              << r.layer << "' parallel=" << r.parallel << " centre=("
                              << r.coordinates[0] << ", " << r.coordinates[1] << ") dims=("
                              << r.dimensions[0] << " x " << r.dimensions[1] << ")"
                              << "  penetration=(" << -dx << ", " << -dy << ") m\n";
                }
            }
        }
        std::cout << "=== " << violations << " turn/reserved overlaps ===\n" << std::endl;
        settings.reset();
    }

    // mas_autocomplete is what the web calls, so real winding has to survive THAT entry point,
    // not just magnetic_autocomplete (what the audit above calls). ABT #650: the window-envelope
    // check read the winding window through a dangling reference, so it failed on the first turn
    // and wind() dropped connection blocking — the layers came back at full window height and,
    // before the warning below existed, said nothing about it.
    TEST_CASE("Test_ABT646_Rewind_Through_Mas_Autocomplete", "[support][abt646][abt650][masautocomplete]") {
        std::ifstream json_file(std::filesystem::path{std::source_location::current().file_name()}
                                    .parent_path()
                                    .append("testData")
                                    .append("abt646_e16_litz_2layer_leadcollision.json")
                                    .string());
        REQUIRE(json_file.good());
        auto masJson = json::parse(json_file);

        std::vector<double> shortestLayerHeight;
        for (bool realWinding : {false, true}) {
            settings.reset();
            settings.set_coil_use_real_winding_geometry(realWinding);
            OpenMagnetics::read_log();   // register the capture sink + raise to WARNING
            OpenMagnetics::Mas mas(masJson);
            auto out = OpenMagnetics::mas_autocomplete(mas, false, json{});
            auto log = OpenMagnetics::read_log();

            auto outMagnetic = out.get_mutable_magnetic();
            auto coil = outMagnetic.get_mutable_coil();
            auto bobbinOut = coil.resolve_bobbin();
            auto processedDescription = bobbinOut.get_processed_description().value();
            auto ww = processedDescription.get_winding_windows()[0];
            // The window the coil comes back with is the one the fit check must have used.
            REQUIRE(ww.get_coordinates());
            CHECK_THAT(ww.get_coordinates().value()[0], Catch::Matchers::WithinAbs(0.0045, 1e-9));
            double windowHeight = ww.get_height().value();

            REQUIRE(coil.get_layers_description());
            double shortest = windowHeight;
            auto layersOut = coil.get_layers_description().value();
            for (const auto& layer : layersOut) {
                if (layer.get_type() != MAS::ElectricalType::CONDUCTION) continue;
                shortest = std::min(shortest, layer.get_dimensions()[1]);
            }
            shortestLayerHeight.push_back(shortest);

            // Requested real winding must either be APPLIED or refused out loud — never dropped
            // in silence, which is how ABT #650 stayed invisible for a day.
            if (realWinding) {
                INFO(log);
                CHECK(log.find("connection blocking was NOT applied") == std::string::npos);
                // A corridor is reserved: at least one conduction layer is shorter than the window.
                CHECK(shortest < windowHeight - 1e-6);
            }
            else {
                // Nothing is blocked with the flag off: every layer spans the full window height.
                CHECK_THAT(shortest, Catch::Matchers::WithinAbs(windowHeight, 1e-5));
            }
        }
        // And the two settings must actually differ — otherwise the flag is doing nothing.
        CHECK(shortestLayerHeight[1] < shortestLayerHeight[0]);
        settings.reset();
    }

}  // namespace
namespace {
    TEST_CASE("Test_Abt685_Shared_Terminal_Row_Svg", "[support][painter][abt685]") {
        // ABT #685: the 8t x 2p E16 with the winding's parallels sharing ONE terminal row. The
        // connection overlay is what to look at — one row for the bundle, plus the vertical stub
        // that lifts the second parallel to its own first turn.
        settings.reset();
        settings.set_coil_use_real_winding_geometry(true);
        auto dataDir = std::filesystem::path{__FILE__}.parent_path().append("testData");
        auto mas = OpenMagneticsTesting::mas_loader(
            (dataDir / "abt646_e16_litz_2layer_leadcollision.json").string());
        auto magnetic = OpenMagnetics::magnetic_autocomplete(mas.get_magnetic());
        auto sourceCoil = magnetic.get_mutable_coil();
        OpenMagnetics::Coil coil;
        coil.set_bobbin(sourceCoil.resolve_bobbin());
        auto windings = sourceCoil.get_functional_description();
        windings[0].set_number_turns(8);
        windings[0].set_number_parallels(2);
        coil.set_functional_description(windings);
        REQUIRE(coil.wind());
        magnetic.set_coil(coil);
        if (std::getenv("MKF_BLOCKING_DIAG"))
        for (const auto& space : coil.get_connection_reserved_spaces()) {
            std::cerr << "[space] " << (space.isTerminal ? "TERM " : "trans")
                      << " w=" << space.winding << " p=" << space.parallel
                      << " layer='" << space.layer << "'"
                      << " at (" << space.coordinates[0] * 1e3 << "," << space.coordinates[1] * 1e3
                      << ") dims=(" << space.dimensions[0] * 1e3 << "x" << space.dimensions[1] * 1e3
                      << ") rot=" << space.rotation << "\n";
        }

        auto outFile = outputFilePath;
        outFile.append("Test_Abt685_Shared_Terminal_Row.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.paint_coil_connections(magnetic);
        painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }
}

// TEMPORARY (ABT #685 review): env-driven Painter export for arbitrary MAS examples, with the
// terminal/connection overlay. MKF_SVG_FIXTURES is a comma-separated list of paths relative to
// MAS/examples (subdirs allowed, e.g. "complete/pushpull_transformer_complete.json"). Real
// winding ON — the connections exist only under the blocking layout. Remove before commit.
namespace {
    TEST_CASE("Tmp_Abt685_Fixture_Svg", "[tmpsvg]") {
        const char* list = std::getenv("MKF_SVG_FIXTURES");
        // ABT #833: this is a MANUAL export tool, not an assertion about the product — it renders
        // whatever designs MKF_SVG_FIXTURES names so a human can look at them. With no list there
        // is nothing to render, and REQUIRE()ing the variable made an unset environment (i.e. every
        // ordinary suite run) a hard FAILURE, which is why it shows up red in the #833 sweep next
        // to genuine geometry defects. Skip instead: absent input is "not asked for", not "broken".
        if (list == nullptr) {
            SKIP("set MKF_SVG_FIXTURES=<comma-separated MAS/examples paths> to export review SVGs");
        }
        settings.reset();
        settings.set_coil_use_real_winding_geometry(true);
        // ABT #685 (Alf, 2026-08-16): both fit relaxations ON for this review test — coating
        // squish (heals the helical-pitch epsilon, e.g. pushpull's ff=1.00068) and horizontal
        // overflow (the over-full complete examples wind with blocking applied, bulging
        // radially, instead of silently skipping the blocking).
        settings.set_coil_allow_coating_squish(true);
        settings.set_coil_allow_horizontal_overflow(true);
        const auto outDir = std::filesystem::path{std::source_location::current().file_name()}
                                .parent_path().append("..").append("output");
        const auto examplesDir = std::filesystem::path{std::source_location::current().file_name()}
                                     .parent_path().append("..").append("MAS").append("examples");
        std::stringstream ss(list);
        std::string name;
        while (std::getline(ss, name, ',')) {
            std::cerr << "[design] " << name << "\n";
            try {
                std::ifstream f((examplesDir / name).string());
                if (!f.good()) {
                    std::cerr << "[svg-fail] " << name << ": example file not found\n";
                    continue;
                }
                // The MVB++ recipe (magnetic_autocomplete_safe): Coil(json, false) skips the
                // ctor-time wind that trips "bad optional access" on the complete examples'
                // raw Basic bobbins; autocomplete then does the full enrichment itself.
                auto j = json::parse(f);
                auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
                OpenMagnetics::Magnetic om;
                om.set_core(OpenMagnetics::Core(magneticJson.at("core")));
                om.set_coil(OpenMagnetics::Coil(magneticJson.at("coil"), false));
                OpenMagnetics::Magnetic magnetic;
                try {
                    magnetic = OpenMagnetics::magnetic_autocomplete(om, json{});
                } catch (const std::exception& e) {
                    std::cerr << "[svg-fail] " << name << ": AUTOCOMPLETE: " << e.what() << "\n";
                    continue;
                }
                auto base = std::filesystem::path(name).stem().string();
                auto outFile = outDir;
                outFile.append("Tmp_Abt685_" + base + ".svg");
                std::filesystem::remove(outFile);
                Painter painter(outFile);
                // Staged, each individually caught: export whatever paints, and name the
                // stage that fails instead of one opaque "bad optional access".
                auto stage = [&](const char* what, auto&& fn) {
                    try {
                        fn();
                    } catch (const std::exception& e) {
                        std::cerr << "[svg-stage-fail] " << name << ": " << what << ": "
                                  << e.what() << "\n";
                    }
                };
                stage("core", [&] { painter.paint_core(magnetic); });
                stage("bobbin", [&] { painter.paint_bobbin(magnetic); });
                stage("turns", [&] { painter.paint_coil_turns(magnetic); });
                stage("connections", [&] { painter.paint_coil_connections(magnetic); });
                if (std::getenv("MKF_DUMP")) {
                    if (magnetic.get_coil().get_turns_description()) {
                        const auto dumpTurns = magnetic.get_coil().get_turns_description().value();
                        for (const auto& t : dumpTurns) {
                            std::cerr << "[turn] " << t.get_name() << " ("
                                      << t.get_coordinates()[0] * 1e3 << ","
                                      << t.get_coordinates()[1] * 1e3 << ")\n";
                        }
                    }
                    auto dumpCoil = magnetic.get_coil();
                    for (const auto& sp : dumpCoil.get_connection_reserved_spaces()) {
                        if (!sp.layer.empty()) continue;
                        std::cerr << "[space] " << (sp.isTerminal ? "TERM " : "trans") << " w="
                                  << sp.winding << " p" << sp.parallel << " at ("
                                  << sp.coordinates[0] * 1e3 << "," << sp.coordinates[1] * 1e3
                                  << ") dims=(" << sp.dimensions[0] * 1e3 << "x"
                                  << sp.dimensions[1] * 1e3 << ")\n";
                    }
                }
                painter.export_svg();
                std::cerr << "[svg] " << outFile.string() << "\n";
            } catch (const std::exception& e) {
                std::cerr << "[svg-fail] " << name << ": " << e.what() << "\n";
            }
        }
        settings.reset();
    }
    // TEMPORARY (ABT #685): repaint Alf's buck-inductor toroid with the new outer-crossing
    // placement so the anchored crossings can be looked at. Writes straight to the path he asked
    // for. Remove once reviewed. Hidden ([.]): it reads and writes MVB++ paths on the developer's
    // machine (ABT #1596), so it is a manual diagnostic, not part of any suite.
    TEST_CASE("Test_Tmp_Buck_Toroid_Repaint", "[.][tmp-buck]") {
        clear_databases();
        std::ifstream json_file("/home/alf/OpenMagnetics/MVB++/tests/mas_complete_fixtures/"
                                "buck_inductor_complete.json");
        REQUIRE(json_file.good());
        auto masJson = json::parse(json_file);
        // ABT #685 (Alf, 2026-08-18): "I want to test the 2 layers, make it 10 turns". The
        // fixture's 8 turns x 3 parallels fit one bore ring now that the phantom stations are
        // gone; 10 x 3 forces a second ring, which is what exercises the ring transition.
        masJson["magnetic"]["coil"]["functionalDescription"][0]["numberTurns"] = 10;
        settings.set_coil_use_real_winding_geometry(true);
        auto magnetic = OpenMagnetics::magnetic_autocomplete(
            OpenMagnetics::Magnetic(masJson["magnetic"]), json{});
        {
            const auto turnsDesc = magnetic.get_mutable_coil().get_turns_description().value();
            std::map<std::pair<std::string, int64_t>, size_t> stations;
            size_t withCrossing = 0;
            for (const auto& t : turnsDesc) {
                ++stations[{t.get_winding(), t.get_parallel()}];
                if (t.get_additional_coordinates()) ++withCrossing;
            }
            for (const auto& [key, n] : stations) {
                std::cerr << "[count] " << key.first << " p" << key.second << ": " << n
                          << " inner crossings" << std::endl;
            }
            std::cerr << "[count] outer crossings total: " << withCrossing << std::endl;
        }
        std::filesystem::path outFile("/home/alf/OpenMagnetics/MVB++/output/mas_sweep/"
                                      "complete_buck_inductor_complete/"
                                      "complete_buck_inductor_complete.DIAGNOSTIC.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic(magnetic, PainterProjection::XY);
        painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));
        settings.reset();
    }
}  // namespace

namespace {
    // Painter::get_color is the only way a field value becomes an SVG colour. The settings store colours as
    // "0xrrggbb", which is not an SVG colour; every result must be "#rrggbb" whatever form the end colours take.
    bool is_svg_hex_colour(const std::string& colour) {
        return colour.size() == 7 && colour[0] == '#' && colour.find_first_not_of("0123456789abcdef", 1) == std::string::npos;
    }

    TEST_CASE("Painter colour scale returns #rrggbb and rejects NaN and invalid limits", "[support][painter][painter-colour]" "[smoke-test]") {
        Painter painter;
        // End colours come out exactly, in "#rrggbb", from either input form.
        CHECK(painter.get_color(0, 1, "0x2b35f5", "#ff0000", 0) == "#2b35f5");
        CHECK(painter.get_color(0, 1, "0x2b35f5", "#ff0000", 1) == "#ff0000");
        CHECK(painter.get_color(0, 1, "#f00", "0x0000ff", 0) == "#ff0000");
        // Linear interpolation per channel, truncated: 0x00 + 0.5 * 0xff = 127.5 -> 0x7f.
        CHECK(painter.get_color(0, 1, "#000000", "#ffffff", 0.5) == "#7f7f7f");
        // Beyond the scale, including the -inf of log10(0) and +inf, the end colour.
        CHECK(painter.get_color(0, 1, "0x2b35f5", "#ff0000", -std::numeric_limits<double>::infinity()) == "#2b35f5");
        CHECK(painter.get_color(0, 1, "0x2b35f5", "#ff0000", std::numeric_limits<double>::infinity()) == "#ff0000");
        CHECK(painter.get_color(0, 1, "0x2b35f5", "#ff0000", -3) == "#2b35f5");
        for (double value : {-1.0, 0.0, 0.13, 0.5, 0.77, 1.0, 2.0}) {
            CHECK(is_svg_hex_colour(painter.get_color(0, 1, settings.get_painter_color_magnetic_field_minimum(), settings.get_painter_color_magnetic_field_maximum(), value)));
        }
        double nan = std::numeric_limits<double>::quiet_NaN();
        double inf = std::numeric_limits<double>::infinity();
        CHECK_THROWS(painter.get_color(0, 1, "#000000", "#ffffff", nan));
        CHECK_THROWS(painter.get_color(nan, 1, "#000000", "#ffffff", 0.5));
        CHECK_THROWS(painter.get_color(0, inf, "#000000", "#ffffff", 0.5));
        CHECK_THROWS(painter.get_color(1, 1, "#000000", "#ffffff", 0.5));
        CHECK_THROWS(painter.get_color(1, 0, "#000000", "#ffffff", 0.5));
        CHECK_THROWS(painter.get_color(0, 1, "red", "#ffffff", 0.5));
        CHECK_THROWS(painter.get_color(0, 1, "#00000", "#ffffff", 0.5));
        CHECK_THROWS(painter.get_color(0, 1, "#000000", "#gg0000", 0.5));
    }
}  // namespace

namespace {
    // The toroid's painted H is the ring-plane field of the toroidal leakage model (LeakageInductance.h,
    // "Toroidal cores"), the field whose energy is the model's L_DM. Until 2026-10 the Painter imaged every
    // crossing in both walls, which cancelled the bore field, and painted nothing outside the core.
    struct ExposedFieldPainter : Painter { using PainterInterface::calculate_magnetic_field; };

    OperatingPoint toroid_sine_operating_point(const std::vector<double>& peakCurrents, double frequency) {
        // A negative peak is a phase of pi.
        OperatingPoint operatingPoint;
        std::vector<OperatingPointExcitation> excitations;
        for (double peak : peakCurrents) {
            SignalDescriptor current;
            current.set_waveform(OpenMagnetics::Inputs::create_waveform(WaveformLabel::SINUSOIDAL, 2 * std::fabs(peak), frequency, 0.5, 0, 0, 0, peak < 0 ? std::numbers::pi : 0));
            OperatingPointExcitation excitation;
            excitation.set_frequency(frequency);
            excitation.set_current(current);
            excitations.push_back(excitation);
        }
        operatingPoint.set_excitations_per_winding(excitations);
        OperatingConditions conditions;
        conditions.set_ambient_temperature(25);
        operatingPoint.set_conditions(conditions);
        return operatingPoint;
    }

    // ∮ H·dl around the circle of the given radius centred on the core axis, by the midpoint rule.
    double ring_plane_circulation(const LeakageInductance::ToroidalRingPlaneConductors& conductors, double radius, size_t numberSegments) {
        double circulation = 0;
        double dphi = 2 * std::numbers::pi / numberSegments;
        for (size_t segment = 0; segment < numberSegments; ++segment) {
            double phi = (segment + 0.5) * dphi;
            auto h = LeakageInductance::calculate_toroidal_ring_plane_field(conductors, radius * std::cos(phi), radius * std::sin(phi));
            circulation += (-h[0] * std::sin(phi) + h[1] * std::cos(phi)) * radius * dphi;
        }
        return circulation;
    }

    TEST_CASE("Painter toroid H is the ring-plane field of the toroidal leakage model, inside and outside the core", "[support][painter][magnetic-field-painter][toroidal][painter-toroid-field]") {
        // WE 744822222 (T 14/8/9, 2 x 18 turns), 1 A peak at 100 kHz in differential and common mode.
        settings.reset();
        clear_databases();
        auto testDataPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_we_744822222_functional.json");
        std::ifstream file(testDataPath);
        REQUIRE(file.good());
        OpenMagnetics::Magnetic magnetic(json::parse(file));
        magnetic = magnetic_autocomplete(magnetic);
        settings.set_painter_number_points_x(40);
        settings.set_painter_number_points_y(40);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);

        double frequency = 100e3;
        // The Painter drives winding w with its current times the MAS direction of w; DM is opposite effective
        // bore currents, CM equal ones.
        auto directions = CoilMesher::calculate_current_direction_per_winding(magnetic.get_coil());
        std::vector<std::pair<std::string, std::vector<double>>> modes = {
            {"DM", {1.0 * directions[0], -1.0 * directions[1]}},
            {"CM", {1.0 * directions[0], 1.0 * directions[1]}},
        };
        for (const auto& [mode, peakCurrents] : modes) {
            INFO(mode);
            auto operatingPoint = toroid_sine_operating_point(peakCurrents, frequency);
            // In-phase effective currents: the MKF harmonic amplitude of each winding's sampled sine, signed by its
            // phase (0 or pi) relative to the reference winding's and by its MAS direction.
            auto referenceWinding = CoilMesher::get_reference_winding_index(magnetic.get_coil());
            std::vector<double> effectiveCurrents;
            for (size_t winding = 0; winding < 2; ++winding) {
                auto waveform = operatingPoint.get_excitations_per_winding()[winding].get_current()->get_waveform().value();
                auto sampled = OpenMagnetics::Inputs::calculate_sampled_waveform(waveform, frequency);
                double amplitude = OpenMagnetics::Inputs::calculate_harmonics_data(waveform, sampled, frequency).get_amplitudes()[1];
                CHECK_THAT(amplitude, Catch::Matchers::WithinRel(1.0, 0.01));
                double relativeSign = (peakCurrents[winding] < 0) == (peakCurrents[referenceWinding] < 0) ? 1.0 : -1.0;
                effectiveCurrents.push_back(amplitude * relativeSign * directions[winding]);
            }
            auto conductors = LeakageInductance::calculate_toroidal_ring_plane_conductors(magnetic, effectiveCurrents);
            REQUIRE(!conductors.bore.empty());

            // 1. The field the Painter paints is calculate_toroidal_ring_plane_field at its grid points. The
            //    phasor of a sampled sine is exact to the waveform's sampling, hence the relative 1e-9.
            ExposedFieldPainter painter;
            auto field = painter.calculate_magnetic_field(operatingPoint, magnetic, 1);
            REQUIRE(field.get_data().size() > 100);
            size_t outsidePoints = 0;
            size_t outsideNonZero = 0;
            size_t borePoints = 0;
            size_t ferritePoints = 0;
            for (const auto& datum : field.get_data()) {
                auto point = datum.get_point();
                auto expected = LeakageInductance::calculate_toroidal_ring_plane_field(conductors, point[0], point[1]);
                double expectedModule = std::hypot(expected[0], expected[1]);
                double tolerance = 1e-9 * expectedModule + 1e-12;
                CHECK(std::fabs(datum.get_real() - expected[0]) <= tolerance);
                CHECK(std::fabs(datum.get_imaginary() - expected[1]) <= tolerance);
                double radius = std::hypot(point[0], point[1]);
                if (radius > conductors.outerWallRadius) {
                    ++outsidePoints;
                    if (std::hypot(datum.get_real(), datum.get_imaginary()) > 0) {
                        ++outsideNonZero;
                    }
                }
                else if (radius < conductors.innerWallRadius) {
                    ++borePoints;
                }
                else {
                    ++ferritePoints;
                }
            }
            // The grid covers the bore, the ferrite and the outside, and the field outside the core is not zero.
            CHECK(borePoints > 0);
            CHECK(ferritePoints > 0);
            REQUIRE(outsidePoints > 0);
            CHECK(outsideNonZero == outsidePoints);

            // 2. The painted SVG carries each point's |H| in its title, to two significant figures, in field order.
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_Toroid_Ring_Plane_Field_" + mode + ".svg");
            std::filesystem::remove(outFile);
            Painter svgPainter(outFile);
            svgPainter.paint_magnetic_field(operatingPoint, magnetic);
            auto svg = svgPainter.export_svg();
            std::regex titleRegex("<title>([-+0-9.e]+) A/m</title>");
            std::vector<double> labels;
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), titleRegex); it != std::sregex_iterator(); ++it) {
                labels.push_back(std::stod((*it)[1].str()));
            }
            REQUIRE(labels.size() == field.get_data().size());
            for (size_t index = 0; index < labels.size(); ++index) {
                auto point = field.get_data()[index].get_point();
                auto expected = LeakageInductance::calculate_toroidal_ring_plane_field(conductors, point[0], point[1]);
                double expectedModule = std::hypot(expected[0], expected[1]);
                // "%.1e": half a unit of the second significant figure.
                double rounding = expectedModule > 0 ? 0.5 * std::pow(10.0, std::floor(std::log10(expectedModule)) - 1) : 0;
                CHECK(std::fabs(labels[index] - expectedModule) <= rounding * (1 + 1e-9));
            }
            CHECK(svg.find("0x") == std::string::npos);

            // 3. Ampère: the circulation is 0 on a circle around the bore centre inside every crossing, Σ I_bore in
            //    the ferrite, and 0 outside every crossing. The integrand is smooth on each circle, so the midpoint
            //    rule converges geometrically; 1e-6 of the turn current is far below any modelling term.
            double boreNetCurrent = 0;
            double smallestBoreRadius = std::numeric_limits<double>::max();
            double largestOuterRadius = 0;
            for (const auto& conductor : conductors.bore) {
                boreNetCurrent += conductor.current;
                smallestBoreRadius = std::min(smallestBoreRadius, std::hypot(conductor.x, conductor.y) - conductor.geometricMeanRadius * std::exp(0.25));
            }
            for (const auto& conductor : conductors.outer) {
                largestOuterRadius = std::max(largestOuterRadius, std::hypot(conductor.x, conductor.y) + conductor.geometricMeanRadius * std::exp(0.25));
            }
            double ferriteRadius = (conductors.innerWallRadius + conductors.outerWallRadius) / 2;
            CHECK_THAT(ring_plane_circulation(conductors, 0.5 * smallestBoreRadius, 4096), Catch::Matchers::WithinAbs(0, 1e-6));
            CHECK_THAT(ring_plane_circulation(conductors, ferriteRadius, 4096), Catch::Matchers::WithinAbs(boreNetCurrent, 1e-6));
            CHECK_THAT(ring_plane_circulation(conductors, 1.5 * largestOuterRadius, 4096), Catch::Matchers::WithinAbs(0, 1e-6));
            if (mode == "CM") {
                CHECK_THAT(std::fabs(boreNetCurrent), Catch::Matchers::WithinRel(36.0 * std::fabs(effectiveCurrents[0]), 1e-12));
            }
            else {
                CHECK_THAT(boreNetCurrent, Catch::Matchers::WithinAbs(0.0, 1e-12));
            }

            // 4. A given field is painted as given on a toroid.
            auto inputFile = outputFilePath;
            inputFile.append("Test_Painter_Toroid_Input_Field_" + mode + ".svg");
            std::filesystem::remove(inputFile);
            Painter inputPainter(inputFile);
            inputPainter.paint_magnetic_field(operatingPoint, magnetic, 1, field);
            auto inputSvg = inputPainter.export_svg();
            size_t inputLabels = std::distance(std::sregex_iterator(inputSvg.begin(), inputSvg.end(), titleRegex), std::sregex_iterator());
            CHECK(inputLabels == field.get_data().size());
            CHECK(std::filesystem::exists(inputFile));
        }
        settings.reset();
    }

    // ---- Painter fix 3: the electric energy of the stray-capacitance model, element by element ----

    // Sums every element's sampled energy and checks it is conserved: the samples plus what the sampler returns
    // as unplaced carry exactly the energy handed to it.
    void check_sampling_conserves(const StrayCapacitance::ElectricEnergyElement& element, double spacing) {
        // Millions of samples: summed with Kahan's compensation, so the check measures the sampler, not the sum.
        double sampled = 0;
        double compensation = 0;
        size_t negativeSamples = 0;
        double unplaced = StrayCapacitance::sample_electric_energy_element(element, 1.0, spacing, [&](double, double, double energy) {
            negativeSamples += energy < 0;
            double corrected = energy - compensation;
            double next = sampled + corrected;
            compensation = (next - sampled) - corrected;
            sampled = next;
        });
        CHECK(negativeSamples == 0);
        CHECK_THAT(sampled + unplaced, Catch::Matchers::WithinRel(1.0, 1e-12));
    }

    TEST_CASE("Electric energy painting of a bobbin inductor is the stray-capacitance model's energy, element by element", "[support][painter][painter-electric-energy]") {
        settings.reset();
        settings.set_stray_capacitance_model(StrayCapacitanceModels::ALBACH);
        OpenMagneticsTesting::PainterTestConfig config;
        auto [magnetic, inputs] = OpenMagneticsTesting::prepare_painter_test(config);
        settings.set_painter_number_points_x(60);
        settings.set_painter_number_points_y(120);
        auto operatingPoint = inputs.get_operating_point(0);
        auto painting = PainterInterface::calculate_electric_energy_painting(operatingPoint, magnetic, 1);

        size_t roundPairs = 0;
        size_t coreFaces = 0;
        for (const auto& element : painting.elements) {
            roundPairs += element.kind == StrayCapacitance::ElectricEnergyElement::Kind::ROUND_PAIR;
            coreFaces += element.kind == StrayCapacitance::ElectricEnergyElement::Kind::CORE_FACE;
        }
        REQUIRE(roundPairs > 0);
        REQUIRE(coreFaces > 0);
        REQUIRE(painting.totalEnergyPerLengthInPlane > 0);

        // 1. Conservation: every in-plane J/m is either in a cell, outside the window, or has no place.
        CHECK_THAT(painting.placedEnergyPerLength + painting.unplacedEnergyPerLength + painting.outsideGridEnergyPerLength,
                   Catch::Matchers::WithinRel(painting.totalEnergyPerLengthInPlane, 1e-9));
        // A bobbin inductor's turns and faces are all in the painted window, and a rectangular face has a place.
        CHECK(painting.unplacedEnergyPerLength == 0);
        // Outside the window: only the turn-to-core faces' far field can go there (each face is the model's
        // conductor over an unbounded plane, which runs past the window's corners); a turn pair's tubes run
        // between its two turns, inside the window.
        {
            const double originX = magnetic.get_mutable_core().get_columns()[0].get_width() / 2;
            const double originY = -0.5 * settings.get_painter_number_points_y() * painting.cellHeight;
            const double endX = originX + settings.get_painter_number_points_x() * painting.cellWidth;
            const double endY = -originY;
            std::map<std::string, double> outsidePerKind;
            for (size_t elementIndex = 0; elementIndex < painting.elements.size(); ++elementIndex) {
                const auto& element = painting.elements[elementIndex];
                std::string key = element.kind == StrayCapacitance::ElectricEnergyElement::Kind::CORE_FACE ? "face" + std::to_string(static_cast<int>(element.surface))
                                                                                                         : "pair" + std::to_string(static_cast<int>(element.kind));
                StrayCapacitance::sample_electric_energy_element(element, painting.energyPerLength[elementIndex], std::min(painting.cellWidth, painting.cellHeight),
                    [&](double x, double y, double energy) {
                        if (x < originX || x >= endX || y < originY || y >= endY) {
                            outsidePerKind[key + (x < originX ? " beside the column" : x >= endX ? " beyond the window" : y < originY ? " below" : " above")] += energy;
                        }
                    });
            }
            double outsideSum = 0;
            for (const auto& [key, energy] : outsidePerKind) {
                std::cout << "outside the window, " << key << ": " << energy / painting.totalEnergyPerLengthInPlane << " of the in-plane energy" << std::endl;
                CHECK(key.rfind("face", 0) == 0);
                outsideSum += energy;
            }
            CHECK_THAT(outsideSum, Catch::Matchers::WithinRel(painting.outsideGridEnergyPerLength, 1e-9));
        }
        // 2. The painted cells integrate (u dA) to the placed energy, and the grid is the painter's exact tiling.
        const size_t numberPointsX = settings.get_painter_number_points_x();
        const size_t numberPointsY = settings.get_painter_number_points_y();
        REQUIRE(painting.field.get_data().size() == numberPointsX * numberPointsY);
        double cellArea = painting.cellWidth * painting.cellHeight;
        double painted = 0;
        double nextToColumn = 0;
        double columnFace = magnetic.get_mutable_core().get_columns()[0].get_width() / 2;
        for (const auto& datum : painting.field.get_data()) {
            REQUIRE(std::isfinite(datum.get_value()));
            REQUIRE(datum.get_value() >= 0);
            painted += datum.get_value() * cellArea;
            if (datum.get_point()[0] < columnFace + painting.cellWidth) {
                nextToColumn += datum.get_value();
            }
        }
        CHECK_THAT(painted, Catch::Matchers::WithinRel(painting.placedEnergyPerLength, 1e-9));
        // 3. The turn-to-core energy reaches the cells against the column (the old painter had no core).
        CHECK(nextToColumn > 0);

        // 4. Each element: sampling conserves, and a round pair's flux tubes integrate to its closed form.
        //    Albach's closed form is the integral of these same tubes, so the difference is the quadrature only.
        double spacing = std::min(painting.cellWidth, painting.cellHeight);
        double worstRoundPair = 0;
        size_t contactCellsChecked = 0;
        for (size_t elementIndex = 0; elementIndex < painting.elements.size(); ++elementIndex) {
            const auto& element = painting.elements[elementIndex];
            check_sampling_conserves(element, spacing);
            if (element.kind != StrayCapacitance::ElectricEnergyElement::Kind::ROUND_PAIR) {
                continue;
            }
            double closedForm = element.capacitance / (2 * element.length);
            double tubes = StrayCapacitance::integrate_electric_energy_element(element, spacing);
            worstRoundPair = std::max(worstRoundPair, std::fabs(tubes - closedForm) / closedForm);
            // 5. Two touching turns store energy at their contact: the cell holding the contact point is lit.
            if (element.gap < 0.1 * spacing && painting.energyPerLength[elementIndex] > 0) {
                double x = (element.firstCentre[0] + element.secondCentre[0]) / 2;
                double y = (element.firstCentre[1] + element.secondCentre[1]) / 2;
                size_t column = static_cast<size_t>(std::floor((x - columnFace) / painting.cellWidth));
                size_t row = static_cast<size_t>(std::floor((y + 0.5 * numberPointsY * painting.cellHeight) / painting.cellHeight));
                REQUIRE(column < numberPointsX);
                REQUIRE(row < numberPointsY);
                CHECK(painting.field.get_data()[row * numberPointsX + column].get_value() > 0);
                ++contactCellsChecked;
            }
        }
        std::cout << "bobbin inductor: worst round-pair tube integral vs closed form " << worstRoundPair << ", contact cells " << contactCellsChecked << std::endl;
        CHECK(worstRoundPair < 1e-3);
        CHECK(contactCellsChecked > 0);
        settings.reset();
    }

    TEST_CASE("Electric energy of a turn over the core is the field of a conductor over a plane", "[support][painter][painter-electric-energy]") {
        settings.reset();
        const double vacuumPermittivity = Constants().vacuumPermittivity;
        StrayCapacitance::ElectricEnergyElement element;
        element.kind = StrayCapacitance::ElectricEnergyElement::Kind::CORE_FACE;
        element.surface = StrayCapacitance::ElectricEnergyElement::Surface::COLUMN;
        element.firstCentre = {3e-3, 1e-3};
        element.length = 1;
        element.conductingRadius = 0.25e-3;
        element.airEquivalentGap = 0.1e-3;
        element.realDistance = 0.4e-3;
        element.capacitance = 1e-12;
        const double height = element.conductingRadius + element.airEquivalentGap;
        const double spacing = 0.02e-3;

        // 1. Isolated: the bipolar integrand is the constant 1/tau0^2, so the integral is Smythe's 2 pi eps0 / acosh(H/r)
        //    halved (energy per V^2), exactly.
        double isolated = StrayCapacitance::integrate_electric_energy_element(element, spacing);
        CHECK_THAT(isolated, Catch::Matchers::WithinRel(std::numbers::pi * vacuumPermittivity / std::acosh(height / element.conductingRadius), 1e-9));
        check_sampling_conserves(element, spacing);
        // Every sample lies on the conductor's side of the core surface (column face at x = centre - realDistance).
        StrayCapacitance::sample_electric_energy_element(element, 1.0, spacing, [&](double x, double, double) {
            CHECK(x >= element.firstCentre[0] - element.realDistance - 1e-12);
        });

        // 2. In a row: the charge-simulation field, cell by cell, integrates to the row capacitance it solves.
        for (double pitch : {0.55e-3, 0.8e-3, 2e-3}) {
            INFO(pitch);
            element.positivePitch = pitch;
            element.negativePitch = pitch;
            double row = StrayCapacitance::integrate_electric_energy_element(element, spacing);
            double closedForm = StrayCapacitance::calculate_conductor_row_over_plane_capacitance_per_length(element.conductingRadius, height, pitch) / 2;
            std::cout << "row pitch " << pitch << ": integral / closed form - 1 = " << row / closedForm - 1 << std::endl;
            CHECK_THAT(row, Catch::Matchers::WithinRel(closedForm, 1e-3));
            check_sampling_conserves(element, spacing);
        }
        settings.reset();
    }

    TEST_CASE("Electric energy painting of WE 744822222 in differential mode is the energy of its DM capacitance", "[support][painter][painter-electric-energy][toroidal]" "[smoke-test]") {
        settings.reset();
        clear_databases();
        auto testDataPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_we_744822222_functional.json");
        std::ifstream file(testDataPath);
        REQUIRE(file.good());
        OpenMagnetics::Magnetic magnetic(json::parse(file));
        magnetic = magnetic_autocomplete(magnetic);
        settings.set_painter_number_points_x(100);
        settings.set_painter_number_points_y(100);
        settings.set_painter_logarithmic_scale(true);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);

        // DM: the same 1 V peak sine on both windings, the second in antiphase.
        const double frequency = 100e3;
        const double peak = 1.0;
        OperatingPoint operatingPoint;
        std::vector<OperatingPointExcitation> excitations;
        for (double phase : {0.0, std::numbers::pi}) {
            SignalDescriptor voltage;
            voltage.set_waveform(OpenMagnetics::Inputs::create_waveform(WaveformLabel::SINUSOIDAL, 2 * peak, frequency, 0.5, 0, 0, 0, phase));
            OperatingPointExcitation excitation;
            excitation.set_frequency(frequency);
            excitation.set_voltage(voltage);
            excitations.push_back(excitation);
        }
        operatingPoint.set_excitations_per_winding(excitations);
        OperatingConditions conditions;
        conditions.set_ambient_temperature(25);
        operatingPoint.set_conditions(conditions);

        auto painting = PainterInterface::calculate_electric_energy_painting(operatingPoint, magnetic, 1);
        REQUIRE(!painting.elements.empty());

        // 1. The elements' energies add up to the DM capacitance's: 1/2 C_DM |V_port|^2, with V_port the rms of the
        //    two windings' start terminals in antiphase (the sampled sine's harmonic, not the nominal peak).
        auto waveform = operatingPoint.get_excitations_per_winding()[0].get_voltage()->get_waveform().value();
        double rms = std::abs(CoilMesher::calculate_harmonic_phasor(waveform, frequency, frequency)) / std::sqrt(2.0);
        StrayCapacitance strayCapacitance(settings.get_stray_capacitance_model());
        double differentialModeCapacitance = strayCapacitance.calculate_differential_mode_capacitance(magnetic.get_coil(), magnetic.get_core(), frequency,
                                                                                                      magnetic.get_core_electrical_reference());
        double portVoltage = 2 * rms;
        std::cout << "744822222 DM: C_DM " << differentialModeCapacitance * 1e12 << " pF, painted elements " << painting.elements.size()
                  << ", total " << painting.totalEnergy << " J, in-plane " << painting.totalEnergyPerLengthInPlane << " J/m, out of plane "
                  << painting.outOfPlaneEnergyPerLength << " J/m, unplaced " << painting.unplacedEnergyPerLength << " J/m, outside grid "
                  << painting.outsideGridEnergyPerLength << " J/m" << std::endl;
        CHECK_THAT(painting.totalEnergy, Catch::Matchers::WithinRel(0.5 * differentialModeCapacitance * portVoltage * portVoltage, 1e-9));

        // 2. Conservation of the in-plane energy, and the painted cells integrate to what was placed.
        CHECK_THAT(painting.placedEnergyPerLength + painting.unplacedEnergyPerLength + painting.outsideGridEnergyPerLength,
                   Catch::Matchers::WithinRel(painting.totalEnergyPerLengthInPlane, 1e-9));
        double cellArea = painting.cellWidth * painting.cellHeight;
        double painted = 0;
        for (const auto& datum : painting.field.get_data()) {
            REQUIRE(std::isfinite(datum.get_value()));
            REQUIRE(datum.get_value() >= 0);
            painted += datum.get_value() * cellArea;
        }
        CHECK_THAT(painted, Catch::Matchers::WithinRel(painting.placedEnergyPerLength, 1e-9));
        // A toroid's top and bottom runs are out of the ring plane, and they carry energy.
        CHECK(painting.outOfPlaneEnergyPerLength > 0);

        // 3. Energy in the cells between the turns and the core: the bore and outer wall faces are lit.
        auto core = magnetic.get_core();
        auto processed = core.get_processed_description().value();
        double outerRadius = processed.get_width() / 2;
        double innerRadius = outerRadius - core.get_columns()[0].get_width();
        double coreFacing = 0;
        for (const auto& datum : painting.field.get_data()) {
            double radius = std::hypot(datum.get_point()[0], datum.get_point()[1]);
            if ((radius < innerRadius && radius > innerRadius - 2 * painting.cellWidth) || (radius > outerRadius && radius < outerRadius + 2 * painting.cellWidth)) {
                coreFacing += datum.get_value();
            }
        }
        CHECK(coreFacing > 0);

        // 4. What the painter paints for SDF_PHYSICS is this painting, cell for cell.
        {
            struct ExposedElectricPainter : Painter { using PainterInterface::calculate_electric_field; };
            ExposedElectricPainter exposedPainter;
            auto painted = exposedPainter.calculate_electric_field(operatingPoint, magnetic, 1, ElectricFieldVisualizationModel::SDF_PHYSICS);
            REQUIRE(painted.get_data().size() == painting.field.get_data().size());
            size_t differentCells = 0;
            for (size_t index = 0; index < painted.get_data().size(); ++index) {
                const auto& expected = painting.field.get_data()[index];
                const auto& actual = painted.get_data()[index];
                differentCells += actual.get_point() != expected.get_point() || std::fabs(actual.get_value() - expected.get_value()) > 1e-12 * std::fabs(expected.get_value());
            }
            CHECK(differentCells == 0);
        }

        // 5. The painter draws it (SDF_PHYSICS) with real colours.
        auto outFile = outputFilePath;
        outFile.append("Test_Electric_Energy_Painting_744822222_DM.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_electric_field(operatingPoint, magnetic, 1, std::nullopt, ElectricFieldVisualizationModel::SDF_PHYSICS, ColorPalette::PLASMA);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));
        std::ifstream svgFile(outFile);
        std::string svg((std::istreambuf_iterator<char>(svgFile)), std::istreambuf_iterator<char>());
        CHECK(std::regex_search(svg, std::regex("fill: ?#[0-9a-fA-F]{6}")));
        CHECK(svg.find("nan") == std::string::npos);
        settings.reset();
    }

    // ABT #1343: the svg library writes <title>/<text> content verbatim, and turn names are built
    // from the MAS winding names, so a winding named like markup produced live markup in every
    // consumer that inserts the SVG. The Painter escapes every label it hands to the library.
    TEST_CASE("Test_Painter_Escapes_Winding_Names", "[support][painter][abt-1343]") {
        settings.reset();
        const std::string hostileName = "<img src=x onerror=1>";
        auto coil = OpenMagneticsTesting::get_quick_coil({6, 3}, {1, 1}, "ETD 34", 1, WindingOrientation::OVERLAPPING,
                                                         WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                         CoilAlignment::INNER_OR_TOP, {});
        coil.get_mutable_functional_description()[0].set_name(hostileName);
        REQUIRE(coil.wind());
        auto core = OpenMagneticsTesting::get_quick_core("ETD 34", OpenMagneticsTesting::get_ground_gap(0.001), 1, "N87");
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Escapes_Winding_Names.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        auto svg = painter.export_svg();

        CHECK(svg.find("&lt;img src=x onerror=1&gt;") != std::string::npos);
        CHECK(svg.find("<img") == std::string::npos);
        settings.reset();
    }

    // ABT #2071 (Alf, 2026-10-25: a painter does not weld): copper of the drawn design that overlaps
    // other copper is filled red, one polygon per overlap, from Coil::judge_copper_overlaps. Design:
    // two turns of Round 0.4 on an E 25/13/7, the second station stated half its coated diameter down
    // onto the first (the TestWireBendLayout TURNS_OVERLAP design).
    TEST_CASE("Test_Painter_Paints_Overlapping_Copper_Red", "[support][painter][abt-2071]") {
        settings.reset();
        auto coil = OpenMagneticsTesting::get_quick_coil({2}, {1}, "E 25/13/7", 1, WindingOrientation::OVERLAPPING,
                                                         WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                         CoilAlignment::CENTERED, {find_wire_by_name("Round 0.4 - Grade 1")});
        auto turns = coil.get_turns_description().value();
        REQUIRE(turns.size() == 2);
        const double diameter = turns[0].get_dimensions().value()[0];
        turns[1].set_coordinates({turns[0].get_coordinates()[0], turns[0].get_coordinates()[1] + diameter / 2});
        coil.set_turns_description(turns);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(OpenMagneticsTesting::get_quick_core("E 25/13/7", OpenMagneticsTesting::get_ground_gap(0.001), 1, "N87"));
        magnetic.set_coil(coil);

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Paints_Overlapping_Copper_Red.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic(magnetic);
        const auto svg = painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));
        size_t red = 0;
        for (size_t at = svg.find("class=\"copper_overlap\""); at != std::string::npos; at = svg.find("class=\"copper_overlap\"", at + 1)) {
            ++red;
        }
        CHECK(red == 1);
        CHECK(svg.find("&apos;" + turns[0].get_name() + "&apos; overlaps &apos;" + turns[1].get_name() + "&apos;") != std::string::npos);
        CHECK(svg.find("#ff0000") != std::string::npos);
        settings.reset();
    }

    // Alf, 2026-10-27: "when we are working with real windings, can you actually ALWAYS paint in
    // Painter the full magnetic, not just +x?" With real winding ON the XY view must show copper,
    // bobbin and ferrite on the -x side too; with it OFF the view keeps its historical +x half.
    TEST_CASE("Test_Painter_Real_Winding_Paints_The_Whole_Magnetic", "[support][painter][real-winding][whole-view]") {
        std::ifstream json_file(std::filesystem::path{std::source_location::current().file_name()}
                                    .parent_path()
                                    .append("testData")
                                    .append("abt646_e16_litz_2layer_leadcollision.json")
                                    .string());
        REQUIRE(json_file.good());
        auto masJson = json::parse(json_file);

        // The most negative x among the points of every element of class `cssClass` (circle cx,
        // rect x, polygon points), in SVG user units; +infinity when there is no such element.
        auto mostNegativeX = [](const std::string& svg, const std::string& cssClass) {
            double minimum = std::numeric_limits<double>::infinity();
            const std::regex element("<(circle|rect|polygon)\\b[^>]*>");
            const std::regex number("-?[0-9]+(\\.[0-9]+)?([eE]-?[0-9]+)?");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), element); it != std::sregex_iterator(); ++it) {
                const std::string tag = it->str();
                if (tag.find("class=\"" + cssClass + "\"") == std::string::npos) {
                    continue;
                }
                std::smatch m;
                if (it->str(1) == "circle" && std::regex_search(tag, m, std::regex("cx=\"([^\"]+)\""))) {
                    minimum = std::min(minimum, std::stod(m.str(1)));
                }
                else if (it->str(1) == "rect" && std::regex_search(tag, m, std::regex(" x=\"([^\"]+)\""))) {
                    minimum = std::min(minimum, std::stod(m.str(1)));
                }
                else if (it->str(1) == "polygon" && std::regex_search(tag, m, std::regex("points=\"([^\"]+)\""))) {
                    const std::string points = m.str(1);
                    bool isX = true;
                    for (auto n = std::sregex_iterator(points.begin(), points.end(), number); n != std::sregex_iterator(); ++n) {
                        if (isX) {
                            minimum = std::min(minimum, std::stod(n->str()));
                        }
                        isX = !isX;
                    }
                }
            }
            return minimum;
        };

        for (bool realWinding : {true, false}) {
            settings.reset();
            settings.set_coil_use_real_winding_geometry(realWinding);
            auto magnetic = OpenMagnetics::magnetic_autocomplete(OpenMagnetics::Magnetic(masJson["magnetic"]), json{});
            auto outFile = outputFilePath;
            outFile.append(std::string("Test_Painter_Real_Winding_Whole_Magnetic_") + (realWinding ? "real" : "ideal") + ".svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic(magnetic, PainterProjection::XY);
            const auto svg = painter.export_svg();

            const double copperMinX = mostNegativeX(svg, "copper");
            const double bobbinMinX = mostNegativeX(svg, "bobbin");
            const double ferriteMinX = mostNegativeX(svg, "ferrite");
            INFO("realWinding " << realWinding << " copper " << copperMinX << " bobbin " << bobbinMinX << " ferrite " << ferriteMinX);
            REQUIRE(std::isfinite(copperMinX));
            REQUIRE(std::isfinite(bobbinMinX));
            REQUIRE(std::isfinite(ferriteMinX));
            if (realWinding) {
                // Copper and bobbin wrap the column, so they cross the plane on -x as well.
                CHECK(copperMinX < 0);
                CHECK(bobbinMinX < 0);
                CHECK(ferriteMinX < 0);
            }
            else {
                CHECK(copperMinX >= 0);
                CHECK(bobbinMinX >= 0);
                CHECK(ferriteMinX >= 0);
            }
        }
        settings.reset();
    }

    // ABT #2257 (Alf, 2026-11-04): "when real winding is drawn, on the painter both halves, +x and -x,
    // are drawn, and the side opposite of the entry has the slope of the turns taken into account. E.g.
    // if a winding starts on +x and has 10 turns, there are 11 crossings on the +x side of the 2D
    // painter, and 10 on the -x, and the 10 ones are at the in-between height of the 11 ones, coming
    // from the slope." Each layer of N turns lays N+1 stations on +x and is crossed N times on -x, each
    // far crossing half way between the two stations its revolution joins.
    // Designs: 10 turns (one layer) and 40 turns (two layers) of Round 0.5 on an E 25/13/7.
    TEST_CASE("Test_Painter_Real_Winding_Far_Side_At_The_Turns_Slope", "[support][painter][real-winding][whole-view][abt-2257]") {
        // Every copper circle of the drawing: its centre (SVG user units) and its title.
        struct CopperCircle {
            double cx;
            double cy;
            std::string title;
        };
        auto copperCircles = [](const std::string& svg) {
            std::vector<CopperCircle> circles;
            const std::regex element("<circle\\b([^>]*)>\\s*<title>([^<]*)</title>");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), element); it != std::sregex_iterator(); ++it) {
                const std::string attributes = it->str(1);
                if (attributes.find("class=\"copper\"") == std::string::npos) {
                    continue;
                }
                std::smatch cx, cy;
                REQUIRE(std::regex_search(attributes, cx, std::regex("cx=\"([^\"]+)\"")));
                REQUIRE(std::regex_search(attributes, cy, std::regex("cy=\"([^\"]+)\"")));
                circles.push_back({std::stod(cx.str(1)), std::stod(cy.str(1)), it->str(2)});
            }
            return circles;
        };

        // The SVG writes coordinates to 0.1 user units, so a midpoint of two printed heights and the
        // printed far height differ by up to two half-units of rounding.
        const double svgResolution = 0.1 + 1e-9;
        for (auto [numberTurns, expectedLayers] : {std::pair<int64_t, size_t>{10, 1}, std::pair<int64_t, size_t>{40, 2}}) {
            settings.reset();
            settings.set_coil_use_real_winding_geometry(true);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(OpenMagneticsTesting::get_quick_core("E 25/13/7", OpenMagneticsTesting::get_ground_gap(0.001), 1, "N87"));
            magnetic.set_coil(OpenMagneticsTesting::get_quick_coil({numberTurns}, {1}, "E 25/13/7", 1, WindingOrientation::OVERLAPPING,
                                                                   WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                                   CoilAlignment::CENTERED, {find_wire_by_name("Round 0.5 - Grade 1")}));
            auto& coil = magnetic.get_mutable_coil();
            const auto turns = coil.get_turns_description().value();
            std::map<std::string, std::vector<size_t>> stationsPerLayer;
            for (size_t index = 0; index < turns.size(); ++index) {
                REQUIRE(turns[index].get_layer());
                stationsPerLayer[turns[index].get_layer().value()].push_back(index);
            }
            INFO(numberTurns << " turns: " << turns.size() << " stations in " << stationsPerLayer.size() << " layers");
            // The premise: N turns in the expected layers, one more station than turns per layer.
            REQUIRE(stationsPerLayer.size() == expectedLayers);
            REQUIRE(turns.size() == size_t(numberTurns) + expectedLayers);

            auto outFile = outputFilePath;
            outFile.append("Test_Painter_Real_Winding_Far_Side_At_The_Turns_Slope_" + std::to_string(numberTurns) + ".svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic(magnetic, PainterProjection::XY);
            const auto svg = painter.export_svg();
            REQUIRE(std::filesystem::exists(outFile));

            // A round turn is drawn as several concentric circles (insulation, copper); the copper one
            // carries the turn's name. +x: one per station; -x: one per revolution.
            std::map<std::string, CopperCircle> nearSide;
            std::vector<CopperCircle> farSide;
            for (const auto& circle : copperCircles(svg)) {
                if (circle.cx > 0) {
                    nearSide[circle.title] = circle;
                }
                else {
                    farSide.push_back(circle);
                }
            }
            CHECK(nearSide.size() == turns.size());
            CHECK(farSide.size() == size_t(numberTurns));

            // Per layer: its stations sorted by height; every far crossing of the layer lies strictly
            // between two consecutive stations, at their midpoint, one per gap.
            for (const auto& [layer, stations] : stationsPerLayer) {
                std::vector<double> stationHeights;
                double stationX = 0;
                for (size_t index : stations) {
                    REQUIRE(nearSide.contains(turns[index].get_name()));
                    stationHeights.push_back(nearSide[turns[index].get_name()].cy);
                    stationX = nearSide[turns[index].get_name()].cx;
                }
                std::sort(stationHeights.begin(), stationHeights.end());
                std::vector<double> farHeights;
                for (const auto& circle : farSide) {
                    if (std::abs(circle.cx + stationX) < svgResolution) {
                        farHeights.push_back(circle.cy);
                    }
                }
                std::sort(farHeights.begin(), farHeights.end());
                INFO("layer " << layer);
                REQUIRE(farHeights.size() + 1 == stationHeights.size());
                for (size_t gap = 0; gap < farHeights.size(); ++gap) {
                    const double midpoint = (stationHeights[gap] + stationHeights[gap + 1]) / 2;
                    CHECK_THAT(farHeights[gap], Catch::Matchers::WithinAbs(midpoint, svgResolution));
                    CHECK(farHeights[gap] > stationHeights[gap]);
                    CHECK(farHeights[gap] < stationHeights[gap + 1]);
                }
            }

            // The drawing is MKF's own turn geometry: every revolution Coil reports is drawn at -x at
            // its half-path point, named after the station it leaves.
            const auto revolutions = coil.get_revolutions_at_half_path();
            CHECK(revolutions.size() == size_t(numberTurns));
            for (const auto& revolution : revolutions) {
                const auto& from = nearSide[turns[revolution.fromTurn].get_name()];
                const auto& to = nearSide[turns[revolution.toTurn].get_name()];
                const auto far = std::find_if(farSide.begin(), farSide.end(), [&](const CopperCircle& circle) {
                    return circle.title == turns[revolution.fromTurn].get_name() + " (far side)";
                });
                REQUIRE(far != farSide.end());
                CHECK_THAT(far->cy, Catch::Matchers::WithinAbs((from.cy + to.cy) / 2, svgResolution));
                CHECK_THAT(far->cx, Catch::Matchers::WithinAbs(-(from.cx + to.cx) / 2, svgResolution));
                // In metres, from the turns description itself: the midpoint of the two stations.
                const auto& fromStation = turns[revolution.fromTurn].get_coordinates();
                const auto& toStation = turns[revolution.toTurn].get_coordinates();
                CHECK(turns[revolution.fromTurn].get_layer().value() == turns[revolution.toTurn].get_layer().value());
                CHECK_THAT(revolution.coordinates[1], Catch::Matchers::WithinAbs((fromStation[1] + toStation[1]) / 2, 1e-12));
                CHECK_THAT(revolution.coordinates[0], Catch::Matchers::WithinAbs((fromStation[0] + toStation[0]) / 2, 1e-12));
            }
        }
        settings.reset();
    }

    // ABT #2747 (Design flow P8, "Painter draws whole sections"): with painterWholeSection on, the XY view shows the
    // whole cross-section with IDEAL winding too, the -x half as well as the +x one: the ferrite and bobbin of the -x
    // half, and every turn round the main column at its far crossing, the turn's own +x crossing reflected about the
    // main column's axis (an ideal coil is a solid of revolution about it). Off, the +x half as before.
    // Design (the Test_Coil_Magnetic_Field_Basic_Painter one): PQ 26/25 3C97, 1 mm ground gap, 14 and 16 turns of
    // Round 0.80 Grade 3, interleaved twice, overlapping sections and layers.
    namespace whole_section {
        OpenMagnetics::Magnetic pq_26_25_two_windings() {
            std::vector<int64_t> numberTurns = {14, 16};
            std::vector<int64_t> numberParallels = {1, 1};
            std::vector<OpenMagnetics::Wire> wires;
            wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});
            wires.push_back({find_wire_by_name("Round 0.80 - Grade 3")});
            auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, "PQ 26/25", 2, WindingOrientation::OVERLAPPING,
                                                             WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                             CoilAlignment::INNER_OR_TOP, wires);
            coil.delimit_and_compact();
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(OpenMagneticsTesting::get_quick_core("PQ 26/25", OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C97"));
            magnetic.set_coil(coil);
            return magnetic;
        }

        OpenMagnetics::Inputs pq_26_25_two_windings_inputs() {
            return OpenMagnetics::Inputs::create_quick_operating_point(125000, 0.001, 25, WaveformLabel::TRIANGULAR, 2000, 0.5, 0,
                                                                       {14.0 / 16.0});
        }

        // The most negative x among the points of every element of class `cssClass` (circle cx, rect x, polygon
        // points), in SVG user units; +infinity when there is no such element.
        double most_negative_x(const std::string& svg, const std::string& cssClass) {
            double minimum = std::numeric_limits<double>::infinity();
            const std::regex element("<(circle|rect|polygon)\\b[^>]*>");
            const std::regex number("-?[0-9]+(\\.[0-9]+)?([eE]-?[0-9]+)?");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), element); it != std::sregex_iterator(); ++it) {
                const std::string tag = it->str();
                if (tag.find("class=\"" + cssClass + "\"") == std::string::npos) {
                    continue;
                }
                std::smatch m;
                if (it->str(1) == "circle" && std::regex_search(tag, m, std::regex("cx=\"([^\"]+)\""))) {
                    minimum = std::min(minimum, std::stod(m.str(1)));
                }
                else if (it->str(1) == "rect" && std::regex_search(tag, m, std::regex(" x=\"([^\"]+)\""))) {
                    minimum = std::min(minimum, std::stod(m.str(1)));
                }
                else if (it->str(1) == "polygon" && std::regex_search(tag, m, std::regex("points=\"([^\"]+)\""))) {
                    const std::string points = m.str(1);
                    bool isX = true;
                    for (auto n = std::sregex_iterator(points.begin(), points.end(), number); n != std::sregex_iterator(); ++n) {
                        if (isX) {
                            minimum = std::min(minimum, std::stod(n->str()));
                        }
                        isX = !isX;
                    }
                }
            }
            return minimum;
        }

        struct CopperCircle {
            double cx;
            double cy;
        };
        // Every copper circle of the drawing by its title (the turn's name, "<name> (far side)" at -x).
        std::map<std::string, CopperCircle> copper_circles(const std::string& svg) {
            std::map<std::string, CopperCircle> circles;
            const std::regex element("<circle\\b([^>]*)>\\s*<title>([^<]*)</title>");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), element); it != std::sregex_iterator(); ++it) {
                const std::string attributes = it->str(1);
                if (attributes.find("class=\"copper\"") == std::string::npos) {
                    continue;
                }
                std::smatch cx, cy;
                REQUIRE(std::regex_search(attributes, cx, std::regex("cx=\"([^\"]+)\"")));
                REQUIRE(std::regex_search(attributes, cy, std::regex("cy=\"([^\"]+)\"")));
                circles[it->str(2)] = {std::stod(cx.str(1)), std::stod(cy.str(1))};
            }
            return circles;
        }

        using Polygon = std::pair<std::string, std::vector<std::pair<double, double>>>;

        // Every polygon whose class starts with `classPrefix`: its title ("" when it has none) and its points.
        std::vector<Polygon> polygons_of_class(const std::string& svg, const std::string& classPrefix) {
            std::vector<Polygon> found;
            const std::regex element("<polygon\\b([^>]*)>(\\s*<title>([^<]*)</title>)?");
            const std::regex number("-?[0-9]+(\\.[0-9]+)?([eE]-?[0-9]+)?");
            for (auto it = std::sregex_iterator(svg.begin(), svg.end(), element); it != std::sregex_iterator(); ++it) {
                const std::string attributes = it->str(1);
                std::smatch cls, pts;
                if (!std::regex_search(attributes, cls, std::regex("class=\"([^\"]*)\"")) || cls.str(1).rfind(classPrefix, 0) != 0) {
                    continue;
                }
                REQUIRE(std::regex_search(attributes, pts, std::regex("points=\"([^\"]+)\"")));
                const std::string points = pts.str(1);
                std::vector<double> numbers;
                for (auto n = std::sregex_iterator(points.begin(), points.end(), number); n != std::sregex_iterator(); ++n) {
                    numbers.push_back(std::stod(n->str()));
                }
                std::vector<std::pair<double, double>> xy;
                for (size_t i = 0; i + 1 < numbers.size(); i += 2) {
                    xy.push_back({numbers[i], numbers[i + 1]});
                }
                found.push_back({it->str(3), xy});
            }
            return found;
        }

        // True when `shape` has, among `all`, its reflection about x = 0 (same points, x negated, within the SVG resolution).
        bool has_reflection(const std::vector<std::pair<double, double>>& shape, const std::vector<Polygon>& all) {
            auto sorted = [](std::vector<std::pair<double, double>> v) {
                std::sort(v.begin(), v.end());
                return v;
            };
            std::vector<std::pair<double, double>> mirrored;
            for (const auto& point : shape) {
                mirrored.push_back({-point.first, point.second});
            }
            mirrored = sorted(mirrored);
            for (const auto& candidate : all) {
                const auto other = sorted(candidate.second);
                if (other.size() != mirrored.size()) {
                    continue;
                }
                bool same = true;
                for (size_t i = 0; i < other.size() && same; ++i) {
                    same = std::abs(other[i].first - mirrored[i].first) < 0.11 && std::abs(other[i].second - mirrored[i].second) < 0.11;
                }
                if (same) {
                    return true;
                }
            }
            return false;
        }

        // The drawing with what changes from run to run taken out: the <style> block and every class attribute (round
        // wires get random class names). What is left is the elements, in order, with their geometry and titles.
        std::string drawn_geometry(std::string svg) {
            // Not a regex: a lazy [\\s\\S]*? over the 600 kB field drawing overflows std::regex's recursion (SIGSEGV).
            for (auto begin = svg.find("<style"); begin != std::string::npos; begin = svg.find("<style")) {
                const auto closing = svg.find("</style>", begin);
                if (closing == std::string::npos) {
                    break;
                }
                svg.erase(begin, closing + std::string("</style>").size() - begin);
            }
            svg = std::regex_replace(svg, std::regex(" class=\"[^\"]*\""), "");
            return svg;
        }
    }  // namespace whole_section

    TEST_CASE("Test_Painter_Whole_Section_Ideal_Winding", "[support][painter][whole-view][abt-2747]") {
        settings.reset();
        settings.set_coil_use_real_winding_geometry(false);
        settings.set_painter_whole_section(true);
        auto magnetic = whole_section::pq_26_25_two_windings();
        const auto turns = magnetic.get_coil().get_turns_description().value();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Whole_Section_Ideal_Winding.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic(magnetic, PainterProjection::XY);
        const auto svg = painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));

        const double copperMinX = whole_section::most_negative_x(svg, "copper");
        const double bobbinMinX = whole_section::most_negative_x(svg, "bobbin");
        const double ferriteMinX = whole_section::most_negative_x(svg, "ferrite");
        INFO("copper " << copperMinX << " bobbin " << bobbinMinX << " ferrite " << ferriteMinX);
        CHECK(copperMinX < 0);
        CHECK(bobbinMinX < 0);
        CHECK(ferriteMinX < 0);

        // Every turn is crossed once more at -x, at its own height, its +x crossing reflected about x = 0.
        const auto circles = whole_section::copper_circles(svg);
        const double svgResolution = 0.1 + 1e-9;
        for (const auto& turn : turns) {
            INFO("turn " << turn.get_name());
            REQUIRE(circles.contains(turn.get_name()));
            REQUIRE(circles.contains(turn.get_name() + " (far side)"));
            const auto& near = circles.at(turn.get_name());
            const auto& far = circles.at(turn.get_name() + " (far side)");
            CHECK(near.cx > 0);
            CHECK_THAT(far.cx, Catch::Matchers::WithinAbs(-near.cx, svgResolution));
            CHECK_THAT(far.cy, Catch::Matchers::WithinAbs(near.cy, svgResolution));
        }
        CHECK(circles.size() == 2 * turns.size());

        // The -x half is a mirror of +x (ABT #2747): (1) what marks a turn at +x (here the copper outside the winding
        // window) marks its far-side crossing too, the same class, so the same colour; (2) the connection bands of the
        // sections and layers (the translucent blue and magenta ones) are drawn at -x as well.
        const auto outside = whole_section::polygons_of_class(svg, "copper_outside_window");
        REQUIRE(!outside.empty());
        for (const auto& polygon : outside) {
            INFO("outside-window mark " << polygon.first);
            CHECK(whole_section::has_reflection(polygon.second, outside));
        }
        CHECK(outside.size() % 2 == 0);
        for (const char* connectionClass : {"connection_transition", "connection_terminal"}) {
            const auto bands = whole_section::polygons_of_class(svg, connectionClass);
            INFO("band class " << connectionClass);
            REQUIRE(!bands.empty());
            for (const auto& band : bands) {
                CHECK(whole_section::has_reflection(band.second, bands));
            }
            CHECK(bands.size() % 2 == 0);
        }
        settings.reset();
    }

    TEST_CASE("Test_Painter_Whole_Section_Ideal_Winding_Magnetic_Field", "[support][painter][magnetic-field-painter][whole-view][abt-2747]") {
        settings.reset();
        settings.set_coil_use_real_winding_geometry(false);
        settings.set_painter_whole_section(true);
        settings.set_painter_number_points_x(50);
        settings.set_painter_number_points_y(100);
        settings.set_painter_include_fringing(true);
        auto magnetic = whole_section::pq_26_25_two_windings();
        auto inputs = whole_section::pq_26_25_two_windings_inputs();

        auto outFile = outputFilePath;
        outFile.append("Test_Painter_Whole_Section_Ideal_Winding_Magnetic_Field.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        const auto svg = painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));

        const double copperMinX = whole_section::most_negative_x(svg, "copper");
        const double ferriteMinX = whole_section::most_negative_x(svg, "ferrite");
        INFO("copper " << copperMinX << " ferrite " << ferriteMinX);
        CHECK(copperMinX < 0);
        CHECK(ferriteMinX < 0);
        settings.reset();
    }

    // Off (the default), the drawing is the one MKF made before painterWholeSection existed (e438c4bf), element for
    // element: tests/testData/abt2747_whole_section_off_{basic,field}.svg hold that drawing, as drawn_geometry gives it.
    TEST_CASE("Test_Painter_Whole_Section_Off_Is_Unchanged", "[support][painter][whole-view][abt-2747]") {
        auto golden = [](const std::string& name) {
            std::ifstream file(std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("testData").append(name));
            REQUIRE(file.good());
            return std::string((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
        };
        // Written only when MKF_WRITE_ABT2747_GOLDEN is set, to make the golden files from the unmodified painter.
        auto writeGolden = [](const std::string& name, const std::string& geometry) {
            if (std::getenv("MKF_WRITE_ABT2747_GOLDEN")) {
                std::ofstream file(std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("testData").append(name));
                file << geometry;
            }
        };
        {
            settings.reset();
            auto magnetic = whole_section::pq_26_25_two_windings();
            Painter painter(outputFilePath / "Test_Painter_Whole_Section_Off_Basic.svg");
            painter.paint_magnetic(magnetic, PainterProjection::XY);
            const auto geometry = whole_section::drawn_geometry(painter.export_svg());
            writeGolden("abt2747_whole_section_off_basic.svg", geometry);
            CHECK(geometry == golden("abt2747_whole_section_off_basic.svg"));
        }
        {
            settings.reset();
            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            settings.set_painter_include_fringing(true);
            auto magnetic = whole_section::pq_26_25_two_windings();
            auto inputs = whole_section::pq_26_25_two_windings_inputs();
            Painter painter(outputFilePath / "Test_Painter_Whole_Section_Off_Field.svg");
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            const auto geometry = whole_section::drawn_geometry(painter.export_svg());
            writeGolden("abt2747_whole_section_off_field.svg", geometry);
            CHECK(geometry == golden("abt2747_whole_section_off_field.svg"));
        }
        settings.reset();
    }

    // The painting time, flag off against on, for the record (ABT #2747): printed, not asserted.
    TEST_CASE("Test_Painter_Whole_Section_Timing", "[.][support][painter][whole-view][abt-2747-timing]") {
        auto timeOf = [](bool wholeSection, bool field) {
            settings.reset();
            settings.set_painter_whole_section(wholeSection);
            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(100);
            auto magnetic = whole_section::pq_26_25_two_windings();
            auto inputs = whole_section::pq_26_25_two_windings_inputs();
            const size_t repetitions = field ? 5 : 20;
            const auto start = std::chrono::steady_clock::now();
            for (size_t repetition = 0; repetition < repetitions; ++repetition) {
                Painter painter(outputFilePath / "Test_Painter_Whole_Section_Timing.svg");
                if (field) {
                    painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
                    painter.paint_core(magnetic);
                    painter.paint_bobbin(magnetic);
                    painter.paint_coil_turns(magnetic);
                }
                else {
                    painter.paint_magnetic(magnetic, PainterProjection::XY);
                }
                painter.export_svg();
            }
            return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() / repetitions;
        };
        for (bool field : {false, true}) {
            for (int round = 0; round < 2; ++round) {
                const double off = timeOf(false, field);
                const double on = timeOf(true, field);
                std::cout << "ABT #2747 timing (" << (field ? "magnetic field" : "basic") << " paint, round " << round << "): off "
                          << off << " ms, on " << on << " ms" << std::endl;
            }
        }
        settings.reset();
    }
    // ABT #2534: the flux density inside the core, as cells coloured by |B| (peak), by the AC amplitude, and animated.
    TEST_CASE("Test_Painter_Core_Flux_Density_E_And_Toroid", "[support][painter][core-flux-density-painter][smoke-test]") {
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 4, 0.5, 5);
        for (std::string shape : {"E 42/21/20", "T 40/24/16"}) {
            json gapping = shape.front() == 'T' ? json::parse("[]") : OpenMagneticsTesting::get_ground_gap(0.001);
            auto magnetic = OpenMagneticsTesting::get_quick_magnetic(shape, gapping, {20}, 1, "N87");
            std::string base = shape.front() == 'T' ? "Toroid" : "E";
            for (auto [view, name] : std::vector<std::pair<CoreFluxDensityView, std::string>>{
                     {CoreFluxDensityView::PEAK, "Peak"}, {CoreFluxDensityView::ALTERNATING_AMPLITUDE, "Amplitude"},
                     {CoreFluxDensityView::ANIMATION, "Animation"},
                     {CoreFluxDensityView::VOLUMETRIC_LOSSES, "Losses"}}) {
                auto outFile = outputFilePath;
                outFile.append("Test_Painter_Core_Flux_Density_" + base + "_" + name + ".svg");
                std::filesystem::remove(outFile);
                Painter painter(outFile);
                painter.paint_core_flux_density(magnetic, inputs.get_operating_point(0), view);
                auto svg = painter.export_svg();
                REQUIRE(std::filesystem::exists(outFile));
                CHECK(svg.find("<polygon") != std::string::npos);
                CHECK((svg.find("<animate") != std::string::npos) == (view == CoreFluxDensityView::ANIMATION));
                CHECK((svg.find("kW/m3") != std::string::npos) == (view == CoreFluxDensityView::VOLUMETRIC_LOSSES));
            }
        }
        settings.reset();
    }

    // The B-H loop plots: every element of the SVGs read back by tag, class and data attributes. Plain find, not
    // std::regex: libstdc++'s regex recurses per character and overflows the stack on the long animate values.
    std::vector<std::string> bh_svg_tags(const std::string& svg, const std::string& tag) {
        std::vector<std::string> tags;
        const std::string opening = "<" + tag;
        for (size_t start = svg.find(opening); start != std::string::npos; start = svg.find(opening, start + 1)) {
            char next = svg[start + opening.size()];
            if (next != ' ' && next != '>' && next != '/' && next != '\n' && next != '\t') {
                continue;
            }
            size_t end = svg.find('>', start);
            REQUIRE(end != std::string::npos);
            tags.push_back(svg.substr(start, end - start + 1));
        }
        return tags;
    }
    std::map<std::string, std::string> bh_svg_attributes(const std::string& text) {
        std::map<std::string, std::string> attributes;
        for (size_t equals = text.find("=\""); equals != std::string::npos; equals = text.find("=\"", equals + 1)) {
            size_t nameStart = equals;
            while (nameStart > 0 && (std::isalnum(static_cast<unsigned char>(text[nameStart - 1])) || text[nameStart - 1] == '-')) {
                --nameStart;
            }
            size_t valueEnd = text.find('"', equals + 2);
            REQUIRE(valueEnd != std::string::npos);
            attributes[text.substr(nameStart, equals - nameStart)] = text.substr(equals + 2, valueEnd - equals - 2);
            equals = valueEnd;
        }
        return attributes;
    }
    struct BhSvgElement {
        std::string source;
        std::map<std::string, std::string> attributes;
    };
    std::vector<BhSvgElement> bh_svg_elements(const std::string& svg, const std::string& tag, const std::string& cssClass) {
        std::vector<BhSvgElement> elements;
        for (const auto& text : bh_svg_tags(svg, tag)) {
            auto attributes = bh_svg_attributes(text);
            if (attributes.contains("class") && attributes["class"] == cssClass) {
                BhSvgElement element;
                element.attributes = attributes;
                element.source = element.attributes["data-source"];
                elements.push_back(element);
            }
        }
        return elements;
    }

    // The checks every B-H plot passes: each loop's peak point is its largest |B| and the H there, the SVG marks it with
    // those values, and the legend's loss is the loop's own f * oint H dB.
    void check_bh_loop_plot(const BhLoopPlot& plot, const std::string& svg) {
        auto peaks = bh_svg_elements(svg, "circle", "bh_peak");
        auto legendLosses = bh_svg_elements(svg, "text", "bh_legend_losses");
        REQUIRE(peaks.size() == plot.loops.size());
        REQUIRE(legendLosses.size() == plot.loops.size());
        for (const auto& plotLoop : plot.loops) {
            const auto& loop = plotLoop.loop;
            std::string source(magic_enum::enum_name(plotLoop.source));
            INFO(source);
            double largest = 0;
            for (double value : loop.magneticFluxDensity) {
                largest = std::max(largest, std::abs(value));
            }
            double peakB = loop.magneticFluxDensity[plotLoop.peakIndex];
            double peakH = loop.magneticFieldStrength[plotLoop.peakIndex];
            CHECK(std::abs(peakB) == largest);
            // Of the samples at the peak |B| (a vertex repeated where H steps), the tip: the largest |H|.
            for (size_t index = 0; index < loop.magneticFluxDensity.size(); ++index) {
                if (std::abs(loop.magneticFluxDensity[index]) == largest) {
                    CHECK(std::abs(loop.magneticFieldStrength[index]) <= std::abs(peakH));
                }
            }
            auto peak = std::find_if(peaks.begin(), peaks.end(), [&](const BhSvgElement& element) { return element.source == source; });
            REQUIRE(peak != peaks.end());
            CHECK_THAT(std::stod(peak->attributes["data-flux-density"]), Catch::Matchers::WithinRel(peakB, 1e-12));
            CHECK_THAT(std::stod(peak->attributes["data-field-strength"]), Catch::Matchers::WithinRel(peakH, 1e-12));
            auto losses = std::find_if(legendLosses.begin(), legendLosses.end(), [&](const BhSvgElement& element) { return element.source == source; });
            REQUIRE(losses != legendLosses.end());
            CHECK(loop.totalVolumetricLosses > 0);
            CHECK_THAT(std::stod(losses->attributes["data-total-volumetric-losses"]), Catch::Matchers::WithinRel(loop.totalVolumetricLosses, 1e-12));
            CHECK_THAT(loop.hysteresisVolumetricLosses + loop.eddyCurrentVolumetricLosses + loop.excessVolumetricLosses,
                       Catch::Matchers::WithinRel(loop.totalVolumetricLosses, 1e-12));
        }
        auto saturation = bh_svg_elements(svg, "line", "bh_saturation");
        REQUIRE(saturation.size() == 2);
        CHECK_THAT(std::stod(saturation[0].attributes["data-saturation-flux-density"]), Catch::Matchers::WithinRel(plot.saturationFluxDensity, 1e-12));
        CHECK(svg.find("kW/m\xC2\xB3") != std::string::npos);
    }

    // Writes the static graph and the animation of the plot and checks both.
    void paint_and_check_bh_loop_plot(const BhLoopPlot& plot, const std::string& name, const OpenMagnetics::Magnetic& magnetic,
                                      const OperatingPoint& operatingPoint) {
        auto staticFile = outputFilePath;
        staticFile.append("Test_Painter_BH_Loop_" + name + ".svg");
        std::filesystem::remove(staticFile);
        Painter staticPainter(staticFile);
        staticPainter.paint_bh_loop(plot);
        auto staticSvg = staticPainter.export_svg();
        REQUIRE(std::filesystem::exists(staticFile));
        CHECK(staticSvg.find("<animate") == std::string::npos);
        check_bh_loop_plot(plot, staticSvg);

        auto animationFile = outputFilePath;
        animationFile.append("Test_Painter_BH_Loop_" + name + "_Animation.svg");
        std::filesystem::remove(animationFile);
        Painter animationPainter(animationFile);
        animationPainter.paint_bh_loop_animation(plot);
        auto animationSvg = animationPainter.export_svg();
        REQUIRE(std::filesystem::exists(animationFile));
        check_bh_loop_plot(plot, animationSvg);

        // In step with the core flux density animation: as many frames, on the same 2 s clock.
        Painter fluxPainter(outputFilePath / ("Test_Painter_BH_Loop_" + name + "_Flux_Animation.svg"));
        fluxPainter.paint_core_flux_density(magnetic, operatingPoint, CoreFluxDensityView::ANIMATION);
        auto fluxSvg = fluxPainter.export_svg();
        auto fluxAnimations = bh_svg_tags(fluxSvg, "animate");
        REQUIRE(!fluxAnimations.empty());
        auto fluxValues = bh_svg_attributes(fluxAnimations.front());
        REQUIRE(fluxValues.contains("values"));
        size_t fluxFrames = std::count(fluxValues["values"].begin(), fluxValues["values"].end(), ';') + 1;
        CHECK(plot.frameTimes.size() == fluxFrames);
        size_t numberAnimations = 0;
        for (const auto& text : bh_svg_tags(animationSvg, "animate")) {
            ++numberAnimations;
            auto attributes = bh_svg_attributes(text);
            CHECK(attributes["dur"] == "2s");
            CHECK(attributes["calcMode"] == "discrete");
            REQUIRE(attributes.contains("values"));
            CHECK(size_t(std::count(attributes["values"].begin(), attributes["values"].end(), ';') + 1) == plot.frameTimes.size());
        }
        // Per loop: the trace's dash offset, and the dot's cx and cy.
        CHECK(numberAnimations == 3 * plot.loops.size());
        CHECK(bh_svg_elements(animationSvg, "path", "bh_trace").size() == plot.loops.size());
        CHECK(bh_svg_elements(animationSvg, "circle", "bh_dot").size() == plot.loops.size());

        // The waveforms, in step with the B-H loop: one dot on the current and one on each loop's B(t), and at every frame
        // a B dot marks the B its loop's B-H dot is at (on the B-H plot y is affine in B, so the two series are affine).
        Painter waveformPainter(outputFilePath / ("Test_Painter_BH_Loop_" + name + "_Waveform_Animation.svg"));
        waveformPainter.paint_bh_waveform_animation(plot);
        auto waveformSvg = waveformPainter.export_svg();
        auto waveformDots = bh_svg_elements(waveformSvg, "circle", "bh_waveform_dot");
        REQUIRE(waveformDots.size() == plot.loops.size() + 1);
        size_t waveformAnimations = 0;
        for (const auto& text : bh_svg_tags(waveformSvg, "animate")) {
            ++waveformAnimations;
            auto attributes = bh_svg_attributes(text);
            CHECK(attributes["dur"] == "2s");
            CHECK(attributes["calcMode"] == "discrete");
            CHECK(size_t(std::count(attributes["values"].begin(), attributes["values"].end(), ';') + 1) == plot.frameTimes.size());
        }
        CHECK(waveformAnimations == 2 * waveformDots.size());
        auto splitNumbers = [](const std::string& text) {
            std::vector<double> numbers;
            std::stringstream stream(text);
            std::string item;
            while (std::getline(stream, item, ';')) {
                numbers.push_back(std::stod(item));
            }
            return numbers;
        };
        // The B-H dots' cy series, in document order (each dot is followed by its cx and cy animations).
        std::map<std::string, std::vector<double>> bhDotY;
        {
            size_t searchFrom = 0;
            while (true) {
                size_t dotStart = animationSvg.find("class=\"bh_dot\"", searchFrom);
                if (dotStart == std::string::npos) {
                    break;
                }
                size_t tagStart = animationSvg.rfind("<circle", dotStart);
                auto dotAttributes = bh_svg_attributes(animationSvg.substr(tagStart, animationSvg.find('>', dotStart) - tagStart + 1));
                size_t close = animationSvg.find("</circle>", dotStart);
                for (const auto& text : bh_svg_tags(animationSvg.substr(dotStart, close - dotStart), "animate")) {
                    auto attributes = bh_svg_attributes(text);
                    if (attributes["attributeName"] == "cy") {
                        bhDotY[dotAttributes["data-source"]] = splitNumbers(attributes["values"]);
                    }
                }
                searchFrom = close;
            }
        }
        for (const auto& plotLoop : plot.loops) {
            std::string source(magic_enum::enum_name(plotLoop.source));
            INFO(source);
            auto dot = std::find_if(waveformDots.begin(), waveformDots.end(), [&](const BhSvgElement& element) { return element.attributes.at("data-signal") == source; });
            REQUIRE(dot != waveformDots.end());
            auto fluxDensities = splitNumbers(dot->attributes.at("data-values"));
            const auto& y = bhDotY[source];
            REQUIRE(y.size() == fluxDensities.size());
            size_t lowest = std::min_element(fluxDensities.begin(), fluxDensities.end()) - fluxDensities.begin();
            size_t highest = std::max_element(fluxDensities.begin(), fluxDensities.end()) - fluxDensities.begin();
            REQUIRE(fluxDensities[highest] > fluxDensities[lowest]);
            double slope = (y[highest] - y[lowest]) / (fluxDensities[highest] - fluxDensities[lowest]);
            for (size_t frame = 0; frame < y.size(); ++frame) {
                // The B-H plot writes cy with six significant digits.
                CHECK_THAT(y[frame], Catch::Matchers::WithinAbs(y[lowest] + slope * (fluxDensities[frame] - fluxDensities[lowest]), 0.01));
            }
        }
    }

    // The core's B-H loop (B = flux / Ae, the loop MKF prices) and those of the wound column's and the corners' most loaded
    // cells of the flux density map, for a DC-biased gapped inductor: every loop centred at its own B_dc.
    TEST_CASE("Test_Painter_BH_Loop_Biased_Inductor", "[support][painter][bh-loop-painter][smoke-test]") {
        settings.reset();
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 4, 0.5, 5);
        auto magnetic = OpenMagneticsTesting::get_quick_magnetic("E 42/21/20", OpenMagneticsTesting::get_ground_gap(0.001), {20}, 1, "N87");
        auto operatingPoint = inputs.get_operating_point(0);
        auto plot = Painter::calculate_bh_loop_plot(magnetic, operatingPoint);
        REQUIRE(plot.loops.size() == 2);
        CHECK(plot.loops[0].source == BhLoopSource::CORE);
        CHECK(plot.loops[1].source == BhLoopSource::CORNER_CELL);
        CHECK(plot.temperature == 25);
        CHECK(plot.frequency == 100000);

        // The core's loop is get_dynamic_bh_loop's for the magnetic, as it is.
        CoreLossesRoshenModel roshen;
        auto coreLoop = roshen.get_dynamic_bh_loop(magnetic, operatingPoint, 25);
        CHECK(plot.loops[0].loop.totalVolumetricLosses == coreLoop.totalVolumetricLosses);
        CHECK(plot.loops[0].loop.magneticFluxDensity == coreLoop.magneticFluxDensity);
        CHECK(plot.loops[0].loop.magneticFieldStrength == coreLoop.magneticFieldStrength);

        // Each cell's loop is centred at the centre of that cell's own B(t) in the map, which is biased.
        auto waveform = CoreMagneticFluxDensity::calculate_waveform(magnetic, operatingPoint);
        for (size_t loopIndex = 1; loopIndex < plot.loops.size(); ++loopIndex) {
            const auto& plotLoop = plot.loops[loopIndex];
            REQUIRE(plotLoop.cellIndex);
            size_t cell = plotLoop.cellIndex.value();
            double minimum = std::numeric_limits<double>::max(), maximum = std::numeric_limits<double>::lowest();
            for (const auto& sample : waveform.fluxDensities) {
                minimum = std::min(minimum, sample[cell]);
                maximum = std::max(maximum, sample[cell]);
            }
            INFO(plotLoop.region << ": B from " << minimum << " to " << maximum << " T");
            CHECK(minimum > 0);
            CHECK_THAT(plotLoop.loop.magneticFluxDensityDcBias, Catch::Matchers::WithinRel((maximum + minimum) / 2, 1e-12));
            CHECK(plotLoop.loop.magneticFieldStrengthDcBias > 0);
            CHECK(plotLoop.loop.hysteresisDcBiasFactor > 1);
            CHECK(waveform.cells[cell].role == CoreFluxDensityRegionRole::CORNER);
        }
        // The core's loop centred at its own B_dc, the centre of B = flux / Ae.
        const auto& core = plot.loops[0].loop;
        double minimum = *std::min_element(core.magneticFluxDensity.begin(), core.magneticFluxDensity.end());
        double maximum = *std::max_element(core.magneticFluxDensity.begin(), core.magneticFluxDensity.end());
        CHECK(minimum > 0);
        CHECK_THAT(core.magneticFluxDensityDcBias, Catch::Matchers::WithinRel((maximum + minimum) / 2, 1e-12));
        // The corner crowds the flux at the window's corner: its most loaded cell peaks above the core's B = flux / Ae.
        CHECK(std::abs(plot.loops[1].loop.magneticFluxDensity[plot.loops[1].peakIndex]) >
              std::abs(plot.loops[0].loop.magneticFluxDensity[plot.loops[0].peakIndex]));
        // The current-driven inductor's B follows its current: the frame of the largest current is that of the largest B.
        REQUIRE(plot.current.size() == plot.currentTime.size());
        {
            Painter waveformPainter(outputFilePath / "Test_Painter_BH_Loop_Biased_Inductor_Waveform.svg");
            waveformPainter.paint_bh_waveform_animation(plot);
            auto dots = bh_svg_elements(waveformPainter.export_svg(), "circle", "bh_waveform_dot");
            auto valuesOf = [&](const std::string& signal) {
                auto dot = std::find_if(dots.begin(), dots.end(), [&](const BhSvgElement& element) { return element.attributes.at("data-signal") == signal; });
                REQUIRE(dot != dots.end());
                std::vector<double> numbers;
                std::stringstream stream(dot->attributes.at("data-values"));
                std::string item;
                while (std::getline(stream, item, ';')) {
                    numbers.push_back(std::stod(item));
                }
                return numbers;
            };
            auto current = valuesOf("CURRENT");
            auto fluxDensity = valuesOf("CORE");
            REQUIRE(current.size() == fluxDensity.size());
            CHECK(std::max_element(current.begin(), current.end()) - current.begin() ==
                  std::max_element(fluxDensity.begin(), fluxDensity.end()) - fluxDensity.begin());
            CHECK(std::min_element(current.begin(), current.end()) - current.begin() ==
                  std::min_element(fluxDensity.begin(), fluxDensity.end()) - fluxDensity.begin());
        }

        paint_and_check_bh_loop_plot(plot, "Biased_Inductor", magnetic, operatingPoint);
        Painter painter(outputFilePath / "Test_Painter_BH_Loop_Biased_Inductor.svg");
        painter.paint_bh_loop(plot);
        auto svg = painter.export_svg();
        auto dcPoints = bh_svg_elements(svg, "path", "bh_dc_point");
        REQUIRE(dcPoints.size() == plot.loops.size());
        for (const auto& plotLoop : plot.loops) {
            std::string source(magic_enum::enum_name(plotLoop.source));
            auto dcPoint = std::find_if(dcPoints.begin(), dcPoints.end(), [&](const BhSvgElement& element) { return element.source == source; });
            REQUIRE(dcPoint != dcPoints.end());
            CHECK_THAT(std::stod(dcPoint->attributes["data-flux-density"]), Catch::Matchers::WithinRel(plotLoop.loop.magneticFluxDensityDcBias, 1e-12));
            CHECK_THAT(std::stod(dcPoint->attributes["data-field-strength"]), Catch::Matchers::WithinRel(plotLoop.loop.magneticFieldStrengthDcBias, 1e-12));
        }
        settings.reset();
    }

    // An unbiased ferrite transformer (no DC point drawn) and a toroid, which has no corner: the core's loop only.
    TEST_CASE("Test_Painter_BH_Loop_Unbiased_Transformer_And_Toroid", "[support][painter][bh-loop-painter]") {
        settings.reset();
        {
            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 1e-3, 25, WaveformLabel::RECTANGULAR, 200, 0.5, 0, {2});
            auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 34/17/11", OpenMagneticsTesting::get_residual_gap(), {24, 12}, 1, "N87");
            auto operatingPoint = inputs.get_operating_point(0);
            auto plot = Painter::calculate_bh_loop_plot(magnetic, operatingPoint);
            REQUIRE(plot.loops.size() == 2);
            for (const auto& plotLoop : plot.loops) {
                CHECK(plotLoop.loop.magneticFluxDensityDcBias == 0);
                CHECK(plotLoop.loop.hysteresisDcBiasFactor == 1);
            }
            paint_and_check_bh_loop_plot(plot, "Unbiased_Transformer", magnetic, operatingPoint);
            Painter painter(outputFilePath / "Test_Painter_BH_Loop_Unbiased_Transformer.svg");
            painter.paint_bh_loop(plot);
            CHECK(bh_svg_elements(painter.export_svg(), "path", "bh_dc_point").empty());
        }
        {
            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 0.5, 0.5, 0);
            auto magnetic = OpenMagneticsTesting::get_quick_magnetic("T 40/24/16", json::parse("[]"), {20}, 1, "N87");
            auto operatingPoint = inputs.get_operating_point(0);
            auto plot = Painter::calculate_bh_loop_plot(magnetic, operatingPoint);
            REQUIRE(plot.loops.size() == 1);
            CHECK(plot.loops[0].source == BhLoopSource::CORE);
            paint_and_check_bh_loop_plot(plot, "Toroid", magnetic, operatingPoint);
        }
        settings.reset();
    }
}  // namespace
