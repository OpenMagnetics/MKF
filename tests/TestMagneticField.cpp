#include <source_location>
#include "support/Painter.h"
#include "physical_models/MagneticField.h"
#include "physical_models/AxisymmetricWindow.h"
#include "physical_models/Reluctance.h"
#include "constructive_models/Bobbin.h"
#include "support/CoilMesher.h"
#include "physical_models/WindingLosses.h"
#include "constructive_models/Mas.h"
#include "json.hpp"
#include "TestingUtils.h"
#include "Models.h"
#include "support/HierarchicalMatrix.h"
#include "support/Exceptions.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <fstream>
#include <map>
#include <string>
#include <cmath>
#include <complex>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

using namespace MAS;
using namespace OpenMagnetics;

namespace { 
    double maximumError = 0.05;
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    bool plot = false;

    std::vector<int64_t> numberTurns = {1};
    std::vector<int64_t> numberParallels = {1};
    std::vector<double> turnsRatios = {};
    uint8_t interleavingLevel = 1;
    int64_t numberStacks = 1;
    double voltagePeakToPeak = 2000;
    double frequency = 125000;
    std::string coreShape = "PQ 26/25";
    std::string coreMaterial = "3C97";
    auto gapping = OpenMagneticsTesting::get_ground_gap(0.001);
    WindingOrientation sectionOrientation = WindingOrientation::OVERLAPPING;
    WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
    CoilAlignment sectionsAlignment = CoilAlignment::INNER_OR_TOP;
    CoilAlignment turnsAlignment = CoilAlignment::CENTERED;

    OpenMagnetics::Coil coil;
    Core core;
    OpenMagnetics::Inputs inputs;


    void setup() {
        coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment);
        core = OpenMagneticsTesting::get_quick_core(coreShape, gapping, numberStacks, coreMaterial);
        inputs = OpenMagnetics::Inputs::create_quick_operating_point(frequency, 0.001, 25, WaveformLabel::TRIANGULAR, voltagePeakToPeak, 0.5, 0, turnsRatios);
        coil.delimit_and_compact();
    }


    TEST_CASE("Test_Magnetic_Field_One_Turn_Round", "[physical-model][magnetic-field]") {

        numberTurns = {1};
        numberParallels = {1};
        turnsRatios = {};
        interleavingLevel = 1;
        numberStacks = 1;
        voltagePeakToPeak = 2000;
        frequency = 125000;
        setup();
        auto turn = coil.get_turns_description().value()[0];

        std::vector<FieldPoint> points;
        FieldPoint fieldPoint;
        double maximumWidth = coil.resolve_wire(0).get_maximum_outer_width();
        double maximumHeight = coil.resolve_wire(0).get_maximum_outer_height();
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] - (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1]});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] + (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1]});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0], turn.get_coordinates()[1] - (maximumHeight / 2) * 1.0001});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0], turn.get_coordinates()[1] + (maximumHeight / 2) * 1.0001});
        points.push_back(fieldPoint);
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON);
        settings.set_magnetic_field_mirroring_dimension(0);
        settings.set_magnetic_field_include_fringing(false);
        auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField);
        auto field = windingWindowMagneticStrengthFieldOutput.get_field_per_frequency()[0];

        double harmonicAmplitude = inputs.get_operating_point(0).get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
        double expectedValue = harmonicAmplitude / (2 * M_PI * maximumWidth / 2);

        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(field.get_data()[0].get_imaginary(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[0].get_real(), Catch::Matchers::WithinAbs(-field.get_data()[1].get_real(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[0].get_imaginary(), Catch::Matchers::WithinAbs(-field.get_data()[1].get_imaginary(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[0].get_real(), Catch::Matchers::WithinAbs(-field.get_data()[2].get_imaginary(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[0].get_imaginary(), Catch::Matchers::WithinAbs(-field.get_data()[2].get_real(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[0].get_real(), Catch::Matchers::WithinAbs(field.get_data()[3].get_imaginary(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[0].get_imaginary(), Catch::Matchers::WithinAbs(field.get_data()[3].get_real(), expectedValue * maximumError));
        if (plot) {

            settings.set_painter_mode(PainterModes::QUIVER);

            settings.set_magnetic_field_number_points_x(50);
            settings.set_magnetic_field_number_points_y(50);

            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Magnetic_Field_One_Turn_Round.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            painter.paint_core(magnetic);
            // painter.paint_coil_sections(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();
        }

 
        settings.reset();
    }

    TEST_CASE("Test_Magnetic_Field_Two_Turns_Round_Same_Current", "[physical-model][magnetic-field]") {
        numberTurns = {2};
        numberParallels = {1};
        turnsRatios = {};
        interleavingLevel = 2;

        sectionsAlignment = CoilAlignment::SPREAD;
        turnsAlignment = CoilAlignment::CENTERED;
        setup();

        auto turn_0 = coil.get_turns_description().value()[0];
        auto turn_1 = coil.get_turns_description().value()[1];

        std::vector<FieldPoint> points;
        FieldPoint fieldPoint;
        fieldPoint.set_point(std::vector<double>{(turn_0.get_coordinates()[0] + turn_1.get_coordinates()[0]) / 2, turn_0.get_coordinates()[1]});
        points.push_back(fieldPoint);
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON);
        // MagneticField magneticField(MagneticFieldStrengthModels::LAMMERANER);
        settings.set_magnetic_field_include_fringing(false);
        auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField);
        auto field = windingWindowMagneticStrengthFieldOutput.get_field_per_frequency()[0];

        double expectedValue = 0;

        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(field.get_data()[0].get_real(), maximumError));

        settings.reset();
    }

    TEST_CASE("Test_Magnetic_Field_Two_Turns_Round_Opposite_Current", "[physical-model][magnetic-field]") {
        numberTurns = {1, 1};
        numberParallels = {1, 1};
        turnsRatios = {1};
        interleavingLevel = 1;

        sectionsAlignment = CoilAlignment::SPREAD;
        turnsAlignment = CoilAlignment::CENTERED;
        setup();

        auto turn_0 = coil.get_turns_description().value()[0];
        auto turn_1 = coil.get_turns_description().value()[1];

        std::vector<FieldPoint> points;
        FieldPoint fieldPoint;
        fieldPoint.set_point(std::vector<double>{(turn_0.get_coordinates()[0] + turn_1.get_coordinates()[0]) / 2, turn_0.get_coordinates()[1]});
        points.push_back(fieldPoint);
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON);
        settings.set_magnetic_field_mirroring_dimension(0);
        settings.set_magnetic_field_include_fringing(false);
        auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField);
        auto field = windingWindowMagneticStrengthFieldOutput.get_field_per_frequency()[0];

        double harmonicAmplitude = inputs.get_operating_point(0).get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
        double distanceCenterPoint = fieldPoint.get_point()[0] - turn_0.get_coordinates()[0];
        double expectedValue = -2 * harmonicAmplitude / (2 * M_PI * distanceCenterPoint);
        REQUIRE((expectedValue - field.get_data()[0].get_imaginary()) / expectedValue < maximumError);
        settings.reset();
    }

    TEST_CASE("Test_Magnetic_Field_Two_Turns_Round_Opposite_Current_Lammeraner", "[physical-model][magnetic-field]") {
        numberTurns = {1, 1};
        numberParallels = {1, 1};
        turnsRatios = {1};
        interleavingLevel = 1;

        sectionsAlignment = CoilAlignment::SPREAD;
        turnsAlignment = CoilAlignment::CENTERED;
        setup();

        auto turn_0 = coil.get_turns_description().value()[0];
        auto turn_1 = coil.get_turns_description().value()[1];

        std::vector<FieldPoint> points;
        FieldPoint fieldPoint;
        fieldPoint.set_point(std::vector<double>{(turn_0.get_coordinates()[0] + turn_1.get_coordinates()[0]) / 2, turn_0.get_coordinates()[1]});
        points.push_back(fieldPoint);
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);


        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        MagneticField magneticField(MagneticFieldStrengthModels::LAMMERANER);
        // Disable core-wall image currents so the test checks the free-space two-wire field against
        // the closed-form -2*I/(2*pi*d), exactly like the Binns-Lawrenson sibling above. Without this
        // the default mirroring adds image contributions (~1.1x) and the closed form no longer applies.
        settings.set_magnetic_field_mirroring_dimension(0);
        settings.set_magnetic_field_include_fringing(false);
        auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField);
        auto field = windingWindowMagneticStrengthFieldOutput.get_field_per_frequency()[0];

        double harmonicAmplitude = inputs.get_operating_point(0).get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
        double distanceCenterPoint = fieldPoint.get_point()[0] - turn_0.get_coordinates()[0];
        double expectedValue = -2 * harmonicAmplitude / (2 * M_PI * distanceCenterPoint);

        // July 2026: after the Lammeraner atan2(dy,dx) fix the field is correctly AZIMUTHAL — for two
        // horizontally-separated turns probed on their shared axis it lands in the imaginary (Y)
        // component, like the Binns-Lawrenson sibling above. The old swapped atan2 rotated it 90 deg
        // into the real (X) component, which this test used to check.
        REQUIRE((expectedValue - field.get_data()[0].get_imaginary()) / expectedValue < maximumError);
        settings.reset();
    }

    TEST_CASE("Test_Magnetic_Image_Method", "[physical-model][magnetic-field]") {
        gapping = OpenMagneticsTesting::get_residual_gap();
        coreShape = "P 9/5";
        std::vector<int64_t> numberTurns = {1};
        std::vector<int64_t> numberParallels = {1};
        std::vector<double> turnsRatios = {};
        setup();

        WindingWindowElement windingWindow = core.get_processed_description().value().get_winding_windows()[0];

        double coreColumnHeight = core.get_columns()[0].get_height();

        auto turn_0 = coil.get_turns_description().value()[0];
        std::vector<FieldPoint> points;
        FieldPoint fieldPoint;
        fieldPoint.set_point(std::vector<double>{turn_0.get_coordinates()[0], coreColumnHeight / 2});
        points.push_back(fieldPoint);
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);


        OpenMagnetics::Wire wire = find_wire_by_name("Round 0.475 - Grade 1");
        auto wires = std::vector<OpenMagnetics::Wire>({wire});
        coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);
        coil.delimit_and_compact();
        auto turn = coil.get_turns_description().value()[0];

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON);
        settings.set_magnetic_field_mirroring_dimension(1);
        settings.set_magnetic_field_include_fringing(false);
        auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField);
        auto field = windingWindowMagneticStrengthFieldOutput.get_field_per_frequency()[0];
 
        auto outFile = outputFilePath;
        outFile.append("Test_Magnetic_Image_Method.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        settings.set_painter_mode(PainterModes::QUIVER);
        settings.set_painter_logarithmic_scale(false);
        settings.set_painter_mirroring_dimension(1);
        settings.set_painter_include_fringing(false);
        settings.set_painter_maximum_value_colorbar(std::nullopt);
        settings.set_painter_minimum_value_colorbar(std::nullopt);
        painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
        REQUIRE(field.get_data().size() == 1);
        settings.reset();
    }


    TEST_CASE("Test_Magnetic_Field_One_Turn_Rectangular", "[physical-model][magnetic-field]") {
        numberTurns = {1};
        numberParallels = {1};
        turnsRatios = {};
        interleavingLevel = 1;
        numberStacks = 1;
        voltagePeakToPeak = 2000;
        frequency = 125000;
        coreShape = "PQ 26/25";
        coreMaterial = "3C97";
        gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        sectionOrientation = WindingOrientation::OVERLAPPING;
        layersOrientation = WindingOrientation::OVERLAPPING;
        sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        turnsAlignment = CoilAlignment::CENTERED;
        setup();


        std::vector<OpenMagnetics::Wire> wires;
        OpenMagnetics::Wire wire;
        wire.set_nominal_value_conducting_width(0.0028);
        wire.set_nominal_value_conducting_height(0.00076);
        wire.set_nominal_value_outer_height(0.0007676);
        wire.set_nominal_value_outer_width(0.002838);
        wire.set_number_conductors(1);
        wire.set_material("copper");
        wire.set_type(WireType::RECTANGULAR);
        wires.push_back(wire);
        coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);

        coil.delimit_and_compact();

        auto turn = coil.get_turns_description().value()[0];

        std::vector<FieldPoint> points;
        FieldPoint fieldPoint;
        double maximumWidth = coil.resolve_wire(0).get_maximum_outer_width();
        double maximumHeight = coil.resolve_wire(0).get_maximum_outer_height();
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] - (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1]});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] + (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1]});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0], turn.get_coordinates()[1] - (maximumHeight / 2) * 1.0001});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0], turn.get_coordinates()[1] + (maximumHeight / 2) * 1.0001});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] + (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1] + 0.00001});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] + (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1] - 0.00001});
        points.push_back(fieldPoint);
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON);
        settings.set_magnetic_field_include_fringing(false);
        auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField);
        auto field = windingWindowMagneticStrengthFieldOutput.get_field_per_frequency()[0];

        double harmonicAmplitude = inputs.get_operating_point(0).get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
        double expectedValue = harmonicAmplitude / (2 * M_PI * maximumWidth / 2);

        REQUIRE_THAT(field.get_data()[4].get_real(), Catch::Matchers::WithinAbs(-field.get_data()[5].get_real(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[4].get_imaginary(), Catch::Matchers::WithinAbs(field.get_data()[5].get_imaginary(), expectedValue * maximumError));
        if (plot) {
            auto outFile = outputFilePath;
            outFile.append("Test_Magnetic_Field_One_Turn_Rectangular.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            settings.set_painter_mode(PainterModes::QUIVER);
            settings.set_painter_logarithmic_scale(false);
            settings.set_painter_mirroring_dimension(0);
            settings.set_painter_include_fringing(false);
            settings.set_painter_maximum_value_colorbar(std::nullopt);
            settings.set_painter_minimum_value_colorbar(std::nullopt);
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            // painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();
            settings.reset();
        }
    }


    TEST_CASE("Test_Magnetic_Field_One_Turn_Foil", "[physical-model][magnetic-field]") {
        numberTurns = {1};
        numberParallels = {1};
        turnsRatios = {};
        interleavingLevel = 1;
        numberStacks = 1;
        voltagePeakToPeak = 2000;
        frequency = 125000;
        coreShape = "PQ 26/25";
        coreMaterial = "3C97";
        gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        sectionOrientation = WindingOrientation::OVERLAPPING;
        layersOrientation = WindingOrientation::OVERLAPPING;
        sectionsAlignment = CoilAlignment::INNER_OR_TOP;
        turnsAlignment = CoilAlignment::CENTERED;
        setup();


        std::vector<OpenMagnetics::Wire> wires;
        OpenMagnetics::Wire wire;
        wire.set_nominal_value_conducting_width(0.00001);
        wire.set_nominal_value_conducting_height(0.0076);
        wire.set_nominal_value_outer_height(0.007676);
        wire.set_nominal_value_outer_width(0.00001);
        wire.set_number_conductors(1);
        wire.set_material("copper");
        wire.set_type(WireType::FOIL);
        wires.push_back(wire);
        coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation, turnsAlignment, sectionsAlignment, wires);

        coil.delimit_and_compact();

        auto turn = coil.get_turns_description().value()[0];

        std::vector<FieldPoint> points;
        FieldPoint fieldPoint;
        double maximumWidth = coil.resolve_wire(0).get_maximum_outer_width();
        double maximumHeight = coil.resolve_wire(0).get_maximum_outer_height();
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] - (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1]});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] + (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1]});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0], turn.get_coordinates()[1] - (maximumHeight / 2) * 1.0001});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0], turn.get_coordinates()[1] + (maximumHeight / 2) * 1.0001});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] + (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1] + 0.00001});
        points.push_back(fieldPoint);
        fieldPoint.set_point(std::vector<double>{turn.get_coordinates()[0] + (maximumWidth / 2) * 1.0001, turn.get_coordinates()[1] - 0.00001});
        points.push_back(fieldPoint);
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON);
        settings.set_magnetic_field_include_fringing(false);
        auto windingWindowMagneticStrengthFieldOutput = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField);
        auto field = windingWindowMagneticStrengthFieldOutput.get_field_per_frequency()[0];

        double harmonicAmplitude = inputs.get_operating_point(0).get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
        double expectedValue = harmonicAmplitude / (2 * M_PI * maximumWidth / 2);

        REQUIRE_THAT(field.get_data()[4].get_real(), Catch::Matchers::WithinAbs(-field.get_data()[5].get_real(), expectedValue * maximumError));
        REQUIRE_THAT(field.get_data()[4].get_imaginary(), Catch::Matchers::WithinAbs(field.get_data()[5].get_imaginary(), expectedValue * maximumError));
        settings.reset();
        if (plot) {
            auto outFile = outputFilePath;
            outFile.append("Test_Magnetic_Field_One_Turn_Foil.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            settings.set_painter_mode(PainterModes::QUIVER);
            settings.set_painter_logarithmic_scale(false);
            settings.set_painter_mirroring_dimension(0);
            settings.set_painter_include_fringing(false);
            settings.set_painter_maximum_value_colorbar(std::nullopt);
            settings.set_painter_minimum_value_colorbar(std::nullopt);
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            // painter.paint_bobbin(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();
            settings.reset();
        }
    }

    // ABT #1463: foil on a round post. The neutral window of a gapped PQ is a solid of revolution (AxisymmetricWindow),
    // and each foil turn is a strip that screens the field crossing it -- the wall correction too, split by the wall it
    // answers. At 10 Hz a foil barely screens (W t / (pi delta^2) ~ 1e-4), so it must read the field of the same turns
    // as rectangles (no strips); at 1 MHz the field between two foils is the screened one, and differs.
    TEST_CASE("Test_Magnetic_Field_Foil_Screening_On_A_Round_Post", "[physical-model][magnetic-field][axisymmetric]" "[smoke-test]") {
        auto fieldBetweenFoils = [&](WireType wireType, double testFrequency) {
            numberTurns = {3};
            numberParallels = {1};
            turnsRatios = {};
            interleavingLevel = 1;
            numberStacks = 1;
            voltagePeakToPeak = 2000;
            frequency = testFrequency;
            coreShape = "PQ 26/25";
            coreMaterial = "3C97";
            gapping = OpenMagneticsTesting::get_ground_gap(0.001);
            sectionOrientation = WindingOrientation::OVERLAPPING;
            layersOrientation = WindingOrientation::OVERLAPPING;
            sectionsAlignment = CoilAlignment::INNER_OR_TOP;
            turnsAlignment = CoilAlignment::CENTERED;
            setup();
            std::vector<OpenMagnetics::Wire> wires;
            OpenMagnetics::Wire wire;
            wire.set_nominal_value_conducting_width(0.0001);
            wire.set_nominal_value_conducting_height(0.0076);
            wire.set_nominal_value_outer_height(0.0076);
            // The coil lays a foil turn out 0.125 mm wide (its interlayer insulation); the rectangles take that outer
            // width so that both sets of turns sit at the same place with the same copper.
            wire.set_nominal_value_outer_width(wireType == WireType::FOIL ? 0.0001 : 0.000125);
            wire.set_number_conductors(1);
            wire.set_material("copper");
            wire.set_type(wireType);
            wires.push_back(wire);
            coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, coreShape, interleavingLevel, sectionOrientation, layersOrientation,
                                                        turnsAlignment, sectionsAlignment, wires);
            coil.delimit_and_compact();
            const auto turns = coil.get_turns_description().value();
            REQUIRE(turns.size() == 3);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            REQUIRE(AxisymmetricWindow::applies(magnetic.get_core(), magnetic.get_coil()));

            // Midway between the first two foils, and beyond the last one, at the foils' mid-height.
            std::vector<FieldPoint> points;
            FieldPoint point;
            point.set_point(std::vector<double>{0.5 * (turns[0].get_coordinates()[0] + turns[1].get_coordinates()[0]), turns[0].get_coordinates()[1]});
            points.push_back(point);
            point.set_point(std::vector<double>{turns[2].get_coordinates()[0] + 0.3e-3, turns[2].get_coordinates()[1]});
            points.push_back(point);
            Field inducedField;
            inducedField.set_data(points);
            inducedField.set_frequency(frequency);
            settings.reset();
            MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
            auto field = magneticField.calculate_magnetic_field_strength_field(inputs.get_operating_point(0), magnetic, inducedField).get_field_per_frequency()[0];
            REQUIRE(field.get_data().size() == 2);
            std::vector<std::complex<double>> values;
            for (const auto& datum : field.get_data()) {
                values.push_back({datum.get_real(), datum.get_imaginary()});
            }
            return values;
        };

        for (double testFrequency : {10.0, 1e6}) {
            std::vector<std::complex<double>> foil;
            REQUIRE_NOTHROW(foil = fieldBetweenFoils(WireType::FOIL, testFrequency));
            auto rectangular = fieldBetweenFoils(WireType::RECTANGULAR, testFrequency);
            for (size_t index = 0; index < foil.size(); ++index) {
                INFO("f = " << testFrequency << " Hz, point " << index << ": foil " << foil[index] << ", rectangles " << rectangular[index]);
                REQUIRE(std::abs(rectangular[index]) > 0);
                const double difference = std::abs(foil[index] - rectangular[index]) / std::abs(rectangular[index]);
                if (testFrequency < 100) {
                    CHECK(difference < 1e-3);
                }
                else if (index == 0) {
                    CHECK(difference > 0.05);
                }
            }
        }
        settings.reset();
    }


    // ABT #376: DOWELL's field model. It was declared in MagneticFieldStrengthModels but the
    // factory had no branch for it, so selecting it threw MODEL_NOT_AVAILABLE — and the
    // model-comparison sweeps that named it failed by the thousand.
    //
    // What defines Dowell is the MMF STAIRCASE: layers are assumed to span the winding breadth b,
    // so the field is parallel to them and set only by the ampere-turns enclosed — H = MMF / b,
    // with no distance dependence at all. These assertions pin exactly that, because it is what
    // separates his model from the 2D ones next to it.
    TEST_CASE("Test_Magnetic_Field_Dowell_Staircase", "[physical-model][magnetic-field][dowell]" "[smoke-test]") {
        settings.reset();
        auto model = MagneticField::factory(MagneticFieldStrengthModels::DOWELL);
        REQUIRE(model != nullptr);

        double windingBreadth = 0.02;
        model->_windingWindowBreadth = windingBreadth;

        double current = 3.0;
        FieldPoint inducingFieldPoint;
        inducingFieldPoint.set_point({0.010, 0.0});
        inducingFieldPoint.set_value(current);

        auto fieldAt = [&](double radialPosition, double axialPosition) {
            FieldPoint inducedFieldPoint;
            inducedFieldPoint.set_point({radialPosition, axialPosition});
            return model->get_magnetic_field_strength_between_two_points(inducingFieldPoint, inducedFieldPoint);
        };

        // One conductor is one step of height I/b, felt only OUTSIDE it.
        double expectedStep = current / windingBreadth;
        CHECK_THAT(fieldAt(0.012, 0.0).get_imaginary(), Catch::Matchers::WithinRel(expectedStep, 1e-9));
        CHECK(fieldAt(0.008, 0.0).get_imaginary() == 0);
        // On the conductor itself, half the step — Dowell's treatment of the layer carrying it.
        CHECK_THAT(fieldAt(0.010, 0.0).get_imaginary(), Catch::Matchers::WithinRel(expectedStep / 2, 1e-9));

        // The field is PARALLEL to the layers: no radial component anywhere.
        CHECK(fieldAt(0.012, 0.0).get_real() == 0);
        CHECK(fieldAt(0.030, 0.005).get_real() == 0);

        // NO distance dependence — the property that makes this a 1D model. Doubling the
        // separation, or moving along the layer, leaves the step untouched (a 2D model would
        // fall off with distance; that difference is the point of offering both).
        CHECK_THAT(fieldAt(0.014, 0.0).get_imaginary(), Catch::Matchers::WithinRel(expectedStep, 1e-9));
        CHECK_THAT(fieldAt(0.012, 0.009).get_imaginary(), Catch::Matchers::WithinRel(expectedStep, 1e-9));

        // Staircase: N conductors enclosed give N steps, i.e. the enclosed ampere-turns over b.
        double accumulatedField = 0;
        size_t numberEnclosedTurns = 5;
        for (size_t turnIndex = 0; turnIndex < numberEnclosedTurns; ++turnIndex) {
            FieldPoint turnFieldPoint;
            turnFieldPoint.set_point({0.006 + 0.001 * double(turnIndex), 0.0});
            turnFieldPoint.set_value(current);
            FieldPoint inducedFieldPoint;
            inducedFieldPoint.set_point({0.015, 0.0});
            accumulatedField += model->get_magnetic_field_strength_between_two_points(turnFieldPoint, inducedFieldPoint).get_imaginary();
        }
        CHECK_THAT(accumulatedField,
                   Catch::Matchers::WithinRel(double(numberEnclosedTurns) * current / windingBreadth, 1e-9));

        // Without a breadth there is no Dowell field, and the model says so rather than guessing.
        auto modelWithoutBreadth = MagneticField::factory(MagneticFieldStrengthModels::DOWELL);
        FieldPoint anyInducedPoint;
        anyInducedPoint.set_point({0.012, 0.0});
        CHECK_THROWS(modelWithoutBreadth->get_magnetic_field_strength_between_two_points(inducingFieldPoint, anyInducedPoint));
        settings.reset();
    }

    // ABT #1304: the closed-form wall-sheet kernel against the thing it integrates -- 20000 Binns-Lawrenson filaments
    // along the same segment -- beside the sheet, beyond its ends, off its line, and 1 um from it.
    TEST_CASE("Test_Magnetic_Field_Mmf_Boundary_Sheet_Kernel_Matches_Filaments", "[physical-model][magnetic-field][mmf-boundary]") {
        const double length = 1e-3;
        WindowWallSheet sheet{{0.0, 0.0}, {0.0, length}, 1.0};
        const size_t numberFilaments = 20000;
        MagneticFieldStrengthBinnsLawrensonModel filamentModel;
        std::vector<std::vector<double>> probes = {{0.3e-3, 0.5e-3}, {-0.05e-3, 0.2e-3}, {0.2e-3, 1.5e-3},
                                                   {1e-6, 0.5e-3}, {-1e-6, 0.5e-3}, {0.0, 1.3e-3}, {2e-3, -1e-3}};
        for (auto& probe : probes) {
            double filamentX = 0;
            double filamentY = 0;
            FieldPoint induced;
            induced.set_point(probe);
            for (size_t index = 0; index < numberFilaments; ++index) {
                FieldPoint filament;
                filament.set_point({0.0, (index + 0.5) * length / numberFilaments});
                filament.set_value(1.0 / numberFilaments);
                auto [fieldX, fieldY] = filamentModel.get_magnetic_field_strength_components_between_two_points(filament, induced);
                filamentX += fieldX;
                filamentY += fieldY;
            }
            auto [sheetX, sheetY] = MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(sheet, 1.0, probe[0], probe[1]);
            double scale = hypot(filamentX, filamentY);
            CHECK_THAT(sheetX, Catch::Matchers::WithinAbs(filamentX, 1e-3 * scale));
            CHECK_THAT(sheetY, Catch::Matchers::WithinAbs(filamentY, 1e-3 * scale));
        }
        // Across the sheet the tangential field jumps by the sheet density I / L, as a current sheet must.
        auto [insideX, insideY] = MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(sheet, 1.0, 1e-9, 0.5e-3);
        auto [outsideX, outsideY] = MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(sheet, 1.0, -1e-9, 0.5e-3);
        CHECK_THAT(std::abs(insideY - outsideY), Catch::Matchers::WithinRel(1.0 / length, 1e-5));
    }

    // ABT #1304: a mu -> inf wall with a ferrite MMF drop along it has tangential H equal to that drop's density. The
    // MMF_BOUNDARY puts exactly that on each wall; the historical lattice (net current, no MMF return) cannot, and
    // this test fails with the ROSHEN fringing model in its place. Checked on the column and lateral walls, away from the gap.
    TEST_CASE("Test_Magnetic_Field_Mmf_Boundary_Honours_The_Core_Walls", "[physical-model][magnetic-field][mmf-boundary]") {
        numberTurns = {8};
        numberParallels = {1};
        turnsRatios = {};
        interleavingLevel = 1;
        numberStacks = 1;
        voltagePeakToPeak = 2000;
        frequency = 125000;
        setup();
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto operatingPoint = inputs.get_operating_point(0);

        settings.reset();
        settings.set_magnetic_field_mirroring_dimension(1);

        auto processed = core.get_processed_description().value();
        auto window = processed.get_winding_windows()[0];
        const double A = window.get_width().value();
        const double B = window.get_height().value();
        const double x0 = core.get_columns()[core.get_main_column_index()].get_width() / 2;
        const double x1 = x0 + A;

        // The ferrite sheets of the two vertical walls (the originals: full-height, largest image factor).
        auto sheets = CoilMesher::generate_window_wall_sheets(magnetic, operatingPoint);
        double columnSheet = 0;
        double lateralSheet = 0;
        for (auto& sheet : sheets) {
            bool fullHeight = std::abs(sheet.start[1] + B / 2) < 1e-12 && std::abs(sheet.end[1] - B / 2) < 1e-12;
            if (fullHeight && sheet.start[0] == x0 && sheet.end[0] == x0 && std::abs(sheet.current) > std::abs(columnSheet)) {
                columnSheet = sheet.current;
            }
            if (fullHeight && sheet.start[0] == x1 && sheet.end[0] == x1 && std::abs(sheet.current) > std::abs(lateralSheet)) {
                lateralSheet = sheet.current;
            }
        }
        REQUIRE(columnSheet != 0);
        REQUIRE(lateralSheet != 0);

        double harmonicAmplitude = operatingPoint.get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
        const double ampereTurns = harmonicAmplitude * numberTurns[0];
        const double windowFieldScale = ampereTurns / B;

        std::vector<FieldPoint> points;
        for (double fraction : {-0.4, -0.3, 0.3, 0.4}) {   // the 1 mm ground gap sits at y = 0
            FieldPoint point;
            point.set_point({x0 + 1e-6, fraction * B});
            points.push_back(point);
            point.set_point({x1 - 1e-6, fraction * B});
            points.push_back(point);
        }
        Field inducedField;
        inducedField.set_data(points);
        inducedField.set_frequency(frequency);
        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
        auto field = magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic, inducedField).get_field_per_frequency()[0];

        for (size_t index = 0; index < field.get_data().size(); ++index) {
            bool onColumn = index % 2 == 0;
            double expectedTangential = std::abs((onColumn ? columnSheet : lateralSheet) * ampereTurns / B);
            CHECK_THAT(std::abs(field.get_data()[index].get_imaginary()), Catch::Matchers::WithinAbs(expectedTangential, 0.03 * windowFieldScale));
        }
        settings.reset();
    }

    // MMF_BOUNDARY: Ampere round the winding window. Just inside a mu -> inf wall the tangential H is the MMF the wall
    // carries, so the circulation along the column face over a gap's mouth is that gap's MMF and along the rest of the
    // walls the ferrite's. MMF_BOUNDARY counts every gap once: the mouth carries the gap's reluctance share R_gap / R_total
    // of NI (MKF's own reluctance model), the remaining walls the rest, the whole contour NI, and every wall exactly its
    // own sources. (ROSHEN puts Roshen's gap MMF 0.9 H_g g at the mouth ON TOP of a lattice whose walls already carry the
    // whole NI -- a double count. A count-once Roshen variant, mouth = 0.9 H_g g with H_g = NI / (R_total A_e mu0), was
    // tried and dropped: on real gaps 0.9 H_g g exceeds NI -- PQ 26/25 1 mm 1.054 NI, E42 1 mm 1.122 NI -- because
    // H_g = B / mu0 ignores the fringing that lowers the gap's reluctance.) Ground gaps 0.1 mm and 1 mm, and the
    // ungapped core (residual gaps), on PQ 26/25. Also: Roshen's Hx IS the mouth sheet's with its coincident image.
    TEST_CASE("Test_Magnetic_Field_Mmf_Boundary_Counts_Each_Gap_Once", "[physical-model][magnetic-field][mmf-boundary]") {
        for (double groundGap : {1e-4, 1e-3, 0.0}) {
            const bool gapped = groundGap > 0;
            numberTurns = {8};
            numberParallels = {1};
            turnsRatios = {};
            interleavingLevel = 1;
            numberStacks = 1;
            voltagePeakToPeak = 2000;
            frequency = 125000;
            gapping = gapped ? OpenMagneticsTesting::get_ground_gap(groundGap) : OpenMagneticsTesting::get_residual_gap();
            setup();
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            auto operatingPoint = inputs.get_operating_point(0);
            settings.reset();
            settings.set_magnetic_field_mirroring_dimension(1);

            auto processed = core.get_processed_description().value();
            auto window = processed.get_winding_windows()[0];
            const double A = window.get_width().value();
            const double B = window.get_height().value();
            const double x0 = core.get_columns()[core.get_main_column_index()].get_width() / 2;
            const double x1 = x0 + A;
            const double y0 = -B / 2;
            const double y1 = B / 2;

            // The main-column gap and its reluctance share of the MMF, from MKF's reluctance model.
            std::optional<CoreGap> mainGap;
            std::optional<size_t> mainGapIndex;
            auto gappingNow = core.get_functional_description().get_gapping();
            for (size_t gapIndex = 0; gapIndex < gappingNow.size(); ++gapIndex) {
                if (static_cast<size_t>(core.find_closest_column_index_by_coordinates(gappingNow[gapIndex].get_coordinates().value())) == core.get_main_column_index()) {
                    mainGap = gappingNow[gapIndex];
                    mainGapIndex = gapIndex;
                }
            }
            REQUIRE(mainGap);
            auto reluctanceModel = ReluctanceModel::factory();
            auto reluctanceOutput = reluctanceModel->get_core_reluctance(core, operatingPoint);
            const double totalReluctance = reluctanceOutput.get_core_reluctance();
            REQUIRE(reluctanceOutput.get_reluctance_per_gap());
            const double gapMmfPerAmpereTurn = reluctanceOutput.get_reluctance_per_gap().value()[mainGapIndex.value()].get_reluctance() / totalReluctance;
            const double gapLength = mainGap->get_length();
            const double gapY = mainGap->get_coordinates().value()[1];
            if (gapped) {
                CHECK(gapMmfPerAmpereTurn > 0.3);  // a gap whose MMF a double count would show
            }

            // Roshen's closed form = 0.9 x (mouth sheet of density H_g + its coincident image).
            for (std::vector<double> probe : {std::vector<double>{x0 + 0.3e-3, gapY + 0.2e-3}, {x0 + 2e-3, gapY - 1e-3}, {x0 + 0.05e-3, gapY}}) {
                FieldPoint point;
                point.set_point(probe);
                auto roshen = MagneticFieldStrengthRoshenModel().get_magnetic_field_strength_between_gap_and_point(mainGap.value(), 1.0, point);
                WindowWallSheet mouth{{x0, gapY - gapLength / 2}, {x0, gapY + gapLength / 2}, 0};
                auto [sheetX, sheetY] = MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(mouth, -0.9 * gapLength, probe[0], probe[1]);
                double scale = hypot(roshen.get_real(), roshen.get_imaginary());
                CHECK_THAT(2 * sheetX, Catch::Matchers::WithinAbs(roshen.get_real(), 1e-9 * scale));
            }

            // Contour 5 um inside the walls, counter-clockwise, midpoint rule with steps of a quarter of that inset (the
            // sheets' ends make the field near the corners vary on the inset's scale). The mouth window reaches 0.5 mm past
            // the gap's ends: at 5 um from the face less than 1 % of the mouth's MMF lies beyond, and the column
            // ferrite's own density over the window is added to the expectation.
            const double inset = 5e-6;
            const double mouthHalfWindow = gapLength / 2 + 0.5e-3;
            std::vector<FieldPoint> points;
            std::vector<std::array<double, 2>> steps;
            std::vector<bool> onMouth;
            std::vector<size_t> wallOf;
            auto addWall = [&](double ax, double ay, double bx, double by, size_t wall) {
                const bool columnWall = wall == 3;
                size_t samples = static_cast<size_t>(std::ceil(hypot(bx - ax, by - ay) / (inset / 4)));
                for (size_t index = 0; index < samples; ++index) {
                    double t = (index + 0.5) / samples;
                    FieldPoint point;
                    point.set_point({ax + t * (bx - ax), ay + t * (by - ay)});
                    points.push_back(point);
                    steps.push_back({(bx - ax) / samples, (by - ay) / samples});
                    onMouth.push_back(columnWall && std::abs(ay + t * (by - ay) - gapY) < mouthHalfWindow);
                    wallOf.push_back(wall);
                }
            };
            addWall(x0 + inset, y0 + inset, x1 - inset, y0 + inset, 0);
            addWall(x1 - inset, y0 + inset, x1 - inset, y1 - inset, 1);
            addWall(x1 - inset, y1 - inset, x0 + inset, y1 - inset, 2);
            addWall(x0 + inset, y1 - inset, x0 + inset, y0 + inset, 3);

            // The window's own sources (each boundary segment once, at its largest image factor), per wall: bottom,
            // lateral, top, column. They must return exactly NI, and the column's mouth sheet must be the gap's reluctance share.
            std::map<std::array<long, 4>, double> originals;
            for (auto& sheet : CoilMesher::generate_window_wall_sheets(magnetic, operatingPoint)) {
                std::array<long, 4> key{std::lround(sheet.start[0] * 1e9), std::lround(sheet.start[1] * 1e9), std::lround(sheet.end[0] * 1e9), std::lround(sheet.end[1] * 1e9)};
                if (std::abs(sheet.current) > std::abs(originals[key])) {
                    originals[key] = sheet.current;
                }
            }
            std::array<double, 4> expectedPerWall{0, 0, 0, 0};
            double columnSheet = 0;
            double mouthSheet = 0;
            const long nx0 = std::lround(x0 * 1e9), nx1 = std::lround(x1 * 1e9), ny0 = std::lround(y0 * 1e9), ny1 = std::lround(y1 * 1e9);
            for (auto& [key, current] : originals) {
                const bool inWindowX = key[0] >= nx0 && key[2] <= nx1 && key[0] <= nx1 && key[2] >= nx0;
                const bool inWindowY = key[1] >= ny0 && key[3] <= ny1 && key[1] <= ny1 && key[3] >= ny0;
                if (key[0] == key[2] && inWindowY && (key[0] == nx0 || key[0] == nx1)) {
                    expectedPerWall[key[0] == nx0 ? 3 : 1] += current;
                    if (key[0] == nx0 && key[1] == ny0 && key[3] == ny1) {
                        columnSheet = current;
                    }
                    else if (key[0] == nx0 && key[1] >= std::lround((gapY - gapLength / 2) * 1e9) - 1 && key[3] <= std::lround((gapY + gapLength / 2) * 1e9) + 1) {
                        // The gap's slot-mouth pieces; the column wall also carries the window corners' bend excess
                        // (CoilMesher corner_excess_squares), which lies outside the gap's span.
                        mouthSheet += current;
                    }
                }
                else if (key[1] == key[3] && inWindowX && (key[1] == ny0 || key[1] == ny1)) {
                    expectedPerWall[key[1] == ny0 ? 0 : 2] += current;
                }
            }
            CHECK_THAT(expectedPerWall[0] + expectedPerWall[1] + expectedPerWall[2] + expectedPerWall[3], Catch::Matchers::WithinAbs(-1.0, 1e-6));
            CHECK_THAT(-mouthSheet, Catch::Matchers::WithinRel(gapMmfPerAmpereTurn, 1e-9));
            REQUIRE(columnSheet != 0);
            const double expectedMouth = gapMmfPerAmpereTurn + std::abs(columnSheet) * 2 * mouthHalfWindow / B;

            Field inducedField;
            inducedField.set_data(points);
            inducedField.set_frequency(frequency);
            MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
            auto field = magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic, inducedField).get_field_per_frequency()[0];
            REQUIRE(field.get_data().size() == points.size());

            double harmonicAmplitude = operatingPoint.get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
            const double ampereTurns = harmonicAmplitude * numberTurns[0];
            double mouthCirculation = 0;
            double wallCirculation = 0;
            std::array<double, 4> circulationPerWall{0, 0, 0, 0};
            for (size_t index = 0; index < points.size(); ++index) {
                double contribution = field.get_data()[index].get_real() * steps[index][0] + field.get_data()[index].get_imaginary() * steps[index][1];
                (onMouth[index] ? mouthCirculation : wallCirculation) += contribution;
                circulationPerWall[wallOf[index]] += contribution;
            }
            // Total: NI. Mouth: the gap's reluctance share, once (plus the column ferrite over the window). Rest: what the gap leaves.
            // Every wall: exactly its own sources -- a double count cannot satisfy all four, since the total is NI.
            CHECK_THAT(std::abs(mouthCirculation + wallCirculation), Catch::Matchers::WithinRel(ampereTurns, 0.005));
            CHECK_THAT(std::abs(mouthCirculation), Catch::Matchers::WithinAbs(expectedMouth * ampereTurns, 0.01 * ampereTurns));
            CHECK_THAT(std::abs(wallCirculation), Catch::Matchers::WithinAbs((1 - expectedMouth) * ampereTurns, 0.01 * ampereTurns));
            for (size_t wall = 0; wall < 4; ++wall) {
                CHECK_THAT(std::abs(circulationPerWall[wall]), Catch::Matchers::WithinAbs(std::abs(expectedPerWall[wall]) * ampereTurns, 0.01 * ampereTurns));
            }
        }
        gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        settings.reset();
    }

    // ABT #1759: the EP family's back leg is displaced only in z (x = 0); it is the window's whole return limb, which the
    // 2-D frame represents by the outer wall x1. Its lateral (residual) gap at x = 0 used to make the wall sources throw
    // ("lateral gaps but none on the x > 0 side"), and with them the default parallel current split, the winding losses
    // and the Painter field plot of every EP with a paralleled winding (Test_Coil_Painter_Web_3). The back leg's gap now
    // opens on x1 with the lateral MMF share, the ferrite walls carry the rest, and the sources return exactly NI.
    TEST_CASE("Test_Magnetic_Field_Mmf_Boundary_Ep_Back_Leg_Gap_Opens_On_The_Outer_Wall", "[physical-model][magnetic-field][mmf-boundary]") {
        settings.reset();
        clear_databases();
        auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coil_painter_web_3_1473.json");
        std::ifstream jsonFile(jsonPath);
        OpenMagnetics::Magnetic magnetic(json::parse(jsonFile));
        auto core = magnetic.get_core();
        if (!core.get_processed_description()) {
            core.process_data();
        }
        core.process_gap_or_throw();
        magnetic.set_core(core);
        REQUIRE(core.get_shape_family() == CoreShapeFamily::EP);
        auto columns = core.get_columns();
        const size_t mainColumnIndex = core.get_main_column_index();
        const double x0 = columns[mainColumnIndex].get_width() / 2;
        const double x1 = x0 + core.get_processed_description()->get_winding_windows()[0].get_width().value();
        // The fixture is the case: one lateral limb, at x = 0, with a residual gap.
        size_t lateralColumns = 0;
        for (size_t columnIndex = 0; columnIndex < columns.size(); ++columnIndex) {
            if (columnIndex != mainColumnIndex) {
                ++lateralColumns;
                REQUIRE(columns[columnIndex].get_coordinates()[0] == 0);
            }
        }
        REQUIRE(lateralColumns == 1);

        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0, {32});
        auto operatingPoint = inputs.get_operating_point(0);
        std::vector<WindowWallSheet> sheets;
        REQUIRE_NOTHROW(sheets = CoilMesher::generate_window_wall_sheets(magnetic, operatingPoint));

        // The function itself throws unless the window's original sources return exactly NI; here: where they sit. Sheets
        // are filtered to the window's height (the lattice's y images fall outside it); along x the cell's own source
        // and its nearest x image coincide on each wall, with the same factor for both walls.
        const double halfHeight = core.get_processed_description()->get_winding_windows()[0].get_height().value() / 2;
        // A gap's mouth is several sheets (CoilMesher::slotMouthPieces, the slot's own distribution, Alf 2026-11-14): its
        // sheets are those lying within the gap's extent on a wall, shorter than the gap.
        std::optional<CoreGap> residualGap;
        std::optional<CoreGap> mainGap;
        for (const auto& gap : core.get_functional_description().get_gapping()) {
            if (static_cast<size_t>(core.find_closest_column_index_by_coordinates(gap.get_coordinates().value())) == mainColumnIndex) {
                mainGap = gap;
            }
            else {
                residualGap = gap;
            }
        }
        REQUIRE(residualGap);
        REQUIRE(mainGap);
        REQUIRE(residualGap->get_type() == GapType::RESIDUAL);
        auto inMouth = [](const WindowWallSheet& sheet, const CoreGap& gap) {
            const double gapY = gap.get_coordinates().value()[1];
            const double halfLength = gap.get_length() / 2;
            const double length = std::hypot(sheet.end[0] - sheet.start[0], sheet.end[1] - sheet.start[1]);
            return length <= gap.get_length() + 1e-12 && std::min(sheet.start[1], sheet.end[1]) >= gapY - halfLength - 1e-12 &&
                   std::max(sheet.start[1], sheet.end[1]) <= gapY + halfLength + 1e-12;
        };
        double backLegGapSheet = 0;
        double mainGapSheet = 0;
        double backLegGapOnColumnWall = 0;
        for (auto& sheet : sheets) {
            if (std::abs(sheet.start[1]) > halfHeight + 1e-12 || std::abs(sheet.end[1]) > halfHeight + 1e-12) {
                continue;
            }
            const bool residualMouth = inMouth(sheet, residualGap.value());
            if (sheet.start[0] == x1 && sheet.end[0] == x1 && residualMouth) {
                backLegGapSheet += sheet.current;
            }
            if (sheet.start[0] == x0 && sheet.end[0] == x0 && residualMouth) {
                backLegGapOnColumnWall += sheet.current;
            }
            if (sheet.start[0] == x0 && sheet.end[0] == x0 && inMouth(sheet, mainGap.value())) {
                mainGapSheet += sheet.current;
            }
        }
        CHECK(backLegGapSheet < 0);
        CHECK(backLegGapOnColumnWall == 0);
        CHECK(mainGapSheet < backLegGapSheet);   // the 0.414 mm ground gap drops far more MMF than the 5 um residual one

        // End to end: the default parallel current split (2-parallel secondary) builds on these sources.
        auto twoWindingInputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0, {32});
        REQUIRE_NOTHROW(MagneticField::calculate_parallel_current_split(magnetic, twoWindingInputs.get_operating_point(0), 25));
        settings.reset();
    }

    // Roshen (IEEE Trans. Magn. 43(8), 2007, as reproduced in Electronics 10, 1683, eqs. 6-7), l_g the half gap, xi the
    // distance from the leg face, y along it: Hx = H_g / (2 pi) ln[(xi^2 + (y - l_g)^2) / (xi^2 + (y + l_g)^2)],
    // Hy = -H_g / pi [atan(2 xi l_g / (xi^2 + y^2 - l_g^2)) + m pi] -- together the field of the mouth as a uniform
    // current sheet of density H_g on the mu -> inf face plus its coincident image, curl-free in the window. MKF had
    // atan(xi l_g / ...) (the factor 2 lost): Hx was that sheet's, Hy was not any field's partner, and the window
    // circulation of the gap field alone was not zero. Checked: both components equal the sheet's (x 0.9); round a
    // closed contour 5 um inside the window walls the gap field circulates 0 in total and 0.9 H_g g along the face over
    // its mouth; the whole ROSHEN window field (lattice + gap) circulates exactly NI. PQ 26/25, 0.1 mm and 1 mm gaps.
    TEST_CASE("Test_Magnetic_Field_Roshen_Gap_Field_Is_Curl_Free", "[physical-model][magnetic-field]") {
        for (double groundGap : {1e-4, 1e-3}) {
            numberTurns = {8};
            numberParallels = {1};
            turnsRatios = {};
            interleavingLevel = 1;
            numberStacks = 1;
            voltagePeakToPeak = 2000;
            frequency = 125000;
            gapping = OpenMagneticsTesting::get_ground_gap(groundGap);
            setup();
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            auto operatingPoint = inputs.get_operating_point(0);
            settings.reset();
            settings.set_magnetic_field_mirroring_dimension(1);

            auto processed = core.get_processed_description().value();
            auto window = processed.get_winding_windows()[0];
            const double A = window.get_width().value();
            const double B = window.get_height().value();
            const double x0 = core.get_columns()[core.get_main_column_index()].get_width() / 2;
            const double x1 = x0 + A;
            const double y0 = -B / 2;
            const double y1 = B / 2;
            std::optional<CoreGap> mainGap;
            for (auto& gap : core.get_functional_description().get_gapping()) {
                if (static_cast<size_t>(core.find_closest_column_index_by_coordinates(gap.get_coordinates().value())) == core.get_main_column_index()) {
                    mainGap = gap;
                }
            }
            REQUIRE(mainGap);
            const double gapLength = mainGap->get_length();
            const double gapY = mainGap->get_coordinates().value()[1];
            MagneticFieldStrengthRoshenModel roshenModel;

            // Both components: 0.9 x (mouth sheet of density H_g = 1 + its coincident image).
            for (std::vector<double> probe : {std::vector<double>{x0 + 0.3e-3, gapY + 0.2e-3}, {x0 + 2e-3, gapY - 1e-3}, {x0 + 0.05e-3, gapY},
                                              {x0 + 1e-3, gapY + 0.4e-3}, {x0 + 0.2e-3, gapY - 0.6 * gapLength}}) {
                FieldPoint point;
                point.set_point(probe);
                auto roshen = roshenModel.get_magnetic_field_strength_between_gap_and_point(mainGap.value(), 1.0, point);
                WindowWallSheet mouth{{x0, gapY - gapLength / 2}, {x0, gapY + gapLength / 2}, 0};
                auto [sheetX, sheetY] = MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(mouth, -0.9 * gapLength, probe[0], probe[1]);
                double scale = hypot(roshen.get_real(), roshen.get_imaginary());
                CHECK_THAT(2 * sheetX, Catch::Matchers::WithinAbs(roshen.get_real(), 1e-9 * scale));
                CHECK_THAT(2 * sheetY, Catch::Matchers::WithinAbs(roshen.get_imaginary(), 1e-9 * scale));
            }

            // Closed contour 5 um inside the walls, counter-clockwise, midpoint rule (steps of a quarter of the inset).
            const double inset = 5e-6;
            const double mouthHalfWindow = gapLength / 2 + 0.5e-3;
            std::vector<FieldPoint> points;
            std::vector<std::array<double, 2>> steps;
            std::vector<bool> onMouth;
            auto addWall = [&](double ax, double ay, double bx, double by, bool columnWall) {
                size_t samples = static_cast<size_t>(std::ceil(hypot(bx - ax, by - ay) / (inset / 4)));
                for (size_t index = 0; index < samples; ++index) {
                    double t = (index + 0.5) / samples;
                    FieldPoint point;
                    point.set_point({ax + t * (bx - ax), ay + t * (by - ay)});
                    points.push_back(point);
                    steps.push_back({(bx - ax) / samples, (by - ay) / samples});
                    onMouth.push_back(columnWall && std::abs(ay + t * (by - ay) - gapY) < mouthHalfWindow);
                }
            };
            addWall(x0 + inset, y0 + inset, x1 - inset, y0 + inset, false);
            addWall(x1 - inset, y0 + inset, x1 - inset, y1 - inset, false);
            addWall(x1 - inset, y1 - inset, x0 + inset, y1 - inset, false);
            addWall(x0 + inset, y1 - inset, x0 + inset, y0 + inset, true);

            // The gap field alone (H_g = 1): curl-free, so 0 round the contour, and 0.9 g along the face over its mouth.
            double gapTotal = 0;
            double gapMouth = 0;
            for (size_t index = 0; index < points.size(); ++index) {
                auto h = roshenModel.get_magnetic_field_strength_between_gap_and_point(mainGap.value(), 1.0, points[index]);
                double contribution = h.get_real() * steps[index][0] + h.get_imaginary() * steps[index][1];
                gapTotal += contribution;
                if (onMouth[index]) {
                    gapMouth += contribution;
                }
            }
            CHECK_THAT(gapTotal, Catch::Matchers::WithinAbs(0, 0.002 * 0.9 * gapLength));
            CHECK_THAT(std::abs(gapMouth), Catch::Matchers::WithinRel(0.9 * gapLength, 0.02));

            // The whole ROSHEN window field: the lattice carries NI and the curl-free gap field adds nothing round the contour.
            Field inducedField;
            inducedField.set_data(points);
            inducedField.set_frequency(frequency);
            MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::ROSHEN);
            auto field = magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic, inducedField).get_field_per_frequency()[0];
            REQUIRE(field.get_data().size() == points.size());
            double harmonicAmplitude = operatingPoint.get_excitations_per_winding()[0].get_current().value().get_harmonics().value().get_amplitudes()[1];
            const double ampereTurns = harmonicAmplitude * numberTurns[0];
            double windowCirculation = 0;
            for (size_t index = 0; index < points.size(); ++index) {
                windowCirculation += field.get_data()[index].get_real() * steps[index][0] + field.get_data()[index].get_imaginary() * steps[index][1];
            }
            CHECK_THAT(std::abs(windowCirculation), Catch::Matchers::WithinRel(ampereTurns, 0.005));
        }
        gapping = OpenMagneticsTesting::get_ground_gap(0.001);
        settings.reset();
    }

    // ABT #1304: with MMF_BOUNDARY every lattice cell is neutral, so the image sum converges -- one and two mirror cells agree.
    TEST_CASE("Test_Magnetic_Field_Mmf_Boundary_Lattice_Converges", "[physical-model][magnetic-field][mmf-boundary]") {
        numberTurns = {8};
        numberParallels = {1};
        turnsRatios = {};
        interleavingLevel = 1;
        numberStacks = 1;
        voltagePeakToPeak = 2000;
        frequency = 125000;
        setup();
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto operatingPoint = inputs.get_operating_point(0);

        // ABT #2267: LAMMERANER too, now that its images keep the pure 2-D field (its finite-turn-length factor scaled
        // them, and the far cells were not neutral).
        for (auto fieldModel : {MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthModels::LAMMERANER}) {
            INFO("field model " << magic_enum::enum_name(fieldModel));
            auto fieldWithCells = [&](int cells) {
                settings.reset();
                settings.set_magnetic_field_mirroring_dimension(cells);
                MagneticField magneticField(fieldModel, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
                return magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic).get_field_per_frequency()[0];
            };
            auto one = fieldWithCells(1);
            auto two = fieldWithCells(2);
            REQUIRE(one.get_data().size() == two.get_data().size());
            double scale = 0;
            for (auto& point : two.get_data()) {
                scale = std::max(scale, hypot(point.get_real(), point.get_imaginary()));
            }
            for (size_t index = 0; index < one.get_data().size(); ++index) {
                CHECK_THAT(one.get_data()[index].get_real(), Catch::Matchers::WithinAbs(two.get_data()[index].get_real(), 0.01 * scale));
                CHECK_THAT(one.get_data()[index].get_imaginary(), Catch::Matchers::WithinAbs(two.get_data()[index].get_imaginary(), 0.01 * scale));
            }
        }
        settings.reset();
    }

    // ABT #2267: the neutral window on a multi-window core (E 42/21/20 with per-column windows, 1 mm ground gap): a primary
    // on the centre leg and a secondary on the left lateral leg. Each window's walls return, per winding, what that winding
    // encloses there (its gaps' and ferrite drops from the column reluctance network), so every lattice cell is neutral
    // (one and two mirror cells agree) and just inside a gapless wall the tangential H is that wall's ferrite sheet.
    // ABT #2267: LAMMERANER's finite-turn-length factor L / hypot(L, d) is the conductor's own; an image (label "image",
    // the core's reply) keeps the pure 2-D field I / (2 pi d), so the image lattice stays neutral with the wall sheets.
    TEST_CASE("Test_Magnetic_Field_Lammeraner_Images_Are_Two_Dimensional", "[physical-model][magnetic-field][mmf-boundary]" "[smoke-test]") {
        MagneticFieldStrengthLammeranerModel model;
        const double turnLength = 0.02;
        const double distance = 0.01;
        FieldPoint inducing;
        inducing.set_point({0.0, 0.0});
        inducing.set_value(1.0);
        inducing.set_turn_length(turnLength);
        FieldPoint induced;
        induced.set_point({distance, 0.0});
        auto [conductorX, conductorY] = model.get_magnetic_field_strength_components_between_two_points(inducing, induced);
        CHECK_THAT(hypot(conductorX, conductorY), Catch::Matchers::WithinRel(1 / (2 * std::numbers::pi * distance) * turnLength / hypot(turnLength, distance), 1e-12));
        inducing.set_label("image");
        auto [imageX, imageY] = model.get_magnetic_field_strength_components_between_two_points(inducing, induced);
        CHECK_THAT(hypot(imageX, imageY), Catch::Matchers::WithinRel(1 / (2 * std::numbers::pi * distance), 1e-12));
        inducing.set_label("image@1");  // an image of a multi-window core's window 1
        auto [windowImageX, windowImageY] = model.get_magnetic_field_strength_components_between_two_points(inducing, induced);
        CHECK_THAT(hypot(windowImageX, windowImageY), Catch::Matchers::WithinRel(1 / (2 * std::numbers::pi * distance), 1e-12));
    }

    TEST_CASE("Test_Magnetic_Field_Mmf_Boundary_Multi_Window", "[physical-model][magnetic-field][mmf-boundary][multi-column]") {
        settings.reset();
        settings.set_core_per_column_winding_windows(true);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_ground_gap(1e-3), 1, "3C97");
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        auto columns = core.get_processed_description()->get_columns();
        REQUIRE(core.get_processed_description()->get_winding_windows().size() == 3);
        json coilJson;
        json bobbinJson;
        to_json(bobbinJson, bobbin);
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 20}, {"numberParallels", 1},
                                                         {"isolationSide", "primary"}, {"wire", "Round 0.475 - Grade 1"}});
        coilJson["functionalDescription"].push_back(json{{"name", "Secondary"}, {"numberTurns", 10}, {"numberParallels", 1},
                                                         {"isolationSide", "secondary"}, {"wire", "Round 0.475 - Grade 1"}});
        OpenMagnetics::Coil coil(coilJson, false);
        coil.get_mutable_functional_description()[1].set_winding_window(2);
        coil.set_core_columns(columns);
        REQUIRE(coil.wind());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0, {2});
        auto operatingPoint = inputs.get_operating_point(0);

        auto regions = CoilMesher::window_regions(magnetic.get_core());
        REQUIRE(regions.size() == 2);
        // The sources: per window and winding they return exactly what the network says the winding encloses there.
        auto sources = CoilMesher::generate_window_wall_sheet_sources(magnetic, operatingPoint);
        std::vector<std::vector<double>> returned(2, std::vector<double>(2, 0.0));
        for (auto& source : sources) {
            REQUIRE(source.winding);
            returned[source.window][source.winding.value()] -= source.current;
        }
        // The primary (20 turns round the centre leg) crosses both windows, in opposite senses; the secondary (10 turns
        // round the left leg) only the left window.
        CHECK_THAT(std::abs(returned[0][0]), Catch::Matchers::WithinRel(20.0, 1e-9));
        CHECK_THAT(std::abs(returned[1][0]), Catch::Matchers::WithinRel(20.0, 1e-9));
        CHECK(returned[0][0] * returned[1][0] < 0);
        CHECK_THAT(std::abs(returned[0][1]), Catch::Matchers::WithinRel(10.0, 1e-9));
        CHECK_THAT(returned[1][1], Catch::Matchers::WithinAbs(0.0, 1e-9));

        auto fieldWithCells = [&](int cells) {
            settings.set_magnetic_field_mirroring_dimension(cells);
            MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
            return magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic).get_field_per_frequency()[0];
        };
        auto one = fieldWithCells(1);
        auto two = fieldWithCells(2);
        REQUIRE(one.get_data().size() == two.get_data().size());
        double scale = 0;
        for (auto& point : two.get_data()) {
            scale = std::max(scale, hypot(point.get_real(), point.get_imaginary()));
        }
        REQUIRE(scale > 0);
        for (size_t index = 0; index < one.get_data().size(); ++index) {
            CHECK_THAT(one.get_data()[index].get_real(), Catch::Matchers::WithinAbs(two.get_data()[index].get_real(), 0.01 * scale));
            CHECK_THAT(one.get_data()[index].get_imaginary(), Catch::Matchers::WithinAbs(two.get_data()[index].get_imaginary(), 0.01 * scale));
        }
        settings.reset();
    }

    // ABT #1304: MMF_BOUNDARY is refused -- not quietly replaced by another model -- where its sources cannot be consistent.
    TEST_CASE("Test_Magnetic_Field_Mmf_Boundary_Refuses_What_It_Cannot_Model", "[physical-model][magnetic-field][mmf-boundary]") {
        numberTurns = {8};
        numberParallels = {1};
        turnsRatios = {};
        interleavingLevel = 1;
        numberStacks = 1;
        voltagePeakToPeak = 2000;
        frequency = 125000;
        setup();
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto operatingPoint = inputs.get_operating_point(0);
        settings.reset();
        // LAMMERANER left this list with ABT #2267 (its images are pure 2-D now; see the lattice test above).
        for (auto fieldModel : {MagneticFieldStrengthModels::DOWELL, MagneticFieldStrengthModels::ALBACH}) {
            MagneticField magneticField(fieldModel, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
            CHECK_THROWS_AS(magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic), ModelNotAvailableException);
        }
        settings.set_magnetic_field_include_fringing(false);
        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
        CHECK_THROWS_AS(magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic), InvalidInputException);
        settings.reset();
    }

// Sullivan's fringing model gives a central-leg gap a field: its cross and dot filaments sit on the
// centre post's two faces. They used to coincide at x = 0 with opposite currents and cancel, so every
// central gap returned exactly zero. Beside the post's +x face the field must point the way Roshen's
// mouth field does (both are a positive gap MMF's fringing field there).
TEST_CASE("Sullivan fringing field of a central-leg gap is not zero", "[physical-model][magnetic-field][fringing][abt-1466]" "[smoke-test]") {
    settings.reset();
    auto core = OpenMagneticsTesting::get_quick_core("E 42/21/15", OpenMagneticsTesting::get_ground_gap(1e-3), 1, "3C97");
    std::optional<CoreGap> mainGap;
    for (auto& gap : core.get_functional_description().get_gapping()) {
        if (static_cast<size_t>(core.find_closest_column_index_by_coordinates(gap.get_coordinates().value())) == core.get_main_column_index()) {
            mainGap = gap;
        }
    }
    REQUIRE(mainGap);
    REQUIRE(std::abs(mainGap->get_coordinates().value()[0]) < 1e-10);
    const double x0 = core.get_columns()[core.get_main_column_index()].get_width() / 2;
    const double gapY = mainGap->get_coordinates().value()[1];
    for (std::vector<double> probe : {std::vector<double>{x0 + 0.3e-3, gapY + 0.2e-3}, {x0 + 0.5e-3, gapY - 0.4e-3}}) {
        FieldPoint point;
        point.set_point(probe);
        auto sullivan = MagneticFieldStrengthSullivanModel().get_magnetic_field_strength_between_gap_and_point(mainGap.value(), 1000.0, point);
        auto roshen = MagneticFieldStrengthRoshenModel().get_magnetic_field_strength_between_gap_and_point(mainGap.value(), 1000.0, point);
        INFO("probe (" << probe[0] << ", " << probe[1] << "): Sullivan (" << sullivan.get_real() << ", " << sullivan.get_imaginary()
             << ") A/m, Roshen (" << roshen.get_real() << ", " << roshen.get_imaginary() << ") A/m");
        REQUIRE(std::abs(roshen.get_real()) > 1);
        REQUIRE(std::abs(roshen.get_imaginary()) > 1);
        CHECK(sullivan.get_real() * roshen.get_real() > 0);
        CHECK(sullivan.get_imaginary() * roshen.get_imaginary() > 0);
    }
}

// A round-post window is a solid of revolution (AxisymmetricWindow): the turns are rings, imaged in the plates, and a
// correction field meets the post face and the outer wall. These pin the pieces against closed forms.
TEST_CASE("Test_Axisymmetric_Window_Ring_Field_On_The_Axis_Is_The_Loop_Formula", "[physical-model][magnetic-field][axisymmetric]") {
    // On the axis of a loop of radius R, H_z = I R^2 / (2 (R^2 + z^2)^(3/2)); approached from r = R/1e4.
    const double radius = 5e-3;
    for (double height : {0.0, 2e-3, 8e-3}) {
        auto [fieldR, fieldZ] = AxisymmetricWindow::ring_field(1.0, radius, 0.0, radius * 1e-4, height);
        const double expected = radius * radius / (2 * std::pow(radius * radius + height * height, 1.5));
        CHECK_THAT(fieldZ, Catch::Matchers::WithinRel(expected, 1e-6));
        CHECK(std::abs(fieldR) < 1e-3 * expected);
    }
}

TEST_CASE("Test_Axisymmetric_Window_Large_Ring_Is_The_Planar_Line", "[physical-model][magnetic-field][axisymmetric]") {
    // Close to a ring of large radius the field is MKF's planar line current: Hx = -I (ys - y) / (2 pi rho^2),
    // Hy = I (xs - x) / (2 pi rho^2).
    const double radius = 10.0;
    for (auto [dr, dz] : std::vector<std::pair<double, double>>{{1e-3, 0}, {0, 1e-3}, {-7e-4, 7e-4}}) {
        auto [fieldR, fieldZ] = AxisymmetricWindow::ring_field(1.0, radius, 0.0, radius + dr, dz);
        const double rhoSquared = dr * dr + dz * dz;
        const double lineX = dz / (2 * std::numbers::pi * rhoSquared);
        const double lineY = -dr / (2 * std::numbers::pi * rhoSquared);
        const double scale = 1 / (2 * std::numbers::pi * std::sqrt(rhoSquared));
        CHECK(std::abs(fieldR - lineX) < 2e-3 * scale);
        CHECK(std::abs(fieldZ - lineY) < 2e-3 * scale);
    }
}

TEST_CASE("Test_Axisymmetric_Window_Correction_Clears_The_Cylinders", "[physical-model][magnetic-field][axisymmetric]") {
    // A ring in the window with all its plate images and the correction: H_z on the post face and the outer wall is
    // only what the uniform mode leaves. A lone ring's means (I / B inside it, 0 outside) cannot both be met by one
    // uniform field, so it splits them: +I / 2B on the post face, -I / 2B on the outer wall. With the wall sources
    // of a neutral window the means agree and this residue vanishes.
    AxisymmetricWindow window(4.75e-3, 11.35e-3, -11e-3, 11e-3);
    auto mismatch = window.empty_mismatch();
    const double ringRadius = 7.1e-3;
    const double ringHeight = 1.3e-3;
    window.add_ring(mismatch, 1.0, ringRadius, ringHeight);
    auto correction = window.solve(mismatch);
    for (double wallRadius : {4.75e-3 + 1e-7, 11.35e-3 - 1e-7}) {
        for (double height : {-9e-3, -3e-3, 0.0, 1.3e-3, 4e-3, 10e-3}) {
            // Every plate image, far enough to converge (dipole decay).
            double fieldZ = 0;
            for (int n = -400; n <= 400; ++n) {
                const double zImage = n * 22e-3 + ((n % 2 == 0) ? 1.0 : -1.0) * ringHeight;
                fieldZ += AxisymmetricWindow::ring_field(1.0, ringRadius, zImage, wallRadius, height).second;
            }
            fieldZ += window.correction_field(correction, wallRadius, height).second;
            const double expected = (wallRadius < 6e-3 ? 0.5 : -0.5) / 22e-3;
            CHECK(std::abs(fieldZ - expected) < 0.02 / 22e-3);
        }
    }
}

// ABT #3634: a flat conductor's curvature part is the ring minus the planar line integrated over its rectangle. One
// reading at the centre, no closer than the half diagonal, was 5-35 % off beside foils 2-8 mm tall at r = 4.7 mm and
// moved a point past the axis beside a 12 mm one.
TEST_CASE("Test_Axisymmetric_Rectangle_Curvature_Is_The_Ring_Integrated_Over_The_Conductor", "[physical-model][magnetic-field][axisymmetric]") {
    const double rs = 4.7e-3;
    const double halfWidth = 0.025e-3;
    // Gauss-Legendre nodes on [-1, 1] by Newton on the Legendre polynomial.
    auto gauss = [](size_t order) {
        std::vector<std::pair<double, double>> nodes;
        for (size_t i = 1; i <= order; ++i) {
            double x = std::cos(std::numbers::pi * (i - 0.25) / (order + 0.5));
            double derivative = 0;
            for (int iteration = 0; iteration < 100; ++iteration) {
                double p0 = 1;
                double p1 = x;
                for (size_t k = 2; k <= order; ++k) {
                    const double p2 = ((2.0 * k - 1) * x * p1 - (k - 1.0) * p0) / k;
                    p0 = p1;
                    p1 = p2;
                }
                derivative = order * (x * p1 - p0) / (x * x - 1);
                const double step = p1 / derivative;
                x -= step;
                if (std::abs(step) < 1e-15) {
                    break;
                }
            }
            nodes.push_back({x, 2 / ((1 - x * x) * derivative * derivative)});
        }
        return nodes;
    };
    const auto across = gauss(4);
    const auto along = gauss(400);
    for (double halfHeight : {1e-3, 4e-3, 6e-3}) {
        for (auto [r, z] : std::vector<std::pair<double, double>>{{4.35e-3, 0.0}, {4.35e-3, -0.5 * halfHeight}, {5.5e-3, 0.0},
                                                                  {5.5e-3, 0.5 * halfHeight}, {6.5e-3, -0.9 * halfHeight}}) {
            double planarR = 0, planarZ = 0, exactR = 0, exactZ = 0;
            for (auto [xi, wi] : across) {
                for (auto [yj, wj] : along) {
                    const double weight = wi * wj / 4;
                    const double filamentR = rs + xi * halfWidth;
                    const double filamentZ = yj * halfHeight;
                    const double dr = r - filamentR;
                    const double dz = z - filamentZ;
                    const double rhoSquared = dr * dr + dz * dz;
                    const double lineR = dz / (2 * std::numbers::pi * rhoSquared);
                    const double lineZ = -dr / (2 * std::numbers::pi * rhoSquared);
                    const auto [ringR, ringZ] = AxisymmetricWindow::ring_field(1.0, filamentR, filamentZ, r, z);
                    planarR += weight * lineR;
                    planarZ += weight * lineZ;
                    exactR += weight * (ringR - lineR);
                    exactZ += weight * (ringZ - lineZ);
                }
            }
            const auto [curvatureR, curvatureZ] = axisymmetric_rectangle_curvature_field(1.0, rs, 0.0, halfWidth, halfHeight, 0.0, r, z);
            const double total = std::hypot(planarR + exactR, planarZ + exactZ);
            INFO("foil half height " << halfHeight << ", point (" << r << ", " << z << ")");
            CHECK(std::hypot(curvatureR - exactR, curvatureZ - exactZ) < 1e-2 * total);
            // The same foil laid along its turned width reads the same.
            const auto [turnedR, turnedZ] = axisymmetric_rectangle_curvature_field(1.0, rs, 0.0, halfHeight, halfWidth, std::numbers::pi / 2, r, z);
            CHECK(std::hypot(turnedR - curvatureR, turnedZ - curvatureZ) < 1e-9 * total);
        }
    }
    // A conductor reaching the axis has no ring; one taller than its radius does.
    CHECK_THROWS_AS(axisymmetric_rectangle_curvature_field(1.0, 1e-3, 0.0, 1.2e-3, 0.5e-3, 0.0, 2e-3, 0.0), CalculationException);
    CHECK_THROWS_AS(axisymmetric_rectangle_curvature_field(1.0, 1e-3, 0.0, 0.5e-3, 1.2e-3, std::numbers::pi / 2, 2e-3, 0.0), CalculationException);
}

// ABT #3603: a round turn's eddy reaction is a ring dipole, and all four walls of a round-post window answer it.
TEST_CASE("Test_Axisymmetric_Window_Ring_Dipole_Is_The_Ring_Field_Differentiated", "[physical-model][magnetic-field][axisymmetric]") {
    const double step = 2e-6;
    for (auto [rs, zs, r, z] : std::vector<std::array<double, 4>>{{12e-3, 1e-3, 13.2e-3, 1e-3}, {12e-3, 1e-3, 12e-3, 2.2e-3}, {12e-3, 1e-3, 11e-3, -4e-3}, {14e-3, 0, 20e-3, 18e-3}}) {
        const auto kernel = AxisymmetricWindow::ring_dipole_kernel(rs, zs, r, z);
        const auto [upR, upZ] = AxisymmetricWindow::ring_field(2 * std::numbers::pi, rs, zs + step, r, z);
        const auto [downR, downZ] = AxisymmetricWindow::ring_field(2 * std::numbers::pi, rs, zs - step, r, z);
        const auto [outR, outZ] = AxisymmetricWindow::ring_field(2 * std::numbers::pi, rs + step, zs, r, z);
        const auto [inR, inZ] = AxisymmetricWindow::ring_field(2 * std::numbers::pi, rs - step, zs, r, z);
        const std::array<double, 4> expected = {(downR - upR) / (2 * step), (outR - inR) / (2 * step), (downZ - upZ) / (2 * step), (outZ - inZ) / (2 * step)};
        const double scale = std::abs(expected[0]) + std::abs(expected[1]) + std::abs(expected[2]) + std::abs(expected[3]);
        for (size_t index = 0; index < 4; ++index) {
            INFO("ring (" << rs << ", " << zs << "), point (" << r << ", " << z << "), component " << index);
            CHECK(std::abs(kernel[index] - expected[index]) < 1e-3 * scale);
        }
    }
    // A ring of large radius is the planar dipole [[u, v], [v, -u]].
    const double dr = 1.1e-3;
    const double dz = -0.7e-3;
    const double rho4 = std::pow(dr * dr + dz * dz, 2);
    const double u = (dr * dr - dz * dz) / rho4;
    const double v = 2 * dr * dz / rho4;
    const auto kernel = AxisymmetricWindow::ring_dipole_kernel(10.0, 0.0, 10.0 + dr, dz);
    const std::array<double, 4> planar = {u, v, v, -u};
    for (size_t index = 0; index < 4; ++index) {
        CHECK(std::abs(kernel[index] - planar[index]) < 2e-3 * (std::abs(u) + std::abs(v)));
    }
}

TEST_CASE("Test_Axisymmetric_Window_Ring_Dipole_Correction_Clears_The_Cylinders", "[physical-model][magnetic-field][axisymmetric]") {
    // The dipole, its plate images (the radial moment turns over in a plate, the axial one does not) and the correction
    // leave no H_z on the post face nor on the outer wall; without the correction it is there.
    AxisymmetricWindow window(4.75e-3, 11.35e-3, -11e-3, 11e-3);
    const double rs = 7.1e-3;
    const double zs = 1.3e-3;
    for (auto [momentR, momentZ] : std::vector<std::pair<double, double>>{{1.0, 0.0}, {0.0, 1.0}, {0.6, -0.8}}) {
        auto radialMismatch = window.empty_mismatch();
        auto axialMismatch = window.empty_mismatch();
        window.add_unit_ring_dipoles(radialMismatch, axialMismatch, rs, zs);
        const auto radialAnswer = window.solve(radialMismatch);
        const auto axialAnswer = window.solve(axialMismatch);
        double largestBefore = 0;
        double largestAfter = 0;
        for (double wallRadius : {4.75e-3 + 1e-7, 11.35e-3 - 1e-7}) {
            for (double height : {-9e-3, -3e-3, 0.0, 1.3e-3, 2.5e-3, 4e-3, 10e-3}) {
                double fieldZ = 0;
                for (int n = -400; n <= 400; ++n) {
                    const double side = (n % 2 == 0) ? 1.0 : -1.0;
                    const auto kernel = AxisymmetricWindow::ring_dipole_kernel(rs, n * 22e-3 + side * zs, wallRadius, height);
                    fieldZ += kernel[2] * side * momentR + kernel[3] * momentZ;
                }
                largestBefore = std::max(largestBefore, std::abs(fieldZ));
                largestAfter = std::max(largestAfter, std::abs(fieldZ + momentR * window.correction_field(radialAnswer, wallRadius, height).second +
                                                              momentZ * window.correction_field(axialAnswer, wallRadius, height).second));
            }
        }
        INFO("moment (" << momentR << ", " << momentZ << "): H_z on the cylinders " << largestBefore << " without the correction, " << largestAfter << " with it");
        CHECK(largestAfter < 2e-3 * largestBefore);
    }
}

TEST_CASE("Test_Axisymmetric_Window_Ring_Own_Mean_Field", "[physical-model][magnetic-field][axisymmetric]") {
    // ABT #3603: the field a ring puts on its own wire, against the ring field summed over pairs of section points. The mean
    // is over the wire's volume, so each point weighs by its radius.
    const double ringRadius = 4.6e-3;
    const double wireRadius = 0.35e-3;
    std::vector<std::pair<double, double>> section;
    const int steps = 24;
    for (int i = 0; i < steps; ++i) {
        for (int k = 0; k < steps; ++k) {
            const double dr = wireRadius * (2 * (i + 0.5) / steps - 1);
            const double dz = wireRadius * (2 * (k + 0.5) / steps - 1);
            if (dr * dr + dz * dz < wireRadius * wireRadius) {
                section.emplace_back(ringRadius + dr, dz);
            }
        }
    }
    double sum = 0;
    double weights = 0;
    for (size_t source = 0; source < section.size(); ++source) {
        for (size_t point = 0; point < section.size(); ++point) {
            if (source != point) {
                sum += section[point].first * AxisymmetricWindow::ring_field(1.0, section[source].first, section[source].second, section[point].first, section[point].second).second;
                weights += section[point].first;
            }
        }
    }
    const double expected = sum / weights;
    CHECK_THAT(AxisymmetricWindow::ring_own_mean_field(1.0, ringRadius, wireRadius), Catch::Matchers::WithinRel(expected, 0.02));
    CHECK_THROWS(AxisymmetricWindow::ring_own_mean_field(1.0, ringRadius, 0.0));
    CHECK_THROWS(AxisymmetricWindow::ring_own_mean_field(1.0, 0.3e-3, wireRadius));
}

TEST_CASE("Test_Gapped_Round_Post_Field_Crosses_A_Foil_At_Low_Frequency", "[physical-model][magnetic-field][axisymmetric]") {
    // ABT #3603: a foil screens the reply of the post face, of the outer wall and of the gap's open mouth, each by its own
    // crossing. At 1 Hz it is transparent, so screening on or off must read the same field on both its sides.
    settings.reset();
    clear_databases();
    const auto mas = OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing.json"));
    auto magnetic = mas.get_magnetic();
    const double foilWidth = 0.05e-3;
    const double foilHeight = 8e-3;
    OpenMagnetics::Wire foil;
    foil.set_nominal_value_conducting_width(foilWidth);
    foil.set_nominal_value_conducting_height(foilHeight);
    foil.set_nominal_value_outer_width(foilWidth);
    foil.set_nominal_value_outer_height(foilHeight);
    foil.set_number_conductors(1);
    foil.set_material("copper");
    foil.set_type(WireType::FOIL);
    auto& coil = magnetic.get_mutable_coil();
    auto windings = coil.get_functional_description();
    auto turns = coil.get_turns_description().value();
    REQUIRE(windings.size() == 1);
    REQUIRE(turns.size() == 1);
    windings.push_back(windings[0]);
    windings[1].set_name("Foil");
    windings[1].set_wire(foil);
    turns[0].set_coordinates(std::vector<double>{5.5e-3, -0.8e-3});
    turns.push_back(turns[0]);
    turns[1].set_name("Foil parallel 0 turn 0");
    turns[1].set_winding("Foil");
    turns[1].set_coordinates(std::vector<double>{4.7e-3, 0});
    turns[1].set_dimensions(std::vector<double>{foilWidth, foilHeight});
    turns[1].set_section("Foil section 0");
    turns[1].set_layer("Foil section 0 layer 0");
    auto sections = coil.get_sections_description().value();
    auto layers = coil.get_layers_description().value();
    auto foilSection = sections[0];
    auto foilLayer = layers[0];
    auto partialWindings = foilLayer.get_partial_windings();
    REQUIRE(partialWindings.size() == 1);
    partialWindings[0].set_winding("Foil");
    foilSection.set_name("Foil section 0");
    foilSection.set_partial_windings(partialWindings);
    foilSection.set_coordinates(std::vector<double>{4.7e-3, 0});
    foilSection.set_dimensions(std::vector<double>{foilWidth, foilHeight});
    foilLayer.set_name("Foil section 0 layer 0");
    foilLayer.set_section("Foil section 0");
    foilLayer.set_partial_windings(partialWindings);
    foilLayer.set_coordinates(std::vector<double>{4.7e-3, 0});
    foilLayer.set_dimensions(std::vector<double>{foilWidth, foilHeight});
    sections.push_back(foilSection);
    layers.push_back(foilLayer);
    coil.set_functional_description(windings);
    coil.set_sections_description(sections);
    coil.set_layers_description(layers);
    coil.set_turns_description(turns);

    Field inducedField;
    std::vector<FieldPoint> points;
    for (double x : {4.35e-3, 6.5e-3}) {
        for (double y : {-3e-3, 0.0, 1e-3, 2.5e-3}) {
            FieldPoint point;
            point.set_point(std::vector<double>{x, y});
            points.push_back(point);
        }
    }
    const double frequency = 1;
    inducedField.set_data(points);
    inducedField.set_frequency(frequency);
    const auto operatingPoint = OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, 1e-3, 22, {1.0}, {1.0, 1e-9});
    auto field_with = [&](bool foilEddyReaction) {
        MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY);
        magneticField.set_include_foil_eddy_reaction(foilEddyReaction);
        return magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic, inducedField).get_field_per_frequency()[0].get_data();
    };
    const auto open = field_with(false);
    const auto screened = field_with(true);
    REQUIRE(open.size() == points.size());
    REQUIRE(screened.size() == points.size());
    for (size_t index = 0; index < points.size(); ++index) {
        const double magnitude = std::hypot(open[index].get_real(), open[index].get_imaginary());
        INFO("point (" << points[index].get_point()[0] << ", " << points[index].get_point()[1] << "): (" << open[index].get_real() << ", " << open[index].get_imaginary() << ") without, ("
             << screened[index].get_real() << ", " << screened[index].get_imaginary() << ") with the foil's screening");
        CHECK(std::hypot(screened[index].get_real() - open[index].get_real(), screened[index].get_imaginary() - open[index].get_imaginary()) < 1e-3 * magnitude);
    }
    settings.reset();
}

TEST_CASE("Test_Slot_Correction_Current_Gradients_Are_The_Currents_Differentiated", "[physical-model][magnetic-field][axisymmetric]") {
    // ABT #3603: a round turn's induced dipole beside a gap's mouth raises the mouth currents' gradient. The fixture is the
    // one round turn of Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing (a 2 mm gap in an ETD 24 post).
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing.json");
    const auto mouths = CoilMesher::slot_mouths(OpenMagneticsTesting::mas_loader(path).get_magnetic());
    REQUIRE(mouths.size() == 1);
    const double step = 1e-7;
    for (auto [x, y] : std::vector<std::pair<double, double>>{{4.631e-3, 0}, {4.631e-3, 1e-3}, {5.2e-3, -0.8e-3}, {6e-3, 3e-3}}) {
        const auto gradients = CoilMesher::slot_correction_current_gradients(mouths[0], x, y);
        const auto right = CoilMesher::slot_correction_currents(mouths[0], x + step, y);
        const auto left = CoilMesher::slot_correction_currents(mouths[0], x - step, y);
        const auto up = CoilMesher::slot_correction_currents(mouths[0], x, y + step);
        const auto down = CoilMesher::slot_correction_currents(mouths[0], x, y - step);
        REQUIRE(gradients.size() == right.size());
        double largest = 0;
        for (const auto& gradient : gradients) {
            largest = std::max({largest, std::abs(gradient[0]), std::abs(gradient[1])});
        }
        REQUIRE(largest > 0);
        for (size_t piece = 0; piece < gradients.size(); ++piece) {
            INFO("source (" << x << ", " << y << "), piece " << piece);
            CHECK(std::abs(gradients[piece][0] - (right[piece] - left[piece]) / (2 * step)) < 1e-4 * largest);
            CHECK(std::abs(gradients[piece][1] - (up[piece] - down[piece]) / (2 * step)) < 1e-4 * largest);
        }
    }
}

TEST_CASE("Test_Axisymmetric_Window_Gap_Mouth_Is_Met_On_The_Post_Face", "[physical-model][magnetic-field][axisymmetric]") {
    // A tangential H wanted on a band of the post face (a gap mouth): the correction gives it there and nothing elsewhere.
    AxisymmetricWindow window(4.75e-3, 11.35e-3, -11e-3, 11e-3);
    auto mismatch = window.empty_mismatch();
    window.add_wall_field(mismatch, true, 0.0, 0.82e-3, 1000.0);
    window.add_wall_field(mismatch, false, -11e-3, 11e-3, 1000.0 * 0.82e-3 / 22e-3);
    auto correction = window.solve(mismatch);
    const double nearPost = 4.75e-3 + 2e-6;
    CHECK_THAT(window.correction_field(correction, nearPost, 0.41e-3).second, Catch::Matchers::WithinRel(1000.0, 0.03));
    CHECK(std::abs(window.correction_field(correction, nearPost, 5e-3).second) < 0.01 * 1000.0);
    CHECK_THAT(window.correction_field(correction, 11.35e-3 - 2e-6, 5e-3).second, Catch::Matchers::WithinRel(1000.0 * 0.82e-3 / 22e-3, 0.05));
}

TEST_CASE("Test_Gmres_Batch_Throws_When_The_Operator_Returns_NaN", "[magnetic-field][gmres]" "[smoke-test]") {
    // ABT #2384: an operator product that is NaN passed "nextNorm != 0" but not "nextNorm > 0", so the next Arnoldi step
    // read a basis vector that was never stored (an out-of-bounds read, seen as a crash in the WASM engine). It must throw.
    using Complex = std::complex<double>;
    OpenMagnetics::GmresBatchApply apply = [](const std::vector<size_t>& systems, const std::vector<const std::vector<Complex>*>& inputs,
                                              const std::vector<std::vector<Complex>*>& outputs) {
        for (size_t index = 0; index < systems.size(); ++index) {
            for (auto& value : *outputs[index]) {
                value = Complex(std::numeric_limits<double>::quiet_NaN(), 0);
            }
        }
    };
    std::vector<OpenMagnetics::GmresPrecondition> identity = {[](const std::vector<Complex>& residual, std::vector<Complex>& result) { result = residual; }};
    std::vector<std::vector<Complex>> rightHandSides = {{Complex(1, 0), Complex(2, 0)}};
    CHECK_THROWS_AS(OpenMagnetics::solve_gmres_batch(apply, identity, rightHandSides, 1e-10, 10, 100), OpenMagnetics::NaNResultException);
}

TEST_CASE("Test_Gmres_Batch_Solves_A_Dense_Complex_System_With_Restarts", "[magnetic-field][gmres]" "[smoke-test]") {
    // ABT #3691: the modified Gram-Schmidt runs in real arithmetic with four partial sums. A dense complex system of 37
    // unknowns (not a multiple of four: the tail of the sums runs too), restarted every 10 steps, three right-hand sides in
    // one batch: every system reaches the tolerance on its true residual, in as many steps as the complex-arithmetic
    // Gram-Schmidt took (pinned), and a system solved in the batch is the one solved alone.
    using Complex = std::complex<double>;
    const size_t n = 37;
    std::vector<Complex> matrix(n * n);
    uint64_t state = 3691;
    auto next = [&state]() {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) / 9007199254740992.0 - 0.5;
    };
    for (size_t row = 0; row < n; ++row) {
        for (size_t column = 0; column < n; ++column) {
            matrix[row * n + column] = Complex(next(), next()) * 0.6 + (row == column ? Complex(2.0 + 0.05 * static_cast<double>(row), 1.0) : Complex(0));
        }
    }
    auto multiply = [&](const std::vector<Complex>& x, std::vector<Complex>& y) {
        for (size_t row = 0; row < n; ++row) {
            Complex sum = 0;
            for (size_t column = 0; column < n; ++column) {
                sum += matrix[row * n + column] * x[column];
            }
            y[row] = sum;
        }
    };
    OpenMagnetics::GmresBatchApply apply = [&](const std::vector<size_t>& systems, const std::vector<const std::vector<Complex>*>& inputs,
                                               const std::vector<std::vector<Complex>*>& outputs) {
        for (size_t index = 0; index < systems.size(); ++index) {
            multiply(*inputs[index], *outputs[index]);
        }
    };
    auto identity = [](const std::vector<Complex>& residual, std::vector<Complex>& result) { result = residual; };
    std::vector<std::vector<Complex>> rightHandSides(3, std::vector<Complex>(n));
    for (auto& rightHandSide : rightHandSides) {
        for (auto& value : rightHandSide) {
            value = Complex(next(), next());
        }
    }
    const double tolerance = 1e-10;
    std::vector<size_t> iterations;
    const auto solutions = OpenMagnetics::solve_gmres_batch(apply, {identity, identity, identity}, rightHandSides, tolerance, 10, 1000, &iterations);
    const std::vector<size_t> pinnedIterations = {31, 31, 32};
    for (size_t system = 0; system < rightHandSides.size(); ++system) {
        std::vector<Complex> product(n);
        multiply(solutions[system], product);
        double residual = 0, reference = 0;
        for (size_t row = 0; row < n; ++row) {
            residual += std::norm(rightHandSides[system][row] - product[row]);
            reference += std::norm(rightHandSides[system][row]);
        }
        CHECK(std::sqrt(residual) <= tolerance * std::sqrt(reference));
        CHECK(iterations[system] == pinnedIterations[system]);
        const auto alone = OpenMagnetics::solve_gmres_batch(apply, {identity}, {rightHandSides[system]}, tolerance, 10, 1000);
        CHECK(alone[0] == solutions[system]);
    }
}


// ABT #2594 (Quicksilver): a hierarchical matrix whose pure parts are built on several threads (EntryPurity) is the same,
// bit for bit, as one built in order on one thread: its products, the impure entries' order-dependent values, and which
// exception an entry throws.
namespace {
std::vector<std::array<double, 2>> purity_test_points(size_t count) {
    std::vector<std::array<double, 2>> points;
    uint64_t state = 0x2594;
    auto next = [&state]() {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) / 9007199254740992.0;
    };
    for (size_t index = 0; index < count; ++index) {
        points.push_back({next() * 0.05, next() * 0.02});
    }
    return points;
}
std::vector<std::complex<double>> purity_test_product(const OpenMagnetics::HierarchicalMatrix& matrix) {
    std::vector<std::complex<double>> x(matrix.columns());
    for (size_t column = 0; column < x.size(); ++column) {
        x[column] = std::complex<double>(std::sin(static_cast<double>(column)), std::cos(0.5 * static_cast<double>(column)));
    }
    std::vector<std::complex<double>> y(matrix.rows(), 0.0);
    matrix.multiply_add(x, y);
    return y;
}
}  // namespace

TEST_CASE("Hierarchical matrix: pure parts built on threads give the matrix built in order", "[hierarchical-matrix][parallel][abt-2594]") {
    const auto points = purity_test_points(700);
    const size_t memoRows = 60;
    // Entries of rows and columns below memoRows go through a first-evaluated-wins memo keyed by a rounded distance, as
    // conductorMeanLog does: their values depend on the order they are evaluated in.
    auto build = [&](bool withPurity) {
        std::map<int64_t, double> memo;
        auto entry = [&](size_t row, size_t column) {
            const double dx = points[row][0] - points[column][0];
            const double dy = points[row][1] - points[column][1];
            const double distance = std::sqrt(dx * dx + dy * dy) + 1e-4;
            if (row < memoRows && column < memoRows) {
                const auto key = static_cast<int64_t>(std::llround(distance * 1e3));
                auto found = memo.find(key);
                if (found != memo.end()) {
                    return found->second;
                }
                const double value = -std::log(distance) + 1e-9 * static_cast<double>(row);
                memo.emplace(key, value);
                return value;
            }
            return -std::log(distance);
        };
        std::optional<OpenMagnetics::HierarchicalMatrix::EntryPurity> purity;
        if (withPurity) {
            purity.emplace();
            purity->impureRows.assign(points.size(), 0);
            purity->impureColumns.assign(points.size(), 0);
            for (size_t index = 0; index < memoRows; ++index) {
                purity->impureRows[index] = 1;
                purity->impureColumns[index] = 1;
            }
        }
        return OpenMagnetics::HierarchicalMatrix(points, points, entry, 1e-6, {}, purity);
    };
    const auto inOrder = purity_test_product(build(false));
    // One thread (Settings::set_maximum_threads(1)) builds the same matrix as several; no thread at all is refused.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    const size_t threads = settings.get_maximum_threads();
    CHECK_THROWS_AS(settings.set_maximum_threads(0), OpenMagnetics::InvalidInputException);
    CHECK(settings.get_maximum_threads() == threads);
    settings.set_maximum_threads(1);
    const auto oneThread = purity_test_product(build(true));
    settings.set_maximum_threads(threads);
    CHECK(oneThread == inOrder);
    for (int repeat = 0; repeat < 3; ++repeat) {
        const auto shared = purity_test_product(build(true));
        REQUIRE(shared.size() == inOrder.size());
        size_t different = 0;
        for (size_t row = 0; row < shared.size(); ++row) {
            if (shared[row] != inOrder[row]) {
                ++different;
            }
        }
        CHECK(different == 0);
    }

    // Several self entries throw (every self entry is evaluated: it lies in a dense block): the one the build in order
    // meets first throws, whichever thread reaches another first.
    auto first_exception = [&](bool withPurity) {
        auto entry = [&](size_t row, size_t column) {
            if (row == column && (row == 5 || row == 200 || row == 400 || row == 650)) {
                throw OpenMagnetics::CalculationException(OpenMagnetics::ErrorCode::CALCULATION_INVALID_RESULT, "entry " + std::to_string(row));
            }
            const double dx = points[row][0] - points[column][0];
            const double dy = points[row][1] - points[column][1];
            return -std::log(std::sqrt(dx * dx + dy * dy) + 1e-4);
        };
        std::optional<OpenMagnetics::HierarchicalMatrix::EntryPurity> purity;
        if (withPurity) {
            purity = OpenMagnetics::HierarchicalMatrix::EntryPurity{std::vector<char>(points.size(), 0), std::vector<char>(points.size(), 0)};
        }
        try {
            OpenMagnetics::HierarchicalMatrix(points, points, entry, 1e-6, {}, purity);
        }
        catch (const OpenMagnetics::CalculationException& exception) {
            return std::string(exception.what());
        }
        return std::string("nothing thrown");
    };
    const auto expected = first_exception(false);
    REQUIRE(expected != "nothing thrown");
    for (int repeat = 0; repeat < 5; ++repeat) {
        CHECK(first_exception(true) == expected);
    }
}
}  // namespace

// ABT #2478 (Alf, 2026-11-30): a stored layout with two turns at one position (a file edited by hand) made the
// parallel current split stop with the ring kernel's arithmetic, "Axisymmetric window: flux of a ring through
// itself" (CALCULATION_INVALID_RESULT). MKF names the two turns instead, with its own ErrorCode.
TEST_CASE("Parallel current split names two turns at one position", "[physical-model][magnetic-field][parallel-current-split][abt-2478]") {
    settings.reset();
    clear_databases();
    const std::string shapeName = "PQ 35/35";
    auto coil = OpenMagneticsTesting::get_quick_coil({6}, {2}, shapeName);
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_ground_gap(0.0005));
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    REQUIRE(AxisymmetricWindow::applies(magnetic.get_core(), magnetic.get_coil()));
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0);
    REQUIRE_NOTHROW(MagneticField::calculate_parallel_current_split(magnetic, inputs.get_operating_point(0), 25));

    auto turns = magnetic.get_coil().get_turns_description().value();
    REQUIRE(turns.size() == 12);
    turns[1].set_coordinates(turns[0].get_coordinates());
    magnetic.get_mutable_coil().set_turns_description(turns);
    try {
        MagneticField::calculate_parallel_current_split(magnetic, inputs.get_operating_point(0), 25);
        FAIL("two turns at one position must be refused");
    }
    catch (const CoincidentTurnsException& exception) {
        CHECK(exception.code() == ErrorCode::COIL_COINCIDENT_TURNS);
        const std::string message = exception.what();
        CHECK(message.find(turns[0].get_name()) != std::string::npos);
        CHECK(message.find(turns[1].get_name()) != std::string::npos);
    }
}
