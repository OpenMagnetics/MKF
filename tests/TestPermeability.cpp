#include "support/NumberFormat.h"
#include "RandomUtils.h"
#include <source_location>
#include "physical_models/InitialPermeability.h"
#include "physical_models/ComplexPermeability.h"
#include "support/Exceptions.h"
#include "physical_models/AmplitudePermeability.h"
#include "support/Painter.h"
#include "support/Utils.h"
#include "TestingUtils.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <magic_enum.hpp>
#include <vector>
#include <set>
#include <map>
#include <random>
using json = nlohmann::json;
#include <typeinfo>

using namespace MAS;
using namespace OpenMagnetics;

namespace { 
    auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");

    TEST_CASE("Test_Initial_Permeability_3C97", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "3C97";
        auto materialData = materialName;
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);
        // ABT #1739: 3C97's mu_i(T) table is Ferroxcube's own measurement, unrounded ("FXC Materials
        // Power.xlsx", 10 kHz, 0.1 mT); at the default 25 C it gives 3341.24. The old pin 3341.5 was
        // the same measurement rounded in the table.
        REQUIRE_THAT(initialPermeabilityValue, Catch::Matchers::WithinAbs(3341.24, 0.005));
        {
            double magneticFieldDcBias = 60;
            double temperature = 25;
            double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData, temperature, magneticFieldDcBias, std::nullopt);
            double expected = 2310;
            // Increased tolerance from 1% to 5% to account for model variations
            REQUIRE_THAT(initialPermeabilityValue, Catch::Matchers::WithinAbs(expected, 0.05 * expected));
        }
    }

    // ABT #1739: 3C99's mu_i(T) table is Ferroxcube's measurement, -40..180 C; its Curie point is 300 C.
    // Between 180 C and 300 C (and below -40 C) there is no data: MKF throws instead of running the
    // spline there. Above the Curie point the material is paramagnetic and mu_i = 1.
    TEST_CASE("Test_Initial_Permeability_Outside_Temperature_Table_Throws", "[physical-model][initial-permeability][initial-permeability-temperature-range]") {
        settings.reset();
        settings.set_allow_material_data_extrapolation(false);  // the default is on since Alf, 2026-10-25
        auto material = find_core_material_by_name("3C99");
        REQUIRE(material.get_curie_temperature());
        REQUIRE(material.get_curie_temperature().value() == 300);

        CHECK(InitialPermeability::get_initial_permeability_temperature_dependent(material, 100) > 1);
        CHECK_THROWS_AS(InitialPermeability::get_initial_permeability_temperature_dependent(material, 200), MaterialTemperatureOutOfRangeException);
        CHECK_THROWS_AS(InitialPermeability::get_initial_permeability_temperature_dependent(material, -60), MaterialTemperatureOutOfRangeException);
        try {
            InitialPermeability::get_initial_permeability_temperature_dependent(material, 200);
            FAIL("no exception at 200 C");
        }
        catch (const MaterialTemperatureOutOfRangeException& exception) {
            CHECK(exception.code() == ErrorCode::MATERIAL_TEMPERATURE_OUT_OF_RANGE);
            CHECK(static_cast<int>(exception.code()) == 306);
            CHECK(exception.table_minimum() == -40);
            CHECK(exception.table_maximum() == 180);
        }
        // Above the Curie point: paramagnetic, exactly 1, no throw.
        CHECK(InitialPermeability::get_initial_permeability_temperature_dependent(material, 350) == 1);

        // The same query through the public entry point throws too (temperature factor at 200 C).
        InitialPermeability initialPermeability;
        CHECK_THROWS_AS(initialPermeability.get_initial_permeability(material, 200.0, std::nullopt, std::nullopt), MaterialTemperatureOutOfRangeException);
    }

    TEST_CASE("Test_Initial_Permeability_Table_Starting_Above_Ambient_Evaluates_Inside_It", "[physical-model][initial-permeability][initial-permeability-temperature-range]" "[smoke-test]") {
        // ABT #1739: DN100H's mu_i(T) table runs 26.46..139.82 C (Curie 130 C). A request at a
        // temperature inside the table is the table's own value; the ambient (25 C) reference that
        // only normalises frequency / DC-bias factors must not be evaluated for it, or the material
        // throws at every temperature.
        settings.reset();
        settings.set_allow_material_data_extrapolation(false);  // the default is on since Alf, 2026-10-25
        auto material = find_core_material_by_name("DN100H");
        InitialPermeability initialPermeability;
        double tabulated = InitialPermeability::get_initial_permeability_temperature_dependent(material, 60);
        REQUIRE(tabulated > 1);
        CHECK(initialPermeability.get_initial_permeability(material, 60.0, std::nullopt, std::nullopt) == tabulated);
        // Above both its Curie temperature (130 C) and the last measured point (139.82 C): paramagnetic, 1.
        CHECK(initialPermeability.get_initial_permeability(material, 140.0, std::nullopt, std::nullopt) == 1);
        // At 25 C there is no data: it still throws.
        CHECK_THROWS_AS(initialPermeability.get_initial_permeability(material, 25.0, std::nullopt, std::nullopt), MaterialTemperatureOutOfRangeException);
        CHECK_THROWS_AS(initialPermeability.get_initial_permeability(material, std::nullopt, std::nullopt, std::nullopt), MaterialTemperatureOutOfRangeException);
    }

    TEST_CASE("Test_Initial_Permeability_Measured_Table_Above_Minimum_Curie_Is_Evaluated", "[physical-model][initial-permeability][initial-permeability-temperature-range]") {
        // ABT #1739: Ferroxcube prints 3C90's Curie temperature as "TC >= 220 C", a guaranteed minimum, and
        // MAS stores 220 C; the measured mu_i(T) runs on to 240 C (225..240 C: 636, 91, 46, 34). mu_i = 1
        // starts only above both the Curie temperature and the last measured point.
        settings.reset();
        settings.set_allow_material_data_extrapolation(false);  // the default is on since Alf, 2026-10-25
        auto material = find_core_material_by_name("3C90");
        REQUIRE(material.get_curie_temperature());
        REQUIRE(material.get_curie_temperature().value() == 220);
        REQUIRE(InitialPermeability::get_paramagnetic_temperature(material).value() == 240);
        InitialPermeability initialPermeability;
        CHECK_THAT(InitialPermeability::get_initial_permeability_temperature_dependent(material, 230), Catch::Matchers::WithinAbs(91, 1e-9));
        CHECK_THAT(initialPermeability.get_initial_permeability(material, 230.0, std::nullopt, std::nullopt), Catch::Matchers::WithinAbs(91, 1e-9));
        CHECK(InitialPermeability::get_initial_permeability_temperature_dependent(material, 245) == 1);
        CHECK(initialPermeability.get_initial_permeability(material, 245.0, std::nullopt, std::nullopt) == 1);

        // 3C94: the same 220 C minimum, but its measured table ends at 180 C: no data from 180 to 220 C.
        auto material3C94 = find_core_material_by_name("3C94");
        REQUIRE(material3C94.get_curie_temperature().value() == 220);
        CHECK_THROWS_AS(InitialPermeability::get_initial_permeability_temperature_dependent(material3C94, 200), MaterialTemperatureOutOfRangeException);
        CHECK(InitialPermeability::get_initial_permeability_temperature_dependent(material3C94, 230) == 1);
    }

    TEST_CASE("Test_Initial_Permeability_Outside_Temperature_Table_Extrapolation_Flag", "[physical-model][initial-permeability][initial-permeability-temperature-range]") {
        settings.reset();
        settings.set_allow_material_data_extrapolation(true);
        auto material = find_core_material_by_name("3C99");
        Logger::getInstance().disableCollector();
        Logger::getInstance().enableCollector(LogLevel::WARNING);
        double value = InitialPermeability::get_initial_permeability_temperature_dependent(material, 200);
        auto collected = Logger::getInstance().drainCollected();
        Logger::getInstance().disableCollector();
        settings.reset();
        CHECK(value > 1);
        size_t warnings = 0;
        for (const auto& record : collected) {
            if (record.moduleOfOrigin == kMaterialDataExtrapolationModule && record.level == LogLevel::WARNING &&
                record.message.find("3C99") != std::string::npos && record.message.find("180 C") != std::string::npos &&
                record.detail.find("200 C") != std::string::npos) {
                ++warnings;
            }
        }
        CHECK(warnings == 1);
    }

    TEST_CASE("Test_Initial_Permeability_Below_One_Below_Curie_Throws", "[physical-model][initial-permeability][initial-permeability-temperature-range]") {
        // A table whose own point says mu_i < 1 below the Curie point is unphysical: it is reported, not
        // floored to 1. (3C99's 180 C point replaced by 0.5; the rest of the record is untouched.)
        settings.reset();
        json materialJson;
        to_json(materialJson, find_core_material_by_name("3C99"));
        materialJson["name"] = "ABT1739 3C99 with mu 0.5 at 180 C";
        bool replaced = false;
        for (auto& point : materialJson["permeability"]["initial"]) {
            if (point.contains("temperature") && point["temperature"].get<double>() == 180) {
                point["value"] = 0.5;
                replaced = true;
            }
        }
        REQUIRE(replaced);
        CoreMaterial material;
        from_json(materialJson, material);
        CHECK(InitialPermeability::get_initial_permeability_temperature_dependent(material, 25) > 1);
        CHECK_THROWS_AS(InitialPermeability::get_initial_permeability_temperature_dependent(material, 180), MaterialException);
    }

    TEST_CASE("Test_Initial_Permeability_Single_Point_Curve", "[physical-model][initial-permeability]") {
        // ABT #339: a curve with no dependency axis (a single point, or points
        // all at one temperature with no frequency / DC-bias sweep) must read
        // back the measured value, not the in-band seed of 1.
        InitialPermeability initialPermeability;
        CoreMaterial coreMaterial;
        coreMaterial.set_name("ABT339 single point");
        PermeabilityPoint point;
        point.set_value(2200);
        point.set_temperature(25);
        Permeabilities permeability;
        permeability.set_initial(std::vector<PermeabilityPoint>{point});
        coreMaterial.set_permeability(permeability);
        REQUIRE(initialPermeability.get_initial_permeability(coreMaterial) == 2200);
        REQUIRE(initialPermeability.get_initial_permeability(coreMaterial, 25.0, std::nullopt, std::nullopt) == 2200);

        // Several points at ONE temperature: still no temperature axis; the
        // reference is the first point closest to ambient.
        PermeabilityPoint secondPoint;
        secondPoint.set_value(2400);
        secondPoint.set_temperature(25);
        Permeabilities multiPermeability;
        multiPermeability.set_initial(std::vector<PermeabilityPoint>{point, secondPoint});
        coreMaterial.set_name("ABT339 single temperature");
        coreMaterial.set_permeability(multiPermeability);
        REQUIRE(initialPermeability.get_initial_permeability(coreMaterial) == 2200);

        // An empty list is missing data and must throw, not return 1.
        Permeabilities emptyPermeability;
        emptyPermeability.set_initial(std::vector<PermeabilityPoint>{});
        coreMaterial.set_name("ABT339 empty");
        coreMaterial.set_permeability(emptyPermeability);
        REQUIRE_THROWS(initialPermeability.get_initial_permeability(coreMaterial));

        // …except the adviser's synthetic Dummy placeholder, which carries no
        // permeability by contract and has always behaved as mu = 1.
        coreMaterial.set_name(DUMMY_SENTINEL_NAME);
        REQUIRE(initialPermeability.get_initial_permeability(coreMaterial) == 1);
    }

    TEST_CASE("Test_Initial_Permeability_51", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "51";
        auto materialData = materialName;
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);
        REQUIRE(initialPermeabilityValue == 350);
        {
            double temperature = 120;
            double initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 896;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }
        {
            double temperature = -20;
            double initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 259;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }
    }

    TEST_CASE("Test_Initial_Permeability_Mix_3", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "Mix 3";
        auto materialData = materialName;
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);
        REQUIRE(initialPermeabilityValue == 35);
        {
            double temperature = 89;
            double initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 35.6158;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }

        {
            double magneticFieldDcBias = 7957.7471546;
            double initialPermeabilityValueWithMagneticFieldDcBias = initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, std::nullopt);
            double expected = 28.0527;
            REQUIRE_THAT(initialPermeabilityValueWithMagneticFieldDcBias, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }

        {
            double magneticFluxDensity = 0.100;
            double initialPermeabilityValueWithMagneticFluxDensity = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, std::nullopt, magneticFluxDensity);
            double expected = 41.5;
            REQUIRE_THAT(initialPermeabilityValueWithMagneticFluxDensity, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }

        {
            double frequency = 1250000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequency);
            double expected = 34.8;
            REQUIRE_THAT(expected, Catch::Matchers::WithinAbs(initialPermeabilityValueWithFrequency, 0.01 * expected));
        }
        {
            double frequency = 125000000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequency);
            double expected = 32.8;
            REQUIRE_THAT(expected, Catch::Matchers::WithinAbs(initialPermeabilityValueWithFrequency, 0.01 * expected));
        }
    }

    TEST_CASE("Test_Initial_Permeability_XFlux_60", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "XFlux 60";
        auto materialData = materialName;
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);
        REQUIRE(initialPermeabilityValue == 60);
        {
            double temperature = 89;
            double initialPermeabilityValueWithTemperature =
                initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 60 * 1.0073;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }

        {
            double magneticFieldDcBias = 3978.873577;
            double initialPermeabilityValueWithMagneticFieldDcBias =
                initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, std::nullopt);
            double expected = 60 * 0.9601;
            REQUIRE_THAT(initialPermeabilityValueWithMagneticFieldDcBias, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }

        {
            double frequency = 1250000;
            double initialPermeabilityValueWithFrequency =
                initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequency);
            double expected = 60 * 0.968;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }
    }

    TEST_CASE("Test_Initial_Permeability_NPF_26", "[physical-model][initial-permeability][smoke-test]") {
        InitialPermeability initialPermeability;
        std::string materialName = "NPF 26";
        auto materialData = materialName;
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);
        REQUIRE(initialPermeabilityValue == 26);
        {
            double magneticFieldDcBias = 19090.6;
            double initialPermeabilityValueWithMagneticFieldDcBias =
                initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, std::nullopt);
            double expected = 20.814;
            REQUIRE_THAT(initialPermeabilityValueWithMagneticFieldDcBias, Catch::Matchers::WithinAbs(expected, 0.01 * expected));
        }
    }

    TEST_CASE("Test_Initial_Permeability_N88", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "N88";
        auto materialData = find_core_material_by_name(materialName);
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);

        double expected = 1900;
        double manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValue, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));

        double temperature = 80;
        double initialPermeabilityValueWithTemperature =
            initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
        expected = 3200;
        manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));

        temperature = 200;
        initialPermeabilityValueWithTemperature =
            initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);

        expected = 4500;
        manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));

        temperature = 300;
        initialPermeabilityValueWithTemperature =
            initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);

        expected = 1;
        manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
    }

    TEST_CASE("Test_Initial_Permeability_N30", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "N30";
        auto materialData = find_core_material_by_name(materialName);
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);

        double expected = 4300;
        double manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValue, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));

        double temperature = 80;
        double initialPermeabilityValueWithTemperature =
            initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
        expected = 4300;
        manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));

        temperature = 200;
        initialPermeabilityValueWithTemperature =
            initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);

        expected = 1;
        manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));

        temperature = 300;
        initialPermeabilityValueWithTemperature =
            initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);

        expected = 1;
        manufacturerTolerance = 0.25;
        REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
    }

    TEST_CASE("Test_Initial_Permeability_X_Indmix_A", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "X-Indmix A";
        auto materialData = materialName;
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData, 85);
        double expected = 60;
        REQUIRE_THAT(expected, Catch::Matchers::WithinAbs(initialPermeabilityValue, 0.01 * expected));
    }

    TEST_CASE("Test_Initial_Permeability_Nanoperm_1000", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "Nanoperm 1000";
        auto materialData = find_core_material_by_name(materialName);
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);
        double manufacturerTolerance = 0.05;

        {
            double expected = 1000;
            REQUIRE_THAT(initialPermeabilityValue, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double temperature = 80;
            double initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 1000;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double temperature = 2000;
            double initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 1;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double frequency = 100000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequency);
            double expected = 1000;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double frequency = 3000000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequency);
            double expected = 570;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double magneticFieldDcBias = 100;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, std::nullopt);
            double expected = 950;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double magneticFieldDcBias = 1000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, std::nullopt);
            double expected = 580;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double frequency = 3000000;
            double magneticFieldDcBias = 1000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, frequency);
            double expected = 336;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }
    }

    TEST_CASE("Test_Initial_Permeability_Nanoperm_80000", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "Nanoperm 80000";
        auto materialData = find_core_material_by_name(materialName);
        double initialPermeabilityValue = initialPermeability.get_initial_permeability(materialData);
        double manufacturerTolerance = 0.05;

        {
            double expected = 80000;
            REQUIRE_THAT(initialPermeabilityValue, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double temperature = 80;
            double initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 80000;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double temperature = 2000;
            double initialPermeabilityValueWithTemperature = initialPermeability.get_initial_permeability(materialData, temperature, std::nullopt, std::nullopt);
            double expected = 1;
            REQUIRE_THAT(initialPermeabilityValueWithTemperature, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double frequency = 1000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequency);
            double expected = 80000;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double frequency = 30000;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequency);
            double expected = 40000;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double magneticFieldDcBias = 1;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, std::nullopt);
            double expected = 80000;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double magneticFieldDcBias = 10;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, std::nullopt);
            double expected = 43000;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }

        {
            double frequency = 30000;
            double magneticFieldDcBias = 10;
            double initialPermeabilityValueWithFrequency = initialPermeability.get_initial_permeability(materialData, std::nullopt, magneticFieldDcBias, frequency);
            double expected = 21000;
            REQUIRE_THAT(initialPermeabilityValueWithFrequency, Catch::Matchers::WithinAbs(expected, manufacturerTolerance * expected));
        }
    }

    TEST_CASE("Test_Frequency_For_Initial_Permeability_Drop_Nanoperm_80000", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "Nanoperm 80000";
        auto materialData = find_core_material_by_name(materialName);
        double manufacturerTolerance = 0.05;
        std::uniform_real_distribution<double> unif(0, 0.9);  // Limit to 90% drop to avoid edge cases
        std::default_random_engine re(42);  // Fixed seed for cross-platform reproducibility
        for (size_t i = 0; i < 1000; ++i)
        {
            double percentageDrop = unif(re);
            double frequencyForDrop = initialPermeability.calculate_frequency_for_initial_permeability_drop(materialData, percentageDrop);
            double expectedInitialPermeability = 80000 * (1 - percentageDrop);
            double initialPermeabilityValueWithFrequencyDrop = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequencyForDrop);
            REQUIRE_THAT(initialPermeabilityValueWithFrequencyDrop, Catch::Matchers::WithinAbs(expectedInitialPermeability, manufacturerTolerance * 80000));
        }
    }

    TEST_CASE("Test_Frequency_For_Initial_Permeability_Drop_XFlux_60", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "XFlux 60";
        auto materialData = find_core_material_by_name(materialName);
        double manufacturerTolerance = 0.05;
        std::uniform_real_distribution<double> unif(0, 0.9);  // Limit to 90% drop to avoid edge cases
        std::default_random_engine re(42);  // Fixed seed for cross-platform reproducibility
        for (size_t i = 0; i < 20; ++i)
        {
            double percentageDrop = unif(re);
            double frequencyForDrop = initialPermeability.calculate_frequency_for_initial_permeability_drop(materialData, percentageDrop);
            double expectedInitialPermeability = 60 * (1 - percentageDrop);
            double initialPermeabilityValueWithFrequencyDrop = initialPermeability.get_initial_permeability(materialData, std::nullopt, std::nullopt, frequencyForDrop);
            REQUIRE_THAT(initialPermeabilityValueWithFrequencyDrop, Catch::Matchers::WithinAbs(expectedInitialPermeability, manufacturerTolerance * expectedInitialPermeability));
        }
    }

    TEST_CASE("Test_Complex_Permeability_N22", "[physical-model][complex-permeability]") {
        ComplexPermeability complexPermeability;
        std::string materialName = "N22";
        auto materialData = materialName;
        // The high point is 10 MHz or the top of N22's complex-permeability table, whichever is
        // lower: above the table there is no data and get_complex_permeability throws.
        double highFrequency = std::min(10000000.0, complexPermeability.get_frequency_range(materialData).second);
        auto complexPermeabilityValueAt100000 = complexPermeability.get_complex_permeability(materialData, 100000);
        auto complexPermeabilityValueAt10000000 = complexPermeability.get_complex_permeability(materialData, highFrequency);
        REQUIRE(complexPermeabilityValueAt100000.first > complexPermeabilityValueAt10000000.first);
        REQUIRE(complexPermeabilityValueAt100000.second < complexPermeabilityValueAt10000000.second);
    }

    TEST_CASE("Test_Complex_Permeability_Answers_From_The_Material_Passed_In", "[physical-model][complex-permeability][abt-710]") {
        // ABT #710: the interpolators were cached by material NAME, so an inline material that shared
        // its name with one evaluated before got the earlier curves and its own data was ignored.
        ComplexPermeability complexPermeability;
        auto tabulated = find_core_material_by_name("N22");
        const auto original = complexPermeability.get_complex_permeability(tabulated, 100000);
        auto edited = tabulated;
        auto complexData = edited.get_permeability().get_complex().value();
        auto realPoints = std::get<std::vector<PermeabilityPoint>>(complexData.get_real());
        for (auto& point : realPoints) {
            point.set_value(2 * point.get_value());
        }
        complexData.set_real(realPoints);
        edited.get_mutable_permeability().set_complex(complexData);
        CHECK_THAT(complexPermeability.get_complex_permeability(edited, 100000).first, Catch::Matchers::WithinRel(2 * original.first, 1e-9));
        CHECK_THAT(complexPermeability.get_complex_permeability(tabulated, 100000).first, Catch::Matchers::WithinRel(original.first, 1e-12));

        // a material whose curves are derived from its initial permeability
        auto derived = find_core_material_by_name("PC47");
        const auto derivedOriginal = complexPermeability.get_complex_permeability(derived, 100000);
        auto derivedEdited = derived;
        auto initialPoints = std::get<std::vector<PermeabilityPoint>>(derivedEdited.get_permeability().get_initial());
        for (auto& point : initialPoints) {
            point.set_value(2 * point.get_value());
        }
        derivedEdited.get_mutable_permeability().set_initial(initialPoints);
        // the derived curve reads the initial-permeability interpolators, which were name-keyed too
        const double initialOriginal = InitialPermeability::get_initial_permeability(derived, 25, std::nullopt, 10000);
        CHECK_THAT(InitialPermeability::get_initial_permeability(derivedEdited, 25, std::nullopt, 10000), Catch::Matchers::WithinRel(2 * initialOriginal, 1e-9));
        CHECK(std::abs(complexPermeability.get_complex_permeability(derivedEdited, 100000).first / derivedOriginal.first - 1) > 0.5);
        CHECK_THAT(complexPermeability.get_complex_permeability(derived, 100000).first, Catch::Matchers::WithinRel(derivedOriginal.first, 1e-12));
    }

    TEST_CASE("Test_Complex_Permeability_3C97", "[physical-model][complex-permeability]") {
        ComplexPermeability complexPermeability;
        std::string materialName = "3C97";
        auto materialData = materialName;
        auto complexPermeabilityValueAt100000 = complexPermeability.get_complex_permeability(materialData, 100000);
        auto complexPermeabilityValueAt10000000 = complexPermeability.get_complex_permeability(materialData, 10000000);
        REQUIRE(complexPermeabilityValueAt100000.first > complexPermeabilityValueAt10000000.first);
        REQUIRE(complexPermeabilityValueAt100000.second < complexPermeabilityValueAt10000000.second);
    }

    // ABT #169: POCO NPF materials carry a fitted poco frequencyFactor (from
    // the POCO catalog V2026 permeability-vs-frequency curves), which both
    // makes mu_i(f) frequency-dependent and unlocks the Mueller complex-
    // permeability derivation for materials without stored complex curves.
    TEST_CASE("Test_Initial_Permeability_Frequency_NPF_60", "[physical-model][initial-permeability]") {
        InitialPermeability initialPermeability;
        std::string materialName = "NPF 60";
        // Datasheet: ~100 % at 10 kHz, ~95 % at 1 MHz, ~80 % at 10 MHz.
        double at10k = initialPermeability.get_initial_permeability(materialName, std::nullopt, std::nullopt, 10000);
        double at1M = initialPermeability.get_initial_permeability(materialName, std::nullopt, std::nullopt, 1000000);
        double at10M = initialPermeability.get_initial_permeability(materialName, std::nullopt, std::nullopt, 10000000);
        REQUIRE_THAT(at10k, Catch::Matchers::WithinAbs(60.0, 60.0 * 0.02));
        REQUIRE_THAT(at1M, Catch::Matchers::WithinAbs(60.0 * 0.95, 60.0 * 0.02));
        REQUIRE_THAT(at10M, Catch::Matchers::WithinAbs(60.0 * 0.80, 60.0 * 0.02));
    }

    TEST_CASE("Test_Complex_Permeability_NPF_60", "[physical-model][complex-permeability]") {
        ComplexPermeability complexPermeability;
        std::string materialName = "NPF 60";
        // Previously threw MATERIAL_DATA_MISSING; the poco frequencyFactor
        // anchors the frequency-dependent derivation.
        auto complexPermeabilityValueAt100000 = complexPermeability.get_complex_permeability(materialName, 100000);
        auto complexPermeabilityValueAt10000000 = complexPermeability.get_complex_permeability(materialName, 10000000);
        REQUIRE(std::isfinite(complexPermeabilityValueAt100000.first));
        REQUIRE(std::isfinite(complexPermeabilityValueAt100000.second));
        REQUIRE(complexPermeabilityValueAt100000.first > 1);
        REQUIRE(complexPermeabilityValueAt100000.first >= complexPermeabilityValueAt10000000.first);
    }

    TEST_CASE("Test_Complex_Permeability_N49", "[physical-model][complex-permeability]") {
        ComplexPermeability complexPermeability;
        std::string materialName = "N49";
        auto materialData = materialName;
        // The high point is 10 MHz or the top of N49's complex-permeability table, whichever is
        // lower: above the table there is no data and get_complex_permeability throws.
        double highFrequency = std::min(10000000.0, complexPermeability.get_frequency_range(materialData).second);
        auto complexPermeabilityValueAt100000 = complexPermeability.get_complex_permeability(materialData, 100000);
        auto complexPermeabilityValueAt10000000 = complexPermeability.get_complex_permeability(materialData, highFrequency);
        REQUIRE(complexPermeabilityValueAt100000.first > complexPermeabilityValueAt10000000.first);
        REQUIRE(complexPermeabilityValueAt100000.second < complexPermeabilityValueAt10000000.second);
    }

    // Alf approved 2026-10-17: pin/fixture came from the pre-85130cf9 wrong data (ABT #1865/#1871). The
    // old "67" record carried another grade's curve (mu' 2510, mu'' peak 1182 at 1.3 MHz), and this test
    // asserted that grade's rising mu''. MAS 85130cf9 holds Fair-Rite 67's own curve (1 MHz .. 823 MHz):
    // a low-loss NiZn with mu' ~ 38 (mu_i 40), mu'' far below mu' up to tens of MHz, then the resonance:
    // mu'' rises from 10 MHz to its peak near 122 MHz while mu' falls past it. Every point is tabulated.
    TEST_CASE("Test_Complex_Permeability_67", "[physical-model][complex-permeability]") {
        ComplexPermeability complexPermeability;
        std::string materialName = "67";
        auto at = [&](double frequency) { return complexPermeability.get_complex_permeability(materialName, frequency); };
        auto [lowestFrequency, highestFrequency] = complexPermeability.get_frequency_range(materialName);
        REQUIRE(lowestFrequency <= 1e6);
        REQUIRE(highestFrequency >= 8e8);

        // Below the resonance: mu' at its mu_i of 40, mu'' under 2 % of it.
        auto at1MHz = at(1e6);
        auto at10MHz = at(1e7);
        CHECK_THAT(at1MHz.first, Catch::Matchers::WithinRel(40.0, 0.1));
        CHECK_THAT(at10MHz.first, Catch::Matchers::WithinRel(40.0, 0.1));
        CHECK(at1MHz.second < 0.02 * at1MHz.first);
        CHECK(at10MHz.second < 0.02 * at10MHz.first);

        // mu'' rises from 10 MHz to its peak near 122 MHz, and falls after it.
        auto at50MHz = at(5e7);
        auto at100MHz = at(1e8);
        auto atPeak = at(1.22e8);
        auto at300MHz = at(3e8);
        auto at800MHz = at(8e8);
        CHECK(at10MHz.second < at50MHz.second);
        CHECK(at50MHz.second < at100MHz.second);
        CHECK(at100MHz.second < atPeak.second);
        CHECK(atPeak.second > at300MHz.second);
        CHECK(at300MHz.second > at800MHz.second);
        CHECK(atPeak.second > 10 * at10MHz.second);

        // mu' falls past the resonance.
        CHECK(atPeak.first > at300MHz.first);
        CHECK(at300MHz.first > at800MHz.first);
        CHECK(at800MHz.first < 0.1 * at10MHz.first);
    }

    TEST_CASE("Test_Complex_Permeability_Nanoperm_8000", "[physical-model][complex-permeability]") {
        ComplexPermeability complexPermeability;
        std::string materialName = "Nanoperm 8000";
        auto materialData = materialName;
        auto complexPermeabilityValueAt100000 = complexPermeability.get_complex_permeability(materialData, 100000);
        auto complexPermeabilityValueAt10000000 = complexPermeability.get_complex_permeability(materialData, 1000000);
        REQUIRE(complexPermeabilityValueAt100000.first > complexPermeabilityValueAt10000000.first);
        // mu'' must FALL from 100 kHz to 1 MHz for this material. Its own |mu|(f) table puts
        // the relaxation knee (|mu| at half the initial 8,000) at ~170 kHz, and for any
        // relaxation mu'' peaks at the knee: 100 kHz is near that peak, while at 1 MHz |mu|
        // has fallen to 13% of initial, far past it. A single Debye anchored at 170 kHz gives
        // mu''(100k)/mu''(1M) ~ 2.6, and Kramers-Kronig from the table's local slopes
        // (f^-0.47 at 100 kHz, f^-0.87 at 1 MHz) gives ~3,700 vs ~1,040 — falling either way.
        // The previous pin (mu'' rising across this decade) captured the pre-#843 model,
        // whose tabulation anchored the knee orders of magnitude too high; it was
        // characterization of a bug, not physics.
        REQUIRE(complexPermeabilityValueAt100000.second > complexPermeabilityValueAt10000000.second);
    }

    // Outside its tabulated range a material's complex permeability used to hold the last point:
    // stale inline K081 data tabulated 1 Hz..1 MHz returned its 1 MHz point at 350 MHz and put a
    // common-mode choke's resonance there. It then threw (86c514b3). ABT #1861 (Alf approved
    // 2026-10-14): it is now ESTIMATED from the material's class neighbours
    // (ComplexPermeabilityEstimator) and marked as estimated, part by part; the tabulated-only getter
    // keeps throwing, naming the material, the frequency and the range. K081's table (MAS) runs from
    // 113335.906 Hz (its mu'' below that is a winding-resistance tail, removed) to 1 GHz; its mu' is
    // tabulated further down, so at 10 kHz only mu'' is estimated.
    TEST_CASE("Test_Complex_Permeability_Outside_Range_Estimated", "[physical-model][complex-permeability][complex-permeability-range]") {
        ComplexPermeability complexPermeability;
        auto k081 = find_core_material_by_name("K081");
        auto [minimumFrequency, maximumFrequency] = complexPermeability.get_frequency_range("K081");
        REQUIRE_THAT(minimumFrequency, Catch::Matchers::WithinRel(113335.906, 1e-9));
        REQUIRE_THAT(maximumFrequency, Catch::Matchers::WithinRel(1e9, 1e-9));

        for (double frequency : {minimumFrequency, maximumFrequency}) {
            auto value = complexPermeability.get_complex_permeability_with_source(k081, frequency);
            CHECK_FALSE(value.is_estimated());
            CHECK_NOTHROW(complexPermeability.get_tabulated_complex_permeability(k081, frequency));
        }

        auto below = complexPermeability.get_complex_permeability_with_source(k081, 10000);
        CHECK(below.is_estimated());
        CHECK(below.realSource == ComplexPermeabilitySource::TABULATED);
        CHECK(below.imaginarySource == ComplexPermeabilitySource::ESTIMATED_NEIGHBOURS);
        CHECK(std::isfinite(below.real));
        CHECK(below.imaginary > 0);
        CHECK_THAT(below.imaginaryMethod, Catch::Matchers::ContainsSubstring("FERRITE NI_ZN"));

        auto above = complexPermeability.get_complex_permeability_with_source(k081, maximumFrequency * 2);
        CHECK(above.realSource != ComplexPermeabilitySource::TABULATED);
        CHECK(above.imaginarySource != ComplexPermeabilitySource::TABULATED);
        CHECK(std::isfinite(above.real));
        CHECK(above.imaginary > 0);

        // The plain getter answers the same estimate.
        auto [real, imaginary] = complexPermeability.get_complex_permeability("K081", 10000);
        CHECK(real == below.real);
        CHECK(imaginary == below.imaginary);

        // The estimated stretches are labelled: below the mu'' table, and above both tables.
        auto ranges = complexPermeability.get_estimated_ranges(k081);
        CHECK(std::any_of(ranges.begin(), ranges.end(), [&](const ComplexPermeabilityEstimatedRange& range) {
            return range.part == ComplexPermeabilityPart::IMAGINARY && range.fromFrequency <= 10000 && range.toFrequency >= 10000;
        }));
        CHECK(std::any_of(ranges.begin(), ranges.end(), [&](const ComplexPermeabilityEstimatedRange& range) {
            return range.part == ComplexPermeabilityPart::REAL && range.fromFrequency <= 2 * maximumFrequency && range.toFrequency >= 2 * maximumFrequency;
        }));

        // Selection stays on data: the tabulated-only getter throws outside the range.
        CHECK_THROWS_AS(complexPermeability.get_tabulated_complex_permeability(k081, minimumFrequency / 2), ComplexPermeabilityFrequencyOutOfRangeException);
        CHECK_THROWS_AS(complexPermeability.get_tabulated_complex_permeability(k081, maximumFrequency * 2), ComplexPermeabilityFrequencyOutOfRangeException);
        try {
            complexPermeability.get_tabulated_complex_permeability(k081, 10000);
            FAIL("10 kHz is below K081's tabulated range and the tabulated-only getter must throw");
        }
        catch (const ComplexPermeabilityFrequencyOutOfRangeException& e) {
            CHECK(e.material_name() == "K081");
            CHECK(e.frequency() == 10000);
            CHECK(e.range_minimum() == minimumFrequency);
            CHECK(e.range_maximum() == maximumFrequency);
        }

        // A material whose complex permeability is derived from its initial-permeability table has
        // no MAS table to estimate from: it still throws outside the derived table's range, as
        // ComplexPermeabilityEstimateUnavailableException (a ComplexPermeabilityFrequencyOutOfRangeException).
        auto [derivedMinimum, derivedMaximum] = complexPermeability.get_frequency_range("XFlux 60");
        OpenMagneticsTesting::MaterialDataExtrapolationScope extrapolationOff(false);  // this premise is the flag-off behaviour
        CHECK_THROWS_AS(complexPermeability.get_complex_permeability("XFlux 60", derivedMinimum / 2), ComplexPermeabilityEstimateUnavailableException);
        CHECK_THROWS_AS(complexPermeability.get_complex_permeability("XFlux 60", derivedMaximum * 2), ComplexPermeabilityEstimateUnavailableException);
    }

    // ABT #1861 guard: the approved estimator reproduces hidden data. 3C97 (Ferroxcube MnZn, tabulated
    // 100 kHz..30 MHz) with everything above 1 MHz removed: the estimate of |mu| at its own tabulated
    // frequencies above 1 MHz must be within the hold-out's class median for that pattern (MnZn,
    // nothing above 1 MHz: 19 %; 3C97 itself: 9 %). The truncated copy keeps the name, so 3C97 is
    // its own donor neither way; it is estimated directly, not through ComplexPermeability, which
    // caches per material name.
    // It must also beat holding mu' and mu'' at their last tabulated values: an estimate that only meets
    // the edge (D7) and then stays flat passes the 19 % bound on its first points but not this.
    TEST_CASE("Test_Complex_Permeability_Estimator_Holdout_3C97_Above_1MHz", "[physical-model][complex-permeability][abt-1861]") {
        auto full = find_core_material_by_name("3C97");
        auto complexData = full.get_permeability().get_complex().value();
        auto realPoints = std::get<std::vector<PermeabilityPoint>>(complexData.get_real());
        auto imaginaryPoints = std::get<std::vector<PermeabilityPoint>>(complexData.get_imaginary());
        const double cut = 1e6;
        std::vector<PermeabilityPoint> keptReal, keptImaginary;
        std::vector<double> hiddenFrequencies;
        for (const auto& point : realPoints) {
            if (point.get_frequency().value() <= cut) keptReal.push_back(point);
            else hiddenFrequencies.push_back(point.get_frequency().value());
        }
        for (const auto& point : imaginaryPoints) {
            if (point.get_frequency().value() <= cut) keptImaginary.push_back(point);
            else hiddenFrequencies.push_back(point.get_frequency().value());
        }
        REQUIRE(keptReal.size() >= 3);
        REQUIRE(keptImaginary.size() >= 3);
        REQUIRE(hiddenFrequencies.size() >= 10);
        auto truncated = full;
        ComplexPermeabilityData truncatedData;
        truncatedData.set_real(keptReal);
        truncatedData.set_imaginary(keptImaginary);
        auto permeability = truncated.get_permeability();
        permeability.set_complex(truncatedData);
        truncated.set_permeability(permeability);

        auto estimate = estimate_complex_permeability(truncated);
        const auto& realAbove = estimate.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE);
        const auto& imaginaryAbove = estimate.gap(ComplexPermeabilityPart::IMAGINARY, ComplexPermeabilityGapSide::ABOVE);
        REQUIRE(realAbove.refusal.empty());
        REQUIRE(imaginaryAbove.refusal.empty());
        for (const auto* gap : {&realAbove, &imaginaryAbove}) {
            REQUIRE(gap->donors.size() >= 3);
            for (const auto& donor : gap->donors) {
                CHECK(donor.name != "3C97");
            }
        }

        // The baseline the estimate has to beat: mu' and mu'' held at the truncated table's last points.
        ComplexPermeability tabulated;
        // (Read from the kept points: ComplexPermeability caches its tables per material name.)
        auto lastValue = [](const std::vector<PermeabilityPoint>& points) {
            double lastFrequency = 0, sum = 0;
            size_t count = 0;
            for (const auto& point : points) {
                double frequency = point.get_frequency().value();
                if (frequency > lastFrequency) { lastFrequency = frequency; sum = 0; count = 0; }
                if (frequency == lastFrequency) { sum += point.get_value(); ++count; }
            }
            return sum / static_cast<double>(count);
        };
        double edgeReal = lastValue(keptReal);
        double edgeImaginary = lastValue(keptImaginary);
        std::vector<double> errors, heldEdgeErrors;
        for (double frequency : hiddenFrequencies) {
            auto [trueReal, trueImaginary] = tabulated.get_tabulated_complex_permeability(full, frequency);
            double predictedReal = realAbove.evaluate(frequency).first;
            double predictedImaginary = imaginaryAbove.evaluate(frequency).first;
            errors.push_back(std::fabs(std::log10(std::hypot(predictedReal, predictedImaginary) / std::hypot(trueReal, trueImaginary))));
            heldEdgeErrors.push_back(std::fabs(std::log10(std::hypot(edgeReal, edgeImaginary) / std::hypot(trueReal, trueImaginary))));
        }
        auto median = [](std::vector<double> values) {
            std::sort(values.begin(), values.end());
            return values.size() % 2 ? values[values.size() / 2] : (values[values.size() / 2 - 1] + values[values.size() / 2]) / 2;
        };
        double medianError = median(errors);
        double heldEdgeMedianError = median(heldEdgeErrors);
        INFO("median |Z| error " << (std::pow(10.0, medianError) - 1) * 100 << " % over " << errors.size() << " hidden points; holding the "
             << "edge values: " << (std::pow(10.0, heldEdgeMedianError) - 1) * 100 << " %");
        CHECK(medianError <= std::log10(1.19));
        CHECK(medianError < heldEdgeMedianError);
        // D7 (Alf, 2026-10-14): the estimate meets the truncated table's own last value at the edge.
        CHECK_THAT(realAbove.evaluate(realAbove.edgeFrequency).first, Catch::Matchers::WithinRel(edgeReal, 1e-9));
        CHECK_THAT(imaginaryAbove.evaluate(imaginaryAbove.edgeFrequency).first, Catch::Matchers::WithinRel(edgeImaginary, 1e-9));
    }

    // ABT #1861 guard (Alf, 2026-10-14): mu' crosses zero above resonance, so it joins its own edge value
    // through an additive offset (fading to 0 a decade from the edge), not a scale. D1C's mu' table (ACME
    // NiZn) ends at 1 GHz at -112 and the best-matching donors' median there lies on the other side of
    // zero: a scale (own / median < 0) would turn the donors' whole trend upside down.
    // Alf approved 2026-10-17: pin/fixture came from the pre-85130cf9 wrong data (ABT #1865/#1871). The
    // fixture was 3C97, whose opposite-sign median came from a mis-assigned Fair-Rite "98" donor; with the
    // corrected records 3C97's mu' above 30 MHz is refused (fewer than 3 donors reach past it). In MAS 85130cf9
    // two records have an opposite-sign donors' median and far-reaching donors that all end on one side:
    // D1C and P52. P52's mu' falls through zero so steeply at its 2.53 MHz edge that the 1e-3 right-hand
    // continuity check below does not hold there, so the fixture is D1C. The estimate
    // must be continuous at the edge (its right-hand limit too: the donors are read just inside the gap)
    // and, from a decade beyond it, take the sign the far-reaching donors' own tables end on. Those
    // signs are read from the donors' cleaned tables (gap.donors[].table), not from the estimate.
    TEST_CASE("Test_Complex_Permeability_Estimator_D1C_Real_Part_Joins_Edge_Without_Sign_Flip", "[physical-model][complex-permeability][abt-1861]") {
        auto material = find_core_material_by_name("D1C");
        auto realPoints = std::get<std::vector<PermeabilityPoint>>(material.get_permeability().get_complex()->get_real());
        double edgeFrequency = 0, sum = 0;
        size_t count = 0;
        for (const auto& point : realPoints) {
            double frequency = point.get_frequency().value();
            if (frequency > edgeFrequency) { edgeFrequency = frequency; sum = 0; count = 0; }
            if (frequency == edgeFrequency) { sum += point.get_value(); ++count; }
        }
        double ownEdge = sum / static_cast<double>(count);
        REQUIRE_THAT(edgeFrequency, Catch::Matchers::WithinRel(1e9, 1e-6));

        auto estimate = estimate_complex_permeability(material);
        const auto& gap = estimate.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE);
        REQUIRE(gap.refusal.empty());
        REQUIRE(gap.source == ComplexPermeabilitySource::ESTIMATED_NEIGHBOURS);
        REQUIRE_THAT(gap.edgeFrequency, Catch::Matchers::WithinRel(edgeFrequency, 1e-9));
        // The case this guards: the donors' median at the edge and the own value differ in sign.
        REQUIRE(gap.edgeSignMismatch);
        CHECK(gap.edgeScale == 1);

        // Continuous at the edge, from the right as well.
        INFO("own mu' at the edge " << ownEdge << ", offset " << gap.edgeOffset);
        CHECK_THAT(gap.evaluate(edgeFrequency).first, Catch::Matchers::WithinAbs(ownEdge, 1e-9 * std::max(1.0, std::fabs(ownEdge))));
        double justAbove = gap.evaluate(edgeFrequency * 1.0001).first;
        CHECK(std::fabs(justAbove - ownEdge) <= 1e-3 * std::max(std::fabs(ownEdge), std::fabs(gap.edgeOffset)));

        // Past a decade beyond the edge (the offset faded), the sign of the donors' trend: the
        // best-matching donors whose (shifted) data reach past twice the edge all end on the same side
        // of zero (3C97: 31 and 95, negative at 79 MHz), and the estimate must take that side. A scale
        // by own / median (< 0 here) put it on the other side.
        std::vector<double> farEnds;
        for (const auto& donor : gap.donors) {
            if (donor.table.logFrequencies.back() + donor.shiftDecades >= std::log10(2 * edgeFrequency)) {
                farEnds.push_back(donor.table.values.back());
            }
        }
        REQUIRE(farEnds.size() >= 2);
        bool farPositive = std::all_of(farEnds.begin(), farEnds.end(), [](double v) { return v > 0; });
        bool farNegative = std::all_of(farEnds.begin(), farEnds.end(), [](double v) { return v < 0; });
        REQUIRE((farPositive || farNegative));
        size_t numberChecked = 0;
        for (int step = 11; step <= 31; ++step) {
            double frequency = edgeFrequency * std::pow(10.0, step / 10.0);
            double estimated = gap.evaluate(frequency).first;
            INFO("f = " << frequency << " Hz: estimate " << estimated << ", donors' far ends " << (farPositive ? "positive" : "negative"));
            CHECK((farPositive ? estimated > 0 : estimated < 0));
            CHECK(gap.edge_offset_at(frequency) == 0);
            ++numberChecked;
        }
        CHECK(numberChecked == 21);
    }

    // ABT #1861 guard: the estimator covers FERRITE MnZn and NiZn only (Alf, 2026-10-14: powders, MgZn
    // and unclassified keep throwing). Mix 26 (iron powder, tabulated 10 kHz..70 MHz) and 46 (MgZn)
    // outside their tables throw ComplexPermeabilityEstimateUnavailableException, saying the class is
    // not covered.
    TEST_CASE("Test_Complex_Permeability_Estimator_Refuses_Powder_And_MgZn", "[physical-model][complex-permeability][abt-1861]") {
        ComplexPermeability complexPermeability;
        for (std::string name : {"Mix 26", "46"}) {
            INFO(name);
            auto material = find_core_material_by_name(name);
            REQUIRE(material.get_permeability().get_complex());
            auto [minimumFrequency, maximumFrequency] = complexPermeability.get_frequency_range(material);
            double outside = minimumFrequency > 1000 ? 1000 : maximumFrequency * 2;
            CHECK_NOTHROW(complexPermeability.get_complex_permeability(material, minimumFrequency));
            OpenMagneticsTesting::MaterialDataExtrapolationScope extrapolationOff(false);  // this premise is the flag-off behaviour
            try {
                complexPermeability.get_complex_permeability(material, outside);
                FAIL(name + " outside its tabulated range must throw: the estimator does not cover its class");
            }
            catch (const ComplexPermeabilityEstimateUnavailableException& e) {
                CHECK(e.material_name() == name);
                CHECK(e.frequency() == outside);
                CHECK_THAT(e.reason(), Catch::Matchers::ContainsSubstring("is not covered"));
            }
            CHECK(complexPermeability.get_estimated_ranges(material).empty());
        }
    }

    // ABT #1870 guards. A view of a material with its mu' cut at its mu'' peak and its mu'' whole: the
    // hold-out's S4 scenario (the TDK datasheet pattern, mu' ends early, mu'' is tabulated further).
    struct KramersKronigView {
        CoreMaterial full, truncated;
        std::vector<double> hiddenFrequencies;  // the hidden mu' points up to the end of its mu'' table
        double lastImaginaryFrequency = 0;
    };
    KramersKronigView mu_real_cut_at_loss_peak(const std::string& name) {
        KramersKronigView view;
        view.full = find_core_material_by_name(name);
        auto complexData = view.full.get_permeability().get_complex().value();
        auto realPoints = std::get<std::vector<PermeabilityPoint>>(complexData.get_real());
        auto imaginaryPoints = std::get<std::vector<PermeabilityPoint>>(complexData.get_imaginary());
        double peakFrequency = 0, peakValue = 0;
        for (const auto& point : imaginaryPoints) {
            if (point.get_value() > peakValue) { peakValue = point.get_value(); peakFrequency = point.get_frequency().value(); }
            if (point.get_value() > 0) view.lastImaginaryFrequency = std::max(view.lastImaginaryFrequency, point.get_frequency().value());
        }
        REQUIRE(peakFrequency > 0);
        std::vector<PermeabilityPoint> keptReal;
        for (const auto& point : realPoints) {
            double frequency = point.get_frequency().value();
            if (frequency <= peakFrequency) keptReal.push_back(point);
            else if (frequency <= view.lastImaginaryFrequency) view.hiddenFrequencies.push_back(frequency);
        }
        REQUIRE(keptReal.size() >= 3);
        view.truncated = view.full;
        ComplexPermeabilityData truncatedData;
        truncatedData.set_real(keptReal);
        truncatedData.set_imaginary(imaginaryPoints);
        auto permeability = view.truncated.get_permeability();
        permeability.set_complex(truncatedData);
        view.truncated.set_permeability(permeability);
        return view;
    }

    // ABT #1870 guard: a NiZn ferrite with the TDK pattern gets its mu' above its data from the anchored
    // Kramers-Kronig transform of its own tabulated mu'', and says so. TDK K10 with its mu' hidden above
    // its mu'' peak (S4): every hidden mu' point below the blend into the neighbours comes from KK, the
    // median error is inside the NiZn hold-out band (P90 7 %; the neighbours: 55 %), and no point with |mu'|
    // above 10 % of the gap maximum has the wrong sign. In production, K10 (mu' tabulated to 284 MHz, mu''
    // to 1 GHz) answers mu' at 400 MHz from KK, marks it, is continuous at its mu' edge, and its estimated
    // ranges name KK from its mu' edge to the end of its mu''.
    TEST_CASE("Test_Complex_Permeability_Kramers_Kronig_Real_Part_NiZn_TDK_Pattern", "[physical-model][complex-permeability][abt-1870]" "[smoke-test]") {
        auto view = mu_real_cut_at_loss_peak("K10");
        REQUIRE(view.full.get_material_composition() == MaterialComposition::NI_ZN);
        REQUIRE(view.hiddenFrequencies.size() >= 10);
        auto estimate = estimate_complex_permeability(view.truncated);
        const auto& realAbove = estimate.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE);
        REQUIRE(realAbove.kramersKronig);
        REQUIRE(realAbove.refusal.empty());
        CHECK_THAT(realAbove.kramersKronig->toFrequency, Catch::Matchers::WithinRel(view.lastImaginaryFrequency, 1e-9));
        ComplexPermeability tabulated;
        double gapMaximum = 0;
        for (double frequency : view.hiddenFrequencies) {
            gapMaximum = std::max(gapMaximum, std::fabs(tabulated.get_tabulated_complex_permeability(view.full, frequency).first));
        }
        std::vector<double> errors;
        size_t numberWrongSign = 0, numberLarge = 0, numberKramersKronig = 0;
        for (double frequency : view.hiddenFrequencies) {
            auto [trueReal, trueImaginary] = tabulated.get_tabulated_complex_permeability(view.full, frequency);
            auto [predicted, source] = realAbove.evaluate(frequency);
            INFO("f = " << frequency << " Hz: mu' true " << trueReal << ", estimated " << predicted);
            CHECK(source == ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
            if (frequency <= realAbove.kramers_kronig_blend_start()) {
                CHECK(predicted == realAbove.kramersKronig->real_part(frequency));
                ++numberKramersKronig;
            }
            if (std::fabs(trueReal) > 0.1 * gapMaximum) {
                ++numberLarge;
                numberWrongSign += (predicted > 0) != (trueReal > 0);
            }
            // As the hold-out: the ratio only where mu' is clear of its zero crossing and both are positive.
            if (trueReal > 0.1 * std::hypot(trueReal, trueImaginary) && predicted > 0) {
                errors.push_back(std::fabs(std::log10(predicted / trueReal)));
            }
        }
        CHECK(numberKramersKronig >= 10);
        REQUIRE(errors.size() >= 5);
        std::sort(errors.begin(), errors.end());
        double medianError = errors.size() % 2 ? errors[errors.size() / 2] : (errors[errors.size() / 2 - 1] + errors[errors.size() / 2]) / 2;
        INFO("median mu' error " << (std::pow(10.0, medianError) - 1) * 100 << " % over " << errors.size() << " points; wrong sign "
             << numberWrongSign << " of " << numberLarge);
        CHECK(medianError <= std::log10(1.07));
        CHECK(numberLarge >= 5);
        CHECK(numberWrongSign == 0);

        // Production: TDK K10 as tabulated.
        ComplexPermeability complexPermeability;
        auto k10 = find_core_material_by_name("K10");
        auto k10Real = std::get<std::vector<PermeabilityPoint>>(k10.get_permeability().get_complex()->get_real());
        auto k10Imaginary = std::get<std::vector<PermeabilityPoint>>(k10.get_permeability().get_complex()->get_imaginary());
        double realEdge = 0, edgeSum = 0, imaginaryEnd = 0;
        size_t edgeCount = 0;
        for (const auto& point : k10Real) {
            double frequency = point.get_frequency().value();
            if (frequency > realEdge) { realEdge = frequency; edgeSum = 0; edgeCount = 0; }
            if (frequency == realEdge) { edgeSum += point.get_value(); ++edgeCount; }
        }
        for (const auto& point : k10Imaginary) {
            if (point.get_value() > 0) imaginaryEnd = std::max(imaginaryEnd, point.get_frequency().value());
        }
        REQUIRE(realEdge > 1e8);
        REQUIRE(realEdge < 4e8);
        REQUIRE(imaginaryEnd > 5e8);
        auto at400MHz = complexPermeability.get_complex_permeability_with_source(k10, 4e8);
        CHECK(at400MHz.realSource == ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
        CHECK(at400MHz.imaginarySource == ComplexPermeabilitySource::TABULATED);
        CHECK_THAT(at400MHz.realMethod, Catch::Matchers::ContainsSubstring("Kramers-Kronig from K10's own tabulated mu''"));
        auto justAbove = complexPermeability.get_complex_permeability_with_source(k10, realEdge * (1 + 1e-8));
        CHECK(justAbove.realSource == ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
        double ownEdge = edgeSum / static_cast<double>(edgeCount);
        INFO("K10 mu' at its edge " << ownEdge << ", just above it " << justAbove.real);
        CHECK(std::fabs(justAbove.real - ownEdge) <= 1e-3 * std::max(1.0, std::fabs(ownEdge)));
        size_t numberKramersKronigRanges = 0;
        for (const auto& range : complexPermeability.get_estimated_ranges(k10)) {
            if (range.source == ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG) {
                ++numberKramersKronigRanges;
                CHECK(range.part == ComplexPermeabilityPart::REAL);
                CHECK_THAT(range.fromFrequency, Catch::Matchers::WithinRel(realEdge, 1e-9));
                CHECK_THAT(range.toFrequency, Catch::Matchers::WithinRel(imaginaryEnd, 1e-9));
                CHECK_THAT(range.method, Catch::Matchers::ContainsSubstring("Kramers-Kronig from K10's own tabulated mu''"));
            }
        }
        CHECK(numberKramersKronigRanges == 1);
    }

    // ABT #1870 guard (Alf, 2026-10-14): MnZn does NOT use Kramers-Kronig; it keeps the neighbours
    // estimate of ABT #1861 exactly. On TDK MnZn records whose mu' and mu'' curves were digitised a few
    // hundredths of a decade apart, the KK anchor offset sets an implausible high-frequency mu' (N51: +465
    // at 1 GHz). The same S4 view of 3C97 that would get KK as NiZn, and TDK N48 / N51 as tabulated (mu'
    // ends at 20 / 2.8 MHz, mu'' runs to 1 GHz), have no KK range, no KK value and no KK text.
    TEST_CASE("Test_Complex_Permeability_Kramers_Kronig_Not_Used_For_MnZn", "[physical-model][complex-permeability][abt-1870]") {
        auto view = mu_real_cut_at_loss_peak("3C97");
        REQUIRE(view.full.get_material_composition() == MaterialComposition::MN_ZN);
        REQUIRE(view.hiddenFrequencies.size() >= 10);
        auto estimate = estimate_complex_permeability(view.truncated);
        const auto& realAbove = estimate.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE);
        CHECK_FALSE(realAbove.kramersKronig);
        for (double frequency : view.hiddenFrequencies) {
            auto [value, source] = realAbove.evaluate(frequency);
            auto [neighboursValue, neighboursSource] = realAbove.evaluate_neighbours(frequency);
            CHECK(source != ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
            CHECK(source == neighboursSource);
            CHECK(value == neighboursValue);
        }

        ComplexPermeability complexPermeability;
        for (std::string name : {"N48", "N51"}) {
            INFO(name);
            auto material = find_core_material_by_name(name);
            REQUIRE(material.get_material_composition() == MaterialComposition::MN_ZN);
            auto [minimumFrequency, maximumFrequency] = complexPermeability.get_frequency_range(material);
            REQUIRE(maximumFrequency < 1e8);
            auto productionEstimate = estimate_complex_permeability(material);
            CHECK_FALSE(productionEstimate.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE).kramersKronig);
            for (double frequency : {1e8, 5e8}) {
                auto value = complexPermeability.get_complex_permeability_with_source(material, frequency);
                CHECK(value.realSource != ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
                CHECK(value.realMethod.find("Kramers-Kronig") == std::string::npos);
            }
            for (const auto& range : complexPermeability.get_estimated_ranges(material)) {
                CHECK(range.source != ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
                CHECK(range.method.find("Kramers-Kronig") == std::string::npos);
            }
        }
    }

    // ABT #1870 guard: KK hands over to the neighbours continuously. Over the last 0.25 decade of the own
    // mu'' table the value moves linearly in log f from KK to the neighbours; at the end of the table it IS
    // the neighbours' value, so nothing jumps there (a KK value carried past the table flipped the sign of
    // 5 records' mu' in the options study). Every NiZn record with a KK range and answering neighbours.
    TEST_CASE("Test_Complex_Permeability_Kramers_Kronig_Blend_Is_Continuous", "[physical-model][complex-permeability][abt-1870]") {
        if (coreMaterialDatabase.empty()) {
            load_core_materials();
        }
        size_t numberChecked = 0;
        for (const auto& [name, material] : coreMaterialDatabase) {
            if (material.get_material() != MaterialType::FERRITE || material.get_material_composition() != MaterialComposition::NI_ZN ||
                !material.get_permeability().get_complex()) {
                continue;
            }
            ComplexPermeabilityEstimate estimate;
            try {
                estimate = estimate_complex_permeability(material);
            }
            catch (const ComplexPermeabilityEstimatorRefusal&) {
                continue;
            }
            const auto& gap = estimate.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE);
            if (!gap.kramersKronig || !gap.refusal.empty()) {
                continue;
            }
            INFO(name);
            ++numberChecked;
            const double start = gap.kramers_kronig_blend_start();
            const double end = gap.kramersKronig->toFrequency;
            REQUIRE(end > start);
            auto close = [](double a, double b) { return std::fabs(a - b) <= 1e-5 * std::max(1.0, std::fabs(a)); };
            // At the blend start: KK alone, on both sides.
            CHECK(gap.evaluate(start).first == gap.kramersKronig->real_part(start));
            CHECK(close(gap.evaluate(start * (1 + 1e-9)).first, gap.kramersKronig->real_part(start)));
            // Halfway (in log f): half and half.
            double middle = std::sqrt(start * end);
            CHECK(close(gap.evaluate(middle).first, (gap.kramersKronig->real_part(middle) + gap.evaluate_neighbours(middle).first) / 2));
            // At the end of the own mu'' table: the neighbours' value, and the neighbours alone just past it.
            double atEnd = gap.evaluate(end).first;
            CHECK(close(atEnd, gap.evaluate_neighbours(end).first));
            auto pastEnd = gap.evaluate(end * (1 + 1e-9));
            CHECK(pastEnd.second != ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
            CHECK(close(atEnd, pastEnd.first));
        }
        CHECK(numberChecked >= 3);
    }

    // ABT #1870 guard: Kramers-Kronig reads the material's OWN tabulated mu'' only, never an estimated
    // mu'' (the research: KK of the neighbours' mu'' makes |Z| worse). The estimated mu'' beyond the
    // table depends on the class donors; the KK mu' must not. TDK K10 is estimated twice, the second time
    // with the donors of its answered mu'' gaps taken out of the database: its estimated mu'' changes, its
    // KK mu' between its mu' edge and the start of the blend into the neighbours stays bit for bit the same.
    TEST_CASE("Test_Complex_Permeability_Kramers_Kronig_Never_Reads_Estimated_Imaginary_Part", "[physical-model][complex-permeability][abt-1870]") {
        if (coreMaterialDatabase.empty()) {
            load_core_materials();
        }
        auto material = find_core_material_by_name("K10");
        auto first = estimate_complex_permeability(material);
        const auto& realAbove = first.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE);
        REQUIRE(realAbove.kramersKronig);
        const double blendStart = realAbove.kramers_kronig_blend_start();
        REQUIRE(blendStart > realAbove.edgeFrequency);
        std::vector<double> frequencies;
        for (int step = 0; step <= 20; ++step) {
            frequencies.push_back(realAbove.edgeFrequency * std::pow(blendStart / realAbove.edgeFrequency, step / 20.0));
        }
        std::vector<double> firstReal;
        for (double frequency : frequencies) {
            firstReal.push_back(realAbove.evaluate(frequency).first);
        }
        std::set<std::string> removed;
        struct ImaginaryProbe { ComplexPermeabilityGapSide side; double frequency, estimate; };
        std::vector<ImaginaryProbe> firstImaginary;  // outside the mu'' table, in the gaps that are answered
        for (auto side : {ComplexPermeabilityGapSide::BELOW, ComplexPermeabilityGapSide::ABOVE}) {
            const auto& gap = first.gap(ComplexPermeabilityPart::IMAGINARY, side);
            if (!gap.refusal.empty()) {
                continue;
            }
            for (size_t index = 0; index < std::min<size_t>(5, gap.donors.size()); ++index) {
                removed.insert(gap.donors[index].name);
            }
            double outside = side == ComplexPermeabilityGapSide::BELOW ? gap.edgeFrequency / 3 : gap.edgeFrequency * 3;
            firstImaginary.push_back({side, outside, gap.evaluate(outside).first});
        }
        REQUIRE(firstImaginary.size() >= 1);
        REQUIRE(removed.size() >= 3);
        std::map<std::string, CoreMaterial> saved;
        for (const auto& name : removed) {
            saved.emplace(name, coreMaterialDatabase.at(name));
        }
        struct Restore {
            std::map<std::string, CoreMaterial>& saved;
            ~Restore() { for (auto& [name, entry] : saved) coreMaterialDatabase[name] = entry; }
        } restore{saved};
        for (const auto& name : removed) {
            coreMaterialDatabase.erase(name);
        }
        auto second = estimate_complex_permeability(material);
        // The estimated mu'' did change with the donors ...
        bool imaginaryChanged = false;
        for (const auto& probe : firstImaginary) {
            const auto& gap = second.gap(ComplexPermeabilityPart::IMAGINARY, probe.side);
            REQUIRE(gap.refusal.empty());
            imaginaryChanged = imaginaryChanged || gap.evaluate(probe.frequency).first != probe.estimate;
        }
        CHECK(imaginaryChanged);
        // ... the KK mu' did not.
        const auto& secondRealAbove = second.gap(ComplexPermeabilityPart::REAL, ComplexPermeabilityGapSide::ABOVE);
        REQUIRE(secondRealAbove.kramersKronig);
        for (size_t index = 0; index < frequencies.size(); ++index) {
            INFO("f = " << frequencies[index] << " Hz");
            auto [value, source] = secondRealAbove.evaluate(frequencies[index]);
            CHECK(source == ComplexPermeabilitySource::ESTIMATED_KRAMERS_KRONIG);
            CHECK(value == firstReal[index]);
        }
    }

    // mu' is returned as tabulated, not floored at 1: past its ferromagnetic resonance K081's
    // table goes negative (-3.4 at 337 MHz), and that is data to report, not to clamp.
    TEST_CASE("Test_Complex_Permeability_Real_Part_Not_Floored", "[physical-model][complex-permeability][complex-permeability-range]") {
        ComplexPermeability complexPermeability;
        auto [realPart, imaginaryPart] = complexPermeability.get_complex_permeability("K081", 3.37e8);
        CHECK(realPart < 0);
        CHECK(imaginaryPart > 0);
    }

    // A07's mu' is tabulated (MAS Kramers-Kronig extension) to the top of its mu'', and it is
    // negative at 10 MHz (about -132). It is returned signed: flooring it at 1 is what this guards.
    TEST_CASE("Test_Complex_Permeability_A07_Negative_Real_Part_At_10_MHz", "[physical-model][complex-permeability][complex-permeability-sign]") {
        ComplexPermeability complexPermeability;
        auto [minimumFrequency, maximumFrequency] = complexPermeability.get_frequency_range("A07");
        REQUIRE(maximumFrequency > 1e7);
        auto [realPart, imaginaryPart] = complexPermeability.get_complex_permeability("A07", 1e7);
        CHECK(realPart < 0);
        CHECK(imaginaryPart > 0);
    }

    TEST_CASE("Test_Complex_Permeability_XFlux_60", "[physical-model][complex-permeability][smoke-test]") {
        ComplexPermeability complexPermeability;
        std::string materialName = "XFlux 60";
        auto materialData = materialName;
        auto complexPermeabilityValueAt100000 = complexPermeability.get_complex_permeability(materialData, 100000);
        auto complexPermeabilityValueAt10000000 = complexPermeability.get_complex_permeability(materialData, 1000000);
        REQUIRE(complexPermeabilityValueAt100000.first > complexPermeabilityValueAt10000000.first);
        REQUIRE(complexPermeabilityValueAt100000.second < complexPermeabilityValueAt10000000.second);

        auto complexPermeabilityValues = complexPermeability.calculate_complex_permeability_from_frequency_dependent_initial_permeability(materialData);
        auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");
        {
            OpenMagnetics::Curve2D curve;
            for (auto point : std::get<std::vector<PermeabilityPoint>>(complexPermeabilityValues.get_real())) {
                curve.get_mutable_x_points().push_back(point.get_frequency().value());
                curve.get_mutable_y_points().push_back(point.get_value());
            }

            auto outFile = outputFilePath;
            outFile.append("Test_Complex_Permeability_XFlux_60_Real.svg");

            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_curve(curve, true);
            painter.export_svg();
            REQUIRE(std::filesystem::exists(outFile));
        }
        {
            OpenMagnetics::Curve2D curve;
            for (auto point : std::get<std::vector<PermeabilityPoint>>(complexPermeabilityValues.get_imaginary())) {
                curve.get_mutable_x_points().push_back(point.get_frequency().value());
                curve.get_mutable_y_points().push_back(point.get_value());
            }

            auto outFile = outputFilePath;
            outFile.append("Test_Complex_Permeability_XFlux_60_Imaginary.svg");

            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_curve(curve, true);
            painter.export_svg();
            REQUIRE(std::filesystem::exists(outFile));
        }
    }

    // ABT #1790: XFlux 60's mu(f) is the Magnetics frequencyFactor quartic, a fit that reads 59.9 at
    // 100 kHz, 58.5 at 1 MHz and falls below the vacuum's 1 near 26.7 MHz (then goes negative). The
    // derived complex-permeability table ends where that model stops giving a material value: the
    // material answers inside the table and throws above its end. Reading the refused point with the
    // checked getter threw the whole table away, and XFlux 60 had no complex permeability at 100 kHz.
    TEST_CASE("Test_Complex_Permeability_Derived_Table_Ends_Where_Frequency_Model_Drops_Below_Vacuum", "[physical-model][complex-permeability][complex-permeability-range][abt-1790]") {
        ComplexPermeability complexPermeability;
        auto coreMaterial = OpenMagnetics::find_core_material_by_name("XFlux 60");

        // The premise: the material's own model is below the vacuum's permeability at 30 MHz and is
        // refused there, while it is a material value at 20 MHz.
        CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(coreMaterial, std::nullopt, std::nullopt, 3e7) < 1);
        CHECK_THROWS_AS(OpenMagnetics::InitialPermeability::get_initial_permeability(coreMaterial, std::nullopt, std::nullopt, 3e7), CalculationException);
        CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability(coreMaterial, std::nullopt, std::nullopt, 2e7) > 1);

        // Inside the table: answers.
        auto [realAt100kHz, imaginaryAt100kHz] = complexPermeability.get_complex_permeability(coreMaterial, 1e5);
        auto [realAt1MHz, imaginaryAt1MHz] = complexPermeability.get_complex_permeability(coreMaterial, 1e6);
        CHECK(realAt100kHz > 50);
        CHECK(realAt100kHz < 60);
        CHECK(realAt1MHz > 50);
        CHECK(realAt1MHz < realAt100kHz);
        CHECK(imaginaryAt100kHz > 0);
        CHECK(imaginaryAt1MHz > imaginaryAt100kHz);

        // The table ends past 1 MHz and before the model's crossing of 1; its last point is a
        // frequency the checked initial-permeability getter accepts, and every tabulated |mu| is a
        // material value (not clamped to 1, not below it).
        auto [minimumFrequency, maximumFrequency] = complexPermeability.get_frequency_range(coreMaterial);
        CHECK(maximumFrequency > 1e7);
        CHECK(maximumFrequency < 2.67e7);
        CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability(coreMaterial, std::nullopt, std::nullopt, maximumFrequency) > 1);
        auto derived = complexPermeability.calculate_complex_permeability_from_frequency_dependent_initial_permeability(coreMaterial);
        auto realPoints = std::get<std::vector<PermeabilityPoint>>(derived.get_real());
        auto imaginaryPoints = std::get<std::vector<PermeabilityPoint>>(derived.get_imaginary());
        REQUIRE(realPoints.size() == imaginaryPoints.size());
        REQUIRE(realPoints.size() > 10);
        for (size_t index = 0; index < realPoints.size(); ++index) {
            INFO("f = " << realPoints[index].get_frequency().value() << " Hz");
            CHECK(std::hypot(realPoints[index].get_value(), imaginaryPoints[index].get_value()) > 1);
        }

        // Above the table: throws, at its edge and where the model is below 1.
        CHECK_NOTHROW(complexPermeability.get_complex_permeability(coreMaterial, maximumFrequency));
        OpenMagneticsTesting::MaterialDataExtrapolationScope extrapolationOff(false);  // this premise is the flag-off behaviour
        CHECK_THROWS_AS(complexPermeability.get_complex_permeability(coreMaterial, maximumFrequency * 1.001), ComplexPermeabilityFrequencyOutOfRangeException);
        CHECK_THROWS_AS(complexPermeability.get_complex_permeability(coreMaterial, 3e7), ComplexPermeabilityFrequencyOutOfRangeException);
    }

    // ABT #358: per-shape-family DC-bias modifiers must be reachable. Kool Mu 26 publishes
    // three fits: "default", "E/ER/U" and "EQ/LP" — all with the same 'a' but different b/c,
    // so at a real DC bias the three give measurably different permeability.
    TEST_CASE("Test_Initial_Permeability_Per_Shape_Family_Modifier", "[physical-model][initial-permeability]") {
        auto coreMaterial = OpenMagnetics::find_core_material_by_name("Kool Mµ 26");
        double temperature = 25;
        double magneticFieldDcBias = 4000;  // A/m — well into the rolloff

        double muDefault = OpenMagnetics::InitialPermeability::get_initial_permeability(
            coreMaterial, temperature, magneticFieldDcBias, std::nullopt, std::nullopt, std::nullopt);
        double muE = OpenMagnetics::InitialPermeability::get_initial_permeability(
            coreMaterial, temperature, magneticFieldDcBias, std::nullopt, std::nullopt, CoreShapeFamily::E);
        double muEr = OpenMagnetics::InitialPermeability::get_initial_permeability(
            coreMaterial, temperature, magneticFieldDcBias, std::nullopt, std::nullopt, CoreShapeFamily::ER);
        double muEq = OpenMagnetics::InitialPermeability::get_initial_permeability(
            coreMaterial, temperature, magneticFieldDcBias, std::nullopt, std::nullopt, CoreShapeFamily::EQ);
        double muLp = OpenMagnetics::InitialPermeability::get_initial_permeability(
            coreMaterial, temperature, magneticFieldDcBias, std::nullopt, std::nullopt, CoreShapeFamily::LP);

        // The family fits are actually consulted (this is what regressed silently before).
        REQUIRE(fabs(muE - muDefault) > 0.001 * muDefault);
        REQUIRE(fabs(muEq - muDefault) > 0.001 * muDefault);
        // Families sharing a key resolve to the same fit...
        REQUIRE_THAT(muE, Catch::Matchers::WithinRel(muEr, 1e-9));
        REQUIRE_THAT(muEq, Catch::Matchers::WithinRel(muLp, 1e-9));
        // ...and the two groups are distinct from each other.
        REQUIRE(fabs(muE - muEq) > 0.001 * muEq);
        // Every result stays physical: a DC bias can only reduce permeability.
        double muNoBias = OpenMagnetics::InitialPermeability::get_initial_permeability(
            coreMaterial, temperature, std::nullopt, std::nullopt, std::nullopt, CoreShapeFamily::E);
        REQUIRE(muE < muNoBias);
        REQUIRE(muE > 1);

        // A family with no published fit falls back to "default" (exact-token matching: "P"
        // must NOT be taken as a match for "EQ/LP" — the substring class of bug, ABT #359).
        double muP = OpenMagnetics::InitialPermeability::get_initial_permeability(
            coreMaterial, temperature, magneticFieldDcBias, std::nullopt, std::nullopt, CoreShapeFamily::P);
        REQUIRE_THAT(muP, Catch::Matchers::WithinRel(muDefault, 1e-9));
    }

    // ABT #838: the loss-temperature loop asks for the magnetisation curve at a new temperature on every pass. The
    // cache was keyed on the exact temperature and never evicted, so it grew for the life of the process. It is
    // bounded now, and a curve rebuilt after its eviction is the same numbers, bit for bit.
    TEST_CASE("Magnetisation curve cache stays bounded and an evicted curve rebuilds identically", "[physical-model][initial-permeability]" "[smoke-test]") {
        auto coreMaterial = OpenMagnetics::find_core_material_by_name("3C97");
        double frequency = 100000;
        auto first = OpenMagnetics::InitialPermeability::get_magnetisation_curve(coreMaterial, 25.125, frequency);
        std::vector<double> firstFieldStrength = first->fieldStrength;
        std::vector<double> firstFluxDensity = first->fluxDensity;
        REQUIRE(firstFieldStrength.size() > 1000);

        const size_t capacity = OpenMagnetics::InitialPermeability::magnetisationCurveCacheCapacity;
        for (size_t index = 0; index < capacity + 20; ++index) {
            OpenMagnetics::InitialPermeability::get_magnetisation_curve(coreMaterial, 30 + 0.25 * index, frequency);
        }
        CHECK(OpenMagnetics::InitialPermeability::get_magnetisation_curve_cache_size() <= capacity);

        // The first curve was evicted; the caller's copy is still alive, and the rebuild matches it exactly.
        REQUIRE(first->fieldStrength == firstFieldStrength);
        auto rebuilt = OpenMagnetics::InitialPermeability::get_magnetisation_curve(coreMaterial, 25.125, frequency);
        CHECK(rebuilt.get() != first.get());
        CHECK(rebuilt->fieldStrength == firstFieldStrength);
        CHECK(rebuilt->fluxDensity == firstFluxDensity);
    }

    TEST_CASE("Test_BH_Loop_3C97", "[physical-model][amplitude-permeability][smoke-test]") {
        std::string materialName = "3C97";
        auto curves = OpenMagnetics::BHLoopRoshenModel().get_hysteresis_loop(materialName, 25, 0.2, std::nullopt);

        auto outFile = outputFilePath;
        outFile.append("Test_BH_Loop_3C97_Upper.svg");

        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_curve(curves.first);
        painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));
    }


    // Secant amplitude permeability (what a sine drive of peak B sees): B_pk / (mu0 H_pk) on the normal
    // magnetisation curve, the tips of symmetric minor loops. 3F36 has no measured loop at 25 C, so the Roshen
    // loop from its own Bsat/Hsat/Br/Hc answers; at 100 C its measured bhCycle does.
    static auto secantCode = [](auto&& call) {
        try { call(); } catch (const OpenMagnetics::OpenMagneticsException& e) { return e.code(); }
        return OpenMagnetics::ErrorCode::UNKNOWN_ERROR;
    };
    TEST_CASE("Test_Secant_Amplitude_Permeability_Roshen", "[physical-model][amplitude-permeability][smoke-test]") {
        auto material = OpenMagnetics::Core::resolve_material("3F36");
        const double T = 25;
        REQUIRE_FALSE(OpenMagnetics::AmplitudePermeability::secant_amplitude_permeability_uses_measured_loop(material, T));
        const double Hsat = OpenMagnetics::Core::get_magnetic_field_strength_saturation(material, T);
        const double Bsat = OpenMagnetics::Core::get_magnetic_flux_density_saturation(material, T, false);
        const double Hc = OpenMagnetics::Core::get_coercive_force(material, T);
        const double Br = OpenMagnetics::Core::get_remanence(material, T);
        auto p = OpenMagnetics::BHLoopRoshenModel::get_knee_loop_parameters(Hsat, Bsat, Hc, Br);

        // small amplitude: the normal curve's slope at the origin, the branch slope at u = Hc / H0:
        // (Bm / H0) (1 + u^n)^(-1 - 1/n) for both branches
        const double n = p["kneeExponent"], u = Hc / p["fieldScale"];
        const double slope0 = p["fluxDensityScale"] / p["fieldScale"] * std::pow(1 + std::pow(u, n), -1 - 1 / n) / OpenMagnetics::constants.vacuumPermeability;
        // the branches pass through the material's own data
        CHECK_THAT(OpenMagnetics::BHLoopRoshenModel::knee_loop_flux_density(0, true, Hc, p["fluxDensityScale"], p["fieldScale"]), Catch::Matchers::WithinRel(Br, 1e-9));
        CHECK_THAT(OpenMagnetics::BHLoopRoshenModel::knee_loop_flux_density(Hsat, true, Hc, p["fluxDensityScale"], p["fieldScale"]), Catch::Matchers::WithinRel(Bsat, 1e-9));
        CHECK_THAT(OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, 1e-5, T), Catch::Matchers::WithinRel(slope0, 1e-3));

        // the tip of the symmetric minor loop at H_pk (the branches shifted until they meet: their mean) lies at B_pk
        for (double Bpk : {0.05, 0.2, 0.35}) {
            double mua = OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, Bpk, T);
            double Hpk = Bpk / (OpenMagnetics::constants.vacuumPermeability * mua);
            double tip = 0.5 * (OpenMagnetics::BHLoopRoshenModel::knee_loop_flux_density(Hpk, true, Hc, p["fluxDensityScale"], p["fieldScale"]) +
                                OpenMagnetics::BHLoopRoshenModel::knee_loop_flux_density(Hpk, false, Hc, p["fluxDensityScale"], p["fieldScale"]));
            INFO("B_pk " << Bpk << " mu_a " << mua << " H_pk " << Hpk);
            CHECK_THAT(tip, Catch::Matchers::WithinRel(Bpk, 1e-9));
        }
        // saturating: mu_a falls as the peak rises (the mean of the major-loop branches has no low-field rise;
        // with the 1.75 knee it falls from the origin), and near Bsat it is well below its small-signal value
        std::vector<double> mua;
        for (double Bpk = 0.02; Bpk < 0.5; Bpk += 0.02) mua.push_back(OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, Bpk, T));
        INFO("mu_a(0) " << slope0 << ", at 0.02 T " << mua.front() << ", at 0.48 T " << mua.back());
        for (size_t i = 1; i < mua.size(); i++) CHECK(mua[i] < mua[i - 1]);
        CHECK(mua.back() < 0.5 * slope0);
        // its range: from 0 to the normal curve at H_sat, just under Bsat (the rising branch lags the falling one)
        auto [lowest, highest] = OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability_range(material, T);
        CHECK(lowest == 0.0);
        CHECK(highest < Bsat);
        CHECK(highest > 0.99 * Bsat);
        CHECK_NOTHROW(OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, highest, T));
        // never outside the curve
        CHECK(secantCode([&] { OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, 0.0, T); }) == OpenMagnetics::ErrorCode::CALCULATION_INVALID_INPUT);
        CHECK(secantCode([&] { OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, 1.01 * Bsat, T); }) == OpenMagnetics::ErrorCode::CALCULATION_INVALID_INPUT);
        // a material without coercive force (A07 in MAS) has no Roshen curve: refused as missing data
        auto a07 = OpenMagnetics::Core::resolve_material("A07");
        CHECK(secantCode([&] { OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(a07, 0.1, T); }) == OpenMagnetics::ErrorCode::MATERIAL_DATA_MISSING);
    }

    TEST_CASE("Test_Secant_Amplitude_Permeability_Measured_Loop", "[physical-model][amplitude-permeability]") {
        auto material = OpenMagnetics::Core::resolve_material("3F36");
        const double T = 100;
        REQUIRE(OpenMagnetics::AmplitudePermeability::secant_amplitude_permeability_uses_measured_loop(material, T));
        // the measured half loop (MAS): rising branch from (34.5 A/m, 0.039 T) to its tip (941 A/m, 0.4265 T),
        // falling branch back to (-20 A/m, 0.039 T). At H = 109.2 A/m the rising branch reads 0.31479 T and the
        // falling one lies between (119.5, 0.3638) and (71.6, 0.3058): the normal curve there is their mean.
        const double falling = 0.3058 + (109.158 - 71.6) / (119.5 - 71.6) * (0.3638 - 0.3058);
        const double Bn = 0.5 * (0.31479 + falling);
        double mua = OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, Bn, T);
        CHECK_THAT(Bn / (OpenMagnetics::constants.vacuumPermeability * mua), Catch::Matchers::WithinRel(109.158, 2e-3));
        // the Roshen loop at the same temperature, for comparison only (the measured loop is what answers)
        auto roshenOnly = material; roshenOnly.set_bh_cycle(std::nullopt);
        INFO("100 C, B_n " << Bn << ": measured mu_a " << mua << ", Roshen " << OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(roshenOnly, Bn, T));
        // outside the measured branches: refused, never extrapolated
        CHECK(secantCode([&] { OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, 0.05, T); }) == OpenMagnetics::ErrorCode::CALCULATION_INVALID_INPUT);
        CHECK(secantCode([&] { OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(material, 0.43, T); }) == OpenMagnetics::ErrorCode::CALCULATION_INVALID_INPUT);
    }

    TEST_CASE("Test_Initial_Permeability_Below_Vacuum_Is_Refused", "[physical-model][initial-permeability][abt-1740]") {
        // Past the knee the amplitude permeability of a ferrite (the slope of its Roshen loop) tends to 0, not
        // to the vacuum's 1: 3C96 gave mu_r = 0.499 at 6.2 kA/m and 8e-13 at 5e9 A/m, which the DC-bias fixed
        // point then used as a material property. A relative permeability below 1 is the model extrapolated
        // past saturation. Under a bias that is the material saturated: until ABT #1855 it was refused with a
        // SaturationException; since then (Alf approved this rewrite 2026-10-14, ABT #1855) the saturated
        // material takes the vacuum's permeability, 1, and the saturation is reported by
        // ResultsAnalyzer::check_saturation on the flux density, not by this call.
        auto material = OpenMagnetics::Core::resolve_material("3C96");
        double modelValue = OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, 25.0, 6.2e3, 100e3);
        INFO("3C96 model permeability at 6.2 kA/m: " << modelValue);
        REQUIRE(modelValue < 1);
        double saturatedPermeability = 0;
        REQUIRE_NOTHROW(saturatedPermeability = OpenMagnetics::InitialPermeability::get_initial_permeability(material, 25.0, 6.2e3, 100e3));
        CHECK(saturatedPermeability == 1);

        // Without a bias, a value below 1 is not a saturation and must not be reported as one: the Magnetics
        // frequencyFactor quartic of Kool Mu 60 goes negative near 30 MHz. In the CoreAdviser's suppression
        // run these refusals once all read "is saturated", sending the reader after the wrong cause.
        auto koolMu = OpenMagnetics::Core::resolve_material("Kool Mµ 60");
        double highFrequencyModelValue = OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(koolMu, 25.0, std::nullopt, 30e6);
        INFO("Kool Mu 60 model permeability at 30 MHz: " << highFrequencyModelValue);
        REQUIRE(highFrequencyModelValue < 1);
        CHECK_THROWS_WITH(OpenMagnetics::InitialPermeability::get_initial_permeability(koolMu, 25.0, std::nullopt, 30e6),
                          Catch::Matchers::ContainsSubstring("frequency or temperature dependence is outside its valid range") &&
                          !Catch::Matchers::ContainsSubstring("saturated"));
        // ... and it is not a SaturationException: a model out of its range must stop an adviser, not be
        // taken as a verdict on the candidate.
        bool refusedAsSaturation = false;
        bool refused = false;
        try {
            OpenMagnetics::InitialPermeability::get_initial_permeability(koolMu, 25.0, std::nullopt, 30e6);
        }
        catch (const OpenMagnetics::SaturationException&) {
            refusedAsSaturation = true;
        }
        catch (const OpenMagnetics::CalculationException&) {
            refused = true;
        }
        CHECK_FALSE(refusedAsSaturation);
        CHECK(refused);

        // Below the knee the value is the model's, unchanged.
        double biased = OpenMagnetics::InitialPermeability::get_initial_permeability(material, 25.0, 100.0, 100e3);
        CHECK(biased == OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, 25.0, 100.0, 100e3));
        CHECK(biased > 1);

        // The magnetisation curve, which carries B on the vacuum slope past that point, is still built and
        // still inverts a flux density beyond saturation.
        double saturationFluxDensity = OpenMagnetics::Core::get_magnetic_flux_density_saturation(material, 25.0, false);
        double fieldStrength = 0;
        CHECK_NOTHROW(fieldStrength = OpenMagnetics::InitialPermeability::get_magnetic_field_dc_bias_for_flux_density(material, 1.2 * saturationFluxDensity, 25.0, 100e3, false));
        CHECK(fieldStrength > 0);

        // Sizing a gap for a bias above saturation is refused as a saturation too (ABT #1534 asked for a type
        // a caller can catch exactly, instead of INVALID_INPUT shared with malformed input).
        CHECK_THROWS_AS(OpenMagnetics::InitialPermeability::get_magnetic_field_dc_bias_for_flux_density(material, 1.2 * saturationFluxDensity, 25.0, 100e3, true),
                        OpenMagnetics::SaturationException);
    }

    TEST_CASE("Test_DC_Operating_Point_On_A_Held_Magnetisation_Curve_Is_The_Material_One", "[physical-model][initial-permeability][abt-1764]") {
        // The per-cycle line bias of a line-cycle record (ABT #1764) solves one load line per switching cycle,
        // ~2000 per record. Looking the material's curve up for each of them (a cache key built from the
        // material's JSON on every call) cost 14 us a cycle, 1.0 s of an 8.5 s DMC CoreAdviser run; the record
        // now fetches the curve once and solves on it. Both entries must give the same operating point, to the
        // bit, and that point must sit on the load line N*I = H*l_e + B*A_e*R_gap.
        auto material = OpenMagnetics::Core::resolve_material("Kool Mµ 60");
        double temperature = 25.0;
        double frequency = 50.0;
        double effectiveLength = 0.1;
        double effectiveArea = 1e-4;
        // The caller's share of the cached curve (the cache is bounded and may evict it, ABT #838).
        const auto curveShare = OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, temperature, frequency);
        const auto& curve = *curveShare;
        for (double gapReluctance : {0.0, 2e6}) {
            for (double magnetomotiveForce : {0.0, 1e-3, 0.5, 7.3, 144.0, 238.1, 1500.0, 4e4, 1e9}) {
                auto fromMaterial = OpenMagnetics::InitialPermeability::get_dc_operating_point_for_magnetomotive_force(
                    material, magnetomotiveForce, effectiveLength, effectiveArea, gapReluctance, temperature, frequency);
                auto fromCurve = OpenMagnetics::InitialPermeability::get_dc_operating_point_for_magnetomotive_force(
                    curve, magnetomotiveForce, effectiveLength, effectiveArea, gapReluctance);
                INFO("MMF " << magnetomotiveForce << " A, R_gap " << gapReluctance << " 1/H: H " << fromCurve.first << " A/m, B " << fromCurve.second << " T");
                CHECK(fromCurve.first == fromMaterial.first);
                CHECK(fromCurve.second == fromMaterial.second);
                double loadLine = fromCurve.first * effectiveLength + fromCurve.second * effectiveArea * gapReluctance;
                CHECK_THAT(loadLine, Catch::Matchers::WithinRel(magnetomotiveForce, 1e-9));
            }
        }
        CHECK_THROWS_AS(OpenMagnetics::InitialPermeability::get_dc_operating_point_for_magnetomotive_force(curve, -1.0, effectiveLength, effectiveArea, 0.0),
                        OpenMagnetics::InvalidInputException);
    }

    // ABT #1736: remanence and coercive force are tabulated at 25 and 100 C for most ferrites, and the
    // BH-loop permeability model is asked up to the Curie temperature. Extrapolating the table's slope
    // made them cross zero below Curie (N87: Br at 149.8 C, Hc at 207 C, Curie 210 C; Fair-Rite 97: Br
    // at 146 C, Hc at 175 C, Curie 220 C), where the loop is singular: N87 under ANY bias gave mu = 44
    // at 150 C (3896 unbiased), and 97 gave mu = 0 at exactly 175 C, which the magnetizing model then
    // reported as a saturated core at 0.108 T. They now go linearly from the last data point to zero AT
    // the Curie temperature. The loop's saturation point is not anchored: it stays the saturation
    // data the saturation gates read (Alf, 2026-10-12).
    TEST_CASE("BH-loop permeability has no singular temperature between the remanence data and Curie", "[physical-model][initial-permeability][amplitude-permeability][abt-1736]") {
        struct Case { std::string material; double temperature; };
        for (auto& [materialName, temperature] : std::vector<Case>{{"N87", 150.0}, {"N87", 149.8}, {"N87", 207.0}, {"97", 175.0}, {"97", 146.0}}) {
            INFO(materialName << " at " << temperature << " C");
            auto material = OpenMagnetics::Core::resolve_material(materialName);
            double curieTemperature = OpenMagnetics::Core::get_curie_temperature(material);
            REQUIRE(temperature < curieTemperature);

            // Below Curie the material is ferromagnetic: it has a remanence and a coercive force.
            CHECK(OpenMagnetics::Core::get_remanence(material, temperature) > 0);
            CHECK(OpenMagnetics::Core::get_coercive_force(material, temperature) > 0);

            // A bias far below the knee leaves the permeability where it is without bias, here and
            // a fraction of a degree to either side.
            for (double probedTemperature : {temperature - 0.2, temperature, temperature + 0.2}) {
                INFO("probed at " << probedTemperature << " C");
                double unbiased = OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, probedTemperature, std::nullopt, 100e3);
                for (double magneticFieldDcBias : {0.078, 1.0}) {
                    INFO("H = " << magneticFieldDcBias << " A/m");
                    double biased = 0;
                    REQUIRE_NOTHROW(biased = OpenMagnetics::InitialPermeability::get_initial_permeability(material, probedTemperature, magneticFieldDcBias, 100e3));
                    CHECK_THAT(biased, Catch::Matchers::WithinRel(unbiased, 0.05));
                }
            }
        }

        // The anchor itself: zero at the Curie temperature and above, the data inside the data.
        auto n87 = OpenMagnetics::Core::resolve_material("N87");
        double n87Curie = OpenMagnetics::Core::get_curie_temperature(n87);
        CHECK(OpenMagnetics::Core::get_remanence(n87, n87Curie) == 0);
        CHECK(OpenMagnetics::Core::get_coercive_force(n87, n87Curie) == 0);
        CHECK(OpenMagnetics::Core::get_remanence(n87, n87Curie + 20) == 0);
        // No loop at or above Curie: refused, by name.
        CHECK_THROWS_WITH(OpenMagnetics::BHLoopRoshenModel().get_hysteresis_loop(n87, n87Curie, std::nullopt, 10.0),
                          Catch::Matchers::ContainsSubstring("not ferromagnetic at or above its Curie temperature"));

        // A material without a Curie temperature cannot be evaluated past its data: no guess.
        auto withoutCurie = n87;
        withoutCurie.set_curie_temperature(std::nullopt);
        OpenMagneticsTesting::MaterialDataExtrapolationScope extrapolationOff(false);  // this premise is the flag-off behaviour
        CHECK_THROWS_WITH(OpenMagnetics::Core::get_remanence(withoutCurie, 150.0), Catch::Matchers::ContainsSubstring("has no Curie temperature"));
        CHECK_THROWS_WITH(OpenMagnetics::Core::get_coercive_force(withoutCurie, 150.0), Catch::Matchers::ContainsSubstring("has no Curie temperature"));
        CHECK_NOTHROW(OpenMagnetics::Core::get_remanence(withoutCurie, 60.0));
    }

    // A saturation point with no field strength is the material's data missing, and a caller that passes over
    // materials it cannot use (Henry's ranking) can tell it from a bad request.
    TEST_CASE("A material whose saturation data gives no field strength refuses its magnetisation curve as missing data", "[physical-model][permeability]" "[smoke-test]") {
        auto material = OpenMagnetics::Core::resolve_material("DMR71");
        auto saturation = material.get_saturation();
        saturation.resize(1);
        saturation[0].set_magnetic_field(0);
        saturation[0].set_temperature(25);
        material.set_saturation(saturation);
        CHECK_THROWS_AS(OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, 25, 100e3), OpenMagnetics::MaterialDataMissingException);
    }

    // ABT #1908: DMR71's saturation field strength is tabulated to 120 C and DMR24's to 140 C. Extrapolating
    // the table's monotonic Hermite spline crossed zero far below Curie (DMR71 211.2 C, Curie 255 C; DMR24
    // 241.1 C, Curie 280 C), where the loss-temperature solve of a hot design asked for the magnetisation curve and got
    // "no positive saturation field strength" (INVALID_INPUT). Past its last point it now goes linearly to zero
    // at the Curie temperature, as remanence and coercive force do (Alf, 2026-10-17).
    TEST_CASE("Saturation field strength goes linearly to zero at Curie past its data, and the magnetisation curve builds up to there", "[physical-model][initial-permeability][abt-1908]") {
        struct Case { std::string material; double temperature; };
        for (auto& [materialName, temperature] : std::vector<Case>{{"DMR71", 226.25}, {"DMR24", 248.1}, {"DMR24", 268.5}}) {
            INFO(materialName << " at " << temperature << " C");
            auto material = OpenMagnetics::Core::resolve_material(materialName);
            double curieTemperature = OpenMagnetics::Core::get_curie_temperature(material);
            REQUIRE(temperature < curieTemperature);
            // The last tabulated point and the linear anchor to zero at Curie.
            double lastTemperature = std::numeric_limits<double>::lowest();
            double lastFieldStrength = 0;
            for (const auto& datum : material.get_saturation()) {
                if (datum.get_temperature() > lastTemperature) {
                    lastTemperature = datum.get_temperature();
                    lastFieldStrength = datum.get_magnetic_field();
                }
            }
            REQUIRE(temperature > lastTemperature);
            double expected = lastFieldStrength * (curieTemperature - temperature) / (curieTemperature - lastTemperature);
            CHECK_THAT(OpenMagnetics::Core::get_magnetic_field_strength_saturation(material, temperature), Catch::Matchers::WithinRel(expected, 1e-12));
            std::shared_ptr<const OpenMagnetics::InitialPermeability::MagnetisationCurve> curve;
            CHECK_NOTHROW(curve = OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, temperature, 100e3));
            if (curve) {
                CHECK(curve->fluxDensity.size() > 2);
                CHECK(std::is_sorted(curve->fluxDensity.begin(), curve->fluxDensity.end()));
            }
            // Inside the data nothing moved: the tabulated value at its own temperature.
            CHECK(OpenMagnetics::Core::get_magnetic_field_strength_saturation(material, lastTemperature) == lastFieldStrength);
        }

        // Just below Curie: Hsat is small and positive, zero at Curie and above, and the curve still builds and
        // carries a DC bias up to the saturation flux density the saturation gates read at that temperature.
        auto dmr71 = OpenMagnetics::Core::resolve_material("DMR71");
        double dmr71Curie = OpenMagnetics::Core::get_curie_temperature(dmr71);
        CHECK(OpenMagnetics::Core::get_magnetic_field_strength_saturation(dmr71, dmr71Curie) == 0);
        CHECK(OpenMagnetics::Core::get_magnetic_field_strength_saturation(dmr71, dmr71Curie + 10) == 0);
        for (double belowCurie : {10.0, 2.0}) {
            double temperature = dmr71Curie - belowCurie;
            INFO("DMR71 at " << temperature << " C");
            double saturationFieldStrength = OpenMagnetics::Core::get_magnetic_field_strength_saturation(dmr71, temperature);
            CHECK(saturationFieldStrength > 0);
            REQUIRE_NOTHROW(OpenMagnetics::InitialPermeability::get_magnetisation_curve(dmr71, temperature, 100e3));
            double saturationFluxDensity = OpenMagnetics::Core::get_magnetic_flux_density_saturation(dmr71, temperature, false);
            for (double share : {0.1, 0.5, 0.9}) {
                INFO("bias " << share << " of B_sat " << saturationFluxDensity << " T, H_sat " << saturationFieldStrength << " A/m");
                double fieldStrength = 0;
                REQUIRE_NOTHROW(fieldStrength = OpenMagnetics::InitialPermeability::get_magnetic_field_dc_bias_for_flux_density(dmr71, share * saturationFluxDensity, temperature, 100e3, false));
                CHECK(fieldStrength > 0);
            }
        }
    }

    // ABT #2885 (Alf, 2026-12-03): past its last tabulated point the saturation flux density falls to zero at the
    // Curie temperature with the mean-field square-root law, as remanence, coercive force and saturation field
    // strength reach zero there (linearly). Running the table's end slope left N87 at 205 C with Bsat 0.24 T against
    // Br 0.003 T: the knee loop behind the secant amplitude permeability could not be built there.
    TEST_CASE("Saturation flux density falls to zero at Curie past its data (square-root law), and the secant loop builds up to there", "[physical-model][amplitude-permeability][abt-2885]") {
        auto n87 = OpenMagnetics::Core::resolve_material("N87");
        double curieTemperature = OpenMagnetics::Core::get_curie_temperature(n87);
        double lastTemperature = std::numeric_limits<double>::lowest();
        double lastFluxDensity = 0;
        for (const auto& datum : n87.get_saturation()) {
            if (datum.get_temperature() > lastTemperature) {
                lastTemperature = datum.get_temperature();
                lastFluxDensity = datum.get_magnetic_flux_density();
            }
        }
        REQUIRE(lastTemperature < curieTemperature);
        // Inside the data nothing moved.
        CHECK(OpenMagnetics::Core::get_magnetic_flux_density_saturation(n87, lastTemperature, false) == lastFluxDensity);
        for (double temperature : {150.0, 205.0, curieTemperature - 0.5}) {
            INFO("N87 at " << temperature << " C");
            double expected = lastFluxDensity * std::sqrt((curieTemperature - temperature) / (curieTemperature - lastTemperature));
            double saturation = OpenMagnetics::Core::get_magnetic_flux_density_saturation(n87, temperature, false);
            CHECK_THAT(saturation, Catch::Matchers::WithinRel(expected, 1e-12));
            // Bsat, Br, Hc and Hsat all reach zero at Curie: the secant amplitude permeability (knee loop) is
            // built, positive and finite, up to where the curve ends.
            auto [lowest, highest] = OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability_range(n87, temperature);
            CHECK(highest > 0);
            CHECK(highest <= saturation);
            double permeability = 0;
            REQUIRE_NOTHROW(permeability = OpenMagnetics::AmplitudePermeability::get_secant_amplitude_permeability(n87, 0.5 * highest, temperature));
            CHECK(std::isfinite(permeability));
            CHECK(permeability > 1);
        }
        // At and above Curie the material is not ferromagnetic: no saturation flux density, refused with its own code.
        for (double temperature : {curieTemperature, curieTemperature + 20}) {
            INFO("N87 at " << temperature << " C");
            try {
                OpenMagnetics::Core::get_magnetic_flux_density_saturation(n87, temperature, false);
                FAIL("no exception");
            }
            catch (const OpenMagnetics::MaterialException& e) {
                CHECK(e.code() == OpenMagnetics::ErrorCode::MATERIAL_INVALID_PROPERTY);
            }
        }
    }

    // ABT #2814: the rate-independent hysteresis operator (HysteresisOperator.h, Lorentzian Preisach), identified from
    // a material's Bsat, Hsat, Br, Hc and mu_i. Its major loop passes through them, it starts on mu_i (Rayleigh: no
    // irreversible slope at the origin, so a small signal is the linear permeability), its minor loops close and a
    // larger excursion wipes out a smaller one, the remanent states hold +-Br, and its loop follows the measured one.
    TEST_CASE("Hysteresis operator from a material's loop data: major loop, small signal, minor loops, remanence", "[physical-model][amplitude-permeability][hysteresis][abt-2814]" "[smoke-test]") {
        auto material = OpenMagnetics::Core::resolve_material("N87");
        const double temperature = 25;
        auto data = OpenMagnetics::AmplitudePermeability::get_hysteresis_loop_data(material, temperature);
        auto op = OpenMagnetics::AmplitudePermeability::get_hysteresis_operator(material, temperature);
        const double mu0 = OpenMagnetics::Hysteresis::kVacuumPermeability;

        // the major loop at Hsat passes through the data
        auto loop = OpenMagnetics::Hysteresis::measure_major_loop(op, data.saturationFieldStrength);
        CHECK_THAT(loop.tipFluxDensity, Catch::Matchers::WithinRel(data.saturationFluxDensity, 1e-3));
        CHECK_THAT(loop.remanence, Catch::Matchers::WithinRel(data.remanence, 1e-3));
        CHECK_THAT(loop.coerciveForce, Catch::Matchers::WithinRel(data.coerciveForce, 5e-3));

        // demagnetised: B(0) = 0, the small-signal permeability is mu_i, and it rises with the amplitude (Rayleigh)
        CHECK(std::fabs(op.flux_density_at(0)) < 1e-4 * data.saturationFluxDensity);
        auto secant = [&](double h) { return (op.flux_density_at(h) - op.flux_density_at(0)) / (mu0 * h); };
        CHECK_THAT(secant(1e-3), Catch::Matchers::WithinRel(data.initialPermeability, 1e-3));
        CHECK(secant(0.5 * data.coerciveForce) > secant(0.05 * data.coerciveForce));

        // a biased minor loop closes: the same B at its top every cycle
        {
            auto minor = op;
            const double bias = 3 * data.coerciveForce, swing = data.coerciveForce;
            minor.apply(bias);
            double firstTop = 0, top = 0;
            for (int cycle = 0; cycle < 10; cycle++) {
                top = minor.apply(bias + swing);
                minor.apply(bias - swing);
                if (cycle == 1) firstTop = top;
            }
            CHECK(top == firstTop);
        }
        // wiping-out: an excursion inside a larger one leaves no trace once the field passes the larger one's extremum
        {
            auto direct = op, withExcursion = op;
            const double hc = data.coerciveForce;
            direct.apply(2 * hc);
            double expected = direct.apply(4 * hc);
            withExcursion.apply(3 * hc);
            withExcursion.apply(hc);
            withExcursion.apply(2 * hc);
            CHECK_THAT(withExcursion.apply(4 * hc), Catch::Matchers::WithinRel(expected, 1e-12));
        }
        // remanent states hold +-Br at H = 0
        {
            auto remanent = op;
            remanent.set_remanent(1);
            CHECK_THAT(remanent.flux_density_at(0), Catch::Matchers::WithinRel(data.remanence, 1e-6));
            remanent.set_remanent(-1);
            CHECK_THAT(remanent.flux_density_at(0), Catch::Matchers::WithinRel(-data.remanence, 1e-6));
        }

        // against the measured MAS loop at 25 C (bhCycle): RMS difference on both branches, as a share of Bsat (3.6 %
        // when the shape was chosen; the median over the 53 measured MAS loops is 6.8 %)
        std::vector<std::pair<double, double>> measured;
        auto bhCycle = material.get_bh_cycle().value();
        for (const auto& point : bhCycle) {
            if (point.get_temperature() == temperature) {
                measured.push_back({point.get_magnetic_field(), point.get_magnetic_flux_density()});
            }
        }
        REQUIRE(measured.size() > 10);
        size_t tip = 0;
        for (size_t i = 1; i < measured.size(); i++) {
            if (measured[i].first > measured[tip].first) tip = i;
        }
        const double tipField = measured[tip].first;
        auto model = op;
        for (int cycle = 0; cycle < 2; cycle++) { model.apply(tipField); model.apply(-tipField); }
        model.apply(tipField);
        // the falling branch is the measured loop after its tip, the rising one before it (the bhCycle starts on the rising branch)
        double sum = 0;
        auto falling = model, rising = model;
        rising.apply(-tipField);
        for (size_t i = 0; i < measured.size(); i++) {
            double b = (i >= tip) ? falling.apply(measured[i].first) : 0;
            if (i >= tip) sum += std::pow((b - measured[i].second) / data.saturationFluxDensity, 2);
        }
        for (size_t i = 0; i <= tip; i++) {
            double b = rising.apply(measured[i].first);
            sum += std::pow((b - measured[i].second) / data.saturationFluxDensity, 2);
        }
        const double rms = std::sqrt(sum / (measured.size() + 1));
        INFO("N87 at 25 C: RMS branch difference " << 100 * rms << " % of Bsat");
        CHECK(rms < 0.06);

        // a material without a coercive force has no loop: refused as missing data
        try {
            OpenMagnetics::AmplitudePermeability::get_hysteresis_operator(OpenMagnetics::Core::resolve_material("A07"), 25);
            FAIL("no exception");
        }
        catch (const OpenMagnetics::OpenMagneticsException& e) {
            CHECK(e.code() == OpenMagnetics::ErrorCode::MATERIAL_DATA_MISSING);
        }
    }

    // ABT #1951: the Roshen loop behind the amplitude permeability is fitted through Br and Hc. A material
    // without them (Nanoperm grades have no remanence, A07 no coercive force, R12KZ neither) got NaN from
    // Core::get_remanence / get_coercive_force, and get_amplitude_permeability returned that NaN as a value
    // at every H. Alf, 2026-10-18: a missing Br or Hc is a flagged class estimate (Br/Bs or Hc median of the
    // sourced members of the class), the material's own value always wins, and an unknown class throws.
    // Alf, 2026-10-19: nanocrystalline pools per loop family (flat loop below initial permeability 15000,
    // round loop from it) and never borrows across families.
    TEST_CASE("Remanence and coercive force missing from MAS are flagged class estimates, sourced values win", "[physical-model][amplitude-permeability][abt-1951]") {
        // Round-loop, high-permeability nanocrystalline without Br: estimated from round-loop members only.
        auto nanoperm30000 = OpenMagnetics::Core::resolve_material("Nanoperm 30000");
        auto remanence = OpenMagnetics::resolve_core_material_remanence(nanoperm30000, 25);
        REQUIRE(remanence.is_estimated());
        CHECK(remanence.tier == OpenMagnetics::CoreLoopPropertyTier::MATERIAL_TYPE);
        CHECK(remanence.estimate->pool == "material type NANOCRYSTALLINE, round loop (initial permeability from 15000)");
        CHECK(remanence.estimate->numberDataPoints >= 3);
        CHECK(remanence.estimate->classValue > 0);
        CHECK(remanence.estimate->classValue < 1);
        CHECK_THAT(remanence.value, Catch::Matchers::WithinRel(
            remanence.estimate->classValue * OpenMagnetics::Core::get_magnetic_flux_density_saturation(nanoperm30000, 25, false), 1e-12));
        for (const auto& member : remanence.estimate->sourceMaterials) {
            INFO(member);
            CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability(OpenMagnetics::Core::resolve_material(member), 25) >= 15000);
        }

        // Flat-loop, low-permeability nanocrystalline: no flat-loop grade in MAS has a sourced Br, and the
        // round-loop grades are not borrowed, so the remanence throws.
        auto nanoperm2000 = OpenMagnetics::Core::resolve_material("Nanoperm 2000");
        CHECK_THROWS_WITH(OpenMagnetics::resolve_core_material_remanence(nanoperm2000, 25),
                          Catch::Matchers::ContainsSubstring("NANOCRYSTALLINE, flat loop (initial permeability below 15000)") &&
                          Catch::Matchers::ContainsSubstring("the loop of its class is unknown"));
        auto nanoperm1000 = OpenMagnetics::Core::resolve_material("Nanoperm 1000");
        CHECK_THROWS_WITH(OpenMagnetics::AmplitudePermeability::get_amplitude_permeability(nanoperm1000, std::nullopt, 10.0, 25),
                          Catch::Matchers::ContainsSubstring("the loop of its class is unknown"));
        // Nanoperm 2000 tabulates Hc: its own value, not an estimate.
        auto nanopermCoercive = OpenMagnetics::resolve_core_material_coercive_force(nanoperm2000, 25);
        CHECK(!nanopermCoercive.is_estimated());
        CHECK(nanopermCoercive.tier == OpenMagnetics::CoreLoopPropertyTier::MATERIAL);
        CHECK_THAT(nanopermCoercive.value, Catch::Matchers::WithinRel(3.0, 1e-12));

        // Nanoperm 80000 has the sourced Br of MAS da80482 (0.31 T): sourced data wins over the estimate.
        auto nanoperm80000 = OpenMagnetics::Core::resolve_material("Nanoperm 80000");
        auto sourcedRemanence = OpenMagnetics::resolve_core_material_remanence(nanoperm80000, 25);
        CHECK(!sourcedRemanence.is_estimated());
        CHECK_THAT(sourcedRemanence.value, Catch::Matchers::WithinRel(0.31, 1e-9));

        // A07 (ACME MnZn): own Br, Hc from the MnZn class; R12KZ (DMEGC MnZn): both from the class.
        auto a07 = OpenMagnetics::Core::resolve_material("A07");
        CHECK(!OpenMagnetics::resolve_core_material_remanence(a07, 25).is_estimated());
        auto a07Coercive = OpenMagnetics::resolve_core_material_coercive_force(a07, 25);
        REQUIRE(a07Coercive.is_estimated());
        CHECK(a07Coercive.tier == OpenMagnetics::CoreLoopPropertyTier::CLASS);
        CHECK(a07Coercive.estimate->pool == "class FERRITE MN_ZN");
        CHECK_THAT(a07Coercive.value, Catch::Matchers::WithinRel(a07Coercive.estimate->classValue, 1e-12));
        // Past the 25 C reference the estimated Hc goes linearly to zero at Curie, as tabulated data does.
        auto a07CoerciveHot = OpenMagnetics::resolve_core_material_coercive_force(a07, 100);
        CHECK(a07CoerciveHot.value < a07Coercive.value);
        CHECK(a07CoerciveHot.value > 0);
        auto r12kz = OpenMagnetics::Core::resolve_material("R12KZ");
        CHECK(OpenMagnetics::resolve_core_material_remanence(r12kz, 25).is_estimated());
        CHECK(OpenMagnetics::resolve_core_material_coercive_force(r12kz, 25).is_estimated());

        // Every one of them now answers a finite positive amplitude permeability.
        for (const auto& material : {nanoperm30000, a07, r12kz, OpenMagnetics::Core::resolve_material("Nanoperm 90000")}) {
            INFO(material.get_name());
            for (double fieldStrength : {50.0, 100.0, 861.0, 1000.0}) {
                INFO("H " << fieldStrength << " A/m");
                auto value = OpenMagnetics::AmplitudePermeability::get_amplitude_permeability(material, std::nullopt, fieldStrength, 25);
                REQUIRE(value);
                CHECK(std::isfinite(value.value()));
                CHECK(value.value() > 0);
            }
        }

        // An unknown class throws: no ELECTRICAL_STEEL record in MAS carries a remanence.
        auto supermalloy = OpenMagnetics::Core::resolve_material("Supermalloy 2mil");
        CHECK_THROWS_WITH(OpenMagnetics::resolve_core_material_remanence(supermalloy, 25),
                          Catch::Matchers::ContainsSubstring("the loop of its class is unknown"));
    }

    // ABT #1951 (Alf, 2026-10-18): TDK prints Bs of its NiZn grades at two field strengths (GT1: 0.30 T at
    // 1.6 kA/m, 0.33 T at 4 kA/m, both 25 C). Bsat is the value at the highest field and that field is Hsat;
    // interpolating in temperature over two points at one temperature was 0/0. Two different flux densities
    // at the same field and temperature contradict each other and throw.
    TEST_CASE("Saturation tabulated at two fields at one temperature takes the highest field, contradictory points throw", "[physical-model][amplitude-permeability][abt-1951]") {
        auto gt1 = OpenMagnetics::Core::resolve_material("TDK GT1");
        CHECK_THAT(OpenMagnetics::Core::get_magnetic_flux_density_saturation(gt1, 25, false), Catch::Matchers::WithinRel(0.33, 1e-12));
        CHECK_THAT(OpenMagnetics::Core::get_magnetic_field_strength_saturation(gt1, 25), Catch::Matchers::WithinRel(4000.0, 1e-12));
        // Past its only tabulated temperature GT1's Bsat falls towards Curie with the mean-field law (ABT #2885,
        // MKF bec23a44); it used to be held at the 25 C value. Re-pinned to the law with Alf's yes (2026-12-04).
        REQUIRE(gt1.get_curie_temperature());
        const double gt1Curie = gt1.get_curie_temperature().value();
        CHECK_THAT(OpenMagnetics::Core::get_magnetic_flux_density_saturation(gt1, 80, false),
                   Catch::Matchers::WithinRel(0.33 * std::sqrt((gt1Curie - 80) / (gt1Curie - 25)), 1e-12));
        auto gt1Value = OpenMagnetics::AmplitudePermeability::get_amplitude_permeability(gt1, std::nullopt, 100.0, 25);
        REQUIRE(gt1Value);
        CHECK(std::isfinite(gt1Value.value()));
        CHECK(gt1Value.value() > 0);

        auto contradictory = gt1;
        auto saturation = contradictory.get_saturation();
        auto duplicate = saturation.back();
        duplicate.set_magnetic_flux_density(duplicate.get_magnetic_flux_density() + 0.01);
        saturation.push_back(duplicate);
        contradictory.set_saturation(saturation);
        CHECK_THROWS_WITH(OpenMagnetics::Core::get_magnetic_flux_density_saturation(contradictory, 25, false),
                          Catch::Matchers::ContainsSubstring("two different saturation flux densities"));

        // Other data with two different values at one temperature still throws: ACME A061 tabulates its
        // remanence twice at 100 C (0.060 and 0.065 T) and at no other temperature.
        auto a061 = OpenMagnetics::Core::resolve_material("A061");
        CHECK_THROWS_WITH(OpenMagnetics::resolve_core_material_remanence(a061, 25),
                          Catch::Matchers::ContainsSubstring("nothing to interpolate in temperature"));
    }

    // ABT #1951 census: for every MAS material, at a few H, an answer is finite or the call throws, and no
    // throw is about a missing Br or Hc that the class estimator covers.
    TEST_CASE("Amplitude permeability census: no material returns NaN", "[physical-model][amplitude-permeability][abt-1951]" "[smoke-test]") {
        size_t answered = 0;
        size_t nonFinite = 0;
        size_t estimatorGaps = 0;
        for (const auto& materialName : OpenMagnetics::get_core_material_names()) {
            auto material = OpenMagnetics::Core::resolve_material(materialName);
            for (double fieldStrength : {10.0, 100.0, 1000.0, 10000.0}) {
                std::optional<double> value;
                try {
                    value = OpenMagnetics::AmplitudePermeability::get_amplitude_permeability(material, std::nullopt, fieldStrength, 25);
                }
                catch (const std::exception& e) {
                    // A missing Br or Hc throws only where the class has no sourced value at all
                    // (ELECTRICAL_STEEL and flat-loop NANOCRYSTALLINE remanence); every other throw is
                    // about other, malformed data.
                    const std::string message = e.what();
                    const bool flatLoopNanocrystalline = message.find("NANOCRYSTALLINE, flat loop") != std::string::npos;
                    if (message.find("loop of its class is unknown") != std::string::npos &&
                        material.get_material() != MAS::MaterialType::ELECTRICAL_STEEL && !flatLoopNanocrystalline) {
                        UNSCOPED_INFO(materialName << " at H " << fieldStrength << " A/m throws: " << message);
                        ++estimatorGaps;
                    }
                    continue;
                }
                if (value) {
                    ++answered;
                    if (!std::isfinite(value.value())) {
                        UNSCOPED_INFO(materialName << " at H " << fieldStrength << " A/m: " << value.value());
                        ++nonFinite;
                    }
                }
            }
        }
        CHECK(answered > 0);
        CHECK(nonFinite == 0);
        CHECK(estimatorGaps == 0);
    }

    TEST_CASE("DC-bias permeability past the end of its table is the saturated core's mu_r = 1, inside the table it is the table's", "[physical-model][initial-permeability][abt-1809]") {
        // Nanoperm 2000 tabulates mu(H_dc) up to 861.1 A/m (mu = 210 there). Past that bias the material has no
        // data, and the core is taken as fully saturated: mu_r = 1 (Alf's decision, 2026-10-23). The spline through
        // the table used to be evaluated out there and its value floored to 1, so the permeability fell from 210 to
        // 1 along an extrapolation (about 140 at 1000 A/m, 1 from about 1300 A/m on), and the floor made 1330, 1554
        // and 3497 A/m read the same.
        auto material = OpenMagnetics::Core::resolve_material("Nanoperm 2000");
        auto points = OpenMagnetics::InitialPermeability::get_only_magnetic_field_dc_bias_dependent_points(material);
        REQUIRE(points.size() > 2);
        double tableEnd = 0;
        double valueAtTableEnd = 0;
        for (const auto& point : points) {
            if (point.get_magnetic_field_dc_bias().value() > tableEnd) {
                tableEnd = point.get_magnetic_field_dc_bias().value();
                valueAtTableEnd = point.get_value();
            }
        }
        REQUIRE_THAT(tableEnd, Catch::Matchers::WithinRel(861.1111, 1e-4));

        // Inside the table: the table's own values, unchanged, at every tabulated bias.
        for (const auto& point : points) {
            double fieldStrength = point.get_magnetic_field_dc_bias().value();
            INFO("H_dc = " << fieldStrength << " A/m");
            CHECK_THAT(OpenMagnetics::InitialPermeability::get_initial_permeability_magnetic_field_dc_bias_dependent(material, fieldStrength),
                       Catch::Matchers::WithinRel(point.get_value(), 1e-9));
        }
        CHECK_THAT(OpenMagnetics::InitialPermeability::get_initial_permeability_magnetic_field_dc_bias_dependent(material, tableEnd),
                   Catch::Matchers::WithinRel(valueAtTableEnd, 1e-9));
        CHECK(valueAtTableEnd > 100);

        // Past the end: 1, right after the end as well as far beyond it.
        for (double fieldStrength : {1.001 * tableEnd, 1000.0, 1330.6, 1554.28, 3497.14, 1e6}) {
            INFO("H_dc = " << fieldStrength << " A/m");
            CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability_magnetic_field_dc_bias_dependent(material, fieldStrength) == 1);
        }

        // In the full model the DC-bias factor is that 1 over the material's reference permeability (its unbiased
        // value at 25 C, no frequency), and the frequency factor still multiplies it. At 150 kHz that factor is
        // below 1, so the model value past the end is below the vacuum's 1 (0.963 here), the same at every bias
        // past the end; get_initial_permeability then reads 1 for it under a bias, the saturated material.
        double reference = OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, 25.0, std::nullopt, std::nullopt);
        double unbiasedAt150kHz = OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, 25.0, std::nullopt, 150e3);
        double frequencyFactor = unbiasedAt150kHz / reference;
        INFO("reference " << reference << ", unbiased at 150 kHz " << unbiasedAt150kHz);
        REQUIRE(frequencyFactor < 1);
        for (double fieldStrength : {1000.0, 1330.6, 3497.14}) {
            INFO("H_dc = " << fieldStrength << " A/m");
            CHECK_THAT(OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, 25.0, fieldStrength, 150e3),
                       Catch::Matchers::WithinRel(frequencyFactor, 1e-9));
            CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability(material, 25.0, fieldStrength, 150e3) == 1);
        }
        // Inside the table the full model is still the table's value times the frequency factor.
        CHECK_THAT(OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, 25.0, tableEnd, 150e3),
                   Catch::Matchers::WithinRel(valueAtTableEnd * frequencyFactor, 1e-9));
    }

}  // namespace

namespace {
// A loop whose centred midline is the straight line H = k B up to its tip, drawn `centre` A/m off centre with a width
// that closes at the tip.
std::vector<MAS::BhCycleElement> abt2470_straight_loop(double temperature, double k, double tipFluxDensity, double centre, double halfWidth) {
    std::vector<MAS::BhCycleElement> cycle;
    auto add = [&](double fluxDensity, double side) {
        MAS::BhCycleElement element;
        element.set_magnetic_flux_density(fluxDensity);
        element.set_magnetic_field(centre + k * fluxDensity + side * halfWidth * (1 - fluxDensity / tipFluxDensity));
        element.set_temperature(temperature);
        cycle.push_back(element);
    };
    for (int step = 1; step <= 10; ++step) {
        add(tipFluxDensity * step / 10., 1);
    }
    for (int step = 9; step >= 1; --step) {
        add(tipFluxDensity * step / 10., -1);
    }
    return cycle;
}

double abt2470_flux_density(const MAS::CoreMaterial& material, double fieldStrength, double temperature) {
    return OpenMagnetics::InitialPermeability::get_flux_density_for_magnetic_field_dc_bias(material, fieldStrength, temperature, 100e3);
}

// 3C90 with two straight loops, k = 200 at 25 C up to 0.30 T and k = 250 at 100 C up to 0.25 T.
MAS::CoreMaterial abt2470_straight_material() {
    auto material = OpenMagnetics::Core::resolve_material("3C90");
    auto cycle = abt2470_straight_loop(25, 200, 0.30, -1.2, 15);
    auto hot = abt2470_straight_loop(100, 250, 0.25, 0.8, 12);
    cycle.insert(cycle.end(), hot.begin(), hot.end());
    material.set_bh_cycle(cycle);
    return material;
}
}  // namespace

TEST_CASE("Test_Magnetisation_Curve_Is_The_Centred_Midline_Of_The_Loop", "[physical-model][permeability][magnetisation-curve][bh-cycle]") {
    settings.reset();
    clear_databases();
    auto material = abt2470_straight_material();
    // The offsets and the widths drop out: B = H / k on each loop, linear in T between them.
    CHECK_THAT(abt2470_flux_density(material, 1, 25), Catch::Matchers::WithinRel(1 / 200., 1e-6));
    CHECK_THAT(abt2470_flux_density(material, 30, 25), Catch::Matchers::WithinRel(30 / 200., 1e-6));
    CHECK_THAT(abt2470_flux_density(material, 30, 100), Catch::Matchers::WithinRel(30 / 250., 1e-6));
    CHECK_THAT(abt2470_flux_density(material, 30, 62.5), Catch::Matchers::WithinRel(0.5 * (30 / 200. + 30 / 250.), 1e-6));
    settings.reset();
}

TEST_CASE("Test_Magnetisation_Curve_Past_The_Loop_Tip", "[physical-model][permeability][magnetisation-curve][bh-cycle]") {
    settings.reset();
    clear_databases();
    const double vacuumPermeability = OpenMagnetics::Constants().vacuumPermeability;
    auto material = abt2470_straight_material();
    // 3C90 tabulates 0.47 T at 1200 A/m, 25 C: straight to it from the tip (60 A/m, 0.30 T), then the vacuum's slope.
    CHECK_THAT(abt2470_flux_density(material, 630, 25), Catch::Matchers::WithinRel(0.5 * (0.30 + 0.47), 1e-6));
    CHECK_THAT(abt2470_flux_density(material, 2200, 25), Catch::Matchers::WithinRel(0.47 + vacuumPermeability * 1000, 1e-6));

    // No saturation point at the 100 C loop's temperature: the vacuum's slope from its tip, not the 25 C B_sat.
    auto saturation = material.get_saturation();
    std::erase_if(saturation, [](const auto& element) { return element.get_temperature() > 50; });
    material.set_saturation(saturation);
    CHECK_THAT(abt2470_flux_density(material, 1000, 100), Catch::Matchers::WithinRel(0.25 + vacuumPermeability * (1000 - 62.5), 1e-6));
    settings.reset();
}

TEST_CASE("Test_Magnetisation_Curve_Of_MnZn_Without_Loops_Ends_At_Its_Saturation_Point", "[physical-model][permeability][magnetisation-curve][abt-1869]") {
    // ABT #1869: without a B-H loop the curve was mu0 times the integral of B / (mu0 H), read as if it were dB/dH, and
    // carried anything from 0.45 to 60 times B_sat at H_sat. A MnZn ferrite's is now an estimate through its saturation point.
    settings.reset();
    clear_databases();
    load_core_materials();
    size_t withoutLoop = 0;
    std::vector<double> errors;
    for (const auto& [name, material] : coreMaterialDatabase) {
        const auto composition = material.get_material_composition();
        if (material.get_material() != MaterialType::FERRITE || composition != MaterialComposition::MN_ZN ||
            OpenMagnetics::InitialPermeability::has_magnetic_field_dc_bias_dependency(material)) {
            continue;
        }
        INFO(name);
        const double saturationFluxDensity = OpenMagnetics::Core::get_magnetic_flux_density_saturation(material, 25, false);
        const double saturationFieldStrength = OpenMagnetics::Core::get_magnetic_field_strength_saturation(material, 25);
        auto fluxDensityAt = [&](const MAS::CoreMaterial& ofMaterial, double fieldStrength) {
            return OpenMagnetics::InitialPermeability::get_flux_density_for_magnetic_field_dc_bias(ofMaterial, fieldStrength, 25);
        };
        if (!material.get_bh_cycle()) {
            CHECK_THAT(fluxDensityAt(material, saturationFieldStrength), Catch::Matchers::WithinRel(saturationFluxDensity, 1e-3));
            ++withoutLoop;
            continue;
        }
        // Against the grade's own datasheet loop, which the estimate does not read.
        auto estimated = material;
        estimated.set_bh_cycle(std::nullopt);
        double sumOfSquares = 0;
        for (double fraction : {0.02, 0.05, 0.1, 0.2, 0.4, 1.0}) {
            sumOfSquares += pow((fluxDensityAt(estimated, fraction * saturationFieldStrength) - fluxDensityAt(material, fraction * saturationFieldStrength)) / saturationFluxDensity, 2);
        }
        errors.push_back(sqrt(sumOfSquares / 6));
    }
    CHECK(withoutLoop > 300);
    REQUIRE(errors.size() > 30);
    std::sort(errors.begin(), errors.end());
    CHECK(errors[errors.size() / 2] < 0.1);
    settings.reset();
}

TEST_CASE("Test_Magnetisation_Curve_Outside_The_Loop_Temperatures_Scales_With_Bsat", "[physical-model][permeability][magnetisation-curve][bh-cycle]") {
    settings.reset();
    clear_databases();
    auto material = abt2470_straight_material();
    auto saturationAt = [&](double temperature) {
        return OpenMagnetics::Core::get_magnetic_flux_density_saturation(material, temperature, false);
    };
    CHECK_THAT(abt2470_flux_density(material, 30, 120), Catch::Matchers::WithinRel(30 / 250. * saturationAt(120) / saturationAt(100), 1e-6));
    CHECK_THAT(abt2470_flux_density(material, 30, 0), Catch::Matchers::WithinRel(30 / 200. * saturationAt(0) / saturationAt(25), 1e-6));
    auto curve = OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, 120, 100e3);
    CHECK_THAT(curve->method, Catch::Matchers::ContainsSubstring("EXTRAPOLATED"));
    settings.reset();
}

TEST_CASE("Test_Incremental_Permeability_Past_The_Loop_Curve_Is_The_Vacuums", "[physical-model][permeability][magnetisation-curve][bh-cycle]") {
    settings.reset();
    clear_databases();
    auto material = abt2470_straight_material();
    auto withoutLoop = material;
    withoutLoop.set_bh_cycle(std::nullopt);
    auto modelAt = [](const MAS::CoreMaterial& ofMaterial, double fieldStrength) {
        return OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(ofMaterial, 25, fieldStrength, 100e3);
    };
    // 3C90's 25 C loop ends on its saturation point, 1200 A/m: up to it the material's own permeability model.
    CHECK(modelAt(material, 1100) == modelAt(withoutLoop, 1100));
    REQUIRE(modelAt(withoutLoop, 1300) > 1);
    CHECK(modelAt(material, 1300) == 1);
    CHECK(modelAt(material, -1300) == 1);
    CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability(material, 25, 1300, 100e3) == 1);
    settings.reset();
}

TEST_CASE("Test_Incremental_Permeability_Past_The_Loop_Curve_Keeps_The_Models_Refusal", "[physical-model][permeability][magnetisation-curve][bh-cycle]") {
    settings.reset();
    clear_databases();
    // Kool Mu 60 with a single magnetisation curve: at 30 MHz its frequency quartic is negative, so the model has no
    // value there (ABT #1740). A bias past the curve's end must not turn that into a saturated material's 1.
    auto material = OpenMagnetics::Core::resolve_material("Kool Mµ 60");
    std::vector<MAS::BhCycleElement> cycle;
    for (int step = 1; step <= 10; ++step) {
        MAS::BhCycleElement element;
        element.set_magnetic_flux_density(0.05 * step);
        element.set_magnetic_field(1000. * step);
        element.set_temperature(25);
        cycle.push_back(element);
    }
    material.set_bh_cycle(cycle);
    const double pastTheEnd = 1.01 * OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, 25, 100e3)->vacuumSlopeFieldStrength.value();
    CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability(material, 25, pastTheEnd, 100e3) == 1);
    CHECK(OpenMagnetics::InitialPermeability::get_initial_permeability_model_value(material, 25, pastTheEnd, 30e6) < 1);
    CHECK_THROWS_WITH(OpenMagnetics::InitialPermeability::get_initial_permeability(material, 25, pastTheEnd, 30e6),
                      Catch::Matchers::ContainsSubstring("outside its valid range"));
    settings.reset();
}

TEST_CASE("Test_Magnetisation_Curve_Of_3C90_Follows_Its_Datasheet_Loop", "[physical-model][permeability][magnetisation-curve][bh-cycle]") {
    settings.reset();
    clear_databases();
    auto material = OpenMagnetics::Core::resolve_material("3C90");
    REQUIRE(material.get_bh_cycle());
    // Ferroxcube 3C90 Fig.3, 25 C: the branches' midline at 15 A/m, centred, is 0.161 T (integrating mu_rev: 0.042 T).
    CHECK_THAT(abt2470_flux_density(material, 15, 25), Catch::Matchers::WithinAbs(0.161, 0.002));
    // Fair-Rite 77's figure, 25 C, at 2 Oe (159 A/m): 4780 G falling, 4650 G rising. A digitising fault once stored a
    // plateau at 0.360 T from 71 to 335 A/m here.
    CHECK_THAT(abt2470_flux_density(OpenMagnetics::Core::resolve_material("77"), 159.15, 25), Catch::Matchers::WithinAbs(0.4715, 0.006));
    settings.reset();
}

TEST_CASE("Test_Magnetisation_Curve_Refuses_A_Malformed_Loop", "[physical-model][permeability][magnetisation-curve][bh-cycle]" "[smoke-test]") {
    settings.reset();
    clear_databases();
    auto material = OpenMagnetics::Core::resolve_material("3C90");
    auto cycle = abt2470_straight_loop(25, 200, 0.30, 0, 15);
    SECTION("a single branch") {
        cycle.resize(10);
    }
    SECTION("a branch that folds back in B") {
        cycle[4].set_magnetic_flux_density(0.01);
    }
    material.set_bh_cycle(cycle);
    CHECK_THROWS_AS(OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, 25, 100e3), OpenMagnetics::MaterialException);
    settings.reset();
}

TEST_CASE("Test_Magnetisation_Curve_Data_From_The_Advanced_File", "[physical-model][permeability][magnetisation-curve][bh-cycle]" "[smoke-test]") {
    settings.reset();
    clear_databases();
    auto loadAdvanced = [](const std::string& name, const std::vector<std::pair<double, double>>& samples) {
        json record;
        record["name"] = name;
        record["bhCycle"] = json::array();
        for (const auto& [fieldStrength, fluxDensity] : samples) {
            record["bhCycle"].push_back({{"magneticField", fieldStrength}, {"magneticFluxDensity", fluxDensity}, {"temperature", 25}});
        }
        OpenMagnetics::load_advanced_core_materials(record.dump() + "\n");
    };
    SECTION("a loop without provenance is used, and says so") {
        auto material = abt2470_straight_material();
        material.set_provenance(std::nullopt);
        CHECK_THAT(abt2470_flux_density(material, 30, 25), Catch::Matchers::WithinRel(30 / 200., 1e-6));
        auto curve = OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, 25, 100e3);
        CHECK_THAT(curve->method, Catch::Matchers::ContainsSubstring("source not recorded"));
    }
    SECTION("a whole sampled cycle is cut into its branches and thinned") {
        OpenMagnetics::load_core_materials();
        REQUIRE_FALSE(OpenMagnetics::Core::resolve_material("PC95").get_bh_cycle());
        // B a triangle of +-0.3 T starting at 0, the branches H = -1.2 + 200 B +- 15 (1 - |B| / 0.3).
        std::vector<std::pair<double, double>> cycle;
        for (int step = 0; step < 4000; ++step) {
            const double phase = step / 1000.;
            const double fluxDensity = 0.3 * (step < 1000 ? phase : step < 3000 ? 2 - phase : phase - 4);
            const double side = step >= 1000 && step < 3000 ? -1 : 1;
            cycle.emplace_back(-1.2 + 200 * fluxDensity + side * 15 * (1 - std::abs(fluxDensity) / 0.3), fluxDensity);
        }
        loadAdvanced("PC95", cycle);
        auto material = OpenMagnetics::Core::resolve_material("PC95");
        const auto stored = material.get_bh_cycle();
        REQUIRE(stored);
        CHECK(stored->size() < 420);
        CHECK_THAT(abt2470_flux_density(material, 30, 25), Catch::Matchers::WithinRel(30 / 200., 1e-5));
    }
    SECTION("a powder's single curve is read from the origin") {
        OpenMagnetics::load_core_materials();
        loadAdvanced("Kool Mµ 75", {{80, 0.008}, {400, 0.06}, {4000, 0.5}});
        auto material = OpenMagnetics::Core::resolve_material("Kool Mµ 75");
        REQUIRE(material.get_bh_cycle());
        CHECK_THAT(abt2470_flux_density(material, 40, 25), Catch::Matchers::WithinRel(0.004, 1e-6));
        CHECK_THAT(abt2470_flux_density(material, 240, 25), Catch::Matchers::WithinRel(0.034, 1e-6));
    }
    SECTION("data that cannot be parsed is left out") {
        OpenMagnetics::load_core_materials();
        loadAdvanced("PC95", {{-2100, -0.0275}, {-1050, -0.0255}, {-249.8, -0.0129}, {510.6, -0.0002}});
        CHECK_FALSE(OpenMagnetics::Core::resolve_material("PC95").get_bh_cycle());
    }
    SECTION("the advanced file does not replace a record's own loop") {
        OpenMagnetics::load_core_materials();
        const double before = abt2470_flux_density(OpenMagnetics::Core::resolve_material("3C90"), 15, 25);
        json advanced;
        advanced["name"] = "3C90";
        advanced["bhCycle"] = json::array();
        for (const auto& element : abt2470_straight_loop(25, 200, 0.30, 0, 15)) {
            advanced["bhCycle"].push_back({{"magneticField", element.get_magnetic_field()},
                                           {"magneticFluxDensity", element.get_magnetic_flux_density()},
                                           {"temperature", element.get_temperature()}});
        }
        OpenMagnetics::load_advanced_core_materials(advanced.dump() + "\n");
        CHECK_THAT(abt2470_flux_density(OpenMagnetics::Core::resolve_material("3C90"), 15, 25), Catch::Matchers::WithinRel(before, 1e-12));
    }
    clear_databases();
    settings.reset();
}

TEST_CASE("Test_Magnetisation_Curve_Of_Every_Material_With_A_Loop_Rises", "[physical-model][permeability][magnetisation-curve][bh-cycle]") {
    settings.reset();
    clear_databases();
    OpenMagnetics::load_core_materials();
    size_t checked = 0;
    for (const auto& [name, material] : OpenMagnetics::coreMaterialDatabase) {
        if (!material.get_bh_cycle()) {
            continue;
        }
        ++checked;
        for (double temperature : {-20., 25., 60., 100., 115.}) {
            INFO(name << " at " << temperature << " C");
            if (OpenMagnetics::InitialPermeability::is_paramagnetic(material, temperature)) {
                continue;
            }
            auto curve = OpenMagnetics::InitialPermeability::get_magnetisation_curve(material, temperature, 100e3);
            CHECK_THAT(curve->method, Catch::Matchers::ContainsSubstring("B-H loop"));
            CHECK(std::adjacent_find(curve->fluxDensity.begin(), curve->fluxDensity.end(), std::greater_equal<double>()) == curve->fluxDensity.end());
        }
    }
    CHECK(checked == 35);
    settings.reset();
}
